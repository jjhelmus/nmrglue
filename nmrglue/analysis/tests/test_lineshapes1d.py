""" Tests for nmrglue.analysis.lineshapes1d """

import numpy as np
from numpy.testing import assert_allclose
import pytest

from nmrglue.analysis import lineshapes1d as ls

X0, FWHM = 80.0, 12.0
SIGMA = FWHM / (2 * np.sqrt(2 * np.log(2)))


@pytest.mark.parametrize("f, scale", [
    (ls.sim_gauss_fwhm, FWHM),
    (ls.sim_lorentz_fwhm, FWHM),
    (ls.sim_gauss_sigma, SIGMA),
    (ls.sim_lorentz_gamma, FWHM / 2),
])
def test_unit_height_and_half_maximum(f, scale):
    assert_allclose(f(X0, X0, scale), 1)
    edges = np.array([X0 - FWHM / 2, X0 + FWHM / 2])
    assert_allclose(f(edges, X0, scale), 0.5)


@pytest.mark.parametrize("eta", [0.0, 0.3, 1.0])
def test_pvoigt(eta):
    x = np.linspace(0, 200, 401)
    expected = ((1 - eta) * ls.sim_gauss_fwhm(x, X0, FWHM) +
                eta * ls.sim_lorentz_fwhm(x, X0, FWHM))
    assert_allclose(ls.sim_pvoigt_fwhm(x, X0, FWHM, eta), expected)
    assert_allclose(ls.sim_pvoigt_fwhm(X0 + FWHM / 2, X0, FWHM, eta), 0.5)


def test_voigt_parametrizations_agree():
    x = np.linspace(0, 200, 401)
    fg, fl = 10.0, 6.0
    assert_allclose(ls.sim_voigt_fwhm(x, X0, fg, fl),
                    ls.sim_voigt_sigmagamma(
                        x, X0, fg / (2 * np.sqrt(2 * np.log(2))), fl / 2))
    assert_allclose(ls.sim_voigt_fwhm(X0, X0, fg, fl), 1)


def test_voigt_limits_and_width():
    x = np.linspace(0, 200, 20001)
    # nearly pure Gaussian and nearly pure Lorentzian
    assert_allclose(ls.sim_voigt_fwhm(x, X0, FWHM, 1e-6),
                    ls.sim_gauss_fwhm(x, X0, FWHM), atol=1e-5)
    assert_allclose(ls.sim_voigt_fwhm(x, X0, 1e-3, FWHM),
                    ls.sim_lorentz_fwhm(x, X0, FWHM), atol=1e-4)
    # Olivero and Longbothum (1977) approximation, accurate to 0.02 %
    fg, fl = 10.0, 6.0
    expected = 0.5346 * fl + np.sqrt(0.2166 * fl ** 2 + fg ** 2)
    _, width = ls.center_fwhm(ls.sim_voigt_fwhm(x, X0, fg, fl))
    assert_allclose(width * (x[1] - x[0]), expected, rtol=1e-3)


CLASSES = [
    (ls.gauss_sigma, (X0, SIGMA)),
    (ls.gauss_fwhm, (X0, FWHM)),
    (ls.lorentz_gamma, (X0, FWHM / 2)),
    (ls.lorentz_fwhm, (X0, FWHM)),
    (ls.voigt_fwhm, (X0, 8.0, 6.0)),
    (ls.voigt_sigmagamma, (X0, 3.0, 3.0)),
    (ls.pvoigt_fwhm, (X0, FWHM, 0.4)),
]


@pytest.mark.parametrize("cls, p", CLASSES)
def test_lineshape_classes(cls, p):
    obj = cls()
    sig = obj.sim(200, p)
    assert sig.shape == (200,)
    assert_allclose(sig[int(X0)], 1)
    assert obj.nparam(200) == len(p) == len(obj.pnames(200))
    assert obj.remove_edge(obj.add_edge(p, (30, 150)), (30, 150)) == p
    assert obj.add_edge(p, (30, 150))[0] == p[0] - 30
    guess = obj.guessp(sig)
    assert len(guess) == len(p)
    assert abs(guess[0] - X0) <= 0.5


@pytest.mark.parametrize("cls, p", CLASSES[:4])
def test_guessp_location_scale(cls, p):
    """ the guess of a 2 parameter lineshape is close to the truth """
    obj = cls()
    assert_allclose(obj.guessp(obj.sim(200, p)), p, rtol=0.02)


def test_pnames():
    assert ls.voigt_sigmagamma().pnames(1) == ("x0", "sigma", "gamma")
    assert ls.voigt_fwhm().pnames(1) == ("x0", "fwhm_gauss", "fwhm_lorentz")


def test_scale_class():
    obj = ls.scale()
    p = [0.5, 2.0, -1.0]
    sig = obj.sim(4, p)
    assert_allclose(sig, [1.0] + p)
    assert obj.nparam(4) == 3 and len(obj.pnames(4)) == 3
    assert_allclose(obj.guessp(3 * sig), p)
    assert obj.add_edge(p, (0, 4)) is p


def test_ls_str2class():
    for name, cls in [("g", ls.gauss_fwhm), ("l", ls.lorentz_fwhm),
                      ("v", ls.voigt_fwhm), ("pv", ls.pvoigt_fwhm),
                      ("s", ls.scale)]:
        assert isinstance(ls.ls_str2class(name), cls)
    with pytest.raises(ValueError):
        ls.ls_str2class("unknown")


def test_center_fwhm():
    sig = 10 * ls.sim_gauss_fwhm(np.arange(200.), X0, FWHM)
    for s in (sig, -sig):       # negative peaks are negated first
        center, width = ls.center_fwhm(s)
        assert center == X0
        assert_allclose(width, FWHM, rtol=0.01)


def test_center_fwhm_bymoments():
    """ the variance is normalized by the area (was off for area != 1) """
    sig = 10 * ls.sim_gauss_fwhm(np.arange(200.), X0, FWHM)
    for s in (sig, -sig, sig / sig.sum()):
        center, width = ls.center_fwhm_bymoments(s)
        assert_allclose(center, X0)
        assert_allclose(width, FWHM, rtol=1e-3)
