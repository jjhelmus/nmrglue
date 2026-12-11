""" Tests for proc_bl.als """

import numpy as np
from numpy.testing import assert_allclose
from scipy.sparse import diags
import pytest

from nmrglue.process import proc_bl

NOISE = 0.2


def _spectrum(n=4096, seed=0):
    """ Positive Lorentzian peaks on a smooth baseline with noise. """
    x = np.arange(n)
    t = np.linspace(-1, 1, n)
    peaks = sum(a / (1 + ((x - c) / w) ** 2) for a, c, w in
                [(100, 600, 3), (60, 1500, 5), (80, 2500, 2), (40, 3300, 8)])
    baseline = 5 * np.sin(1.5 * np.pi * t) + 3 * t ** 2
    noise = np.random.default_rng(seed).normal(0, NOISE, n)
    return peaks + noise, baseline


def test_als_is_whittaker_smoother_at_p_half():
    """ p=0.5 gives equal weights: one dense Whittaker solve """
    y = np.random.default_rng(1).normal(size=200)
    d = diags([1., -2., 1.], [0, 1, 2], shape=(198, 200)).toarray()
    z = np.linalg.solve(np.eye(200) + 7.0 * d.T @ d, y)
    assert_allclose(proc_bl.als(y, lam=7.0, p=0.5, niter=1), y - z)


def test_als_removes_baseline():
    signal, baseline = _spectrum()
    est = (signal + baseline) - proc_bl.als(signal + baseline)
    err = est - baseline
    # uncorrected error is up to 8; ALS sits slightly below the noise
    assert err.std() < 2 * NOISE
    assert np.abs(err).max() < 5 * NOISE


def test_als_nd_and_complex():
    signal, baseline = _spectrum(1024)
    data = np.array([signal + baseline, signal + 2 * baseline])
    out = proc_bl.als(data)
    assert out.shape == data.shape
    assert_allclose(out[0], proc_bl.als(data[0]))
    cdata = data[0] + 1j * baseline
    cout = proc_bl.als(cdata)
    assert_allclose(cout.real, out[0])
    assert_allclose(cout.imag, baseline)


def test_als_invalid_parameters():
    with pytest.raises(ValueError):
        proc_bl.als(np.zeros(10), p=1.0)
    with pytest.raises(ValueError):
        proc_bl.als(np.zeros(10), lam=0)
