""" Tests for baseline and solvent functions in nmrglue.process.proc_bl """

import numpy as np
from numpy.testing import assert_allclose
import pytest

from nmrglue.process import proc_bl

N = 256
X = np.arange(N, dtype=float)


def _peaks():
    return sum(a / (1 + ((X - c) / 2.) ** 2) for a, c in [(50, 60),
                                                          (30, 180)])


def test_calc_bl_linear_and_base():
    # piecewise linear baseline through nodes 0, 100, 255
    bl = np.interp(X, [0, 100, 255], [2.0, -1.0, 3.0])
    assert_allclose(proc_bl.calc_bl_linear(bl, [0, 100, 255]), bl)
    # node half-width averaging is exact on a straight line (not at a kink)
    line = 2.0 - 0.03 * X
    assert_allclose(proc_bl.calc_bl_linear(line, [10, 120, 240],
                                           nw=5)[10:241], line[10:241])
    assert_allclose(proc_bl.base(bl + 0, [0, 100, 255]), 0, atol=1e-12)
    data2 = np.array([bl, 2 * bl])
    assert_allclose(proc_bl.base(data2, [0, 100, 255]), 0, atol=1e-12)


def test_cbf():
    data = _peaks() + 4.0
    out = proc_bl.cbf(data, last=10)
    n = N * 10 // 100 + 1
    assert_allclose(out, data - data[-n:].mean())
    assert abs(out[-n:].mean()) < 1e-12
    # 2D: only the rows selected by apply are corrected
    data2 = np.array([data, data + 1, data + 2])
    out2 = proc_bl.cbf(data2.copy(), last=10, apply=slice(1, 3))
    assert_allclose(out2[0], data2[0])
    assert_allclose(out2[1:, -n:].mean(axis=1), 0, atol=1e-12)


def test_cbf_explicit():
    data = _peaks() + 4.0
    out = proc_bl.cbf_explicit(data, calc=slice(100, 150))
    assert_allclose(out, data - data[100:150].mean())
    data2 = np.array([data, data + 1])
    out2 = proc_bl.cbf_explicit(data2.copy(), calc=slice(100, 150))
    assert_allclose(out2[:, 100:150].mean(axis=1), 0, atol=1e-12)


def test_med_removes_offset():
    data = _peaks() + 4.0 + 0.5 * np.sin(X / 40.)
    out = proc_bl.med(data.copy())
    # away from the peaks and the zero padded edges; near the peaks the
    # median window (mw=24) also removes part of the Lorentzian tails
    far = np.r_[100:140, 220:236]
    assert np.median(np.abs(out[far] - _peaks()[far])) < 0.15
    out2 = proc_bl.med(np.array([data, data]))
    assert_allclose(out2[0], out)


@pytest.mark.parametrize("func", [proc_bl.sol_boxcar, proc_bl.sol_sine,
                                  proc_bl.sol_sine2, proc_bl.sol_gaussian])
def test_sol_removes_low_frequency(func):
    """ a constant (on-resonance solvent) is removed away from the edges """
    w = 16
    out = func(np.full(N, 3.0), w=w)
    assert_allclose(out[w:-w], 0, atol=1e-12)
    out2 = func(np.full((2, N), 3.0), w=w)
    assert_allclose(out2[:, w:-w], 0, atol=1e-12)


def test_sol_boxcar_keeps_high_frequency():
    alt = np.where(np.arange(N) % 2, 1.0, -1.0)
    assert_allclose(proc_bl.sol_boxcar(alt + 3.0, w=16)[16:-16],
                    alt[16:-16], atol=1e-12)
