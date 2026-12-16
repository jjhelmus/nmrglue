""" Tests for the polynomial baseline functions in proc_bl """

import numpy as np
from numpy.testing import assert_allclose
import pytest

import nmrglue as ng
from nmrglue.process import proc_bl


# corrected data must match the baseline-free signal to within the noise sd;
# lorentzian tails left in the baseline sections bias the fit slightly
NOISE = 0.2


def _spectrum(n=2048, seed=0):
    """ Lorentzian peaks on a cubic baseline with gaussian noise. """
    x = np.arange(n)
    peaks = sum(a / (1 + ((x - c) / w) ** 2)
                for a, c, w in [(100, 400, 3), (60, 1000, 5), (80, 1500, 2)])
    t = np.linspace(-1, 1, n)
    baseline = 5 + 3 * t - 4 * t ** 2 + 2 * t ** 3
    noise = np.random.default_rng(seed).normal(0, NOISE, n)
    return peaks + noise, baseline


def test_poly_fd_removes_baseline_keeps_peaks():
    signal, baseline = _spectrum()
    corrected = proc_bl.poly_fd(signal + baseline, order=3)
    residual = corrected - signal
    assert np.abs(residual).max() < NOISE
    assert_allclose(corrected[400], signal[400], atol=NOISE)


def test_poly_fd_2d_and_complex():
    signal, baseline = _spectrum()
    data = np.array([signal + baseline, signal - baseline])
    corrected = proc_bl.poly_fd(data, order=3)
    assert corrected.shape == data.shape
    assert np.abs(corrected - signal).max() < NOISE

    cdata = (signal + baseline) + 1j * baseline
    ccorr = proc_bl.poly_fd(cdata, order=3)
    assert np.abs(ccorr.real - signal).max() < NOISE
    assert np.abs(ccorr.imag).max() < NOISE


def test_poly_fd_no_baseline_points_unchanged():
    data = np.zeros(64)
    data[::2] = 1.0     # every section varies more than the estimated noise
    data[1::4] = 5.0
    assert_allclose(proc_bl.poly_fd(data, order=4, frac=0.1, thres=0.01),
                    data)
    with pytest.raises(ValueError):
        proc_bl.poly_fd(data, frac=1.5)


def test_poly_td_removes_polynomial():
    n = 1024
    t = np.linspace(-1, 1, n)
    offset = (2 + 1j) + (0.5 - 0.3j) * t + 0.8 * t ** 2
    fid = np.exp(2j * np.pi * 100 * np.arange(n) / n) * np.exp(-t - 1)
    corrected = proc_bl.poly_td(fid + offset, order=2)
    assert np.abs(corrected - fid).max() < 0.05
    stacked = proc_bl.poly_td(np.array([offset, 2 * offset]), order=2)
    assert np.abs(stacked).max() < 1e-10


def test_pipe_proc_poly():
    signal, baseline = _spectrum()
    dic = ng.pipe.create_dic(ng.fileiobase.create_blank_udic(1))
    data = (signal + baseline).astype("float32")
    ndic, ndata = ng.pipe_proc.poly(dic, data, ord=3)
    assert np.abs(ndata - signal).max() < NOISE
    assert ndic["FDMAX"] == ndata.max()
    _, tdata = ng.pipe_proc.poly(dic, baseline, ord=3, time=True)
    assert np.abs(tdata).max() < 1e-10
