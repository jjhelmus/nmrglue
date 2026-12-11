""" Tests for leastsqbound """

import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import leastsq

from nmrglue.analysis.leastsqbound import leastsqbound

X = np.linspace(0, 10, 200)
Y = 3 * np.exp(-X / 2) + 0.5 + np.random.default_rng(0).normal(0, 0.05, 200)
TRUE = [3, 2, 0.5]
P0 = [1, 1, 0]
# optimum lies inside the bounds, so bounded and unbounded fits agree
BOUNDS = [(0, 10), (0.1, None), (None, 5)]


def err(p):
    return p[0] * np.exp(-X / p[1]) + p[2] - Y


def jac(p):
    e = np.exp(-X / p[1])
    return np.array([e, p[0] * X / p[1] ** 2 * e, np.ones_like(X)]).T


def test_bounded_fit():
    p, ier = leastsqbound(err, P0, bounds=BOUNDS)
    assert ier in (1, 2, 3, 4)
    assert_allclose(p, TRUE, atol=0.05)


def test_active_bound():
    p, _ = leastsqbound(err, P0, bounds=[(0, 10), (0.1, 1.5), (None, 5)])
    assert_allclose(p[1], 1.5, atol=1e-6)


def test_full_output_matches_unbounded():
    """ cov_x and fjac are converted to the external parameters """
    p, cov, info, mesg, ier = leastsqbound(err, P0, bounds=BOUNDS,
                                           full_output=True)
    pu, covu, infou, _, _ = leastsq(err, P0, full_output=True)
    assert ier in (1, 2, 3, 4)
    assert_allclose(p, pu, rtol=1e-6)
    assert_allclose(cov, covu, rtol=1e-4)
    # both stop within xtol of the optimum, from different parametrizations
    assert_allclose(info["fvec"], infou["fvec"], atol=1e-6)


def test_dfun():
    """ An analytic Jacobian gives the same fit as finite differences """
    p_fd, _ = leastsqbound(err, P0, bounds=BOUNDS)
    p, _ = leastsqbound(err, P0, bounds=BOUNDS, Dfun=jac)
    assert_allclose(p, p_fd, rtol=1e-6)
    p_cd, _ = leastsqbound(err, P0, bounds=BOUNDS, col_deriv=1,
                           Dfun=lambda q: jac(q).T)
    assert_allclose(p_cd, p_fd, rtol=1e-6)
    _, cov, _, _, _ = leastsqbound(err, P0, bounds=BOUNDS, Dfun=jac,
                                   full_output=True)
    _, covu, _, _, _ = leastsq(err, P0, Dfun=jac, full_output=True)
    assert_allclose(cov, covu, rtol=1e-4)


def test_no_bounds_is_leastsq():
    assert_allclose(leastsqbound(err, P0)[0], leastsq(err, P0)[0])
