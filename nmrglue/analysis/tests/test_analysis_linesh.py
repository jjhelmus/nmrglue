import numpy as np


import nmrglue as ng
from nmrglue.analysis.linesh import fit_spectrum


def test_fit_spectrum():
    _bb = np.random.uniform(0, 77, size=65536)
    lineshapes = ['g']
    params = [[(13797.0, 2.2495075273313034)],
              [(38979.0, 5.8705185693227664)],
              [(39066.0, 5.7125954296137103)],
              [(39153.0, 5.7791485451283791)],
              [(41649.0, 4.260242375400459)],
              [(49007.0, 4.2683625950679964)],
              [(54774.0, 3.2907139764685569)]]
    amps = [35083.008667, 32493.824402, 32716.156556, 33310.711914, 82682.928405,
            82876.544313, 85355.658142]
    bounds = [[[(None, None), (0, None)]], [[(None, None), (0, None)]],
              [[(None, None), (0, None)]], [[(None, None), (0, None)]],
              [[(None, None), (0, None)]], [[(None, None), (0, None)]],
              [[(None, None), (0, None)]]]
    ampbounds = [None, None, None, None, None, None, None]
    centers = [(13797.0,), (38979.0,), (39066.0,), (39153.0,), (41649.0,),
               (49007.0,), (54774.0,)]
    rIDs = [1, 2, 3, 4, 5, 6, 7]
    box_width = (5,)
    error_flag = False
    verb = False

    params_best, amp_best, iers = ng.linesh.fit_spectrum(
        _bb, lineshapes, params, amps, bounds, ampbounds, centers,
        rIDs, box_width, error_flag, verb=False)


def test_fit_NDregion_error_flag():
    """ error_flag=True returns parameter errors (crashed on numpy 2) """
    yy, xx = np.mgrid[0:30, 0:40]
    noise = np.random.default_rng(0).normal(0, 0.3, (30, 40))
    region = 50 * np.exp(-((xx - 18.3) ** 2 / (2 * 2.1 ** 2)) -
                         ((yy - 14.7) ** 2 / (2 * 1.6 ** 2))) + noise
    params, amps, p_err, amp_err, ier = ng.linesh.fit_NDregion(
        region, ["g", "g"], [[(14, 2), (17, 2)]], [40],
        bounds=[[((0, 30), (0.5, 5)), ((0, 40), (0.5, 5))]],
        ampbounds=[(0, 200)], error_flag=True)
    assert ier in (1, 2, 3, 4)
    (y0, _), (x0, _) = params[0]
    assert abs(y0 - 14.7) < 0.05 and abs(x0 - 18.3) < 0.05
    errs = np.array(p_err[0]).ravel()
    assert np.all(np.isfinite(errs)) and np.all(errs > 0)
    assert 0 < amp_err[0] < 1
