""" Tests for nmrglue.analysis.segmentation """

import numpy as np

from nmrglue.analysis import segmentation as seg

# two peaks (maxima at 2 and 5) joined above the threshold by a valley at 3
DATA = np.array([0, 2, 5, 3, 4, 7, 2, 0.])
THRES = 1


def _pts(locations):
    return sorted(tuple(int(i) for i in loc) for loc in locations)


def test_connected():
    assert _pts(seg.find_all_connected(DATA, THRES)) == [(5,)]
    assert _pts(seg.find_connected(DATA, 5, THRES)) == [(i,) for i in
                                                       range(1, 7)]
    assert seg.find_connected(DATA, 0, THRES) == []
    locs, slices = seg.find_all_connected(DATA, THRES, find_segs=True)
    assert slices == [(slice(1, 7),)]


def test_downward_splits_at_valley():
    locs, slices = seg.find_all_downward(DATA, THRES, find_segs=True)
    assert _pts(locs) == [(2,), (5,)]
    assert len(slices) == 2
    # from the maximum, only strictly decreasing paths are followed
    assert _pts(seg.find_downward(DATA, 5, THRES)) == [(3,), (4,), (5,),
                                                      (6,)]
    assert _pts(seg.find_downward(DATA, 2, THRES)) == [(1,), (2,), (3,)]


def test_negative_variants_mirror_positive():
    assert _pts(seg.find_all_nconnected(-DATA, -THRES)) == [(5,)]
    assert _pts(seg.find_all_upward(-DATA, -THRES)) == [(2,), (5,)]
    assert (_pts(seg.find_nconnected(-DATA, 5, -THRES)) ==
            _pts(seg.find_connected(DATA, 5, THRES)))
    assert (_pts(seg.find_upward(-DATA, 5, -THRES)) ==
            _pts(seg.find_downward(DATA, 5, THRES)))


def test_diagonal_connection_2d():
    data = np.zeros((4, 4))
    data[0, 0] = data[1, 1] = 5
    assert len(seg.find_all_connected(data, 1)) == 2
    assert len(seg.find_all_connected(data, 1, diag=True)) == 1
    assert len(seg.find_connected(data, (0, 0), 1)) == 1
    assert len(seg.find_connected(data, (0, 0), 1, diag=True)) == 2


def test_downward_2d_matches_single_point():
    yy, xx = np.mgrid[0:20, 0:30]
    data = (10 * np.exp(-((xx - 8) ** 2 + (yy - 10) ** 2) / 8.) +
            8 * np.exp(-((xx - 20) ** 2 + (yy - 9) ** 2) / 8.))
    # the valley between the peaks (about 0.2) is above the threshold
    thres = 0.05
    locs = _pts(seg.find_all_downward(data, thres))
    assert locs == [(9, 20), (10, 8)]
    assert len(seg.find_all_connected(data, thres)) == 1
    for loc in locs:
        assert data[loc] == max(data[p] for p in
                                seg.find_downward(data, loc, thres))
