""" Unit tests for nmrglue/fileio/bruker.py module """

import os
import shutil
import tempfile

import numpy as np
import nmrglue as ng
import pytest

# Test data.
DATA_DIR = os.path.join(os.path.dirname(__file__), 'bruker_test_data')
SYNTHETIC_PPROG = os.path.join(DATA_DIR, 'synthetic_pulseprogram')


def test_jcamp1(tmp_path):
    """Read and write known acquisition parameters from a packaged fixture."""
    source = os.path.join(DATA_DIR, '1', 'acqus')
    dic = ng.bruker.read_jcamp(source)

    assert dic['LFILTER'] == 200
    assert dic['PRECHAN'] == [5, 1, 5, 5, 2, 5, 5, 5,
                              5, 5, 5, 5, 5, 5, 5, 5]
    assert dic['SW_h'] == 10000
    assert dic['NUC1'] == '1H'
    assert len(dic['_comments']) == 2

    output = tmp_path / 'acqus'
    ng.bruker.write_jcamp(dic, output)
    text = output.read_text()
    assert '##$LFILTER= 200' in text
    assert '##$PRECHAN= (0..15)' in text
    assert ng.bruker.read_jcamp(output) == dic


def test_jcamp2(tmp_path):
    """Read and write known processing parameters from a packaged fixture."""
    source = os.path.join(DATA_DIR, '1', 'pdata', '1', 'procs')
    dic = ng.bruker.read_jcamp(source)

    assert dic['OFFSET'] == 13.03153
    assert dic['SF'] == 600.13
    assert dic['SI'] == 2
    assert dic['BYTORDP'] == 0
    assert dic['AXNUC'] == '1H'

    output = tmp_path / 'procs'
    ng.bruker.write_jcamp(dic, output)
    text = output.read_text()
    assert '##$OFFSET= 13.03153' in text
    assert '##$AXNUC= <1H>' in text
    assert ng.bruker.read_jcamp(output) == dic


def test_pprog(tmp_path):
    """Read and write a synthetic pulse-program parser fixture."""
    expected = {
        'var': {'LOOPC': '58', 'DELAY': '0.25'},
        'incr': [[0], [2], [3], [4]],
        'loop': [4, 58, 8, 16],
        'phase': [[1], [2], [3], [4]],
        'ph_extra': [[''], ['(p2)'], [''], ['(p4)']],
    }

    dic = ng.bruker.read_pprog(SYNTHETIC_PPROG)
    assert dic == expected

    output = tmp_path / 'pulseprogram'
    ng.bruker.write_pprog(output, dic)
    text = output.read_text()
    assert '"LOOPC=58"' in text
    assert text.count('lo to 0 times') == 4
    assert ng.bruker.read_pprog(output) == dic


def _make_2d_dic(indirect_dic):
    """Return minimal Bruker parameters for a 2D dataset."""
    return {
        'acqus': {
            'AQ_mod': 3,
            'NUC1': '1H',
            'O1': 0.0,
            'SFO1': 400.0,
            'SW_h': 10000.0,
        },
        'procs': {'SF': 400.0},
        **indirect_dic,
    }


@pytest.mark.parametrize('fnmode', [1, 2])
def test_guess_udic_magnitude_indirect_dimension(fnmode):
    """QF and QSEC indirect dimensions are real, not complex."""
    dic = _make_2d_dic({
        'acqu2s': {
            'FnMODE': fnmode,
            'NUC1': '1H',
            'SFO1': 400.0,
            'SW': 10.0,
        },
        'proc2s': {'SF': 400.0},
    })
    data = np.zeros((40, 128), dtype=np.complex128)

    udic = ng.bruker.guess_udic(dic, data)
    converter = ng.convert.converter()
    converter.from_bruker(dic, data)
    pipe_dic, pipe_data = converter.to_pipe()
    _, transposed = ng.pipe_proc.tp(pipe_dic.copy(), pipe_data)

    assert udic[0]['encoding'] == 'magnitude'
    assert udic[0]['complex'] is False
    assert pipe_dic['FDF2QUADFLAG'] == 0.0
    assert pipe_dic['FDF1QUADFLAG'] == 1.0
    assert transposed.shape == (128, 40)


@pytest.mark.parametrize('mc2', [0, 1])
def test_guess_udic_magnitude_indirect_dimension_from_proc_params(mc2):
    """Processed QF and QSEC indirect dimensions are real, not complex."""
    dic = _make_2d_dic({
        'proc2s': {
            'AXNUC': '1H',
            'MC2': mc2,
            'OFFSET': 0.0,
            'SF': 400.0,
            'SW_p': 4000.0,
        },
    })
    data = np.zeros((40, 128), dtype=np.complex128)

    udic = ng.bruker.guess_udic(dic, data)

    assert udic[0]['encoding'] == 'magnitude'
    assert udic[0]['complex'] is False

@pytest.mark.parametrize('shape, storage_dtype, isfloat', [
    ((4,), '<i4', False),
    ((4,), '<f8', True),
    ((2, 4), '<i4', False),
    (np.array([2, 3, 4]), '<i4', False),
])
def test_read_lowmem_complex_traces(tmp_path, shape, storage_dtype, isfloat):
    stored = np.arange(2 * np.prod(shape), dtype=storage_dtype)
    filename = 'fid' if len(shape) == 1 else 'ser'
    (tmp_path / filename).write_bytes(stored.tobytes())
    expected = (stored[::2] + 1j * stored[1::2]).reshape(shape)

    _, data = ng.bruker.read_lowmem(
        str(tmp_path), shape=shape, cplex=True, big=False, isfloat=isfloat,
        read_pulseprogram=False, read_acqus=False, read_procs=False,
    )

    assert data.shape == expected.shape
    np.testing.assert_array_equal(data[:], expected)
    np.testing.assert_array_equal(data[..., :2], expected[..., :2])
    np.testing.assert_array_equal(data[..., ::-2], expected[..., ::-2])


@pytest.mark.parametrize('big', [False, True])
@pytest.mark.parametrize('cplex', [False, True])
@pytest.mark.parametrize('isfloat', [False, True])
def test_read_lowmem_trace_offsets(tmp_path, big, cplex, isfloat):
    real = np.arange(12, dtype=np.int32).reshape(3, 4)
    imag = -real - 1
    if isfloat:
        real = real + 0.25
        imag = imag - 0.5

    byte_order = '>' if big else '<'
    storage_dtype = byte_order + ('f8' if isfloat else 'i4')
    stored = np.stack((real, imag), axis=-1) if cplex else real
    (tmp_path / 'ser').write_bytes(stored.astype(storage_dtype).tobytes())
    expected = real + 1j * imag if cplex else real
    _, data = ng.bruker.read_lowmem(
        str(tmp_path), shape=expected.shape, cplex=cplex, big=big,
        isfloat=isfloat, read_pulseprogram=False, read_acqus=False,
        read_procs=False,
    )

    assert data.shape == expected.shape
    assert data.dtype == expected.dtype
    np.testing.assert_array_equal(data[:], expected)
    np.testing.assert_array_equal(data[1:, ::-2], expected[1:, ::-2])


def test_read_pdata():
    """Reading processed bruker 1D data"""

    # read processed data
    specdir = os.path.join(DATA_DIR, '1', 'pdata', '1')
    dic, data = ng.bruker.read_pdata(specdir)

    # check that the data is correct
    assert np.all(data == [-36275840.0, -34775104.0])

    # check dictionaries are correct
    assert len(dic.keys()) == 2
    assert 'procs' in dic.keys()
    assert 'acqus' in dic.keys()
    assert len(dic['procs'].keys()) == 131
    assert len(dic['acqus'].keys()) == 298

    # specifying proc(s) files
    # (fired this error in 0.8 version:
    # UnboundLocalError: local variable 'pdata_path' referenced before
    # assignment)

    proc = os.path.join(specdir, 'procs')
    dic, data = ng.bruker.read_pdata(specdir, procs_files = [proc])
    assert len(dic['procs'].keys()) == 131


def test_reorder_submatrix():
    """reordering submatrix back and forth"""

    # make a dummy matrix
    data = np.arange(16, dtype='float64').reshape(4, 4)

    # correctly reordered matrix
    rdata = np.array([[ 0,  1,  4,  5],
                      [ 2,  3,  6,  7],
                      [ 8,  9, 12, 13],
                      [10, 11, 14, 15]], dtype='float64')

    # reorder from the submatrix form
    r1data = ng.bruker.reorder_submatrix(data, shape=(4, 4),
                                         submatrix_shape=(2, 2), reverse=False)

    # reorder to the submatrix form
    r2data = ng.bruker.reorder_submatrix(r1data, shape=(4, 4),
                                         submatrix_shape=(2, 2), reverse=True)
    # checks
    assert np.all(rdata == r1data)
    assert np.all(data == r2data)


def test_write_pdata():
    """ Writing a processed Bruker dataset """

    dic, data = ng.bruker.read_pdata(os.path.join(DATA_DIR, '1', 'pdata', '1'))

    # write to a temperory file
    td = tempfile.mkdtemp('.')
    ng.bruker.write_pdata(td, dic, data, write_procs=True, pdata_folder=10)

    assert os.path.isdir(os.path.join(td, 'pdata', '10'))
    assert os.path.isfile(os.path.join(td, 'pdata', '10', 'procs'))
    assert os.path.isfile(os.path.join(td, 'pdata', '10', 'proc'))
    assert os.path.isfile(os.path.join(td, 'pdata', '10', '1r'))

    rdic, rdata = ng.bruker.read_pdata(os.path.join(td, 'pdata', '10'))

    assert np.all(data == rdata)
    assert rdic['procs'].keys() == dic['procs'].keys()
    shutil.rmtree(td)
