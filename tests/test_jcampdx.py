""" Tests for the fileio.jcampdx submodule """

import os
import tempfile
import numpy as np
import pytest
import nmrglue as ng
from setup import DATA_DIR


def test_jcampdx1():
    '''JCAMP-DX read: format testset'''
    cases = []

    # these 4 files have exactly the same datapoints
    cases.append("BRUKAFFN.DX")  # 0
    cases.append("BRUKPAC.DX")  # 1
    cases.append("BRUKSQZ.DX")  # 2
    cases.append("TEST32.DX")  # 3

    # the rest have the same data than the first ones but slightly
    # different values probably due to some processing steps
    cases.append("BRUKNTUP.DX")  # 4
    cases.append("BRUKDIF.DX")  # 5
    cases.append("TESTSPEC.DX")  # 6
    cases.append("TESTNTUP.DX")  # 7

    npoints_target = 16384

    # target data values are from the BRUKAFFN.DX file
    # which is most human-readable

    # some values from the beginning:
    target_first20 = [
        2259260, -5242968, -7176216, -1616072,
        10650432, 4373926, -3660824, 2136488,
        8055988, 1757248, 3559312, 1108422,
        -5575546, -233168, -1099612, -4657542,
        -4545530, -1996712, -5429568, -7119772]

    # some values from the middle
    target_7144_7164 = [
        4613558, 9603556, 11823620, 3851634,
        14787192, 17047672, 34585306, 69387092,
        307952794, 542345870, 143662704, 52472738,
        29157730, 12017988, 10142310, -6518692,
        11292386, 4692342, 2839598, 4948336]

    # some values from the end:
    target_last20 = [
        -2731004, 2823836, 1542934, 8096410,
        1143092, -5356388, 4028632, 121858,
        3829486, 5562002, -3851528, 919686,
        1060812, -4446420, -716388, 2080534,
        7145886, 11400102, 5012684, 1505988]

    for i, case in enumerate(cases):

        print(case)

        # read
        casepath = os.path.join(DATA_DIR, "jcampdx", case)
        dic, data = ng.jcampdx.read(casepath)

        # check some dic entries:
        assert "DATATYPE" in dic
        assert "DATA TYPE" not in dic
        assert "END" not in dic
        if "BRUK" in case:
            assert dic["DATATYPE"][0] == "NMR Spectrum"
            assert dic["$SOLVENT"][0] == "<MeOH>"  # single $ is not comment
            assert "Bruker" not in dic
            assert "Bruker NMR JCAMP-DX V1.0" in dic["_comments"]  # comment

        # check data point counts:
        if "NTUP" not in case:  # no ##NPOINTS in NTUPLES format
            npoints_dic = int(dic["NPOINTS"][0])
            assert npoints_dic == npoints_target
            npoints_read = len(data)
        else:  # NTUPLES has both real & imag arrays
            npoints_read = len(data[0])  # R
            assert len(data[1]) == npoints_target  # I
            data = data[0]
        assert npoints_read == npoints_target

        # check data:
        epsilon_e = 1e-9
        epsilon_r = 15000
        for idx in range(20):
            print(target_first20[idx], data[idx])
            if i < 4:  # exactly same data
                assert np.abs(target_first20[idx]-data[idx]) < epsilon_e
            else:  # roughly same data
                assert np.abs(target_first20[idx]-data[idx]) < epsilon_r

        for idx in range(20):
            dslice = data[7144:7164]
            print(target_7144_7164[idx], dslice[idx])
            if i < 4:  # exactly same data
                assert np.abs(target_7144_7164[idx]-dslice[idx]) < epsilon_e
            else:  # roughly same data
                assert np.abs(target_7144_7164[idx]-dslice[idx]) < epsilon_r

        for idx in range(20):
            dslice = data[-20:]
            print(target_last20[idx], dslice[idx])
            if i < 4:  # exactly same data
                assert np.abs(target_last20[idx]-dslice[idx]) < epsilon_e
            else:  # roughly same data
                assert np.abs(target_last20[idx]-dslice[idx]) < epsilon_r

        # check udic:
        udic = ng.jcampdx.guess_udic(dic, data)
        assert np.abs(udic[0]["obs"] - 100.4) < epsilon_e
        assert np.abs(udic[0]["sw"] - 24038.5) < epsilon_e
        assert udic[0]["size"] == npoints_target
        assert udic[0]["label"] == "13C"
        assert udic[0]["time"] is False
        assert udic[0]["freq"] is True
        assert udic[0]["complex"] is False


def test_jcampdx2():
    '''JCAMP-DX read: miscellaneous files '''
    cases = []
    # check the following values from each read:
    # npoints, first, last, freq, sweep
    # note: first and last are raw values from datalines for convenience,
    # i.e. not scaled with YFACTORS
    cases.append(("TESTFID.DX", 16384, 573, -
                 11584, 100.4, (16384-1)/0.6815317))
    cases.append(("bruker1.dx", 16384, -5, -51, 200.13, 4098.3606557377))
    cases.append(("bruker2.dx", 16384, 42, 422, 300.13336767, 6024.096385479))
    cases.append(("bruker3.dx", 16384, 22, -313, 300.13336729, 6024.096385479))
    cases.append(("aug07.dx",
                  4096, -22288, -25148, 400.13200065, 4006.41025641027))
    cases.append(("aug07b.dx",
                  4096, -324909, -205968, 400.13200065, 4006.41025641027))
    cases.append(("aug07c.dx",
                  4096, -322709, -64216, 400.13200065, 4006.41025641027))
    cases.append(("aug07d.dx",
                  4096, -21208, 3029, 400.13200065, 4006.41025641027))
    cases.append(("aug07e.dx",
                  4096, -501497, 79397, 400.13200065, 4006.41025641027))

    epsilon = 1e-9

    for case in cases:
        print(case[0])
        # read
        casepath = os.path.join(DATA_DIR, "jcampdx", case[0])
        dic, rawdata = ng.jcampdx.read(casepath)
        if isinstance(rawdata, list):
            data = rawdata[0]  # for data with both R&I, check only R
        else:
            data = rawdata

        # since first and last are raw values, do yfactor
        # back-scaling here
        is_ntuples = ng.jcampdx.get_is_ntuples(dic)
        if is_ntuples:
            yfactor_r, _yfactor_i = ng.jcampdx.find_yfactors(dic)
            data = data / yfactor_r
        else:
            yfactor = float(dic["YFACTOR"][0])
            data = data / yfactor

        # check data
        assert len(data) == case[1]
        assert np.abs(data[0]-case[2]) < epsilon
        assert np.abs(data[-1]-case[3]) < epsilon

        # check udic
        udic = ng.jcampdx.guess_udic(dic, data)
        assert np.abs(udic[0]["obs"] - case[4]) < epsilon
        assert np.abs(udic[0]["sw"] - case[5]) < epsilon
        if dic["DATATYPE"][0] == "NMR FID":
            assert udic[0]["time"] is True
            assert udic[0]["freq"] is False
            assert udic[0]["complex"] is False
            assert len(rawdata) == 2  # [R,I]
            # FID: merge raw arrays and assert changes
            data = ng.jcampdx.get_complex_array(rawdata)
            assert len(data) == case[1]
            udic = ng.jcampdx.guess_udic(dic, data)
            assert udic[0]["complex"] is True
        else:
            assert udic[0]["time"] is False
            assert udic[0]["freq"] is True
            assert udic[0]["complex"] is False


def test_jcampdx_dicstructure():
    '''JCAMP-DX read: ensure correct dic structure '''

    casepath = os.path.join(DATA_DIR, "jcampdx", "dicstructure.jdx")
    dic, data = ng.jcampdx.read(casepath)

    # check data
    assert len(data) == 8
    assert data[-1] == 8.0

    # check dic:
    assert dic["DATATYPE"][0] == "NMR SPECTRUM"
    assert dic[".OBSERVENUCLEUS"][0] == "^1H"
    assert "_datatype_LINK" in dic
    assert "_datatype_NMRPEAKTABLE" in dic
    assert "_datatype_NMRSPECTRUM" not in dic
    assert "_datatype_NA" in dic
    assert len(dic["_datatype_LINK"]) == 2
    assert len(dic["_datatype_NMRPEAKTABLE"]) == 1
    assert len(dic["_datatype_NA"]) == 1
    assert dic["_datatype_LINK"][0]["DUMMYENTRY"][0] == "1.0"
    assert dic["_datatype_LINK"][1]["DUMMYENTRY"][0] == "2.0"
    assert dic["_datatype_NMRPEAKTABLE"][0]["DUMMYENTRY"][0] == "3.0"
    assert dic["_datatype_NA"][0]["DUMMYENTRY"][0] == "4.0"
    assert dic["_datatype_NA"][0]["_comments"][0] == "comment line"
    assert dic["_datatype_NA"][0]["_comments"][1] == "another comment"


def test_jcampdx_dicstructure2():
    '''JCAMP-DX read: ensure correct dic structure
    (nested LINKs, multiple spectra)'''

    casepath = os.path.join(DATA_DIR, "jcampdx", "dicstructure2.jdx")
    dic, data = ng.jcampdx.read(casepath)

    # check data
    assert len(data) == 8
    assert data[-1] == 8.0

    # check dic:
    assert dic["DATATYPE"][0] == "NMR SPECTRUM"
    assert dic[".OBSERVENUCLEUS"][0] == "^1H"
    assert "_datatype_LINK" in dic
    assert "_datatype_NMRSPECTRUM" in dic
    assert len(dic["_datatype_LINK"]) == 2
    assert dic["_datatype_LINK"][0]["DUMMYENTRY"][0] == "INNER LINK"
    assert dic["_datatype_LINK"][1]["DUMMYENTRY"][0] == "OUTER LINK"

    # another spectrum is read to sub-dict, we must parse data for it separately
    dic2 = dic["_datatype_NMRSPECTRUM"][0]
    data2 = ng.jcampdx.getdataarray(dic2)

    # check data
    assert len(data2) == 8
    assert data2[-1] == 1.0


def test_jcampdx_show_all_data():
    # Test NTUPLES with show_all_data=True
    content_ntup = (
        "##TITLE=Test NTUPLES\n"
        "##JCAMPDX=5.0\n"
        "##DATATYPE=NMR SPECTRUM\n"
        "##DATA CLASS=NTUPLES\n"
        "##NUM DIM=1\n"
        "##SYMBOL=X, R, I\n"
        "##VARNAME=FREQUENCY, REAL, IMAGINARY\n"
        "##VARTYPE=RANDOM, DEPENDENT, DEPENDENT\n"
        "##VARFORM=(X++(R..R))\n"
        "##FACTOR=1, 2.5, 5.0\n"
        "##PAGE=N=1\n"
        "##DATA TABLE=(X++(R..R)), R\n"
        "1.0 10 20 30\n"
        "##PAGE=N=2\n"
        "##DATA TABLE=(X++(I..I)), I\n"
        "1.0 100 200 300\n"
        "##END=\n"
    )

    fd, path = tempfile.mkstemp()
    try:
        with os.fdopen(fd, 'w') as f:
            f.write(content_ntup)

        # Test normal read (returns only first real & imaginary arrays)
        dic, data = ng.jcampdx.read(path, show_all_data=False)
        assert len(data) == 2
        # YFACTOR applied: R factor=2.5, I factor=5.0
        assert np.allclose(data[0], [25.0, 50.0, 75.0])
        assert np.allclose(data[1], [500.0, 1000.0, 1500.0])

        # Test show_all_data=True (returns {'real': [...], 'imaginary': [...]})
        dic, data_all = ng.jcampdx.read(path, show_all_data=True)
        assert isinstance(data_all, dict)
        assert 'real' in data_all
        assert 'imaginary' in data_all
        assert len(data_all['real']) == 1
        assert len(data_all['imaginary']) == 1
        assert np.allclose(data_all['real'][0], [25.0, 50.0, 75.0])
        assert np.allclose(data_all['imaginary'][0], [500.0, 1000.0, 1500.0])

        # size comes from a page, not from the dict's two keys, which a
        # two-point spectrum would have hidden
        udic = ng.jcampdx.guess_udic(dic, data_all)
        assert udic[0]["size"] == 3
    finally:
        os.remove(path)


# NTUPLES data whose dependent variable is declared as something other
# than R/I, as written by JEOL/MestReNova and Bruker for 2D spectra: the
# variable list is (F1, F2, Y) and every page is an (F2++(Y..Y)) table.
_NTUPLES_Y_TEMPLATE = (
    "##TITLE=Test NTUPLES with Y symbol\n"
    "##JCAMPDX=6.0\n"
    "##DATATYPE=NMR SPECTRUM\n"
    "##DATA CLASS=NTUPLES\n"
    "##NUM DIM=2\n"
    "##NTUPLES=NMR SPECTRUM\n"
    "##VAR_NAME=FREQUENCY1, FREQUENCY2, SPECTRUM\n"
    "##SYMBOL=F1, F2, Y\n"
    "##VAR_TYPE=INDEPENDENT, INDEPENDENT, DEPENDENT\n"
    "##VAR_FORM=AFFN, AFFN, ASDF\n"
    "%s"
    "##PAGE=F1=1\n"
    "##DATA TABLE=(F2++(Y..Y)), PROFILE\n"
    "1.0 10 20\n"
    "##PAGE=F1=2\n"
    "##DATA TABLE=(F2++(Y..Y)), PROFILE\n"
    "1.0 30 40\n"
    "##END=\n"
)


def _write_jcamp(content):
    fd, path = tempfile.mkstemp()
    with os.fdopen(fd, 'w') as f:
        f.write(content)
    return path


def test_jcampdx_ntuples_symbol_factor():
    '''NTUPLES FACTOR is picked by the table's own dependent symbol'''
    # Y is the third entry of SYMBOL, so its factor is the third of FACTOR
    path = _write_jcamp(_NTUPLES_Y_TEMPLATE % "##FACTOR=1, 1, 2.0\n")
    try:
        # all pages, each scaled by Y's factor and not by F1's or F2's
        _, data_all = ng.jcampdx.read(path, show_all_data=True)
        assert isinstance(data_all, dict)
        assert len(data_all['real']) == 2
        assert data_all['imaginary'] == []
        assert np.allclose(data_all['real'][0], [20.0, 40.0])
        assert np.allclose(data_all['real'][1], [60.0, 80.0])

        # the single-array form is scaled identically
        _, data = ng.jcampdx.read(path, show_all_data=False)
        assert np.allclose(data, [20.0, 40.0])
    finally:
        os.remove(path)


def test_jcampdx_ntuples_symbol_factor_case():
    '''NTUPLES FACTOR symbols are matched case-insensitively'''
    content = (_NTUPLES_Y_TEMPLATE % "##FACTOR=1, 1, 2.0\n").replace(
        "(F2++(Y..Y))", "(f2++(y..y))")
    path = _write_jcamp(content)
    try:
        _, data_all = ng.jcampdx.read(path, show_all_data=True)
        assert np.allclose(data_all['real'][0], [20.0, 40.0])
    finally:
        os.remove(path)


def test_jcampdx_ntuples_symbol_factor_missing():
    '''NTUPLES data is left unscaled, with a warning, if its FACTOR is absent'''
    # FACTOR declares only the two independent variables, so Y has none
    path = _write_jcamp(_NTUPLES_Y_TEMPLATE % "##FACTOR=1, 1\n")
    try:
        with pytest.warns(UserWarning, match="no FACTOR found for symbol Y"):
            _, data_all = ng.jcampdx.read(path, show_all_data=True)
        assert np.allclose(data_all['real'][0], [10.0, 20.0])
        assert np.allclose(data_all['real'][1], [30.0, 40.0])
    finally:
        os.remove(path)


# a two dimensional spectrum, stored the way JEOL, MestReNova and Bruker
# write them: DATATYPE nD NMR SPECTRUM, one (F2++(Y..Y)) page per F1 value
_ND_SPECTRUM = (
    "##TITLE=Test nD NTUPLES\n"
    "##JCAMPDX=6.0\n"
    "##DATATYPE=nD NMR SPECTRUM\n"
    "##DATA CLASS=NTUPLES\n"
    "##NUM DIM=2\n"
    "##.OBSERVE FREQUENCY=100.0\n"
    "##.OBSERVE NUCLEUS=^1H\n"
    "##NTUPLES=nD NMR SPECTRUM\n"
    "##VAR_NAME=FREQUENCY1, FREQUENCY2, SPECTRUM\n"
    "##SYMBOL=F1, F2, Y\n"
    "##VAR_TYPE=INDEPENDENT, INDEPENDENT, DEPENDENT\n"
    "##VAR_FORM=AFFN, AFFN, ASDF\n"
    "##UNITS=HZ, HZ, ARBITRARY UNITS\n"
    "##FIRST=500, 400, 10\n"
    "##LAST=100, 200, 40\n"
    "##FACTOR=1, 1, 2.0\n"
    "##PAGE=F1=500\n"
    "##DATA TABLE=(F2++(Y..Y)), PROFILE\n"
    "1.0 10 20\n"
    "##PAGE=F1=100\n"
    "##DATA TABLE=(F2++(Y..Y)), PROFILE\n"
    "1.0 30 40\n"
    "##END=\n"
)


def test_jcampdx_read_nd_spectrum():
    '''JCAMP-DX read: nD NMR SPECTRUM sections are found and scaled'''
    path = _write_jcamp(_ND_SPECTRUM)
    try:
        dic, data_all = ng.jcampdx.read(path, show_all_data=True)

        # every page is present, and scaled by Y's factor
        assert len(data_all['real']) == 2
        assert np.allclose(data_all['real'][0], [20.0, 40.0])
        assert np.allclose(data_all['real'][1], [60.0, 80.0])

        # the section's parameters were promoted, as for any other datatype
        assert dic["DATATYPE"][0] == "nD NMR SPECTRUM"

        # the udic describes the direct dimension: F2 is the abscissa of each
        # page, so the sweep comes from F2's FIRST and LAST and not F1's
        with pytest.warns(UserWarning, match="direct dimension only"):
            udic = ng.jcampdx.guess_udic(dic, data_all)
        assert udic[0]["size"] == 2
        assert udic[0]["sw"] == 200.0
        assert udic[0]["obs"] == 100.0
        assert udic[0]["label"] == "1H"
    finally:
        os.remove(path)


def test_jcampdx_prefers_1d_over_nd():
    '''JCAMP-DX read: a 1D section wins over an nD one in the same file'''
    # LINK file holding both, as Bruker and MestReNova write for 2D datasets
    content = (
        "##TITLE=Both\n"
        "##JCAMPDX=6.0\n"
        "##DATATYPE=LINK\n"
        "##BLOCKS=2\n"
        + _ND_SPECTRUM +
        "##TITLE=The 1D part\n"
        "##JCAMPDX=5.0\n"
        "##DATATYPE=NMR SPECTRUM\n"
        "##DATA CLASS=XYDATA\n"
        "##FIRSTX=1\n"
        "##LASTX=2\n"
        "##XUNITS=HZ\n"
        "##YFACTOR=1\n"
        "##XYDATA=(X++(Y..Y))\n"
        "1.0 7 8\n"
        "##END=\n"
        "##END=\n"
    )
    path = _write_jcamp(content)
    try:
        # the nD section is listed first but must not win, so that files which
        # already returned their 1D spectrum keep returning it
        dic, data = ng.jcampdx.read(path)
        assert np.allclose(data, [7.0, 8.0])
        assert dic["DATATYPE"][0] == "NMR SPECTRUM"
        # the nD section is still reachable from the dic
        assert "_datatype_NDNMRSPECTRUM" in dic
    finally:
        os.remove(path)


def test_jcampdx_inline_comment_preserves_data_line(tmp_path):
    path = tmp_path / "inline-comment.jdx"
    path.write_text(
        "##TITLE= Inline comment\n"
        "##DATA TYPE= NMR SPECTRUM\n"
        "##XYDATA= (X++(Y..Y))\n"
        "0 1 2$$ comment\n"
        "2 3 4\n"
        "##END=\n",
        encoding="ascii",
    )

    _, data = ng.jcampdx.read(path)
    np.testing.assert_array_equal(data, [1, 2, 3, 4])
