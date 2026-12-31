import numpy as np
import pytest
from nmrglue.analysis.linesh import sim_NDregion, sim_NDregion_fast, s_single_NDregion
from nmrglue.analysis.lineshapes1d import ls_str2class

def _reference(shape, lineshapes, params, amps):
    classes = [ls_str2class(l) if isinstance(l, str) else l for l in lineshapes]
    out = np.zeros(shape, dtype=float)
    for amp, peak in zip(amps, params):
        flat = [amp] + [v for dim in peak for v in dim]
        out += s_single_NDregion(list(flat), shape, classes)
    return out

def _params(shape, npeaks, seed=1):
    rng = np.random.default_rng(seed)
    params = [[tuple([float(rng.uniform(0.1, 0.9) * n), float(rng.uniform(2.0, 6.0))]) for n in shape] for _ in range(npeaks)]
    return params, list(rng.uniform(0.5, 1.5, npeaks))

@pytest.mark.parametrize("shape,lineshapes", [
    ((512,), ["g"]), ((512,), ["l"]),
    ((64, 256), ["g", "g"]), ((64, 256), ["l", "l"]), ((64, 256), ["g", "l"]),
    ((16, 32, 128), ["g", "g", "g"]), ((16, 32, 128), ["l", "g", "l"]),
])
def test_sim_NDregion_matches_reference(shape, lineshapes):
    params, amps = _params(shape, 3)
    expected = _reference(shape, lineshapes, params, amps)
    result = sim_NDregion(shape, lineshapes, params, amps)
    assert result.shape == shape and result.dtype == np.float64
    assert np.allclose(result, expected, rtol=1e-12, atol=1e-12)

def test_sim_NDregion_zero_peaks():
    result = sim_NDregion((64, 256), ["g", "g"], [], [])
    assert result.shape == (64, 256) and np.all(result == 0.0)
    result_1d = sim_NDregion((512,), ["g"], [], [])
    assert result_1d.shape == (512,) and np.all(result_1d == 0.0)

def test_sim_NDregion_fast_blocked_path():
    shape = (32, 128, 64)
    params, amps = _params(shape, 5, seed=7)
    # Tiny max_block forces several blocks, exercising the blocked loop.
    result = sim_NDregion_fast(shape, ["g", "l", "g"], params, amps, max_block=100)
    assert np.allclose(result, _reference(shape, ["g", "l", "g"], params, amps), rtol=1e-12, atol=1e-12)
    assert np.allclose(result, sim_NDregion(shape, ["g", "l", "g"], params, amps), rtol=1e-12, atol=1e-12)

def test_sim_NDregion_fast_zero_peaks_1d():
    result = sim_NDregion_fast((512,), ["l"], [], [], max_block=10)
    assert result.shape == (512,) and np.all(result == 0.0)
