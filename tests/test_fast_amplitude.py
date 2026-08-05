"""Fast amplitude solver: parity with reference, determinism, guard."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

from nspc.amplitude_solver import solve_amplitude_model
from nspc.factor_solver import Factor, FactorModel
from nspc.fast_amplitude_solver import solve_amplitude_model_fast

_FP = Path(__file__).resolve().parents[1] / "experiments" / "22_frustrated_packing.py"
_spec = importlib.util.spec_from_file_location("frustrated_packing", _FP)
_fp = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _fp
_spec.loader.exec_module(_fp)


def test_fast_amplitude_matches_reference() -> None:
    model = _fp.frustrated_instance(50, 4, 2, 80, 0.5, 3)
    kwargs = dict(rounds=40, restarts=2, seed=5)
    ref = solve_amplitude_model(model, **kwargs)
    fast = solve_amplitude_model_fast(model, **kwargs)
    assert np.isclose(fast.energy, ref.energy, atol=1e-6)


def test_fast_amplitude_is_deterministic() -> None:
    model = _fp.frustrated_instance(40, 4, 2, 60, 0.5, 7)
    a = solve_amplitude_model_fast(model, rounds=30, restarts=2, seed=1)
    b = solve_amplitude_model_fast(model, rounds=30, restarts=2, seed=1)
    assert np.array_equal(a.states, b.states)
    assert a.energy == b.energy


def test_fast_amplitude_rejects_higher_order() -> None:
    unary = np.zeros((3, 2), dtype=np.float64)
    triple = Factor((0, 1, 2), np.zeros((2, 2, 2), dtype=np.float64))
    model = FactorModel(3, 2, unary, [triple], name="triple")
    with pytest.raises(ValueError):
        solve_amplitude_model_fast(model, rounds=10, restarts=1)
