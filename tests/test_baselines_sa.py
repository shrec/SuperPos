"""Simulated annealing baseline: validity, determinism, and descent."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

from nspc.baselines import simulated_annealing
from nspc.factor_solver import total_energy

_FP = Path(__file__).resolve().parents[1] / "experiments" / "22_frustrated_packing.py"
_spec = importlib.util.spec_from_file_location("frustrated_packing", _FP)
_fp = importlib.util.module_from_spec(_spec)
sys.modules["frustrated_packing"] = _fp
_spec.loader.exec_module(_fp)


def test_returns_valid_assignment() -> None:
    model = _fp.frustrated_instance(30, 4, 2, 40, 0.5, 3)
    states, seconds = simulated_annealing(model, sweeps=20, restarts=2, seed=1)
    assert states.shape == (model.variable_count,)
    assert states.min() >= 0 and states.max() < model.local_states
    assert seconds > 0.0


def test_is_deterministic_for_fixed_seed() -> None:
    model = _fp.frustrated_instance(24, 4, 2, 30, 0.5, 5)
    a, _ = simulated_annealing(model, sweeps=15, restarts=2, seed=7)
    b, _ = simulated_annealing(model, sweeps=15, restarts=2, seed=7)
    assert np.array_equal(a, b)


def test_beats_a_random_assignment() -> None:
    model = _fp.frustrated_instance(40, 4, 2, 60, 0.5, 9)
    states, _ = simulated_annealing(model, sweeps=30, restarts=2, seed=2)
    rng = np.random.default_rng(0)
    random_energies = [
        total_energy(model, rng.integers(0, model.local_states, size=model.variable_count))
        for _ in range(10)
    ]
    assert total_energy(model, states) < min(random_energies)


def test_more_sweeps_do_not_hurt_on_average() -> None:
    # annealing keeps the best state it reaches, so a longer schedule should
    # not systematically produce worse energy
    short, long = [], []
    for seed in range(4):
        model = _fp.frustrated_instance(30, 4, 2, 40, 0.5, 100 + seed)
        s, _ = simulated_annealing(model, sweeps=10, restarts=1, seed=1)
        l, _ = simulated_annealing(model, sweeps=40, restarts=1, seed=1)
        short.append(total_energy(model, s))
        long.append(total_energy(model, l))
    assert np.mean(long) <= np.mean(short)
