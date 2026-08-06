"""Batched solver: shape contracts, equivalence, and the scatter."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

from nspc.batch_solver import instance_family, solve_batch
from nspc.factor_solver import total_energy
from nspc.fast_solver import solve_factor_model_fast

_FP = Path(__file__).resolve().parents[1] / "experiments" / "22_frustrated_packing.py"
_spec = importlib.util.spec_from_file_location("frustrated_packing", _FP)
_fp = importlib.util.module_from_spec(_spec)
sys.modules["frustrated_packing"] = _fp
_spec.loader.exec_module(_fp)


def _models(count: int, n: int = 24, q: int = 4):
    """A batchable family: one topology, independently drawn energies.

    Re-running the generator with different seeds would change the edge list
    too, which is exactly what the batch contract forbids.
    """
    base = _fp.frustrated_instance(n, q, 2, 30, 0.5, 100)
    return instance_family(base, count, seed=7)


def test_returns_one_result_per_instance() -> None:
    models = _models(5)
    result = solve_batch(models, rounds=30, restarts=2, seed=1)
    assert result.states.shape == (5, models[0].variable_count)
    assert result.energies.shape == (5,)
    assert result.seconds > 0.0


def test_reported_energies_match_the_models() -> None:
    """The batched energy bookkeeping must agree with the per-model energy."""
    models = _models(4)
    result = solve_batch(models, rounds=30, restarts=2, seed=3)
    for k, model in enumerate(models):
        assert np.isclose(
            result.energies[k], total_energy(model, result.states[k]), atol=1e-9
        )


def test_states_are_valid_assignments() -> None:
    models = _models(6)
    result = solve_batch(models, rounds=25, restarts=2, seed=5)
    assert result.states.min() >= 0
    assert result.states.max() < models[0].local_states


def test_batched_quality_is_comparable_to_sequential() -> None:
    """Batching changes the memory layout, not the dynamics."""
    models = _models(8)
    batched = solve_batch(models, rounds=40, restarts=3, damping=0.8, seed=1)
    singles = np.array([
        solve_factor_model_fast(m, rounds=40, restarts=3, damping=0.8, seed=1).energy
        for m in models
    ])
    # same distribution, different RNG consumption order: allow a small margin
    assert abs(float(np.mean(batched.energies - singles))) < 0.1 * abs(float(singles.mean()))


def test_rejects_mismatched_state_count() -> None:
    a = _fp.frustrated_instance(20, 4, 2, 20, 0.5, 1)
    b = _fp.frustrated_instance(20, 6, 2, 20, 0.5, 2)  # different q
    with pytest.raises(ValueError):
        solve_batch([a, b], rounds=10, restarts=1)


def test_rejects_different_topologies_with_equal_edge_counts() -> None:
    """Equal edge counts are not enough: the edges themselves must match."""
    a = _fp.frustrated_instance(24, 4, 2, 30, 0.5, 11)
    b = _fp.frustrated_instance(24, 4, 2, 30, 0.5, 12)
    assert len(a.pairwise_left) == len(b.pairwise_left)
    with pytest.raises(ValueError):
        solve_batch([a, b], rounds=10, restarts=1)


def test_rejects_empty_batch() -> None:
    with pytest.raises(ValueError):
        solve_batch([], rounds=10, restarts=1)
