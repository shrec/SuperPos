"""Invariants for the frustrated packing experiment."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

from nspc.baselines import loopy_min_sum, loopy_min_sum_tuned
from nspc.factor_solver import total_energy
from nspc.fast_solver import solve_factor_model_fast

EXPERIMENT = Path(__file__).resolve().parents[1] / "experiments" / "22_frustrated_packing.py"
spec = importlib.util.spec_from_file_location("frustrated_packing", EXPERIMENT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)


def test_generator_is_deterministic() -> None:
    a = module.frustrated_instance(30, 4, 2, 30, 0.5, 7)
    b = module.frustrated_instance(30, 4, 2, 30, 0.5, 7)
    assert np.array_equal(a.unary_energy, b.unary_energy)
    assert len(a.factors) == len(b.factors)
    for fa, fb in zip(a.factors, b.factors):
        assert np.array_equal(fa.energy, fb.energy)


def test_clash_tables_carry_frustration() -> None:
    model = module.frustrated_instance(40, 4, 2, 60, 0.5, 3)
    total_clashes = sum(int(f.energy.sum()) for f in model.factors)
    total_cells = sum(f.energy.size for f in model.factors)
    # roughly clash_prob of pairs clash; assert non-trivial frustration present
    assert 0.2 * total_cells < total_clashes < 0.8 * total_cells


def test_graph_is_cyclic() -> None:
    model = module.frustrated_instance(50, 4, 2, 80, 0.5, 5)
    assert len(model.pairwise_left) > model.variable_count - 1


def test_solver_leaves_residual_energy_under_frustration() -> None:
    model = module.frustrated_instance(60, 4, 2, 120, 0.5, 9)
    result = solve_factor_model_fast(model, rounds=80, restarts=4, seed=1)
    # genuine frustration: no clash-free packing, so reached energy is positive
    assert total_energy(model, result.states) > 0.0


def test_tuned_bp_is_no_worse_than_default_damping() -> None:
    # tuned BP takes the best over a damping grid that includes 0.5, so it can
    # never reach worse energy than the single-damping baseline it contains.
    model = module.frustrated_instance(50, 4, 2, 100, 0.5, 4)
    default_states, _ = loopy_min_sum(model, iterations=30, damping=0.5)
    tuned_states, _ = loopy_min_sum_tuned(model, iterations=30, dampings=(0.3, 0.5, 0.7))
    assert total_energy(model, tuned_states) <= total_energy(model, default_states) + 1e-9
