"""Invariants for the rotamer packing probe and shared baselines."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

from nspc.baselines import greedy_assign, loopy_min_sum, multi_start_icm, working_set_bytes
from nspc.factor_solver import solve_factor_model, total_energy

EXPERIMENT = Path(__file__).resolve().parents[1] / "experiments" / "21_rotamer_packing_probe.py"
spec = importlib.util.spec_from_file_location("rotamer_packing_probe", EXPERIMENT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)


def test_generator_is_deterministic() -> None:
    m1, n1 = module.packing_instance(30, 3, 2, 20, 1, 0.4, 9)
    m2, n2 = module.packing_instance(30, 3, 2, 20, 1, 0.4, 9)
    assert np.array_equal(n1, n2)
    assert np.array_equal(m1.unary_energy, m2.unary_energy)
    assert len(m1.factors) == len(m2.factors)


def test_native_packing_is_clash_free() -> None:
    model, native = module.packing_instance(40, 4, 2, 40, 2, 0.5, 11)
    for factor in model.factors:
        i, j = factor.variables
        assert factor.energy[native[i], native[j]] == 0.0


def test_contact_graph_is_denser_than_tree() -> None:
    model, _ = module.packing_instance(60, 4, 2, 80, 2, 0.3, 5)
    # more contacts than a spanning tree (n-1) => cyclic, packing-like
    assert len(model.pairwise_left) > model.variable_count - 1


def test_baselines_run_and_are_valid_assignments() -> None:
    model, _ = module.packing_instance(24, 3, 2, 15, 1, 0.3, 3)
    for method_states, _ in (
        loopy_min_sum(model, iterations=60),
        multi_start_icm(model, restarts=6, max_sweeps=20, seed=3),
        greedy_assign(model),
    ):
        assert method_states.shape == (model.variable_count,)
        assert method_states.min() >= 0 and method_states.max() < model.local_states


def test_bp_working_set_exceeds_projection_on_dense_graph() -> None:
    model, _ = module.packing_instance(50, 4, 2, 100, 2, 0.3, 7)
    assert working_set_bytes(model, "loopy-bp") > working_set_bytes(model, "projection")


def test_projection_recovers_clean_low_noise_instance() -> None:
    model, native = module.packing_instance(24, 3, 2, 10, 0, 0.0, 2)
    result = solve_factor_model(model, rounds=200, restarts=4, seed=2)
    assert total_energy(model, result.states) <= total_energy(model, native) + 1e-9
