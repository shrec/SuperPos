"""Invariants for the linguistic-slice disambiguation experiment."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

EXPERIMENT = Path(__file__).resolve().parents[1] / "experiments" / "20_linguistic_slice_disambiguation.py"
spec = importlib.util.spec_from_file_location("linguistic_slice_experiment", EXPERIMENT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)


def test_generator_is_deterministic() -> None:
    first_model, first_truth, first_edges = module.linguistic_slice(24, 3, 0.3, 1, 0.4, 7)
    second_model, second_truth, second_edges = module.linguistic_slice(24, 3, 0.3, 1, 0.4, 7)
    assert np.array_equal(first_truth, second_truth)
    assert first_edges == second_edges
    assert np.array_equal(first_model.unary_energy, second_model.unary_energy)


def test_planted_assignment_has_zero_factor_energy() -> None:
    model, truth, edges = module.linguistic_slice(32, 4, 0.3, 2, 0.5, 11)
    for factor in model.factors:
        i, j = factor.variables
        assert factor.energy[truth[i], truth[j]] == 0.0
    assert len(edges) >= 31


def test_projection_solves_clean_instance() -> None:
    model, truth, _ = module.linguistic_slice(24, 3, 0.3, 0, 0.0, 3)
    result = module.solve_factor_model(model, rounds=200, restarts=4, seed=3)
    assert np.array_equal(result.states, truth)


def test_bp_working_set_exceeds_projection_on_sparse_graphs() -> None:
    model, _, _ = module.linguistic_slice(48, 4, 0.3, 1, 0.3, 5)
    assert module.working_set_bytes(model, "loopy-bp") > module.working_set_bytes(
        model, "projection"
    )
