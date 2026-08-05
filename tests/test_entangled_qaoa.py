"""Invariants for the small-N entangled QAOA experiment."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

from nspc.factor_solver import total_energy

EXPERIMENT = Path(__file__).resolve().parents[1] / "experiments" / "25_entangled_qaoa_small.py"
spec = importlib.util.spec_from_file_location("entangled_qaoa", EXPERIMENT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)


def test_generator_is_deterministic() -> None:
    a, ea = module.small_frustrated(10, 3.0, 0.5, 4)
    b, eb = module.small_frustrated(10, 3.0, 0.5, 4)
    assert np.array_equal(a.unary_energy, b.unary_energy)
    assert ea == eb


def test_brute_force_is_a_true_lower_bound() -> None:
    model, _ = module.small_frustrated(10, 3.0, 0.5, 7)
    opt = module.brute_force_optimum(model)
    rng = np.random.default_rng(0)
    for _ in range(20):
        states = rng.integers(0, 2, size=model.variable_count)
        assert opt <= total_energy(model, states) + 1e-9


def test_mixer_is_unitary_norm_preserving() -> None:
    n = 6
    rng = np.random.default_rng(1)
    state = rng.normal(size=2 ** n) + 1j * rng.normal(size=2 ** n)
    state /= np.linalg.norm(state)
    out = module._apply_mixer(state, n, beta=0.7)
    assert np.isclose(np.linalg.norm(out), 1.0, atol=1e-9)


def test_entangled_qaoa_reaches_optimum_on_tiny_instance() -> None:
    model, _ = module.small_frustrated(8, 3.0, 0.5, 3)
    opt = module.brute_force_optimum(model)
    table = module._energy_table(model)
    rng = np.random.default_rng(2)
    reached = module.entangled_qaoa(model, table, p=2, rng=rng, restarts=150, samples=256)
    assert reached <= opt + 1e-9
