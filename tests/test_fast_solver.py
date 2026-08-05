"""Fast solver: parity with the reference, determinism, correctness, guards."""
import numpy as np
import pytest

from nspc.factor_solver import (
    Factor,
    FactorModel,
    equality_factor,
    solve_factor_model,
    total_energy,
)
from nspc.fast_solver import fast_total_energy, solve_factor_model_fast


def _planted_chain(n: int, q: int, seed: int) -> tuple[FactorModel, np.ndarray]:
    rng = np.random.default_rng(seed)
    planted = np.zeros(n, dtype=np.int64)
    for i in range(1, n):
        planted[i] = (planted[i - 1] + 1 + rng.integers(0, q - 1)) % q
    unary = np.zeros((n, q), dtype=np.float64)
    for i in range(n):
        unary[i, planted[i]] = -1.0
    factors = [
        Factor((i, i + 1), equality_factor(q))  # penalize equal adjacent states
        for i in range(n - 1)
    ]
    model = FactorModel(
        variable_count=n,
        local_states=q,
        unary_energy=unary,
        factors=factors,
        name="planted-chain",
    )
    return model, planted


def test_fast_total_energy_matches_reference() -> None:
    model, planted = _planted_chain(12, 4, seed=1)
    rng = np.random.default_rng(0)
    for _ in range(5):
        states = rng.integers(0, model.local_states, size=model.variable_count)
        assert np.isclose(
            fast_total_energy(model, states), total_energy(model, states), atol=1e-9
        )


def test_fast_matches_reference_noise_free() -> None:
    model, _ = _planted_chain(24, 3, seed=2)
    kwargs = dict(rounds=200, restarts=3, noise=0.0, seed=7)
    ref = solve_factor_model(model, **kwargs)
    fast = solve_factor_model_fast(model, **kwargs)
    assert np.isclose(fast.energy, ref.energy, atol=1e-6)


def test_fast_is_deterministic() -> None:
    model, _ = _planted_chain(20, 4, seed=3)
    a = solve_factor_model_fast(model, rounds=150, restarts=3, seed=5)
    b = solve_factor_model_fast(model, rounds=150, restarts=3, seed=5)
    assert np.array_equal(a.states, b.states)
    assert a.energy == b.energy


def test_fast_recovers_planted_clean_instance() -> None:
    model, planted = _planted_chain(24, 3, seed=4)
    result = solve_factor_model_fast(model, rounds=200, restarts=4, seed=4)
    assert result.energy <= total_energy(model, planted) + 1e-9


def test_fast_rejects_higher_order_model() -> None:
    unary = np.zeros((3, 2), dtype=np.float64)
    triple = Factor((0, 1, 2), np.zeros((2, 2, 2), dtype=np.float64))
    model = FactorModel(
        variable_count=3,
        local_states=2,
        unary_energy=unary,
        factors=[triple],
        name="triple",
    )
    with pytest.raises(ValueError):
        solve_factor_model_fast(model, rounds=10, restarts=1)
