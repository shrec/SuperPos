"""Permutation solver: parity with the dense path, structure, and cost."""
import numpy as np
import pytest

from nspc.factor_solver import Factor, FactorModel, total_energy
from nspc.fast_solver import solve_factor_model_fast
from nspc.permutation_solver import (
    PermutationModel,
    permutation_total_energy,
    solve_permutation_model,
)


def _pair(n: int, q: int, seed: int, penalty: float = 1.0):
    """Build the same group-relation network as dense and permutation models."""
    rng = np.random.default_rng(seed)
    perms = np.stack([rng.permutation(q) for _ in range(n - 1)])
    unary = rng.standard_normal((n, q)) * 0.1
    factors = []
    for k in range(n - 1):
        table = np.full((q, q), penalty, dtype=np.float64)
        table[np.arange(q), perms[k]] = 0.0
        factors.append(Factor((k, k + 1), table))
    dense = FactorModel(n, q, unary, factors, name="dense")
    perm = PermutationModel(
        variable_count=n,
        local_states=q,
        unary_energy=unary,
        left=np.arange(n - 1),
        right=np.arange(1, n),
        permutations=perms,
        penalties=np.full(n - 1, penalty),
    )
    return dense, perm


def test_energy_matches_dense_model() -> None:
    dense, perm = _pair(20, 6, seed=1)
    rng = np.random.default_rng(0)
    for _ in range(20):
        states = rng.integers(0, dense.local_states, size=dense.variable_count)
        assert np.isclose(
            total_energy(dense, states), permutation_total_energy(perm, states), atol=1e-9
        )


def test_solution_matches_dense_solver() -> None:
    dense, perm = _pair(24, 8, seed=3)
    a = solve_factor_model_fast(dense, rounds=80, restarts=3, seed=5)
    b = solve_permutation_model(perm, rounds=80, restarts=3, seed=5)
    assert np.isclose(a.energy, b.energy, atol=1e-9)


def test_factor_memory_is_linear_not_quadratic_in_q() -> None:
    small_dense, small_perm = _pair(12, 6, seed=7)
    big_dense, big_perm = _pair(12, 24, seed=7)
    # dense grows ~q^2, permutation grows ~q
    dense_growth = big_dense.pairwise_energy.nbytes / small_dense.pairwise_energy.nbytes
    perm_growth = big_perm.factor_bytes() / small_perm.factor_bytes()
    assert dense_growth > 8.0   # (24/6)^2 = 16
    assert perm_growth < 6.0    # (24/6)   = 4


def test_inverse_permutation_is_correct() -> None:
    _, perm = _pair(10, 7, seed=11)
    rows = np.arange(perm.edge_count())[:, None]
    identity = perm.inverse[rows, perm.permutations]
    assert np.array_equal(identity, np.broadcast_to(np.arange(7), identity.shape))


def test_rejects_malformed_permutations() -> None:
    with pytest.raises(ValueError):
        PermutationModel(
            variable_count=3,
            local_states=4,
            unary_energy=np.zeros((3, 4)),
            left=np.array([0]),
            right=np.array([1]),
            permutations=np.zeros((1, 3), dtype=np.int64),  # wrong width
            penalties=np.ones(1),
        )
