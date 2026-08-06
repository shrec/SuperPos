"""Dead-end elimination must never remove an optimal candidate."""
import itertools

import numpy as np

from nspc.dee import exact_branch_and_bound, goldstein_dee
from nspc.factor_solver import Factor, FactorModel, total_energy


def _random_model(n: int, q: int, seed: int) -> FactorModel:
    rng = np.random.default_rng(seed)
    unary = rng.standard_normal((n, q))
    factors = []
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < 0.5:
                factors.append(Factor((i, j), rng.standard_normal((q, q))))
    return FactorModel(n, q, unary, factors, name="dee-test")


def _brute_force(model: FactorModel) -> tuple[np.ndarray, float]:
    best_states, best_energy = None, np.inf
    for combo in itertools.product(range(model.local_states), repeat=model.variable_count):
        states = np.array(combo, dtype=np.int64)
        energy = total_energy(model, states)
        if energy < best_energy:
            best_energy, best_states = energy, states
    return best_states, best_energy


def test_dee_never_eliminates_an_optimal_candidate() -> None:
    """The soundness property: the optimum must survive pruning."""
    for seed in range(6):
        model = _random_model(n=6, q=4, seed=seed)
        optimal_states, _ = _brute_force(model)
        result = goldstein_dee(model)
        for i, state in enumerate(optimal_states):
            assert result.alive[i, state], f"DEE removed an optimal candidate (seed {seed})"


def test_dee_leaves_at_least_one_candidate_per_position() -> None:
    model = _random_model(n=8, q=5, seed=11)
    result = goldstein_dee(model)
    assert (result.alive.sum(axis=1) >= 1).all()
    assert result.survivors + result.eliminated == result.total


def test_exact_search_matches_brute_force() -> None:
    for seed in (3, 5, 7):
        model = _random_model(n=6, q=4, seed=seed)
        _, optimum = _brute_force(model)
        alive = goldstein_dee(model).alive
        states, energy, proved = exact_branch_and_bound(model, alive, time_limit=30.0)
        assert proved
        assert np.isclose(energy, optimum, atol=1e-9)
        assert np.isclose(total_energy(model, states), optimum, atol=1e-9)


def test_upper_bound_does_not_break_optimality() -> None:
    model = _random_model(n=6, q=4, seed=9)
    _, optimum = _brute_force(model)
    alive = goldstein_dee(model).alive
    # a bound taken from a heuristic must not exclude the true optimum
    _, energy, proved = exact_branch_and_bound(
        model, alive, time_limit=30.0, upper_bound=optimum + 5.0
    )
    assert proved
    assert np.isclose(energy, optimum, atol=1e-9)
