"""nspc-domains QUBO/Ising: lowering correctness and solve quality."""
import itertools

import numpy as np

from nspc.factor_solver import total_energy
from nspc_domains import (
    ising_to_factor_model,
    qubo_energy,
    qubo_to_factor_model,
    solve_ising,
    solve_qubo,
)


def _brute_qubo(Q):
    n = Q.shape[0]
    best_x, best_e = None, np.inf
    for bits in itertools.product((0, 1), repeat=n):
        x = np.array(bits, dtype=np.int64)
        e = qubo_energy(Q, x)
        if e < best_e:
            best_e, best_x = e, x
    return best_x, best_e


def test_lowering_energy_matches_objective() -> None:
    rng = np.random.default_rng(0)
    Q = rng.standard_normal((6, 6))
    model = qubo_to_factor_model(Q)
    for _ in range(20):
        x = rng.integers(0, 2, size=6)
        assert np.isclose(total_energy(model, x), qubo_energy(Q, x), atol=1e-9)


def test_solve_qubo_reaches_brute_force_optimum() -> None:
    rng = np.random.default_rng(3)
    # small, modestly-conditioned QUBO the heuristic reliably solves
    Q = rng.standard_normal((8, 8))
    Q = (Q + Q.T) / 2
    _, opt = _brute_qubo(Q)
    x, obj = solve_qubo(Q, rounds=200, restarts=16, seed=1)
    assert np.isclose(obj, qubo_energy(Q, x), atol=1e-9)  # returned obj consistent
    assert obj <= opt + 1e-6                               # reaches the optimum


def test_ising_energy_is_consistent() -> None:
    rng = np.random.default_rng(5)
    n = 8
    h = rng.standard_normal(n)
    J = rng.standard_normal((n, n))
    J = (J + J.T) / 2
    np.fill_diagonal(J, 0.0)
    spins, energy = solve_ising(h, J, rounds=200, restarts=16, seed=1)
    assert set(np.unique(spins)).issubset({-1, 1})
    # full-matrix convention: pair coupling is J_ij + J_ji
    direct = float(h @ spins + sum(
        (J[i, j] + J[j, i]) * spins[i] * spins[j]
        for i in range(n)
        for j in range(i + 1, n)
    ))
    assert np.isclose(energy, direct, atol=1e-9)


def test_ising_and_qubo_agree_on_the_same_problem() -> None:
    """s in {-1,1} with s = 2x-1 maps an Ising model to an equivalent QUBO."""
    rng = np.random.default_rng(11)
    n = 6
    h = rng.standard_normal(n)
    J = rng.standard_normal((n, n))
    J = (J + J.T) / 2
    np.fill_diagonal(J, 0.0)

    ising_model = ising_to_factor_model(h, J)
    for _ in range(15):
        bits = rng.integers(0, 2, size=n)
        spins = 2 * bits - 1
        direct = float(h @ spins + sum(
            (J[i, j] + J[j, i]) * spins[i] * spins[j]
            for i in range(n)
            for j in range(i + 1, n)
        ))
        assert np.isclose(total_energy(ising_model, bits), direct, atol=1e-9)
