"""QUBO / Ising domain: the flagship discrete quadratic optimization API.

QUBO: minimize ``x^T Q x`` over ``x in {0,1}^n``.
Ising: minimize ``h . s + s^T J s`` (off-diagonal part) over ``s in {-1,+1}^n``,
i.e. ``sum_i h_i s_i + sum_{i<j} (J_ij + J_ji) s_i s_j``. The full-matrix
convention is used for both, so symmetric and upper-triangular inputs behave
predictably and the two APIs agree with each other.

Both lower to a q=2 factor model — the same object the validated
frustrated-optimization results use — so the measured behavior of the
projection solver applies directly to this API.
"""
from __future__ import annotations

import numpy as np

from nspc.factor_solver import Factor, FactorModel
from nspc.fast_solver import fast_total_energy, solve_factor_model_fast


def qubo_to_factor_model(Q: np.ndarray, *, name: str = "qubo") -> FactorModel:
    """Lower a QUBO matrix to a q=2 factor model.

    ``x^T Q x = sum_i Q_ii x_i + sum_{i<j} (Q_ij + Q_ji) x_i x_j``.
    """
    Q = np.asarray(Q, dtype=np.float64)
    if Q.ndim != 2 or Q.shape[0] != Q.shape[1]:
        raise ValueError("Q must be a square matrix")
    n = Q.shape[0]

    unary = np.zeros((n, 2), dtype=np.float64)
    unary[:, 1] = np.diag(Q)

    factors = []
    for i in range(n):
        for j in range(i + 1, n):
            w = Q[i, j] + Q[j, i]
            if w != 0.0:
                energy = np.zeros((2, 2), dtype=np.float64)
                energy[1, 1] = w  # cost only when both bits are 1
                factors.append(Factor(variables=(i, j), energy=energy))
    return FactorModel(n, 2, unary, factors, name=name)


def ising_to_factor_model(
    h: np.ndarray, J: np.ndarray, *, name: str = "ising"
) -> FactorModel:
    """Lower an Ising model to a q=2 factor model with state 0->-1, 1->+1.

    The coupling of pair ``(i, j)`` is ``J_ij + J_ji`` (full-matrix
    convention, matching ``x^T Q x`` in :func:`qubo_to_factor_model`).
    """
    h = np.asarray(h, dtype=np.float64)
    J = np.asarray(J, dtype=np.float64)
    n = h.shape[0]
    if J.shape != (n, n):
        raise ValueError("J must be n x n matching h")

    spin = np.array([-1.0, 1.0])
    unary = h[:, None] * spin[None, :]  # h_i * s

    factors = []
    for i in range(n):
        for j in range(i + 1, n):
            w = J[i, j] + J[j, i]
            if w != 0.0:
                energy = w * np.outer(spin, spin)
                factors.append(Factor(variables=(i, j), energy=energy))
    return FactorModel(n, 2, unary, factors, name=name)


def qubo_energy(Q: np.ndarray, x: np.ndarray) -> float:
    """Exact QUBO objective ``x^T Q x`` for a 0/1 vector, for cross-checking."""
    Q = np.asarray(Q, dtype=np.float64)
    x = np.asarray(x, dtype=np.float64)
    return float(x @ Q @ x)


def solve_qubo(
    Q: np.ndarray,
    *,
    rounds: int = 200,
    restarts: int = 8,
    seed: int = 0,
) -> tuple[np.ndarray, float]:
    """Minimize ``x^T Q x`` and return ``(x, objective)``.

    The returned objective is recomputed as the exact QUBO value, so it is
    always consistent with ``x`` regardless of solver internals.
    """
    model = qubo_to_factor_model(Q)
    result = solve_factor_model_fast(model, rounds=rounds, restarts=restarts, seed=seed)
    x = np.asarray(result.states, dtype=np.int64)
    return x, qubo_energy(Q, x)


def solve_ising(
    h: np.ndarray,
    J: np.ndarray,
    *,
    rounds: int = 200,
    restarts: int = 8,
    seed: int = 0,
) -> tuple[np.ndarray, float]:
    """Minimize the Ising energy and return ``(spins, energy)`` with spins in
    {-1,+1}. Energy is recomputed from the factor model for consistency."""
    model = ising_to_factor_model(h, J)
    result = solve_factor_model_fast(model, rounds=rounds, restarts=restarts, seed=seed)
    spins = 2 * np.asarray(result.states, dtype=np.int64) - 1
    energy = fast_total_energy(model, result.states)
    return spins, energy
