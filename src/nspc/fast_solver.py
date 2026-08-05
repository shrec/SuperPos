"""Optimized projection-relaxation solver.

Numerically-equivalent, faster implementation of
``factor_solver.solve_factor_model`` for uniform-q models whose factors are
unary + pairwise (the inference / packing domains). It follows
sdk/DEVELOPMENT_RULES.md:

- **Invariants hoisted:** the temperature and noise schedules depend only on
  the round index, not on data or restart, so they are precomputed once as
  arrays instead of recomputed every round.
- **No hot-path allocations:** every per-round buffer (local energies, edge
  messages, gathered beliefs, logits, noise) is allocated once and reused via
  ``out=`` / in-place ops. The reference reallocated all of them each round.
- **Fast scatter:** the reference used ``np.add.at`` (unbuffered, slow). Edge
  endpoints are invariant, so the scatter is done with per-column
  ``np.bincount``, which runs in C.
- **Vectorized energy:** ``total_energy`` looped over every factor in Python
  each round; here the pairwise energy is gathered in one indexed reduction.

The RNG call sequence (one Dirichlet per restart, one normal draw per round
when ``noise`` is set) is preserved exactly, so results match the reference
up to floating-point summation order in the scatter.
"""
from __future__ import annotations

import time

import numpy as np

from .factor_solver import FactorModel, SolveResult


def fast_total_energy(model: FactorModel, states: np.ndarray) -> float:
    """Vectorized total energy: unary + gathered pairwise + explicit higher."""
    states = np.asarray(states, dtype=np.int64)
    n = model.variable_count
    energy = float(model.unary_energy[np.arange(n), states].sum())
    if len(model.pairwise_left):
        left = states[model.pairwise_left]
        right = states[model.pairwise_right]
        edge_idx = np.arange(len(model.pairwise_left))
        energy += float(model.pairwise_energy[edge_idx, left, right].sum())
    for factor in model.higher_factors:
        energy += float(factor.energy[tuple(states[list(factor.variables)])])
    return energy


def solve_factor_model_fast(
    model: FactorModel,
    *,
    rounds: int = 500,
    restarts: int = 8,
    damping: float = 0.4,
    start_temperature: float = 3.0,
    end_temperature: float = 0.02,
    noise: float = 0.1,
    seed: int = 0,
) -> SolveResult:
    if rounds < 2:
        raise ValueError("rounds must be at least 2")
    if not 0.0 < damping <= 1.0:
        raise ValueError("damping must be in (0, 1]")
    if model.higher_factors:
        raise ValueError("fast solver supports unary + pairwise models only")

    n = model.variable_count
    q = model.local_states
    unary = model.unary_energy
    pl = model.pairwise_left
    pr = model.pairwise_right
    pe = model.pairwise_energy
    n_edges = len(pl)
    has_pw = n_edges > 0

    # --- invariants: schedule precomputed once (not per round) ---
    fractions = np.arange(rounds, dtype=np.float64) / (rounds - 1)
    neg_inv_temp = -1.0 / (
        start_temperature * (end_temperature / start_temperature) ** fractions
    )
    noise_scales = noise * (1.0 - fractions) if noise else None

    # --- buffers: allocated once, reused every round ---
    local = np.empty((n, q), dtype=np.float64)
    logits = np.empty((n, q), dtype=np.float64)
    beliefs = np.empty((n, q), dtype=np.float64)
    ones_q = np.ones(q, dtype=np.float64)
    left_beliefs = np.empty((n_edges, q), dtype=np.float64) if has_pw else None
    right_beliefs = np.empty((n_edges, q), dtype=np.float64) if has_pw else None
    to_left = np.empty((n_edges, q), dtype=np.float64) if has_pw else None
    to_right = np.empty((n_edges, q), dtype=np.float64) if has_pw else None
    noise_buf = np.empty((n, q), dtype=np.float64) if noise else None

    rng = np.random.default_rng(seed)
    best_states: np.ndarray | None = None
    best_energy = np.inf
    best_round = 0
    best_restart = 0
    best_beliefs: np.ndarray | None = None
    start_time = time.perf_counter()

    for restart in range(restarts):
        beliefs[:] = rng.dirichlet(ones_q, size=n)

        for r in range(rounds):
            # local expected energies: unary + pairwise scatter (reused buffers)
            np.copyto(local, unary)
            if has_pw:
                np.take(beliefs, pl, axis=0, out=left_beliefs)
                np.take(beliefs, pr, axis=0, out=right_beliefs)
                np.einsum("eab,eb->ea", pe, right_beliefs, out=to_left, optimize=True)
                np.einsum("eab,ea->eb", pe, left_beliefs, out=to_right, optimize=True)
                for s in range(q):
                    local[:, s] += np.bincount(pl, weights=to_left[:, s], minlength=n)
                    local[:, s] += np.bincount(pr, weights=to_right[:, s], minlength=n)

            # logits = -local / temperature  (schedule hoisted)
            np.multiply(local, neg_inv_temp[r], out=logits)
            if noise:
                # draw every round to preserve the reference RNG stream
                rng.standard_normal(out=noise_buf)
                noise_buf *= noise_scales[r]
                logits += noise_buf

            # softmax rows, in place
            logits -= logits.max(axis=1, keepdims=True)
            np.exp(logits, out=logits)
            logits /= logits.sum(axis=1, keepdims=True)

            # beliefs = (1-damping)*beliefs + damping*preferred, in place
            logits *= damping
            beliefs *= 1.0 - damping
            beliefs += logits

            states = np.argmax(beliefs, axis=1)
            energy = fast_total_energy(model, states)
            if energy < best_energy:
                best_energy = energy
                best_states = states.copy()
                best_beliefs = beliefs.copy()
                best_round = r
                best_restart = restart

    assert best_states is not None and best_beliefs is not None
    return SolveResult(
        states=best_states,
        energy=best_energy,
        best_round=best_round,
        restart=best_restart,
        beliefs=best_beliefs,
        seconds=time.perf_counter() - start_time,
    )
