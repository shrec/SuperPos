"""Permutation-factor solver: the group-relation fast path.

`results/reports/body_algebra_report.md` §4 records the key structural fact
about projection bodies: a group relation between two bodies is a *permutation*
of the state vector, not a general matrix. One edge therefore costs

- dense pairwise factor: ``q^2`` multiply-accumulates and ``q^2`` stored floats;
- permutation factor: ``q`` accumulations, zero multipliers, ``q`` stored ints.

The dense solver in :mod:`nspc.fast_solver` cannot see that structure — it
contracts a full ``q x q`` table per edge. This module exploits it, which is
what makes high-``q`` bodies (the dodecahedron body has ``q = 60`` rotational
states on 12 ports) affordable rather than quadratically expensive.

Model form: every edge carries a permutation ``p`` and a penalty ``w``, with

    E(a, b) = 0 if b == p[a] else w

so the "agreeing" configuration is the group relation and every disagreement
costs ``w``. The mean-field message reduces to a gather:

    to_left[a]  = w * (1 - belief_right[p[a]])
    to_right[b] = w * (1 - belief_left[p^-1[b]])

which is O(q) per edge with no multiplies in the inner contraction.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np

from .factor_solver import SolveResult


@dataclass(slots=True)
class PermutationModel:
    """Uniform-q model whose pairwise factors are permutation relations."""

    variable_count: int
    local_states: int
    unary_energy: np.ndarray          # (n, q)
    left: np.ndarray                  # (e,) int
    right: np.ndarray                 # (e,) int
    permutations: np.ndarray          # (e, q) int: b == perm[a] is free
    penalties: np.ndarray             # (e,) float
    name: str = "permutation-model"
    inverse: np.ndarray = field(init=False, repr=False)

    def __post_init__(self) -> None:
        self.unary_energy = np.asarray(self.unary_energy, dtype=np.float64)
        self.left = np.asarray(self.left, dtype=np.int64)
        self.right = np.asarray(self.right, dtype=np.int64)
        self.permutations = np.asarray(self.permutations, dtype=np.int64)
        self.penalties = np.asarray(self.penalties, dtype=np.float64)
        n, q = self.variable_count, self.local_states
        if self.unary_energy.shape != (n, q):
            raise ValueError(f"unary_energy must have shape {(n, q)}")
        if self.permutations.shape != (len(self.left), q):
            raise ValueError("permutations must have shape (edges, q)")
        inverse = np.empty_like(self.permutations)
        rows = np.arange(len(self.left))[:, None]
        inverse[rows, self.permutations] = np.arange(q)[None, :]
        self.inverse = inverse

    def edge_count(self) -> int:
        return len(self.left)

    def factor_bytes(self) -> int:
        """Stored factor memory — the quantity that is q per edge, not q^2."""
        return self.permutations.nbytes + self.penalties.nbytes


def permutation_total_energy(model: PermutationModel, states: np.ndarray) -> float:
    states = np.asarray(states, dtype=np.int64)
    energy = float(model.unary_energy[np.arange(model.variable_count), states].sum())
    if model.edge_count():
        left_states = states[model.left]
        right_states = states[model.right]
        expected = model.permutations[np.arange(model.edge_count()), left_states]
        energy += float((model.penalties * (right_states != expected)).sum())
    return energy


def solve_permutation_model(
    model: PermutationModel,
    *,
    rounds: int = 200,
    restarts: int = 4,
    damping: float = 0.4,
    start_temperature: float = 3.0,
    end_temperature: float = 0.02,
    noise: float = 0.1,
    seed: int = 0,
) -> SolveResult:
    """Same relaxation dynamics as the dense solver, O(q) per edge."""
    if rounds < 2:
        raise ValueError("rounds must be at least 2")
    if not 0.0 < damping <= 1.0:
        raise ValueError("damping must be in (0, 1]")

    n, q = model.variable_count, model.local_states
    unary = model.unary_energy
    left, right = model.left, model.right
    perm, inv = model.permutations, model.inverse
    penalties = model.penalties[:, None]
    n_edges = model.edge_count()
    has_edges = n_edges > 0

    fractions = np.arange(rounds, dtype=np.float64) / (rounds - 1)
    neg_inv_temp = -1.0 / (
        start_temperature * (end_temperature / start_temperature) ** fractions
    )
    noise_scales = noise * (1.0 - fractions) if noise else None

    local = np.empty((n, q), dtype=np.float64)
    logits = np.empty((n, q), dtype=np.float64)
    beliefs = np.empty((n, q), dtype=np.float64)
    ones_q = np.ones(q, dtype=np.float64)
    to_left = np.empty((n_edges, q), dtype=np.float64) if has_edges else None
    to_right = np.empty((n_edges, q), dtype=np.float64) if has_edges else None
    noise_buf = np.empty((n, q), dtype=np.float64) if noise else None
    rows = np.arange(n_edges)[:, None] if has_edges else None

    rng = np.random.default_rng(seed)
    best_states: np.ndarray | None = None
    best_beliefs: np.ndarray | None = None
    best_energy = np.inf
    best_round = best_restart = 0
    start_time = time.perf_counter()

    for restart in range(restarts):
        beliefs[:] = rng.dirichlet(ones_q, size=n)

        for r in range(rounds):
            np.copyto(local, unary)
            if has_edges:
                # gather, not contract: O(q) per edge, no q x q table touched
                np.copyto(to_left, beliefs[right][rows, perm])
                np.copyto(to_right, beliefs[left][rows, inv])
                np.subtract(1.0, to_left, out=to_left)
                np.subtract(1.0, to_right, out=to_right)
                to_left *= penalties
                to_right *= penalties
                for s in range(q):
                    local[:, s] += np.bincount(left, weights=to_left[:, s], minlength=n)
                    local[:, s] += np.bincount(right, weights=to_right[:, s], minlength=n)

            np.multiply(local, neg_inv_temp[r], out=logits)
            if noise:
                rng.standard_normal(out=noise_buf)
                noise_buf *= noise_scales[r]
                logits += noise_buf

            logits -= logits.max(axis=1, keepdims=True)
            np.exp(logits, out=logits)
            logits /= logits.sum(axis=1, keepdims=True)
            logits *= damping
            beliefs *= 1.0 - damping
            beliefs += logits

            states = np.argmax(beliefs, axis=1)
            energy = permutation_total_energy(model, states)
            if energy < best_energy:
                best_energy = energy
                best_states = states.copy()
                best_beliefs = beliefs.copy()
                best_round, best_restart = r, restart

    assert best_states is not None and best_beliefs is not None
    return SolveResult(
        states=best_states,
        energy=best_energy,
        best_round=best_round,
        restart=best_restart,
        beliefs=best_beliefs,
        seconds=time.perf_counter() - start_time,
    )
