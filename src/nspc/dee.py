"""Dead-end elimination: the field-standard exactness tool for packing/design.

Every comparison in this repository so far has been *relative* — method A
reached lower energy than method B — because the true optimum of a packing or
design instance was unknown. Dead-end elimination (Desmet et al. 1992) is the
method structural biology uses to make such instances exactly solvable: it
proves that certain candidates cannot appear in any global optimum and removes
them, often shrinking the search space enough that the exact optimum can then
be found outright.

Implemented here:

- **Goldstein criterion** (Goldstein 1994), the standard strengthening of the
  original DEE inequality. Candidate ``r`` at position ``i`` is provably absent
  from every global optimum if some alternative ``t`` satisfies

      E_i(r) - E_i(t) + sum_j min_s [ E_ij(r,s) - E_ij(t,s) ] > 0

  i.e. even in the most favourable possible surrounding, ``r`` is worse.
- Iterated singles elimination to a fixed point.
- Exact branch-and-bound over whatever survives, so instances that reduce
  enough get a *proven* optimum rather than another heuristic's best guess.

Nothing here is approximate: a candidate is only removed when the inequality
proves it cannot be optimal, so the surviving space always contains the global
optimum.
"""
from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np

from .factor_solver import FactorModel


@dataclass(slots=True)
class DEEResult:
    alive: np.ndarray          # (n, q) bool mask of surviving candidates
    eliminated: int
    total: int
    rounds: int
    seconds: float

    @property
    def survivors(self) -> int:
        return int(self.alive.sum())

    def log_search_space(self) -> float:
        """log10 of the remaining search space size."""
        counts = self.alive.sum(axis=1).astype(np.float64)
        return float(np.log10(np.maximum(counts, 1.0)).sum())


def _neighbor_tables(model: FactorModel) -> list[list[tuple[int, np.ndarray]]]:
    neighbors: list[list[tuple[int, np.ndarray]]] = [
        [] for _ in range(model.variable_count)
    ]
    for k in range(len(model.pairwise_left)):
        i = int(model.pairwise_left[k])
        j = int(model.pairwise_right[k])
        table = model.pairwise_energy[k]
        neighbors[i].append((j, table))
        neighbors[j].append((i, table.T))
    return neighbors


def goldstein_dee(model: FactorModel, *, max_rounds: int = 20) -> DEEResult:
    """Eliminate provably non-optimal candidates by the Goldstein criterion."""
    start = time.perf_counter()
    n, q = model.variable_count, model.local_states
    unary = model.unary_energy
    neighbors = _neighbor_tables(model)
    alive = np.ones((n, q), dtype=bool)

    rounds = 0
    for _ in range(max_rounds):
        rounds += 1
        removed = 0
        for i in range(n):
            candidates = np.flatnonzero(alive[i])
            if len(candidates) <= 1:
                continue

            # bound[r, t] = E_i(r) - E_i(t) + sum_j min_s [E_ij(r,s) - E_ij(t,s)]
            # computed for every (r, t) pair at once. The criterion is a sum
            # over ALL neighbours — later terms can be negative, so the total
            # must be completed before testing, or candidates that are in fact
            # optimal get eliminated.
            bound = unary[i][:, None] - unary[i][None, :]
            for j, table in neighbors[i]:
                mask = alive[j]
                if not mask.any():
                    continue
                sub = table[:, mask]                      # (q, |alive_j|)
                bound += (sub[:, None, :] - sub[None, :, :]).min(axis=2)

            # r is eliminated if some surviving alternative t proves it
            provable = bound > 0.0
            provable[:, ~alive[i]] = False                 # t must be alive
            np.fill_diagonal(provable, False)              # t != r
            doomed = np.flatnonzero(provable.any(axis=1) & alive[i])
            if len(doomed):
                # never empty a position: keep the best-bounded candidate
                if len(doomed) == int(alive[i].sum()):
                    keep = doomed[np.argmin(unary[i][doomed])]
                    doomed = doomed[doomed != keep]
                alive[i, doomed] = False
                removed += len(doomed)
        if removed == 0:
            break

    total = n * q
    return DEEResult(
        alive=alive,
        eliminated=total - int(alive.sum()),
        total=total,
        rounds=rounds,
        seconds=time.perf_counter() - start,
    )


def exact_branch_and_bound(
    model: FactorModel,
    alive: np.ndarray,
    *,
    time_limit: float = 60.0,
    upper_bound: float | None = None,
) -> tuple[np.ndarray | None, float, bool]:
    """Exact search over the surviving candidates.

    Returns ``(states, energy, proved)``. ``proved`` is True only when the
    search completed within the limit, in which case the energy is the global
    optimum of the instance (DEE removes nothing that could be optimal).
    """
    start = time.perf_counter()
    n = model.variable_count
    unary = model.unary_energy
    neighbors = _neighbor_tables(model)
    order = np.argsort(alive.sum(axis=1))  # most-constrained position first
    depth_of = np.empty(n, dtype=np.int64)
    depth_of[order] = np.arange(n)

    # Admissible completion bound. Pairwise energies may be negative, so a
    # unary-only bound would over-estimate the remaining cost and could prune
    # the optimum. Include, for every edge still touching an unassigned
    # position, the most favourable value it could contribute.
    lower_rest = np.zeros(n + 1, dtype=np.float64)
    unary_min = np.zeros(n, dtype=np.float64)
    for i in range(n):
        options = np.flatnonzero(alive[i])
        unary_min[i] = min(float(unary[i, r]) for r in options) if len(options) else 0.0

    edge_min_at_depth = np.zeros(n + 1, dtype=np.float64)
    for k in range(len(model.pairwise_left)):
        i = int(model.pairwise_left[k])
        j = int(model.pairwise_right[k])
        sub = model.pairwise_energy[k][np.ix_(alive[i], alive[j])]
        contribution = min(0.0, float(sub.min())) if sub.size else 0.0
        # the edge is still "open" until both endpoints are assigned
        last_open = max(depth_of[i], depth_of[j])
        edge_min_at_depth[: last_open + 1] += contribution

    for idx in range(n - 1, -1, -1):
        lower_rest[idx] = lower_rest[idx + 1] + unary_min[int(order[idx])]
    lower_rest[:n] += edge_min_at_depth[:n]

    best_energy = np.inf if upper_bound is None else float(upper_bound)
    best_states: np.ndarray | None = None
    states = np.zeros(n, dtype=np.int64)
    timed_out = False

    def recurse(depth: int, cost: float) -> None:
        nonlocal best_energy, best_states, timed_out
        if timed_out:
            return
        if time.perf_counter() - start > time_limit:
            timed_out = True
            return
        if cost + lower_rest[depth] >= best_energy:
            return
        if depth == n:
            best_energy = cost
            best_states = states.copy()
            return
        i = int(order[depth])
        assigned = order[:depth]
        for r in np.flatnonzero(alive[i]):
            delta = float(unary[i, r])
            for j, table in neighbors[i]:
                if j in assigned:
                    delta += float(table[r, states[j]])
            states[i] = r
            recurse(depth + 1, cost + delta)
            if timed_out:
                return

    recurse(0, 0.0)
    return best_states, best_energy, not timed_out
