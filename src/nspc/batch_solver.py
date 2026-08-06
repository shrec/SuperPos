"""Batched projection solver: many instances advanced in lockstep.

The projection update is *fully synchronous* — every variable's new belief is
computed from the previous round's beliefs only, so within a round there are no
dependencies at all. That is what makes the method natively parallel, and it is
the same property the original architecture was built around (experiment 02's
parallel tree).

This module exploits it in the way that matters for throughput on wide
hardware: ``B`` independent instances sharing a topology are stacked into a
single ``(B, n, q)`` belief tensor and advanced together, so one round is one
large batched array operation rather than ``B`` small ones. On a CPU that
amortizes interpreter and memory overhead; on a GPU it is the shape the
hardware wants.

Single-flip methods (simulated annealing, iterated conditional modes) cannot be
batched this way: each proposal depends on the state produced by the previous
proposal, so their inner loop is a dependency chain per instance and the only
available parallelism is running separate chains — which raises throughput but
never shortens a single solve.
"""
from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np

from .factor_solver import FactorModel


@dataclass(slots=True)
class BatchResult:
    states: np.ndarray      # (B, n)
    energies: np.ndarray    # (B,)
    seconds: float


def instance_family(base: FactorModel, count: int, *, seed: int = 0) -> list[FactorModel]:
    """A batchable family: one shared topology, independently drawn energies.

    Batching requires the same edge list across instances, so a family cannot be
    made by re-running a generator with different seeds — that changes the
    topology too. This keeps ``base``'s edges and redraws the tables and fields
    by permuting each table's entries, which preserves every table's value
    distribution while making the instances independent problems.
    """
    from .factor_solver import Factor

    rng = np.random.default_rng(seed)
    family = [base]
    for _ in range(count - 1):
        factors = []
        for k in range(len(base.pairwise_left)):
            table = base.pairwise_energy[k].ravel().copy()
            rng.shuffle(table)
            factors.append(
                Factor(
                    variables=(int(base.pairwise_left[k]), int(base.pairwise_right[k])),
                    energy=table.reshape(base.local_states, base.local_states),
                )
            )
        unary = base.unary_energy.copy()
        rng.shuffle(unary, axis=1)
        family.append(
            FactorModel(
                base.variable_count, base.local_states, unary, factors,
                name=f"{base.name}-variant",
            )
        )
    return family


def solve_batch(
    models: list[FactorModel],
    *,
    rounds: int = 200,
    restarts: int = 4,
    damping: float = 0.8,
    start_temperature: float = 3.0,
    end_temperature: float = 0.02,
    noise: float = 0.1,
    seed: int = 0,
) -> BatchResult:
    """Advance ``len(models)`` instances in lockstep.

    All models must share ``q``, ``n`` and edge lists; only the energies differ,
    which is the case for a family of instances on one topology. Results are
    identical in distribution to solving each separately — the batching changes
    the memory layout, not the dynamics.
    """
    if not models:
        raise ValueError("no models")
    first = models[0]
    n, q = first.variable_count, first.local_states
    left, right = first.pairwise_left, first.pairwise_right
    n_edges = len(left)
    for model in models[1:]:
        if (model.variable_count, model.local_states) != (n, q):
            raise ValueError("batched models must share n and q")
        # The batch advances one shared edge list, so the edges themselves must
        # match — equal counts are not enough, and a mismatch would silently
        # pair one model's tables with another's topology.
        if not (
            np.array_equal(model.pairwise_left, left)
            and np.array_equal(model.pairwise_right, right)
        ):
            raise ValueError("batched models must share the same edge list")
        if model.higher_factors:
            raise ValueError("batched solver supports unary + pairwise models only")

    batch = len(models)
    unary = np.stack([m.unary_energy for m in models])                 # (B,n,q)
    tables = np.stack([m.pairwise_energy for m in models])             # (B,e,q,q)

    fractions = np.arange(rounds, dtype=np.float64) / (rounds - 1)
    neg_inv_temp = -1.0 / (
        start_temperature * (end_temperature / start_temperature) ** fractions
    )
    noise_scales = noise * (1.0 - fractions) if noise else None

    beliefs = np.empty((batch, n, q), dtype=np.float64)
    local = np.empty((batch, n, q), dtype=np.float64)
    logits = np.empty((batch, n, q), dtype=np.float64)
    noise_buf = np.empty((batch, n, q), dtype=np.float64) if noise else None
    ones_q = np.ones(q, dtype=np.float64)

    rng = np.random.default_rng(seed)
    best_states = np.zeros((batch, n), dtype=np.int64)
    best_energies = np.full(batch, np.inf)
    start = time.perf_counter()

    arange_b = np.arange(batch)[:, None]
    edge_idx = np.arange(n_edges)[None, :]
    # flat scatter targets into the (B*n, q) view, precomputed once
    offsets = (np.arange(batch) * n)[:, None]
    flat_left = (offsets + left[None, :]).ravel()
    flat_right = (offsets + right[None, :]).ravel()

    for _restart in range(restarts):
        beliefs[:] = rng.dirichlet(ones_q, size=(batch, n))

        for r in range(rounds):
            np.copyto(local, unary)
            if n_edges:
                lb = beliefs[:, left, :]                                # (B,e,q)
                rb = beliefs[:, right, :]
                # 'z' is the batch axis; 'a'/'b' are the two state axes
                to_left = np.einsum("zeab,zeb->zea", tables, rb, optimize=True)
                to_right = np.einsum("zeab,zea->zeb", tables, lb, optimize=True)
                # scatter-add into (B*n, q) with bincount rather than np.add.at,
                # which is unbuffered and would dominate the batched timing
                local_flat = local.reshape(-1, q)
                for idx, contribution in ((flat_left, to_left), (flat_right, to_right)):
                    flat_contribution = contribution.reshape(-1, q)
                    for s in range(q):
                        local_flat[:, s] += np.bincount(
                            idx, weights=flat_contribution[:, s], minlength=batch * n
                        )

            np.multiply(local, neg_inv_temp[r], out=logits)
            if noise:
                rng.standard_normal(out=noise_buf)
                noise_buf *= noise_scales[r]
                logits += noise_buf

            logits -= logits.max(axis=2, keepdims=True)
            np.exp(logits, out=logits)
            logits /= logits.sum(axis=2, keepdims=True)
            logits *= damping
            beliefs *= 1.0 - damping
            beliefs += logits

            states = np.argmax(beliefs, axis=2)                         # (B,n)
            energies = unary[arange_b, np.arange(n)[None, :], states].sum(axis=1)
            if n_edges:
                ls = states[:, left]
                rs = states[:, right]
                energies = energies + tables[arange_b, edge_idx, ls, rs].sum(axis=1)
            improved = energies < best_energies
            if improved.any():
                best_energies = np.where(improved, energies, best_energies)
                best_states[improved] = states[improved]

    return BatchResult(
        states=best_states,
        energies=best_energies,
        seconds=time.perf_counter() - start,
    )
