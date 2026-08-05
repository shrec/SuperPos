"""Reusable strong baselines and reporting helpers for benchmarks.

Baselines operate on ``FactorModel`` instances that use only unary and
pairwise factors (the common case for the inference/packing domains). They are
the comparison set for the three-verdict discipline: quality is never quoted
without its wall time and analytic working set.
"""
from __future__ import annotations

import math
import time

import numpy as np

from .factor_solver import FactorModel, total_energy


def paired_interval(differences: np.ndarray) -> tuple[float, float, float]:
    """Mean and 95% normal-approximation CI of paired differences."""
    values = np.asarray(differences, dtype=float)
    mean = float(values.mean())
    if len(values) < 2:
        return mean, float("nan"), float("nan")
    error = float(values.std(ddof=1) / math.sqrt(len(values)))
    return mean, mean - 1.96 * error, mean + 1.96 * error


def _pairwise_neighbors(model: FactorModel) -> list[list[tuple[int, np.ndarray]]]:
    neighbors: list[list[tuple[int, np.ndarray]]] = [
        [] for _ in range(model.variable_count)
    ]
    for index in range(len(model.pairwise_left)):
        i = int(model.pairwise_left[index])
        j = int(model.pairwise_right[index])
        table = model.pairwise_energy[index]
        neighbors[i].append((j, table))
        neighbors[j].append((i, table.T))
    return neighbors


def loopy_min_sum(
    model: FactorModel,
    *,
    iterations: int,
    damping: float = 0.5,
) -> tuple[np.ndarray, float]:
    """Damped min-sum loopy belief propagation over the pairwise factors."""
    start = time.perf_counter()
    q = model.local_states
    src: list[int] = []
    dst: list[int] = []
    energy: list[np.ndarray] = []
    reverse: list[int] = []
    for index in range(len(model.pairwise_left)):
        i = int(model.pairwise_left[index])
        j = int(model.pairwise_right[index])
        table = model.pairwise_energy[index]
        src.append(i); dst.append(j); energy.append(table)
        src.append(j); dst.append(i); energy.append(table.T)
        reverse.extend([2 * index + 1, 2 * index])
    if not src:
        states = np.argmin(model.unary_energy, axis=1)
        return states, time.perf_counter() - start
    src_a = np.asarray(src)
    dst_a = np.asarray(dst)
    reverse_a = np.asarray(reverse)
    energy_a = np.stack(energy, axis=0)
    messages = np.zeros((len(src_a), q), dtype=np.float64)

    for _ in range(iterations):
        incoming = np.zeros((model.variable_count, q), dtype=np.float64)
        np.add.at(incoming, dst_a, messages)
        exclusive = model.unary_energy[src_a] + incoming[src_a] - messages[reverse_a]
        proposed = np.min(energy_a + exclusive[:, :, None], axis=1)
        proposed -= proposed.min(axis=1, keepdims=True)
        messages = (1.0 - damping) * messages + damping * proposed

    beliefs = model.unary_energy.copy()
    np.add.at(beliefs, dst_a, messages)
    states = np.argmin(beliefs, axis=1)
    return states, time.perf_counter() - start


def loopy_min_sum_tuned(
    model: FactorModel,
    *,
    iterations: int,
    dampings: tuple[float, ...] = (0.1, 0.3, 0.5, 0.7, 0.9),
) -> tuple[np.ndarray, float]:
    """A generously-tuned BP baseline: best energy over a damping grid.

    The wall time is the TOTAL over the grid, so tuning is charged as real
    cost — at a matched wall-clock budget this BP gets fewer effective
    iterations, which is the fair way to give it its best shot.
    """
    start = time.perf_counter()
    best_states: np.ndarray | None = None
    best_energy = math.inf
    for damping in dampings:
        states, _ = loopy_min_sum(model, iterations=iterations, damping=damping)
        energy = total_energy(model, states)
        if energy < best_energy:
            best_energy, best_states = energy, states
    assert best_states is not None
    return best_states, time.perf_counter() - start


def multi_start_icm(
    model: FactorModel,
    *,
    restarts: int,
    max_sweeps: int,
    seed: int,
) -> tuple[np.ndarray, float]:
    """Multi-start iterated conditional modes (greedy coordinate descent)."""
    start = time.perf_counter()
    rng = np.random.default_rng(seed)
    neighbors = _pairwise_neighbors(model)
    best_states: np.ndarray | None = None
    best_energy = math.inf
    for _ in range(restarts):
        states = rng.integers(0, model.local_states, size=model.variable_count)
        for _ in range(max_sweeps):
            changed = False
            for node in range(model.variable_count):
                local = model.unary_energy[node].copy()
                for other, table in neighbors[node]:
                    local += table[:, states[other]]
                choice = int(np.argmin(local))
                if choice != states[node]:
                    states[node] = choice
                    changed = True
            if not changed:
                break
        energy = total_energy(model, states)
        if energy < best_energy:
            best_energy, best_states = energy, states.copy()
    assert best_states is not None
    return best_states, time.perf_counter() - start


def projection_tuned(
    model: FactorModel,
    *,
    rounds: int,
    restarts: int,
    seed: int,
    dampings: tuple[float, ...] = (0.2, 0.4, 0.6, 0.8),
) -> tuple[np.ndarray, float]:
    """Damping-tuned projection: best energy over a damping grid.

    Symmetric with :func:`loopy_min_sum_tuned` — the tuning cost is charged
    into the returned wall time, so a tuned-vs-tuned comparison is fair. This
    exists because earlier benchmarks gave BP a damping grid while the
    projection solver was pinned to the conventional 0.4, which experiment 28
    showed is not its best value.
    """
    from .fast_solver import solve_factor_model_fast

    start = time.perf_counter()
    best_states: np.ndarray | None = None
    best_energy = math.inf
    for damping in dampings:
        result = solve_factor_model_fast(
            model, rounds=rounds, restarts=restarts, damping=damping, seed=seed
        )
        if result.energy < best_energy:
            best_energy, best_states = result.energy, result.states
    assert best_states is not None
    return best_states, time.perf_counter() - start


def simulated_annealing(
    model: FactorModel,
    *,
    sweeps: int,
    restarts: int,
    seed: int,
    start_temperature: float = 2.0,
    end_temperature: float = 0.02,
) -> tuple[np.ndarray, float]:
    """Single-site Metropolis annealing — the canonical spin-glass baseline.

    Uses incremental delta-energy over precomputed neighbor lists (invariant
    hoisting, no hot-path allocation), geometric temperature schedule, and
    multi-restart. This is the standard method the physics literature compares
    discrete optimizers against, so it belongs in every benchmark here.
    """
    start = time.perf_counter()
    rng = np.random.default_rng(seed)
    neighbors = _pairwise_neighbors(model)
    n, q = model.variable_count, model.local_states
    unary = model.unary_energy
    temperatures = start_temperature * (
        end_temperature / start_temperature
    ) ** (np.arange(sweeps) / max(sweeps - 1, 1))

    best_states: np.ndarray | None = None
    best_energy = math.inf
    for _ in range(restarts):
        states = rng.integers(0, q, size=n)
        energy = total_energy(model, states)
        for sweep in range(sweeps):
            temperature = temperatures[sweep]
            order = rng.permutation(n)
            proposals = rng.integers(0, q - 1, size=n)
            accept_noise = rng.random(n)
            for step, node in enumerate(order):
                current = states[node]
                proposed = proposals[step]
                if proposed >= current:
                    proposed += 1  # uniform over the other q-1 states
                delta = unary[node, proposed] - unary[node, current]
                for other, table in neighbors[node]:
                    delta += table[proposed, states[other]] - table[current, states[other]]
                if delta <= 0.0 or accept_noise[step] < math.exp(-delta / temperature):
                    states[node] = proposed
                    energy += delta
        energy = total_energy(model, states)
        if energy < best_energy:
            best_energy, best_states = energy, states.copy()

    assert best_states is not None
    return best_states, time.perf_counter() - start


def greedy_assign(model: FactorModel) -> tuple[np.ndarray, float]:
    """One-pass deterministic assignment by strongest local evidence."""
    start = time.perf_counter()
    confidence = np.sort(model.unary_energy, axis=1)
    gap = confidence[:, 1] - confidence[:, 0]
    order = np.argsort(-gap)
    neighbors = _pairwise_neighbors(model)
    states = np.full(model.variable_count, -1, dtype=np.int64)
    for node in order:
        local = model.unary_energy[node].copy()
        for other, table in neighbors[node]:
            if states[other] >= 0:
                local += table[:, states[other]]
        states[node] = int(np.argmin(local))
    return states, time.perf_counter() - start


def working_set_bytes(model: FactorModel, method: str) -> int:
    """Analytic solver working set (state that scales with the instance)."""
    n, q = model.variable_count, model.local_states
    e = len(model.pairwise_left)
    if method == "projection":
        return 2 * n * q * 8
    if method == "loopy-bp":
        return (2 * 2 * e * q + n * q) * 8
    return n * 8
