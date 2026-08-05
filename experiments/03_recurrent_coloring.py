#!/usr/bin/env python3
"""Fully synchronous continuous projections versus hard ternary updates."""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def softmax(values: np.ndarray) -> np.ndarray:
    values = values - np.max(values, axis=-1, keepdims=True)
    exponentials = np.exp(values)
    return exponentials / np.sum(exponentials, axis=-1, keepdims=True)


def planted_graph(n: int, average_degree: float, seed: int):
    rng = np.random.default_rng(seed)
    planted = rng.integers(0, 3, size=n)
    planted[:3] = np.arange(3)
    probability = min(1.0, average_degree / max(1.0, 2.0 * n / 3.0))
    u, v = [], []
    for left in range(n):
        for right in range(left + 1, n):
            if planted[left] != planted[right] and rng.random() < probability:
                u.append(left)
                v.append(right)
    return np.asarray(u), np.asarray(v), planted


def conflicts(colors: np.ndarray, u: np.ndarray, v: np.ndarray) -> int:
    return int(np.sum(colors[u] == colors[v]))


def neighbor_sum(channels: np.ndarray, u: np.ndarray, v: np.ndarray):
    result = np.zeros_like(channels)
    np.add.at(result, u, channels[v])
    np.add.at(result, v, channels[u])
    return result


def soft_projection(n, u, v, rounds, seed):
    rng = np.random.default_rng(seed)
    channels = softmax(rng.normal(0.0, 0.15, size=(n, 3)))
    best = 10**9
    first_zero = rounds + 1
    trace = []
    for step in range(rounds):
        fraction = step / max(1, rounds - 1)
        temperature = 1.5 * (0.03 / 1.5) ** fraction
        noise = 0.08 * (1.0 - fraction)
        field = neighbor_sum(channels, u, v)
        preferred = softmax((-field + noise * rng.normal(size=(n, 3))) / temperature)
        channels = 0.55 * channels + 0.45 * preferred
        value = conflicts(np.argmax(channels, axis=1), u, v)
        trace.append(value)
        best = min(best, value)
        if value == 0 and first_zero == rounds + 1:
            first_zero = step + 1
    return best, first_zero, np.asarray(trace)


def hard_ternary(n, u, v, rounds, seed, update_fraction):
    rng = np.random.default_rng(seed)
    colors = rng.integers(0, 3, size=n)
    best = conflicts(colors, u, v)
    first_zero = rounds + 1
    trace = []
    for step in range(rounds):
        fraction = step / max(1, rounds - 1)
        temperature = 1.0 * (0.02 / 1.0) ** fraction
        counts = np.zeros((n, 3), dtype=float)
        np.add.at(counts, (u, colors[v]), 1.0)
        np.add.at(counts, (v, colors[u]), 1.0)
        uniform = np.clip(rng.random((n, 3)), 1e-12, 1.0 - 1e-12)
        gumbel = -np.log(-np.log(uniform))
        proposed = np.argmax(-counts + temperature * gumbel, axis=1)
        mask = rng.random(n) < update_fraction
        colors[mask] = proposed[mask]
        value = conflicts(colors, u, v)
        trace.append(value)
        best = min(best, value)
        if value == 0 and first_zero == rounds + 1:
            first_zero = step + 1
    return best, first_zero, np.asarray(trace)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=60)
    parser.add_argument("--rounds", type=int, default=600)
    parser.add_argument("--output", type=Path, default=Path("results/data/recurrent_projection_coloring_results.csv"))
    args = parser.parse_args()

    rows = []
    solvers = [
        ("Soft projection, 100% synchronous", "soft", 1.0),
        ("Hard ternary, 100% synchronous", "hard", 1.0),
        ("Hard ternary, 75% active", "hard", 0.75),
    ]
    for n in (24, 48, 96):
        collected = {name: [] for name, _, _ in solvers}
        for trial in range(args.trials):
            u, v, _ = planted_graph(n, 6.0, 10_000 * n + trial)
            for index, (name, kind, fraction) in enumerate(solvers):
                seed = 1_000_000 + n * 1000 + trial * 10 + index
                result = (
                    soft_projection(n, u, v, args.rounds, seed)
                    if kind == "soft"
                    else hard_ternary(n, u, v, args.rounds, seed, fraction)
                )
                collected[name].append(result[:2])
        for name, _, fraction in solvers:
            values = collected[name]
            best = np.asarray([item[0] for item in values])
            first = np.asarray([item[1] for item in values])
            solved = best == 0
            rows.append({
                "nodes": n,
                "solver": name,
                "success_rate": float(np.mean(solved)),
                "mean_best_conflicts": float(np.mean(best)),
                "median_first_solution_round": float(np.median(first[solved])) if np.any(solved) else np.nan,
                "active_fraction_per_round": fraction,
                "trials": args.trials,
            })

    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.output, index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
