#!/usr/bin/env python3
"""Build several task-specific solvers from one projection/factor algebra.

This is intentionally not one universal optimizer. Each domain receives its
own compact variables, local factors and annealing schedule, while sharing the
same synchronous projection-relaxation runtime.
"""
from __future__ import annotations

import math
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nspc.factor_solver import solve_factor_model  # noqa: E402
from nspc.specialized_tasks import (  # noqa: E402
    assignment_problem,
    associative_memory,
    latin_square,
    molecular_valence_toy,
    planted_coloring,
    weighted_maxcut,
)

DATA_DIR = ROOT / "results" / "data"
FIG_DIR = ROOT / "results" / "figures"
REPORT_DIR = ROOT / "results" / "reports"
for directory in (DATA_DIR, FIG_DIR, REPORT_DIR):
    directory.mkdir(parents=True, exist_ok=True)

DETAIL_CSV = DATA_DIR / "multidomain_solver_trials.csv"
SUMMARY_CSV = DATA_DIR / "multidomain_solver_summary.csv"
QUALITY_PNG = FIG_DIR / "multidomain_solver_quality.png"
RUNTIME_PNG = FIG_DIR / "multidomain_solver_runtime.png"
REPORT_MD = REPORT_DIR / "multidomain_solver_report.md"


def coloring_conflicts(states: np.ndarray, edges: list[tuple[int, int]]) -> int:
    return int(sum(states[left] == states[right] for left, right in edges))


def greedy_coloring(nodes: int, colors: int, edges: list[tuple[int, int]], seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    adjacency = [[] for _ in range(nodes)]
    for left, right in edges:
        adjacency[left].append(right)
        adjacency[right].append(left)
    states = np.full(nodes, -1, dtype=np.int64)
    for node in rng.permutation(nodes):
        counts = np.zeros(colors, dtype=np.int64)
        for neighbor in adjacency[node]:
            if states[neighbor] >= 0:
                counts[states[neighbor]] += 1
        states[node] = int(np.argmin(counts))
    return states


def cut_weight(states: np.ndarray, edges: list[tuple[int, int]], weights: np.ndarray) -> float:
    return float(
        sum(
            weight
            for (left, right), weight in zip(edges, weights, strict=True)
            if states[left] != states[right]
        )
    )


def maxcut_local_search(
    nodes: int,
    edges: list[tuple[int, int]],
    weights: np.ndarray,
    seed: int,
    restarts: int = 16,
) -> tuple[np.ndarray, float]:
    rng = np.random.default_rng(seed)
    adjacency: list[list[tuple[int, float]]] = [[] for _ in range(nodes)]
    for (left, right), weight in zip(edges, weights, strict=True):
        adjacency[left].append((right, float(weight)))
        adjacency[right].append((left, float(weight)))

    best_states = np.zeros(nodes, dtype=np.int64)
    best_weight = -1.0
    for _ in range(restarts):
        states = rng.integers(0, 2, size=nodes)
        improved = True
        while improved:
            improved = False
            for node in rng.permutation(nodes):
                gain = 0.0
                for neighbor, weight in adjacency[node]:
                    gain += weight if states[node] == states[neighbor] else -weight
                if gain > 1e-12:
                    states[node] ^= 1
                    improved = True
        value = cut_weight(states, edges, weights)
        if value > best_weight:
            best_weight = value
            best_states = states.copy()
    return best_states, best_weight


def latin_valid(board: np.ndarray) -> bool:
    order = board.shape[0]
    target = set(range(order))
    return all(set(board[row]) == target for row in range(order)) and all(
        set(board[:, column]) == target for column in range(order)
    )


def molecule_metrics(states, atom_types, edges, valences):
    degrees = np.zeros(len(atom_types), dtype=np.int64)
    for active, (left, right) in zip(states, edges, strict=True):
        if active:
            degrees[left] += 1
            degrees[right] += 1
    violations = int(np.sum(np.abs(degrees - valences)))
    bonds = int(np.sum(states))
    return violations, bonds


def solve_one(task: str, trial: int) -> dict[str, object]:
    seed_offsets = {"3-coloring": 11, "MaxCut": 23, "assignment": 37, "Latin-square": 41, "molecular-valence": 53, "pattern-completion": 67}
    seed = 10_000 * (trial + 1) + seed_offsets[task]

    if task == "3-coloring":
        instance = planted_coloring(nodes=36, average_degree=5.5, seed=seed)
        baseline = greedy_coloring(36, 3, instance.edges, seed + 1)
        baseline_quality = coloring_conflicts(baseline, instance.edges)
        result = solve_factor_model(
            instance.model,
            rounds=350,
            restarts=8,
            damping=0.42,
            start_temperature=3.0,
            end_temperature=0.015,
            noise=0.12,
            seed=seed + 2,
        )
        quality = coloring_conflicts(result.states, instance.edges)
        success = quality == 0
        return {
            "task": task,
            "trial": trial,
            "success": success,
            "quality": quality,
            "baseline_quality": baseline_quality,
            "lower_is_better": True,
            "seconds": result.seconds,
            "best_round": result.best_round,
            "variables": instance.model.variable_count,
            "local_states": instance.model.local_states,
            "factors": len(instance.model.factors),
        }

    if task == "MaxCut":
        instance = weighted_maxcut(nodes=72, average_degree=7.0, seed=seed)
        _, baseline_quality = maxcut_local_search(
            72, instance.edges, instance.weights, seed + 1
        )
        result = solve_factor_model(
            instance.model,
            rounds=250,
            restarts=5,
            damping=0.45,
            start_temperature=2.5,
            end_temperature=0.02,
            noise=0.12,
            seed=seed + 2,
        )
        quality = cut_weight(result.states, instance.edges, instance.weights)
        success = quality >= 0.98 * baseline_quality
        return {
            "task": task,
            "trial": trial,
            "success": success,
            "quality": quality,
            "baseline_quality": baseline_quality,
            "lower_is_better": False,
            "seconds": result.seconds,
            "best_round": result.best_round,
            "variables": instance.model.variable_count,
            "local_states": instance.model.local_states,
            "factors": len(instance.model.factors),
        }

    if task == "assignment":
        instance = assignment_problem(size=8, seed=seed)
        rows, columns = linear_sum_assignment(instance.costs)
        optimum = float(instance.costs[rows, columns].sum())
        result = solve_factor_model(
            instance.model,
            rounds=300,
            restarts=8,
            damping=0.38,
            start_temperature=3.0,
            end_temperature=0.01,
            noise=0.10,
            seed=seed + 2,
        )
        valid = len(set(result.states.tolist())) == 8
        quality = float(instance.costs[np.arange(8), result.states].sum()) if valid else math.inf
        success = valid and abs(quality - optimum) < 1e-9
        return {
            "task": task,
            "trial": trial,
            "success": success,
            "quality": quality,
            "baseline_quality": optimum,
            "lower_is_better": True,
            "seconds": result.seconds,
            "best_round": result.best_round,
            "variables": instance.model.variable_count,
            "local_states": instance.model.local_states,
            "factors": len(instance.model.factors),
        }

    if task == "Latin-square":
        instance = latin_square(order=5, clue_fraction=0.28, seed=seed)
        result = solve_factor_model(
            instance.model,
            rounds=350,
            restarts=8,
            damping=0.34,
            start_temperature=3.5,
            end_temperature=0.008,
            noise=0.15,
            seed=seed + 2,
        )
        board = result.states.reshape(5, 5)
        clue_ok = bool(np.all(board[instance.clue_mask] == instance.planted[instance.clue_mask]))
        success = latin_valid(board) and clue_ok
        row_column_violations = 0
        for row in range(5):
            row_column_violations += 5 - len(set(board[row]))
        for column in range(5):
            row_column_violations += 5 - len(set(board[:, column]))
        baseline_quality = int(np.sum(~instance.clue_mask))
        return {
            "task": task,
            "trial": trial,
            "success": success,
            "quality": row_column_violations,
            "baseline_quality": baseline_quality,
            "lower_is_better": True,
            "seconds": result.seconds,
            "best_round": result.best_round,
            "variables": instance.model.variable_count,
            "local_states": instance.model.local_states,
            "factors": len(instance.model.factors),
        }

    if task == "molecular-valence":
        instance = molecular_valence_toy(seed=seed)
        result = solve_factor_model(
            instance.model,
            rounds=400,
            restarts=8,
            damping=0.25,
            start_temperature=5.0,
            end_temperature=0.008,
            noise=0.20,
            seed=seed + 2,
        )
        violations, bonds = molecule_metrics(
            result.states,
            instance.atom_types,
            instance.edges,
            instance.valences,
        )
        rng = np.random.default_rng(seed + 3)
        random_violations = []
        for _ in range(5000):
            random_states = rng.integers(0, 2, size=len(instance.edges))
            random_violations.append(
                molecule_metrics(
                    random_states,
                    instance.atom_types,
                    instance.edges,
                    instance.valences,
                )[0]
            )
        return {
            "task": task,
            "trial": trial,
            "success": violations == 0,
            "quality": violations,
            "baseline_quality": float(np.mean(random_violations)),
            "lower_is_better": True,
            "seconds": result.seconds,
            "best_round": result.best_round,
            "variables": instance.model.variable_count,
            "local_states": instance.model.local_states,
            "factors": len(instance.model.factors),
            "selected_bonds": bonds,
        }

    if task == "pattern-completion":
        instance = associative_memory(bits=64, stored_patterns=4, seed=seed)
        result = solve_factor_model(
            instance.model,
            rounds=250,
            restarts=5,
            damping=0.40,
            start_temperature=2.0,
            end_temperature=0.015,
            noise=0.10,
            seed=seed + 2,
        )
        predicted = np.where(result.states == 1, 1, -1)
        quality = float(np.mean(predicted == instance.target_spins))
        baseline = np.where(instance.known_mask, instance.target_spins, 1)
        baseline_quality = float(np.mean(baseline == instance.target_spins))
        return {
            "task": task,
            "trial": trial,
            "success": quality == 1.0,
            "quality": quality,
            "baseline_quality": baseline_quality,
            "lower_is_better": False,
            "seconds": result.seconds,
            "best_round": result.best_round,
            "variables": instance.model.variable_count,
            "local_states": instance.model.local_states,
            "factors": len(instance.model.factors),
        }

    raise ValueError(task)


def normalized_improvement(row: pd.Series) -> float:
    quality = float(row["quality"])
    baseline = float(row["baseline_quality"])
    if bool(row["lower_is_better"]):
        if not math.isfinite(quality):
            return -1.0
        denominator = max(abs(baseline), 1e-12)
        return (baseline - quality) / denominator
    denominator = max(abs(baseline), 1e-12)
    return (quality - baseline) / denominator


def main() -> None:
    tasks = [
        "3-coloring",
        "MaxCut",
        "assignment",
        "Latin-square",
        "molecular-valence",
        "pattern-completion",
    ]

    rows = []
    for task in tasks:
        for trial in range(2):
            print(f"Running {task}, trial {trial}...", flush=True)
            rows.append(solve_one(task, trial))

    details = pd.DataFrame(rows)
    details["normalized_improvement_vs_baseline"] = details.apply(
        normalized_improvement,
        axis=1,
    )
    details.to_csv(DETAIL_CSV, index=False)

    summary = (
        details.groupby("task", as_index=False)
        .agg(
            success_rate=("success", "mean"),
            mean_quality=("quality", "mean"),
            mean_baseline_quality=("baseline_quality", "mean"),
            mean_normalized_improvement=("normalized_improvement_vs_baseline", "mean"),
            median_seconds=("seconds", "median"),
            median_best_round=("best_round", "median"),
            variables=("variables", "max"),
            local_states=("local_states", "max"),
            factors=("factors", "max"),
        )
    )
    summary.to_csv(SUMMARY_CSV, index=False)

    plt.figure(figsize=(11, 6))
    plt.bar(summary["task"], summary["success_rate"])
    plt.ylabel("Success rate")
    plt.title("One projection algebra, multiple task-specific solvers")
    plt.xticks(rotation=20, ha="right")
    plt.ylim(0.0, 1.05)
    plt.tight_layout()
    plt.savefig(QUALITY_PNG, dpi=180)
    plt.close()

    plt.figure(figsize=(11, 6))
    plt.bar(summary["task"], summary["median_seconds"])
    plt.ylabel("Median Python runtime (seconds)")
    plt.title("Research-harness runtime by specialized solver")
    plt.xticks(rotation=20, ha="right")
    plt.tight_layout()
    plt.savefig(RUNTIME_PNG, dpi=180)
    plt.close()

    report = f"""# Multi-domain Specialized Solver Suite

## Design principle

The method is reusable; the machine does not have to be universal. Every task
uses its own compact variables, local constraints and annealing schedule while
sharing the same synchronous projection/factor algebra.

The implemented task-specific solvers are:

1. planted 3-coloring;
2. weighted MaxCut;
3. linear assignment;
4. clue-constrained Latin square;
5. molecular valence / bond selection;
6. associative pattern completion.

## Results

{summary.to_markdown(index=False)}

## Interpretation

The experiment demonstrates breadth of representation, not dominance over the
best specialized algorithm in every domain.

- Assignment is checked against SciPy's exact Hungarian implementation.
- MaxCut is compared with a multi-start greedy local search.
- Coloring is compared with a one-pass greedy construction.
- Molecular valence is compared with random candidate bond graphs.
- Pattern completion is compared with leaving unknown bits at a fixed default.

The current Python runtime deliberately prioritizes clarity. Its high-order
factor marginalization uses Python loops and NumPy scatter operations. The hot
pairwise kernel is therefore a strong candidate for native C/C++, SIMD,
OpenMP and CUDA implementations.
"""
    REPORT_MD.write_text(report, encoding="utf-8")

    print(summary.to_string(index=False))
    print("\nOutputs:")
    for path in (DETAIL_CSV, SUMMARY_CSV, QUALITY_PNG, RUNTIME_PNG, REPORT_MD):
        print(path)


if __name__ == "__main__":
    main()
