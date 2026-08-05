#!/usr/bin/env python3
"""Linguistic-slice disambiguation: projection relaxation vs BP/ICM/greedy.

Bridge experiment toward BitNN v2 (GeoAI): ambiguous roots are q-state
variables, typed agreement/valency constraints are pairwise factors, and the
task is to recover the planted globally consistent sense assignment from
noisy local evidence. Instances here are synthetic planted slices shaped
like that problem — the real BitNN typed-graph slice can be dropped into the
same harness later; no GeoAI data is used or required.

Methods, all on identical paired instances:

- projection: nspc.factor_solver soft synchronous relaxation;
- loopy-bp: damped min-sum belief propagation (vectorized);
- icm: multi-start iterated conditional modes;
- greedy-nav: one-pass deterministic navigation ordered by evidence
  confidence (the "route by strongest local signal" baseline).

Reported per method: per-node accuracy, exact-solution rate, wall time and
analytic working-set bytes (three-verdict discipline: feasibility, density,
latency — see sdk/benchmarks/README.md).
"""
from __future__ import annotations

import argparse
import math
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from nspc.factor_solver import Factor, FactorModel, solve_factor_model, total_energy


def paired_interval(differences: np.ndarray) -> tuple[float, float, float]:
    values = np.asarray(differences, dtype=float)
    mean = float(values.mean())
    if len(values) < 2:
        return mean, float("nan"), float("nan")
    error = float(values.std(ddof=1) / math.sqrt(len(values)))
    return mean, mean - 1.96 * error, mean + 1.96 * error


def linguistic_slice(
    nodes: int,
    senses: int,
    extra_edge_fraction: float,
    decoys_per_edge: int,
    evidence_error: float,
    seed: int,
) -> tuple[FactorModel, np.ndarray, list[tuple[int, int]]]:
    """Planted sense-disambiguation slice.

    A random spanning tree plus extra cycle edges carries agreement factors:
    the planted sense pair costs 0, ``decoys_per_edge`` random other pairs
    also cost 0 (grammatical but globally wrong alternatives), everything
    else costs 1. Unary evidence points at the true sense except with
    probability ``evidence_error``, where it points at a wrong one.
    """
    rng = np.random.default_rng(seed)
    truth = rng.integers(0, senses, size=nodes)

    edges: set[tuple[int, int]] = set()
    order = rng.permutation(nodes)
    for position in range(1, nodes):
        parent = int(order[rng.integers(0, position)])
        child = int(order[position])
        edges.add((min(parent, child), max(parent, child)))
    extra = int(extra_edge_fraction * nodes)
    while extra > 0:
        i, j = int(rng.integers(0, nodes)), int(rng.integers(0, nodes))
        if i != j and (min(i, j), max(i, j)) not in edges:
            edges.add((min(i, j), max(i, j)))
            extra -= 1
    edge_list = sorted(edges)

    factors = []
    for i, j in edge_list:
        energy = np.ones((senses, senses), dtype=np.float64)
        energy[truth[i], truth[j]] = 0.0
        for _ in range(decoys_per_edge):
            a, b = int(rng.integers(0, senses)), int(rng.integers(0, senses))
            energy[a, b] = 0.0
        factors.append(Factor(variables=(i, j), energy=energy))

    unary = np.zeros((nodes, senses), dtype=np.float64)
    for node in range(nodes):
        if rng.random() < evidence_error:
            wrong = (int(truth[node]) + 1 + int(rng.integers(0, senses - 1))) % senses
            unary[node, wrong] = -0.5
        else:
            unary[node, truth[node]] = -0.5

    model = FactorModel(
        variable_count=nodes,
        local_states=senses,
        unary_energy=unary,
        factors=factors,
        name="linguistic-slice",
    )
    return model, truth, edge_list


def loopy_min_sum(
    model: FactorModel,
    edge_list: list[tuple[int, int]],
    *,
    iterations: int,
    damping: float = 0.5,
) -> tuple[np.ndarray, float]:
    """Damped min-sum loopy BP, fully vectorized over directed edges."""
    start = time.perf_counter()
    q = model.local_states
    directed_src: list[int] = []
    directed_dst: list[int] = []
    directed_energy: list[np.ndarray] = []
    reverse_index: list[int] = []
    for index, (i, j) in enumerate(edge_list):
        table = model.pairwise_energy[index]
        directed_src.append(i)
        directed_dst.append(j)
        directed_energy.append(table)
        directed_src.append(j)
        directed_dst.append(i)
        directed_energy.append(table.T)
        reverse_index.extend([2 * index + 1, 2 * index])
    src = np.asarray(directed_src)
    dst = np.asarray(directed_dst)
    reverse = np.asarray(reverse_index)
    energy = np.stack(directed_energy, axis=0)
    messages = np.zeros((len(src), q), dtype=np.float64)

    for _ in range(iterations):
        incoming = np.zeros((model.variable_count, q), dtype=np.float64)
        np.add.at(incoming, dst, messages)
        exclusive = model.unary_energy[src] + incoming[src] - messages[reverse]
        proposed = np.min(energy + exclusive[:, :, None], axis=1)
        proposed -= proposed.min(axis=1, keepdims=True)
        messages = (1.0 - damping) * messages + damping * proposed

    beliefs = model.unary_energy.copy()
    np.add.at(beliefs, dst, messages)
    states = np.argmin(beliefs, axis=1)
    return states, time.perf_counter() - start


def multi_start_icm(
    model: FactorModel,
    *,
    restarts: int,
    max_sweeps: int,
    seed: int,
) -> tuple[np.ndarray, float]:
    start = time.perf_counter()
    rng = np.random.default_rng(seed)
    best_states: np.ndarray | None = None
    best_energy = math.inf
    neighbors: list[list[tuple[int, np.ndarray]]] = [[] for _ in range(model.variable_count)]
    for index in range(len(model.pairwise_left)):
        i = int(model.pairwise_left[index])
        j = int(model.pairwise_right[index])
        table = model.pairwise_energy[index]
        neighbors[i].append((j, table))
        neighbors[j].append((i, table.T))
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


def greedy_navigation(
    model: FactorModel,
) -> tuple[np.ndarray, float]:
    """One-pass deterministic navigation by strongest local evidence."""
    start = time.perf_counter()
    confidence = np.sort(model.unary_energy, axis=1)
    gap = confidence[:, 1] - confidence[:, 0]
    order = np.argsort(-gap)
    neighbors: list[list[tuple[int, np.ndarray]]] = [[] for _ in range(model.variable_count)]
    for index in range(len(model.pairwise_left)):
        i = int(model.pairwise_left[index])
        j = int(model.pairwise_right[index])
        table = model.pairwise_energy[index]
        neighbors[i].append((j, table))
        neighbors[j].append((i, table.T))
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


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=12)
    parser.add_argument("--nodes", type=int, default=96)
    parser.add_argument("--senses", type=int, default=4)
    parser.add_argument("--decoys", type=int, default=2)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    noise_levels = (0.3, 0.5)
    methods = ("projection", "loopy-bp", "icm", "greedy-nav")

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for directory in (data_dir, report_dir, figure_dir):
        directory.mkdir(parents=True, exist_ok=True)

    rows: list[list[object]] = []
    accuracy: dict[tuple[str, float], list[float]] = {
        (method, noise): [] for method in methods for noise in noise_levels
    }
    seconds: dict[str, list[float]] = {method: [] for method in methods}
    memory: dict[str, int] = {}

    for noise in noise_levels:
        for trial in range(args.trials):
            seed = args.seed + 1000 * int(noise * 10) + trial
            model, truth, edge_list = linguistic_slice(
                args.nodes, args.senses, 0.3, args.decoys, noise, seed
            )

            outputs: dict[str, tuple[np.ndarray, float]] = {}
            projection = solve_factor_model(
                model, rounds=220, restarts=4, seed=seed
            )
            outputs["projection"] = (projection.states, projection.seconds)
            outputs["loopy-bp"] = loopy_min_sum(model, edge_list, iterations=120)
            outputs["icm"] = multi_start_icm(
                model, restarts=24, max_sweeps=40, seed=seed
            )
            outputs["greedy-nav"] = greedy_navigation(model)

            for method in methods:
                states, wall = outputs[method]
                node_accuracy = float(np.mean(states == truth))
                accuracy[(method, noise)].append(node_accuracy)
                seconds[method].append(wall)
                memory[method] = working_set_bytes(model, method)
                rows.append(
                    [
                        method,
                        noise,
                        trial,
                        seed,
                        args.nodes,
                        args.senses,
                        len(edge_list),
                        node_accuracy,
                        int(np.array_equal(states, truth)),
                        total_energy(model, states),
                        wall,
                        working_set_bytes(model, method),
                    ]
                )

    csv_path = data_dir / "linguistic_slice_disambiguation.csv"
    header = (
        "method,evidence_error,trial,seed,nodes,senses,edges,"
        "node_accuracy,exact_solution,energy,seconds,working_set_bytes"
    )
    with csv_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(header + "\n")
        for row in rows:
            handle.write(",".join(str(value) for value in row) + "\n")
    print(f"wrote {csv_path}")

    lines = [
        "# Linguistic-Slice Disambiguation (bridge experiment toward BitNN v2)",
        "",
        f"Trials per noise level: `{args.trials}`. Nodes: `{args.nodes}`, "
        f"senses: `{args.senses}`, decoys per edge: `{args.decoys}`. "
        f"Base seed: `{args.seed}`.",
        "",
        "Planted synthetic slices shaped like typed-graph sense disambiguation: "
        "agreement factors admit decoy-compatible pairs, unary evidence is "
        "noisy. Not GeoAI data; the harness accepts a real slice unchanged.",
        "",
        "## Mean per-node accuracy",
        "",
        "| method | " + " | ".join(f"error {noise:.0%}" for noise in noise_levels)
        + " | median seconds | working set |",
        "| --- | " + " | ".join("---:" for _ in noise_levels) + " | ---: | ---: |",
    ]
    for method in methods:
        cells = " | ".join(
            f"{float(np.mean(accuracy[(method, noise)])):.4f}" for noise in noise_levels
        )
        lines.append(
            f"| `{method}` | {cells} | "
            f"{float(np.median(seconds[method])) * 1000:.2f} ms | "
            f"{memory[method] / 1024:.1f} KiB |"
        )
    lines += ["", "## Paired differences (projection minus baseline)", ""]
    for noise in noise_levels:
        for baseline in ("loopy-bp", "icm", "greedy-nav"):
            differences = np.asarray(accuracy[("projection", noise)]) - np.asarray(
                accuracy[(baseline, noise)]
            )
            mean, low, high = paired_interval(differences)
            lines.append(
                f"- error {noise:.0%}, vs `{baseline}`: "
                f"{mean:+.4f} (95% CI [{low:+.4f}, {high:+.4f}])"
            )
    lines += [
        "",
        "## Scope",
        "",
        "Structural budgets were fixed per method and wall time is recorded "
        "per trial, so quality is never quoted without its cost. Working-set "
        "sizes are analytic solver-state bytes; BP carries two directed "
        "messages per edge, projection carries one belief row per node.",
    ]
    report_path = report_dir / "linguistic_slice_disambiguation.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {report_path}")

    figure_path = figure_dir / "linguistic_slice_disambiguation.png"
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    positions = np.arange(len(methods))
    width = 0.35
    for offset, noise in enumerate(noise_levels):
        values = [float(np.mean(accuracy[(method, noise)])) for method in methods]
        axes[0].bar(
            positions + (offset - 0.5) * width,
            values,
            width,
            label=f"evidence error {noise:.0%}",
        )
    axes[0].set_xticks(positions)
    axes[0].set_xticklabels(methods, rotation=15, fontsize=8)
    axes[0].set_ylabel("mean per-node accuracy")
    axes[0].set_title("Disambiguation accuracy")
    axes[0].legend(fontsize=8)
    axes[1].bar(
        positions,
        [memory[method] / 1024 for method in methods],
        color="#4878a8",
    )
    axes[1].set_xticks(positions)
    axes[1].set_xticklabels(methods, rotation=15, fontsize=8)
    axes[1].set_ylabel("working set (KiB)")
    axes[1].set_title("Solver working set")
    fig.tight_layout()
    fig.savefig(figure_path, dpi=150)
    plt.close(fig)
    print(f"wrote {figure_path}")


if __name__ == "__main__":
    main()
