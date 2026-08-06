#!/usr/bin/env python3
"""Body geometries: does the arrangement itself change the outcome?

Every instance family in this repository so far uses one topology -- a chain
plus random long-range contacts. But the project's founding thesis is that the
body and its arrangement determine what projections exist, and experiment 27
already showed a body's internal structure changes both representation cost and
solver behaviour. Arrangement is the same question one level up.

Three geometries are built here, with bodies placed in real 3D coordinates and
contacts derived from distance rather than drawn at random:

- **helix** -- bodies on a single helical path. Neighbours along the strand plus
  contacts across turns. Bounded width by construction.
- **double helix** -- two strands wound together with rung couplings between
  paired bodies, adding a second interaction scale.
- **cone** -- stacked rings of decreasing radius, so degree varies
  systematically along the axis; the only generator here where local density
  changes *within* one instance.
- **random** -- the existing chain-plus-random-contacts family, as the control.

The controls matter more than the geometries: q, the clash probability and the
mean degree are held as close as the shapes allow, so any difference in verdict
is attributable to arrangement rather than to difficulty. Each family is
measured on separator and treewidth (experiment 37's method), the descriptors
of experiment 34, and an anytime comparison against the baselines.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import statistics
import sys
import time
from pathlib import Path

import numpy as np

from nspc.baselines import (
    loopy_min_sum_tuned,
    multi_start_icm,
    paired_interval,
    projection_tuned,
    simulated_annealing,
)
from nspc.descriptors import describe
from nspc.factor_solver import Factor, FactorModel, total_energy

_HERE = Path(__file__).resolve().parents[0]


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, _HERE / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


_sep = _load("separator_analysis", "37_separator_analysis.py")


# --------------------------------------------------------------- geometries

def helix_positions(n: int, per_turn: float = 6.0, radius: float = 3.0,
                    rise: float = 1.2) -> np.ndarray:
    k = np.arange(n)
    angle = 2.0 * np.pi * k / per_turn
    return np.stack([radius * np.cos(angle), radius * np.sin(angle), rise * k], axis=1)


def double_helix_positions(n: int, per_turn: float = 10.0, radius: float = 4.0,
                           rise: float = 1.4) -> np.ndarray:
    """Two strands wound together; body i alternates between strands."""
    half = n // 2
    k = np.arange(half)
    angle = 2.0 * np.pi * k / per_turn
    strand_a = np.stack(
        [radius * np.cos(angle), radius * np.sin(angle), rise * k], axis=1)
    strand_b = np.stack(
        [radius * np.cos(angle + np.pi), radius * np.sin(angle + np.pi), rise * k], axis=1)
    positions = np.empty((2 * half, 3), dtype=np.float64)
    positions[0::2] = strand_a
    positions[1::2] = strand_b
    return positions[:n]


def cone_positions(n: int, rings: int = 10, top_radius: float = 1.0,
                   base_radius: float = 7.0, height: float = 12.0) -> np.ndarray:
    """Stacked rings of decreasing radius: degree varies along the axis."""
    positions = []
    per_ring = max(1, n // rings)
    for r in range(rings):
        frac = r / max(rings - 1, 1)
        radius = top_radius + (base_radius - top_radius) * frac
        z = height * (1.0 - frac)
        count = per_ring if r < rings - 1 else n - per_ring * (rings - 1)
        for j in range(max(count, 0)):
            angle = 2.0 * np.pi * j / max(count, 1)
            positions.append([radius * np.cos(angle), radius * np.sin(angle), z])
    return np.asarray(positions[:n], dtype=np.float64)


def contacts_from_positions(positions: np.ndarray, cutoff: float,
                            backbone: bool = True) -> list[tuple[int, int]]:
    n = len(positions)
    edges: set[tuple[int, int]] = set()
    if backbone:
        for i in range(n - 1):
            edges.add((i, i + 1))
    distance = np.linalg.norm(positions[:, None, :] - positions[None, :, :], axis=2)
    for i in range(n):
        for j in range(i + 1, n):
            if distance[i, j] <= cutoff:
                edges.add((i, j))
    return sorted(edges)


def calibrate_cutoff(positions: np.ndarray, target_degree: float) -> float:
    """Choose the cutoff that puts mean degree closest to the target.

    Degree is the control variable: without matching it, a geometry comparison
    would only be measuring density.
    """
    n = len(positions)
    distance = np.linalg.norm(positions[:, None, :] - positions[None, :, :], axis=2)
    candidates = np.unique(np.round(distance[distance > 0], 3))
    best, best_gap = candidates[0], float("inf")
    for cutoff in candidates:
        edges = contacts_from_positions(positions, float(cutoff))
        degree = 2.0 * len(edges) / n
        gap = abs(degree - target_degree)
        if gap < best_gap:
            best, best_gap = float(cutoff), gap
        if degree > target_degree * 1.5:
            break
    return best


def build_model(edges, n: int, q: int, clash: float, seed: int) -> FactorModel:
    """Heterogeneous frustrated tables on a given topology (same recipe as the
    packing family, so only the arrangement differs)."""
    rng = np.random.default_rng(seed)
    factors = []
    for i, j in edges:
        table = (rng.random((q, q)) < clash).astype(np.float64)
        factors.append(Factor((i, j), table))
    unary = rng.standard_normal((n, q)) * 0.1
    return FactorModel(n, q, unary, factors, name="geometry")


# ------------------------------------------------------------------ harness

METHODS = {
    "projection": lambda m: projection_tuned(m, rounds=40, restarts=2, seed=1)[0],
    "simulated-annealing": lambda m: simulated_annealing(m, sweeps=60, restarts=2, seed=1)[0],
    "icm": lambda m: multi_start_icm(m, restarts=10, max_sweeps=40, seed=1)[0],
    "bp-tuned": lambda m: loopy_min_sum_tuned(m, iterations=30)[0],
}


def _median_time(run, repeats: int) -> float:
    run()
    xs = []
    for _ in range(repeats):
        t = time.perf_counter()
        run()
        xs.append(time.perf_counter() - t)
    return statistics.median(xs)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--variables", type=int, default=72)
    parser.add_argument("--q", type=int, default=8)
    parser.add_argument("--clash", type=float, default=0.5)
    parser.add_argument("--target-degree", type=float, default=6.0)
    parser.add_argument("--instances", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--seed", type=int, default=81081)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    n = args.variables
    geometries = {
        "helix": helix_positions(n),
        "double-helix": double_helix_positions(n),
        "cone": cone_positions(n),
    }

    families: dict[str, list] = {}
    topology_info: dict[str, dict] = {}

    for name, positions in geometries.items():
        cutoff = calibrate_cutoff(positions, args.target_degree)
        edges = contacts_from_positions(positions, cutoff)
        families[name] = [
            build_model(edges, n, args.q, args.clash, args.seed + k)
            for k in range(args.instances)
        ]
        probe = families[name][0]
        topology_info[name] = {
            "edges": len(edges),
            "degree": 2.0 * len(edges) / n,
            "cutoff": cutoff,
            "separator": _sep.spectral_bisection_separator(probe),
            "treewidth": _sep.min_fill_treewidth_bound(probe),
            "descriptors": describe(probe),
        }

    # control family: the existing chain-plus-random-contacts topology
    rng = np.random.default_rng(args.seed)
    target_edges = int(round(args.target_degree * n / 2))
    control_edges = {(i, i + 1) for i in range(n - 1)}
    while len(control_edges) < target_edges:
        i, j = int(rng.integers(0, n)), int(rng.integers(0, n))
        if i != j:
            control_edges.add((min(i, j), max(i, j)))
    control_edges = sorted(control_edges)
    families["random (control)"] = [
        build_model(control_edges, n, args.q, args.clash, args.seed + k)
        for k in range(args.instances)
    ]
    probe = families["random (control)"][0]
    topology_info["random (control)"] = {
        "edges": len(control_edges),
        "degree": 2.0 * len(control_edges) / n,
        "cutoff": float("nan"),
        "separator": _sep.spectral_bisection_separator(probe),
        "treewidth": _sep.min_fill_treewidth_bound(probe),
        "descriptors": describe(probe),
    }

    results: dict[str, dict[str, list[float]]] = {}
    times: dict[str, dict[str, float]] = {}
    for name, models in families.items():
        results[name] = {m: [] for m in METHODS}
        times[name] = {}
        for method, fn in METHODS.items():
            ts = []
            for model in models:
                holder: dict[str, np.ndarray] = {}

                def run(m=model, f=fn, h=holder):
                    h["s"] = f(m)

                ts.append(_median_time(run, args.repeats))
                results[name][method].append(total_energy(model, holder["s"]))
            times[name][method] = statistics.median(ts) * 1000.0

    lines = [
        "# Body geometries: helix, double helix, cone",
        "",
        f"{args.instances} instances per geometry, {n} bodies, q={args.q}, "
        f"clash probability {args.clash}, contact cutoffs calibrated to a mean "
        f"degree near {args.target_degree}. Bodies are placed in real 3D "
        "coordinates and contacts come from distance, not from random draws; "
        "the tables are the same heterogeneous frustrated recipe used by the "
        "packing family, so only the arrangement differs.",
        "",
        "## Topology",
        "",
        "| geometry | edges | mean degree | separator | treewidth | heterogeneity | frustration |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name, info in topology_info.items():
        d = info["descriptors"]
        lines.append(
            f"| {name} | {info['edges']} | {info['degree']:.1f} | "
            f"{info['separator']} | {info['treewidth']} | "
            f"{d.heterogeneity:.2f} | {d.frustration:.2f} |"
        )

    lines += [
        "",
        "## Reached energy (lower better) and wall-clock",
        "",
        "| geometry | projection | SA | icm | bp-tuned | proj ms | SA ms |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name in families:
        r = results[name]
        t = times[name]
        lines.append(
            f"| {name} | {statistics.mean(r['projection']):.2f} | "
            f"{statistics.mean(r['simulated-annealing']):.2f} | "
            f"{statistics.mean(r['icm']):.2f} | "
            f"{statistics.mean(r['bp-tuned']):.2f} | "
            f"{t['projection']:.1f} | {t['simulated-annealing']:.1f} |"
        )

    lines += ["", "## Paired verdicts (projection minus baseline)", "",
              "| geometry | vs SA | vs icm | vs bp-tuned |",
              "| --- | :-- | :-- | :-- |"]
    for name in families:
        proj = np.asarray(results[name]["projection"])
        cells = []
        for base in ("simulated-annealing", "icm", "bp-tuned"):
            mean, low, high = paired_interval(proj - np.asarray(results[name][base]))
            tag = "win" if high < 0 else ("loss" if low > 0 else "tie")
            cells.append(f"{mean:+.2f} [{low:+.2f},{high:+.2f}] {tag}")
        lines.append(f"| {name} | " + " | ".join(cells) + " |")

    lines += [
        "",
        "## Reading",
        "",
        "The separator column is the structural prediction to check first: a "
        "helix is bounded-width by construction, so exact methods should remain "
        "feasible there while the random control stays hopeless (experiment 37 "
        "measured separators of 30 on the random family). The verdict columns "
        "answer the question the item was written for -- whether arrangement "
        "alone moves the outcome at fixed q, fixed degree and fixed table "
        "statistics. If the verdicts differ across geometries, arrangement is a "
        "design variable and not merely a source of instances; if they agree, "
        "geometry is neutral and the discriminator remains heterogeneity plus "
        "frustration.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    for d in (data_dir, report_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "body_geometries.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("geometry,edges,degree,separator,treewidth,heterogeneity,frustration,"
                "method,mean_energy,median_ms\n")
        for name, info in topology_info.items():
            d = info["descriptors"]
            for method in METHODS:
                h.write(
                    f"{name},{info['edges']},{info['degree']:.3f},{info['separator']},"
                    f"{info['treewidth']},{d.heterogeneity:.4f},{d.frustration:.4f},"
                    f"{method},{statistics.mean(results[name][method]):.4f},"
                    f"{times[name][method]:.4f}\n"
                )
    (report_dir / "body_geometries.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
