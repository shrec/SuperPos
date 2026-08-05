#!/usr/bin/env python3
"""Frustrated packing: quality (energy) at equal wall-clock.

Experiment 21 used a planted clash-free native, so every soft method reached
it and quality could not differentiate them. This experiment removes the
planted solution: contact clash tables are random, so most instances have no
conflict-free packing and methods settle into different local minima. Lower
reached energy is strictly better, and the fair question is which method
reaches lower energy at EQUAL WALL-CLOCK.

Method (fair, per sdk/benchmarks): single thread, each solver swept over a
budget grid, timed as the median of repeated runs after a warm-up; energy is
the mean reached energy over paired instances. We then compare at matched
wall-clock targets and report paired energy differences with 95% CIs.

Hypothesis under test (from experiment 03): projection's damped soft dynamics
may reach lower energy than oscillation-prone loopy BP on frustrated loopy
graphs, while multi-start ICM is a strong local-search baseline.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import statistics
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from nspc.baselines import loopy_min_sum, multi_start_icm, paired_interval
from nspc.factor_solver import Factor, FactorModel, total_energy
from nspc.fast_solver import solve_factor_model_fast


def frustrated_instance(residues, rotamers, window, long_range, clash_prob, seed):
    rng = np.random.default_rng(seed)
    contacts: set[tuple[int, int]] = set()
    for i in range(residues):
        for j in range(i + 1, min(i + window + 1, residues)):
            contacts.add((i, j))
    added = 0
    while added < long_range:
        i, j = int(rng.integers(0, residues)), int(rng.integers(0, residues))
        if i != j and (min(i, j), max(i, j)) not in contacts:
            contacts.add((min(i, j), max(i, j)))
            added += 1
    factors = []
    for i, j in sorted(contacts):
        clash = (rng.random((rotamers, rotamers)) < clash_prob).astype(np.float64)
        factors.append(Factor(variables=(i, j), energy=clash))
    unary = rng.standard_normal((residues, rotamers)) * 0.1
    model = FactorModel(
        variable_count=residues,
        local_states=rotamers,
        unary_energy=unary,
        factors=factors,
        name="frustrated-packing",
    )
    return model


def _median_time(run, repeats: int) -> float:
    run()  # warm-up, discarded
    samples = []
    for _ in range(repeats):
        t = time.perf_counter()
        run()
        samples.append(time.perf_counter() - t)
    return statistics.median(samples)


PROJ_ROUNDS = (10, 20, 40, 80, 160)
BP_ITERS = (5, 10, 20, 40, 80)
ICM_RESTARTS = (1, 2, 4, 8, 16)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instances", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--residues", type=int, default=80)
    parser.add_argument("--rotamers", type=int, default=4)
    parser.add_argument("--clash-prob", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=5050)
    parser.add_argument("--target-ms", type=float, default=15.0)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    models = [
        frustrated_instance(args.residues, args.rotamers, 2, 120, args.clash_prob, args.seed + k)
        for k in range(args.instances)
    ]

    # energy[method][budget_index] = list of per-instance energies
    curves: dict[str, list[tuple[int, float, float]]] = {}
    per_instance_energy: dict[tuple[str, int], list[float]] = {}

    def sweep(name, budgets, make_run):
        pts = []
        for b in budgets:
            energies, times = [], []
            for model in models:
                run, get_states = make_run(model, b)
                med = _median_time(run, args.repeats)
                energies.append(total_energy(model, get_states()))
                times.append(med)
                per_instance_energy[(name, b)] = per_instance_energy.get((name, b), [])
                per_instance_energy[(name, b)].append(total_energy(model, get_states()))
            pts.append((b, statistics.median(times) * 1000.0, statistics.mean(energies)))
        curves[name] = pts

    def proj_run(model, rounds):
        h = {}
        return (lambda: h.__setitem__("r", solve_factor_model_fast(model, rounds=rounds, restarts=4, seed=1))), (lambda: h["r"].states)

    def bp_run(model, iters):
        h = {}
        return (lambda: h.__setitem__("s", loopy_min_sum(model, iterations=iters)[0])), (lambda: h["s"])

    def icm_run(model, restarts):
        h = {}
        return (lambda: h.__setitem__("s", multi_start_icm(model, restarts=restarts, max_sweeps=40, seed=1)[0])), (lambda: h["s"])

    sweep("projection", PROJ_ROUNDS, proj_run)
    sweep("loopy-bp", BP_ITERS, bp_run)
    sweep("icm", ICM_RESTARTS, icm_run)

    # matched wall-clock: for each method pick the budget with median time
    # closest to target without exceeding it (fall back to smallest).
    def matched(name):
        candidates = [p for p in curves[name] if p[1] <= args.target_ms]
        chosen = max(candidates, key=lambda p: p[1]) if candidates else min(curves[name], key=lambda p: p[1])
        return chosen  # (budget, time_ms, mean_energy)

    m_proj = matched("projection")
    m_bp = matched("loopy-bp")
    m_icm = matched("icm")

    lines = [
        "# Frustrated Packing: energy at equal wall-clock",
        "",
        f"{args.instances} paired instances, {args.residues} residues, "
        f"q={args.rotamers}, clash probability {args.clash_prob}. No planted "
        f"clash-free native (genuine frustration). Single thread, median of "
        f"{args.repeats} repeats after warm-up. Lower reached energy is better.",
        "",
        "## Energy vs wall-clock (budget sweep)",
        "",
        "| method | budget | median time | mean energy |",
        "| --- | ---: | ---: | ---: |",
    ]
    for name, budgets in (("projection", PROJ_ROUNDS), ("loopy-bp", BP_ITERS), ("icm", ICM_RESTARTS)):
        for (b, t_ms, en) in curves[name]:
            lines.append(f"| `{name}` | {b} | {t_ms:.2f} ms | {en:.2f} |")

    lines += [
        "",
        f"## Matched wall-clock (target <= {args.target_ms:.0f} ms) — the fair comparison",
        "",
        "| method | budget | time | mean energy |",
        "| --- | ---: | ---: | ---: |",
        f"| projection | {m_proj[0]} | {m_proj[1]:.2f} ms | {m_proj[2]:.2f} |",
        f"| loopy-bp | {m_bp[0]} | {m_bp[1]:.2f} ms | {m_bp[2]:.2f} |",
        f"| icm | {m_icm[0]} | {m_icm[1]:.2f} ms | {m_icm[2]:.2f} |",
        "",
        "## Paired energy differences at matched budget (projection minus baseline; negative = projection lower/better)",
        "",
    ]
    proj_e = np.asarray(per_instance_energy[("projection", m_proj[0])])
    for base, mb in (("loopy-bp", m_bp), ("icm", m_icm)):
        base_e = np.asarray(per_instance_energy[(base, mb[0])])
        mean, low, high = paired_interval(proj_e - base_e)
        verdict = "projection better" if high < 0 else ("baseline better" if low > 0 else "unresolved")
        lines.append(
            f"- vs `{base}` (at {mb[1]:.1f} ms): {mean:+.2f} "
            f"(95% CI [{low:+.2f}, {high:+.2f}]) — {verdict}"
        )
    lines += [
        "",
        "## Scope",
        "",
        "Energy is the domain-faithful quality metric under genuine frustration; "
        "there is no known global optimum, so methods are compared by reached "
        "energy at matched wall-clock, paired, with 95% CIs. A promotion of "
        "packing to a claimed SDK domain still requires real PDB instances and a "
        "field baseline (SCWRL / dead-end elimination); this measures the "
        "quality-vs-time frontier on frustrated synthetic instances only.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for d in (data_dir, report_dir, figure_dir):
        d.mkdir(parents=True, exist_ok=True)

    csv_path = data_dir / "frustrated_packing.csv"
    with csv_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("method,budget,median_time_ms,mean_energy\n")
        for name in ("projection", "loopy-bp", "icm"):
            for (b, t_ms, en) in curves[name]:
                handle.write(f"{name},{b},{t_ms:.4f},{en:.4f}\n")
    report_path = report_dir / "frustrated_packing.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    fig, ax = plt.subplots(figsize=(7.5, 5))
    for name, marker in (("projection", "o"), ("loopy-bp", "s"), ("icm", "^")):
        ts = [p[1] for p in curves[name]]
        es = [p[2] for p in curves[name]]
        ax.plot(ts, es, marker=marker, label=name)
    ax.set_xlabel("median wall-clock (ms)")
    ax.set_ylabel("mean reached energy (lower better)")
    ax.set_title("Frustrated packing: energy vs wall-clock")
    ax.legend()
    fig.tight_layout()
    fig.savefig(figure_dir / "frustrated_packing.png", dpi=150)
    plt.close(fig)

    print("\n".join(lines))
    print(f"\nwrote {csv_path}\nwrote {report_path}")


if __name__ == "__main__":
    main()
