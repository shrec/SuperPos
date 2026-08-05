#!/usr/bin/env python3
"""Frustration sweep + stronger BP: does the quality win survive?

Experiment 22 showed the projection solver reaching lower energy than loopy BP
and multi-start ICM at equal wall-clock on one frustration level (clash prob
0.5) against a basic damped BP. This experiment stress-tests that win two ways
at once:

1. **Frustration sweep.** Clash probability is swept over the full range, so
   we see whether the advantage holds across easy-to-hard frustration.
2. **Stronger BP.** A generously-tuned BP baseline (best energy over a damping
   grid, with the tuning cost charged into its wall-clock) is added, so the win
   cannot be an artifact of one badly-chosen BP damping.

Fair conditions: single thread, all methods at budgets calibrated to a common
wall-clock (~11-12 ms), timed as the median of repeated runs after warm-up,
paired instances, 95% CIs. Lower reached energy is better.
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

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from nspc.baselines import (
    loopy_min_sum,
    loopy_min_sum_tuned,
    multi_start_icm,
    paired_interval,
    simulated_annealing,
)
from nspc.factor_solver import total_energy
from nspc.fast_solver import solve_factor_model_fast

_EXP = Path(__file__).resolve().parents[0] / "22_frustrated_packing.py"
_spec = importlib.util.spec_from_file_location("frustrated_packing", _EXP)
_fp = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _fp
_spec.loader.exec_module(_fp)


def _median_time(run, repeats: int) -> float:
    run()
    xs = []
    for _ in range(repeats):
        t = time.perf_counter()
        run()
        xs.append(time.perf_counter() - t)
    return statistics.median(xs)


# Budgets calibrated (from experiment 22) to land near ~11-12 ms wall-clock.
METHODS = {
    "projection": lambda m: solve_factor_model_fast(m, rounds=20, restarts=4, seed=1),
    "simulated-annealing": lambda m: simulated_annealing(m, sweeps=25, restarts=2, seed=1)[0],
    "bp-default": lambda m: loopy_min_sum(m, iterations=40, damping=0.5)[0],
    "bp-tuned": lambda m: loopy_min_sum_tuned(m, iterations=12)[0],
    "icm": lambda m: multi_start_icm(m, restarts=4, max_sweeps=40, seed=1)[0],
}


def _states(name, result):
    return result.states if name == "projection" else result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instances", type=int, default=6)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--residues", type=int, default=80)
    parser.add_argument("--rotamers", type=int, default=4)
    parser.add_argument("--seed", type=int, default=6060)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    clash_probs = (0.2, 0.35, 0.5, 0.65, 0.8)
    names = list(METHODS)

    # energy[clash][method] = list per instance; time[clash][method] = median ms
    energy: dict[float, dict[str, list[float]]] = {}
    times: dict[float, dict[str, float]] = {}

    for cp in clash_probs:
        models = [
            _fp.frustrated_instance(args.residues, args.rotamers, 2, 120, cp, args.seed + k)
            for k in range(args.instances)
        ]
        energy[cp] = {n: [] for n in names}
        times[cp] = {}
        for name, fn in METHODS.items():
            ts = []
            for model in models:
                holder: dict[str, object] = {}

                def run(m=model, f=fn, h=holder):
                    h["r"] = f(m)

                ts.append(_median_time(run, args.repeats))
                states = _states(name, holder["r"])
                energy[cp][name].append(total_energy(model, states))
            times[cp][name] = statistics.median(ts) * 1000.0

    rows = []
    lines = [
        "# Frustration Sweep with a Stronger BP Baseline",
        "",
        f"{args.instances} paired instances/level, {args.residues} residues, "
        f"q={args.rotamers}. Single thread, median of {args.repeats} repeats. "
        f"`bp-tuned` = best energy over damping grid (0.1..0.9), tuning cost "
        f"charged into its wall-clock. All budgets calibrated to ~11-12 ms.",
        "",
        "## Mean reached energy by clash probability (lower better)",
        "",
        "| clash prob | projection | simulated-annealing | bp-default | bp-tuned | icm |",
        "| ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for cp in clash_probs:
        means = {n: statistics.mean(energy[cp][n]) for n in names}
        lines.append(
            f"| {cp:.2f} | {means['projection']:.2f} | {means['simulated-annealing']:.2f} | "
            f"{means['bp-default']:.2f} | {means['bp-tuned']:.2f} | {means['icm']:.2f} |"
        )
        for n in names:
            rows.append((cp, n, means[n], times[cp][n]))

    lines += [
        "",
        "## Median wall-clock by method (ms) — confirms fair matching",
        "",
        "| clash prob | projection | simulated-annealing | bp-default | bp-tuned | icm |",
        "| ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for cp in clash_probs:
        t = times[cp]
        lines.append(
            f"| {cp:.2f} | {t['projection']:.1f} | {t['simulated-annealing']:.1f} | "
            f"{t['bp-default']:.1f} | {t['bp-tuned']:.1f} | {t['icm']:.1f} |"
        )

    lines += [
        "",
        "## Paired energy differences (projection minus baseline; negative = projection better)",
        "",
        "| clash prob | vs simulated-annealing | vs bp-default | vs bp-tuned | vs icm |",
        "| ---: | ---: | ---: | ---: | ---: |",
    ]
    verdicts = {"simulated-annealing": [], "bp-default": [], "bp-tuned": [], "icm": []}
    for cp in clash_probs:
        proj = np.asarray(energy[cp]["projection"])
        cells = []
        for base in ("simulated-annealing", "bp-default", "bp-tuned", "icm"):
            diff = proj - np.asarray(energy[cp][base])
            mean, low, high = paired_interval(diff)
            tag = "win" if high < 0 else ("loss" if low > 0 else "tie")
            verdicts[base].append(tag)
            cells.append(f"{mean:+.2f} [{low:+.2f},{high:+.2f}] {tag}")
        lines.append(f"| {cp:.2f} | " + " | ".join(cells) + " |")

    def summary(base):
        wins = verdicts[base].count("win")
        return f"{wins}/{len(clash_probs)} levels projection wins vs {base}"

    lines += [
        "",
        "## Honest reading",
        "",
        f"- {summary('simulated-annealing')} (canonical frustrated-optimization baseline)",
        f"- {summary('bp-default')}",
        f"- {summary('bp-tuned')} (this is the strong, damping-tuned BP)",
        f"- {summary('icm')}",
        "",
        "A win means the 95% CI of the paired energy difference excludes zero in "
        "projection's favour at matched wall-clock. Where `bp-tuned` closes the "
        "gap, the earlier advantage was partly BP tuning, reported honestly. "
        "Promotion to a claimed SDK domain still requires real PDB packing "
        "instances against a field baseline (SCWRL / dead-end elimination).",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for d in (data_dir, report_dir, figure_dir):
        d.mkdir(parents=True, exist_ok=True)

    csv_path = data_dir / "frustration_sweep.csv"
    with csv_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("clash_prob,method,mean_energy,median_time_ms\n")
        for cp, n, e, t in rows:
            handle.write(f"{cp},{n},{e:.4f},{t:.4f}\n")
    report_path = report_dir / "frustration_sweep.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    fig, ax = plt.subplots(figsize=(7.5, 5))
    for name, marker in (("projection", "o"), ("simulated-annealing", "P"), ("bp-default", "s"), ("bp-tuned", "D"), ("icm", "^")):
        ys = [statistics.mean(energy[cp][name]) for cp in clash_probs]
        ax.plot(clash_probs, ys, marker=marker, label=name)
    ax.set_xlabel("clash probability (frustration)")
    ax.set_ylabel("mean reached energy at ~11-12 ms (lower better)")
    ax.set_title("Frustration sweep: energy at matched wall-clock")
    ax.legend()
    fig.tight_layout()
    fig.savefig(figure_dir / "frustration_sweep.png", dpi=150)
    plt.close(fig)

    print("\n".join(lines))
    print(f"\nwrote {csv_path}\nwrote {report_path}")


if __name__ == "__main__":
    main()
