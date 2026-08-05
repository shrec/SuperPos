#!/usr/bin/env python3
"""What do wave functions add? Amplitude (QAOA) vs real-valued projection.

Both solvers are given the same optimized hot path and are compared at matched
wall-clock on frustrated packing across a clash-probability sweep. The only
difference is the dynamics:

- projection: real probability vectors, softmax + damping, energy descent
  (dissipative — it relaxes to a minimum);
- amplitude: complex amplitude vectors evolved by an alternating cost-phase
  unitary and a shift-mixer unitary (product-state QAOA), where amplitudes of
  different alternatives add and can cancel (interference). It is made to
  settle by an adiabatic-style angle schedule + renormalization + best-so-far
  measurement, since a purely unitary process would not converge.

Question answered: does single-site interference beat real-valued relaxation
here, and is it worth its cost? `bp-tuned` is included as an external
reference. Lower reached energy is better; paired 95% CIs, single thread.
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

from nspc.baselines import loopy_min_sum_tuned, paired_interval
from nspc.factor_solver import total_energy
from nspc.fast_amplitude_solver import solve_amplitude_model_fast
from nspc.fast_solver import solve_factor_model_fast

_FP = Path(__file__).resolve().parents[0] / "22_frustrated_packing.py"
_spec = importlib.util.spec_from_file_location("frustrated_packing", _FP)
_fp = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _fp
_spec.loader.exec_module(_fp)


def _median_time(run, repeats):
    run()
    xs = []
    for _ in range(repeats):
        t = time.perf_counter()
        run()
        xs.append(time.perf_counter() - t)
    return statistics.median(xs)


# Budgets calibrated to ~11-13 ms (amplitude is given equal-or-more time).
METHODS = {
    "projection": lambda m: solve_factor_model_fast(m, rounds=20, restarts=4, seed=1).states,
    "amplitude": lambda m: solve_amplitude_model_fast(m, rounds=40, restarts=2, seed=1).states,
    "bp-tuned": lambda m: loopy_min_sum_tuned(m, iterations=12)[0],
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instances", type=int, default=24)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--residues", type=int, default=80)
    parser.add_argument("--rotamers", type=int, default=4)
    parser.add_argument("--seed", type=int, default=7070)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    clash_probs = (0.2, 0.35, 0.5, 0.65, 0.8)
    names = list(METHODS)
    energy = {cp: {n: [] for n in names} for cp in clash_probs}
    times = {cp: {} for cp in clash_probs}

    for cp in clash_probs:
        models = [
            _fp.frustrated_instance(args.residues, args.rotamers, 2, 120, cp, args.seed + k)
            for k in range(args.instances)
        ]
        for name, fn in METHODS.items():
            ts = []
            for model in models:
                holder = {}

                def run(m=model, f=fn, h=holder):
                    h["s"] = f(m)

                ts.append(_median_time(run, args.repeats))
                energy[cp][name].append(total_energy(model, holder["s"]))
            times[cp][name] = statistics.median(ts) * 1000.0

    lines = [
        "# Wave functions vs real-valued relaxation (frustrated packing)",
        "",
        f"{args.instances} paired instances/level, {args.residues} residues, "
        f"q={args.rotamers}. Both solvers share the optimized hot path; matched "
        f"~11-13 ms, single thread, median of {args.repeats} repeats. Lower "
        "energy is better.",
        "",
        "## Mean reached energy by clash probability",
        "",
        "| clash prob | projection | amplitude | bp-tuned |",
        "| ---: | ---: | ---: | ---: |",
    ]
    for cp in clash_probs:
        m = {n: statistics.mean(energy[cp][n]) for n in names}
        lines.append(f"| {cp:.2f} | {m['projection']:.2f} | {m['amplitude']:.2f} | {m['bp-tuned']:.2f} |")

    lines += [
        "",
        "## Median wall-clock (ms)",
        "",
        "| clash prob | projection | amplitude | bp-tuned |",
        "| ---: | ---: | ---: | ---: |",
    ]
    for cp in clash_probs:
        t = times[cp]
        lines.append(f"| {cp:.2f} | {t['projection']:.1f} | {t['amplitude']:.1f} | {t['bp-tuned']:.1f} |")

    lines += [
        "",
        "## Paired differences (amplitude minus projection; negative = amplitude better)",
        "",
        "| clash prob | amplitude - projection | verdict |",
        "| ---: | ---: | :-- |",
    ]
    amp_verdicts = []
    for cp in clash_probs:
        diff = np.asarray(energy[cp]["amplitude"]) - np.asarray(energy[cp]["projection"])
        mean, low, high = paired_interval(diff)
        v = "amplitude better" if high < 0 else ("projection better" if low > 0 else "tie")
        amp_verdicts.append(v)
        lines.append(f"| {cp:.2f} | {mean:+.2f} [{low:+.2f}, {high:+.2f}] | {v} |")

    amp_wins = amp_verdicts.count("amplitude better")
    proj_wins = amp_verdicts.count("projection better")
    lines += [
        "",
        "## Honest reading",
        "",
        f"Across {len(clash_probs)} frustration levels at matched wall-clock: "
        f"amplitude better {amp_wins}, projection better {proj_wins}, "
        f"tie {len(clash_probs) - amp_wins - proj_wins}.",
        "",
        "Interpretation: the product-state amplitude (QAOA) solver adds "
        "single-site interference — amplitudes of a variable's alternatives can "
        "cancel — but no entanglement between variables (product ansatz keeps it "
        "O(N q) and classically efficient). Whether that interference helps here "
        "is decided by the paired result above, not by the label 'quantum-"
        "inspired'. Going beyond a product state (a joint amplitude tensor) would "
        "add genuine entanglement but cost exponentially on a classical machine "
        "for unstructured problems (the experiment 10-11 wall), so it is out of "
        "scope for a classical solver.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for d in (data_dir, report_dir, figure_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "amplitude_vs_projection_frustrated.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("clash_prob,method,mean_energy,median_time_ms\n")
        for cp in clash_probs:
            for n in names:
                h.write(f"{cp},{n},{statistics.mean(energy[cp][n]):.4f},{times[cp][n]:.4f}\n")
    (report_dir / "amplitude_vs_projection_frustrated.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    fig, ax = plt.subplots(figsize=(7.5, 5))
    for name, marker in (("projection", "o"), ("amplitude", "*"), ("bp-tuned", "D")):
        ys = [statistics.mean(energy[cp][name]) for cp in clash_probs]
        ax.plot(clash_probs, ys, marker=marker, label=name)
    ax.set_xlabel("clash probability (frustration)")
    ax.set_ylabel("mean reached energy at ~12 ms (lower better)")
    ax.set_title("Wave-function vs real-valued relaxation")
    ax.legend()
    fig.tight_layout()
    fig.savefig(figure_dir / "amplitude_vs_projection_frustrated.png", dpi=150)
    plt.close(fig)

    print("\n".join(lines))


if __name__ == "__main__":
    main()
