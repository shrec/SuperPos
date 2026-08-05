#!/usr/bin/env python3
"""Tuned vs tuned: the fairness correction.

Earlier benchmarks in this repo gave loopy BP a damping grid (`bp-tuned`, with
its tuning cost charged into wall-clock) while the projection solver was pinned
to the conventional damping 0.4. Experiment 28 then showed 0.4 is *not* the
projection solver's best value on these instances, so that pairing was
asymmetric — the baseline was tuned and our method was not.

This benchmark removes the asymmetry: both methods get the same treatment (best
energy over a damping grid, tuning cost charged into their own wall-clock), and
simulated annealing and ICM are given proportionally larger budgets so every
method sits in one wall-clock band. One problem class, paired instances, 95%
CIs, single thread, measured costs.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import statistics
import sys
from pathlib import Path

import numpy as np

from nspc.baselines import (
    loopy_min_sum_tuned,
    multi_start_icm,
    paired_interval,
    projection_tuned,
    simulated_annealing,
)
from nspc.factor_solver import total_energy

_ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location(
    "frustrated_packing", _ROOT / "experiments" / "22_frustrated_packing.py"
)
_fp = importlib.util.module_from_spec(_spec)
sys.modules["frustrated_packing"] = _fp
_spec.loader.exec_module(_fp)

sys.path.insert(0, str(Path(__file__).parent))
from bench_cost import measure  # noqa: E402


METHODS = {
    # both tuned over a damping grid, tuning cost charged to each
    "projection-tuned": lambda m: projection_tuned(m, rounds=20, restarts=4, seed=1)[0],
    "bp-tuned": lambda m: loopy_min_sum_tuned(m, iterations=45)[0],
    # untuned methods given comparable total wall-clock
    "simulated-annealing": lambda m: simulated_annealing(m, sweeps=90, restarts=2, seed=1)[0],
    "icm": lambda m: multi_start_icm(m, restarts=16, max_sweeps=40, seed=1)[0],
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instances", type=int, default=16)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--variables", type=int, default=80)
    parser.add_argument("--q", type=int, default=8)
    parser.add_argument("--clash-prob", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=21021)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    models = [
        _fp.frustrated_instance(args.variables, args.q, 2, 120, args.clash_prob, args.seed + k)
        for k in range(args.instances)
    ]
    names = list(METHODS)
    energy = {n: [] for n in names}
    wall = {n: [] for n in names}
    cpu = {n: [] for n in names}
    mem = {n: [] for n in names}

    for name, fn in METHODS.items():
        for model in models:
            holder: dict[str, np.ndarray] = {}

            def run(m=model, f=fn, h=holder):
                h["s"] = f(m)

            w, c, peak = measure(run, args.repeats)
            wall[name].append(w)
            cpu[name].append(c)
            mem[name].append(peak)
            energy[name].append(total_energy(model, holder["s"]))

    lines = [
        "# Tuned vs tuned — the fairness correction",
        "",
        f"Frustrated packing, {args.variables} variables, q={args.q}, clash "
        f"{args.clash_prob}. {args.instances} identical instances per method, "
        f"median of {args.repeats} repeats after warm-up, single thread, "
        "measured peak memory and CPU. Both `projection-tuned` and `bp-tuned` "
        "take the best energy over a damping grid with the tuning cost charged "
        "into their own wall-clock; SA and ICM get proportionally larger "
        "budgets so all methods sit in one band.",
        "",
        "| method | mean energy | wall (ms) | CPU (ms) | peak memory |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for n in names:
        lines.append(
            f"| `{n}` | {statistics.mean(energy[n]):.2f} | "
            f"{statistics.median(wall[n]):.1f} | {statistics.median(cpu[n]):.1f} | "
            f"{statistics.median(mem[n])/1024:.1f} KiB |"
        )

    lines += [
        "",
        "## Paired differences (projection-tuned minus baseline; negative = projection better)",
        "",
    ]
    proj = np.asarray(energy["projection-tuned"])
    for n in names:
        if n == "projection-tuned":
            continue
        mean, low, high = paired_interval(proj - np.asarray(energy[n]))
        verdict = "projection better" if high < 0 else ("baseline better" if low > 0 else "tie")
        lines.append(f"- vs `{n}`: {mean:+.2f} [{low:+.2f}, {high:+.2f}] — {verdict}")

    lines += [
        "",
        "## Reading",
        "",
        "This is the symmetric comparison: whatever tuning the baseline gets, "
        "our method gets, and both pay for it in wall-clock. Any verdict here "
        "is not an artifact of one side being hand-pinned to a convention.",
    ]

    report_dir = args.output_dir / "reports"
    data_dir = args.output_dir / "data"
    for d in (report_dir, data_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "tuned_vs_tuned.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("method,mean_energy,median_wall_ms,median_cpu_ms,median_peak_bytes\n")
        for n in names:
            h.write(
                f"{n},{statistics.mean(energy[n]):.4f},{statistics.median(wall[n]):.4f},"
                f"{statistics.median(cpu[n]):.4f},{int(statistics.median(mem[n]))}\n"
            )
    (report_dir / "tuned_vs_tuned.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
