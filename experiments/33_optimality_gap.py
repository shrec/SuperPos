#!/usr/bin/env python3
"""How far from optimal is everyone? DEE + exact search on real design instances.

Experiment 32 recorded the repository's first real-data win, but the comparison
was *relative*: projection reached lower energy than simulated annealing, ICM
and tuned BP. Nobody knew how far any of them was from the true optimum, so a
2.78% edge could have been the difference between 3% and 6% error — or between
0.1% and 2.9%.

This experiment establishes ground truth using the tool structural biology
actually uses for it: **dead-end elimination** (Goldstein criterion) to
provably remove candidates that cannot appear in any global optimum, followed
by exact branch-and-bound over whatever survives. Where the search completes,
the reported optimum is *proved*, and every method's optimality gap is exact.

Two things this can show, and both are worth knowing:

- if all methods are within a fraction of a percent of the proven optimum, the
  experiment-32 win is real but of little practical consequence;
- if the baselines leave a meaningful gap that projection closes, the win
  matters in absolute terms, not just relative ones.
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
from nspc.dee import exact_branch_and_bound, goldstein_dee
from nspc.factor_solver import total_energy

_EXP = Path(__file__).resolve().parents[0] / "32_protein_design.py"
_spec = importlib.util.spec_from_file_location("protein_design", _EXP)
_design = importlib.util.module_from_spec(_spec)
sys.modules["protein_design"] = _design
_spec.loader.exec_module(_design)

METHODS = {
    "projection-tuned": lambda m: projection_tuned(m, rounds=40, restarts=3, seed=1)[0],
    "simulated-annealing": lambda m: simulated_annealing(m, sweeps=90, restarts=2, seed=1)[0],
    "icm": lambda m: multi_start_icm(m, restarts=12, max_sweeps=40, seed=1)[0],
    "bp-tuned": lambda m: loopy_min_sum_tuned(m, iterations=45)[0],
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb-dir", type=Path, required=True)
    parser.add_argument("--types", type=int, default=3)
    parser.add_argument("--rotations", type=int, default=3)
    parser.add_argument("--max-positions", type=int, default=45)
    parser.add_argument("--contact-cutoff", type=float, default=9.0)
    parser.add_argument("--radius", type=float, default=3.6)
    parser.add_argument("--time-limit", type=float, default=90.0)
    parser.add_argument("--seed", type=int, default=31031)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    paths = sorted(args.pdb_dir.glob("*.pdb"))
    library = _design.harvest_library(paths)
    names = list(METHODS)
    rows = []

    for path in paths:
        try:
            model, info = _design.build_design_instance(
                path, library, args.types, args.rotations,
                args.contact_cutoff, args.radius, args.seed,
            )
        except ValueError:
            continue
        if info["positions"] > args.max_positions:
            continue  # keep instances where an exact proof is plausible

        # heuristic solutions first; the best of them bounds the exact search
        reached = {}
        for name, fn in METHODS.items():
            states = fn(model)
            reached[name] = total_energy(model, states)

        dee = goldstein_dee(model)
        best_heuristic = min(reached.values())
        states, optimum, proved = exact_branch_and_bound(
            model, dee.alive, time_limit=args.time_limit,
            upper_bound=best_heuristic + 1e-9,
        )
        rows.append((path.stem, info, dee, reached, optimum, proved))
        status = "proved" if proved else "timeout"
        print(f"{path.stem}: {info['positions']} pos, q={info['q']}, "
              f"DEE removed {dee.eliminated}/{dee.total} "
              f"(space 10^{dee.log_search_space():.1f}), {status}")

    proved_rows = [r for r in rows if r[5]]

    lines = [
        "# Optimality gaps on real design instances (DEE + exact search)",
        "",
        "Dead-end elimination (Goldstein criterion) provably removes candidates "
        "that cannot appear in any global optimum; exact branch-and-bound then "
        "searches what survives. Where the search completed, the optimum is "
        "**proved** and every gap below is exact. Instances are the "
        "experiment-32 design family, restricted to "
        f"<= {args.max_positions} positions so proofs are feasible "
        f"(q={args.types * args.rotations}).",
        "",
        "## Dead-end elimination",
        "",
        "| structure | positions | candidates | eliminated | remaining space | exact |",
        "| --- | ---: | ---: | ---: | ---: | :-- |",
    ]
    for stem, info, dee, _reached, _opt, proved in rows:
        lines.append(
            f"| `{stem}` | {info['positions']} | {dee.total} | "
            f"{dee.eliminated} ({100.0*dee.eliminated/dee.total:.0f}%) | "
            f"10^{dee.log_search_space():.1f} | "
            f"{'proved' if proved else 'timeout'} |"
        )

    if proved_rows:
        lines += [
            "",
            "## Optimality gap where the optimum is proved (% above optimum)",
            "",
            "| structure | optimum | projection | SA | icm | bp-tuned |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ]
        for stem, _info, _dee, reached, optimum, _p in proved_rows:
            def gap(name: str) -> str:
                if abs(optimum) < 1e-9:
                    return f"{reached[name] - optimum:+.2f}"
                return f"{100.0 * (reached[name] - optimum) / abs(optimum):+.2f}%"

            lines.append(
                f"| `{stem}` | {optimum:.2f} | {gap('projection-tuned')} | "
                f"{gap('simulated-annealing')} | {gap('icm')} | {gap('bp-tuned')} |"
            )

        lines += ["", "## Mean optimality gap and paired verdicts", ""]
        gaps = {
            name: np.asarray([
                (r[3][name] - r[4]) / max(abs(r[4]), 1e-9) * 100.0 for r in proved_rows
            ])
            for name in names
        }
        for name in names:
            exact_hits = sum(
                1 for r in proved_rows if r[3][name] <= r[4] + 1e-6
            )
            lines.append(
                f"- `{name}`: mean gap {gaps[name].mean():+.3f}%, "
                f"reached the proved optimum on {exact_hits}/{len(proved_rows)}"
            )
        lines += [""]
        for base in ("simulated-annealing", "icm", "bp-tuned"):
            mean, low, high = paired_interval(gaps["projection-tuned"] - gaps[base])
            tag = "projection closer" if high < 0 else (
                "baseline closer" if low > 0 else "tie")
            lines.append(
                f"- gap difference vs `{base}`: {mean:+.3f} pp "
                f"[{low:+.3f}, {high:+.3f}] -- **{tag}**"
            )

    lines += [
        "",
        "## Reading",
        "",
        "This converts every earlier relative comparison into an absolute one "
        "on the instances where a proof was obtained. If all methods sit within "
        "a fraction of a percent of the proved optimum, experiment 32's win is "
        "real but small in consequence; if the baselines leave a real gap that "
        "projection closes, the win matters absolutely. DEE also reports how "
        "much of the search space these instances actually contain once "
        "provably-bad candidates are removed, which is itself a statement about "
        "how hard the family is.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    for d in (data_dir, report_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "optimality_gap.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("structure,positions,q,dee_eliminated,dee_total,log_space,proved,"
                "optimum,method,energy\n")
        for stem, info, dee, reached, optimum, proved in rows:
            for name in names:
                h.write(
                    f"{stem},{info['positions']},{info['q']},{dee.eliminated},"
                    f"{dee.total},{dee.log_search_space():.4f},{proved},"
                    f"{optimum:.4f},{name},{reached[name]:.4f}\n"
                )
    (report_dir / "optimality_gap.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print()
    print("\n".join(lines))


if __name__ == "__main__":
    main()
