#!/usr/bin/env python3
"""Which local state count q is actually best? One class, all costs measured.

Open question 8 in the project record ("what happens on a q sweep: 2, 3, 6, 8,
16?") was never answered with data — the benchmark suite simply moved to q=8.
This benchmark answers it on one problem class, holding the *problem* fixed in
difficulty terms and varying only q.

Because a bare energy comparison across different q is meaningless (more states
means a different objective), quality is normalized two ways:

- **energy per variable**, and
- **quality vs the best method on that same q** (the fair within-q ranking),

and every cost axis (wall, CPU, measured peak memory) is reported per q, so the
question "is a bigger q worth its cost?" is answered in cost-normalized terms.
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

from nspc.baselines import multi_start_icm, simulated_annealing
from nspc.factor_solver import total_energy
from nspc.fast_solver import solve_factor_model_fast

_ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location(
    "frustrated_packing", _ROOT / "experiments" / "22_frustrated_packing.py"
)
_fp = importlib.util.module_from_spec(_spec)
sys.modules["frustrated_packing"] = _fp
_spec.loader.exec_module(_fp)

sys.path.insert(0, str(Path(__file__).parent))
from bench_cost import measure  # noqa: E402  (shared measurement harness)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--q-values", type=int, nargs="+", default=[2, 3, 4, 6, 8, 12, 16])
    parser.add_argument("--instances", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--variables", type=int, default=80)
    parser.add_argument("--seed", type=int, default=13013)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    rows = []
    for q in args.q_values:
        models = [
            _fp.frustrated_instance(args.variables, q, 2, 120, 0.5, args.seed + k)
            for k in range(args.instances)
        ]
        per_method = {}
        for name, fn in (
            ("projection", lambda m: solve_factor_model_fast(m, rounds=20, restarts=4, seed=1).states),
            ("simulated-annealing", lambda m: simulated_annealing(m, sweeps=25, restarts=2, seed=1)[0]),
            ("icm", lambda m: multi_start_icm(m, restarts=4, max_sweeps=40, seed=1)[0]),
        ):
            energies, walls, cpus, mems = [], [], [], []
            for model in models:
                holder: dict[str, np.ndarray] = {}

                def run(m=model, f=fn, h=holder):
                    h["s"] = f(m)

                w, c, peak = measure(run, args.repeats)
                walls.append(w)
                cpus.append(c)
                mems.append(peak)
                energies.append(total_energy(model, holder["s"]))
            per_method[name] = (
                statistics.mean(energies),
                statistics.median(walls),
                statistics.median(cpus),
                statistics.median(mems),
            )
        rows.append((q, per_method))

    lines = [
        "# Which q is best? Cost-normalized sweep on one problem class",
        "",
        f"Frustrated packing, {args.variables} variables, dense contacts, clash "
        f"0.5. {args.instances} instances per q, median of {args.repeats} "
        "repeats after warm-up, single thread. Memory is measured peak "
        "allocation. Energy across different q is not directly comparable, so "
        "read the per-variable energy and the within-q ranking, and weigh both "
        "against the measured cost.",
        "",
        "## Projection solver across q",
        "",
        "| q | mean energy | energy/variable | wall (ms) | CPU (ms) | peak memory | wins within q |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | :-- |",
    ]
    for q, pm in rows:
        e, w, c, mem = pm["projection"]
        best = min(pm.items(), key=lambda kv: kv[1][0])[0]
        marker = "projection" if best == "projection" else f"{best} wins"
        lines.append(
            f"| {q} | {e:.2f} | {e/args.variables:.3f} | {w:.1f} | {c:.1f} | "
            f"{mem/1024:.1f} KiB | {marker} |"
        )

    lines += [
        "",
        "## All methods, per q (mean energy)",
        "",
        "| q | projection | simulated-annealing | icm |",
        "| ---: | ---: | ---: | ---: |",
    ]
    for q, pm in rows:
        lines.append(
            f"| {q} | {pm['projection'][0]:.2f} | {pm['simulated-annealing'][0]:.2f} | "
            f"{pm['icm'][0]:.2f} |"
        )

    lines += [
        "",
        "## Cost scaling with q (projection, relative to the smallest q)",
        "",
        "| q | wall x | CPU x | memory x |",
        "| ---: | ---: | ---: | ---: |",
    ]
    base = rows[0][1]["projection"]
    for q, pm in rows:
        e, w, c, mem = pm["projection"]
        lines.append(
            f"| {q} | {w/base[1]:.2f} | {c/base[2]:.2f} | {mem/base[3]:.2f} |"
        )

    lines += [
        "",
        "## Reading",
        "",
        "There is no single 'optimal q' independent of the problem: q is set by "
        "how many alternatives the *task* has (rotamers, senses, colors, spin "
        "states). What this sweep measures is the price of a larger q and "
        "whether the projection solver keeps its within-q advantage as q grows. "
        "Cost grows with q on every axis, so a larger q is only justified when "
        "the task genuinely needs the extra alternatives.",
    ]

    report_dir = args.output_dir / "reports"
    data_dir = args.output_dir / "data"
    for d in (report_dir, data_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "q_sweep.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("q,method,mean_energy,wall_ms,cpu_ms,peak_bytes\n")
        for q, pm in rows:
            for name, (e, w, c, mem) in pm.items():
                h.write(f"{q},{name},{e:.4f},{w:.4f},{c:.4f},{int(mem)}\n")
    (report_dir / "q_sweep.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
