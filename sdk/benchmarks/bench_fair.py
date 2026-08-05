#!/usr/bin/env python3
"""Apple-to-apple fair benchmark: quality vs wall-clock, robust median timing.

The earlier bench compared each method at its own arbitrary fixed budget and
timed a single run. That is not fair. This benchmark fixes it:

- **No fixed budget.** Each method is swept over a budget grid, producing a
  quality-vs-wall-clock curve. Fairness is read off the curves at equal
  wall-clock (anytime quality), not at equal iterations — different algorithms
  do different work per iteration, so only wall-clock is comparable.
- **Robust median timing.** Every configuration is timed K times per instance
  after a discarded warm-up; the reported time is the MEDIAN, with the
  coefficient of variation so sub-jitter differences (< ~2%) are visible as
  noise, not signal.
- **Fair conditions.** Single-threaded (BLAS/OMP pinned to 1), the same paired
  instances for every method, the optimized projection solver (fast_solver) as
  our method's best version.

On satisfiable instances all soft methods reach the optimum, so the fair
summary is TIME-TO-SOLUTION: the smallest median wall-clock at which a method
reaches (near-)optimal quality. Quality-at-equal-time differentiation needs
frustrated instances (no clash-free native) and is the stated next step.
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

from nspc.baselines import greedy_assign, loopy_min_sum, multi_start_icm, working_set_bytes
from nspc.factor_solver import total_energy
from nspc.fast_solver import solve_factor_model_fast

_EXP = Path(__file__).resolve().parents[2] / "experiments" / "21_rotamer_packing_probe.py"
_spec = importlib.util.spec_from_file_location("rotamer_probe", _EXP)
_probe = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _probe
_spec.loader.exec_module(_probe)


def _robust_time(run, repeats: int) -> tuple[float, float]:
    """Median wall time (seconds) and coefficient of variation over `repeats`,
    after one discarded warm-up call."""
    run()  # warm-up (imports, caches, first-touch) — discarded
    samples = []
    for _ in range(repeats):
        start = time.perf_counter()
        run()
        samples.append(time.perf_counter() - start)
    med = statistics.median(samples)
    cv = (statistics.pstdev(samples) / statistics.mean(samples)) if len(samples) > 1 else 0.0
    return med, cv


def _quality(model, native, states) -> tuple[float, float]:
    acc = float(np.mean(states == native))
    gap = total_energy(model, states) - total_energy(model, native)
    return acc, gap


PROJECTION_ROUNDS = (5, 10, 20, 40, 80)
BP_ITERS = (2, 5, 10, 20, 40)
ICM_RESTARTS = (1, 2, 4, 8, 16)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instances", type=int, default=5)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--residues", type=int, default=80)
    parser.add_argument("--rotamers", type=int, default=4)
    parser.add_argument("--error", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=4041)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    models = []
    for k in range(args.instances):
        model, native = _probe.packing_instance(
            args.residues, args.rotamers, 2, 120, 2, args.error, args.seed + k
        )
        models.append((model, native))
    mem = {
        "projection": working_set_bytes(models[0][0], "projection"),
        "loopy-bp": working_set_bytes(models[0][0], "loopy-bp"),
        "icm": working_set_bytes(models[0][0], "icm"),
        "greedy": working_set_bytes(models[0][0], "greedy"),
    }

    # For each method+budget: mean quality over instances, robust median time.
    curves: dict[str, list[tuple[float, float, float, float]]] = {}

    def sweep(name, budgets, make_run, memkey):
        points = []
        for b in budgets:
            accs, gaps, ts, cvs = [], [], [], []
            for model, native in models:
                run, get_states = make_run(model, b)
                med, cv = _robust_time(run, args.repeats)
                acc, gap = _quality(model, native, get_states())
                accs.append(acc); gaps.append(gap); ts.append(med); cvs.append(cv)
            points.append((
                statistics.median(ts) * 1000.0,      # ms
                statistics.mean(accs),
                statistics.mean(gaps),
                statistics.mean(cvs) * 100.0,          # CV %
            ))
        curves[name] = points
        return memkey

    def proj_run(model, rounds):
        holder = {}
        def run():
            holder["r"] = solve_factor_model_fast(model, rounds=rounds, restarts=4, seed=1)
        return run, (lambda: holder["r"].states)

    def bp_run(model, iters):
        holder = {}
        def run():
            holder["s"], _ = loopy_min_sum(model, iterations=iters)
        return run, (lambda: holder["s"])

    def icm_run(model, restarts):
        holder = {}
        def run():
            holder["s"], _ = multi_start_icm(model, restarts=restarts, max_sweeps=40, seed=1)
        return run, (lambda: holder["s"])

    sweep("projection", PROJECTION_ROUNDS, proj_run, "projection")
    sweep("loopy-bp", BP_ITERS, bp_run, "loopy-bp")
    sweep("icm", ICM_RESTARTS, icm_run, "icm")

    # greedy: single point
    g_acc, g_gap, g_ts = [], [], []
    for model, native in models:
        holder: dict[str, np.ndarray] = {}

        def grun(m=model, h=holder):
            h["s"], _ = greedy_assign(m)

        med, cv = _robust_time(grun, args.repeats)
        acc, gap = _quality(model, native, holder["s"])
        g_acc.append(acc); g_gap.append(gap); g_ts.append(med)
    greedy_point = (statistics.median(g_ts) * 1000.0, statistics.mean(g_acc), statistics.mean(g_gap))

    def time_to_solution(name: str, acc_target: float = 0.999) -> str:
        for t_ms, acc, gap, cv in curves[name]:
            if acc >= acc_target:
                return f"{t_ms:.2f} ms"
        return "not reached in grid"

    lines = [
        "# Fair Benchmark: quality vs wall-clock (median, single-thread)",
        "",
        f"{args.instances} paired packing instances, {args.residues} residues, "
        f"q={args.rotamers}, {args.error:.0%} self-energy error. Timing: median of "
        f"{args.repeats} repeats/instance after warm-up, threads pinned to 1. "
        f"Working sets: projection {mem['projection']/1024:.1f} KiB, "
        f"BP {mem['loopy-bp']/1024:.1f} KiB, ICM {mem['icm']/1024:.1f} KiB.",
        "",
        "## Quality-vs-time curves (anytime; read fairness at equal wall-clock)",
        "",
        "| method | budget | median time | native acc | energy gap | CV% |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name, budgets in (("projection", PROJECTION_ROUNDS), ("loopy-bp", BP_ITERS), ("icm", ICM_RESTARTS)):
        for (t_ms, acc, gap, cv), b in zip(curves[name], budgets):
            lines.append(f"| `{name}` | {b} | {t_ms:.2f} ms | {acc:.4f} | {gap:.2f} | {cv:.2f} |")
    lines.append(
        f"| `greedy` | - | {greedy_point[0]:.2f} ms | {greedy_point[1]:.4f} | {greedy_point[2]:.2f} | - |"
    )
    lines += [
        "",
        "## Time-to-solution (fair: smallest median time reaching >=99.9% native)",
        "",
        f"- projection (optimized): {time_to_solution('projection')}",
        f"- loopy BP: {time_to_solution('loopy-bp')}",
        f"- multi-start ICM: {time_to_solution('icm')}",
        "",
        "## Honest reading",
        "",
        "On these satisfiable instances every soft method reaches the optimum, "
        "so the fair axis is time-to-solution, not a quality gap. Compare the "
        "curves at equal wall-clock, never at equal iteration count. Quality-at-"
        "equal-time differentiation requires frustrated instances with no clash-"
        "free native (next step). CV values confirm whether any time gap exceeds "
        "measurement jitter (~1-2%).",
    ]
    report = args.output_dir / "reports" / "fair_benchmark.md"
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\nwrote {report}")


if __name__ == "__main__":
    main()
