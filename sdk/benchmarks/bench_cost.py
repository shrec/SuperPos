#!/usr/bin/env python3
"""One problem class, all costs MEASURED: quality, wall time, CPU time, memory.

Earlier benchmarks in this repo mixed problem classes and reported *analytic*
working-set estimates rather than measured memory, and never measured CPU cost
at all. This benchmark fixes all three:

- **One problem class.** Every method solves the identical instances of a
  single class (frustrated packing by default; `--problem spinglass` runs the
  Edwards-Anderson class instead — but never both in one comparison).
- **Measured, not estimated.** Peak memory is measured with `tracemalloc`
  (which numpy registers its array allocations with), CPU time with
  `time.process_time`, wall time as the median of repeated runs after warm-up.
- **Cost-normalized verdicts.** Quality is reported per millisecond, per CPU
  millisecond and per megabyte, so "slightly worse but far cheaper" is visible
  as the win it can be.

Quality = reached energy (lower better). Paired 95% CIs over identical
instances. Single thread.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import gc
import importlib.util
import statistics
import sys
import time
import tracemalloc
from pathlib import Path

import numpy as np

from nspc.baselines import (
    loopy_min_sum_tuned,
    multi_start_icm,
    paired_interval,
    simulated_annealing,
)
from nspc.factor_solver import total_energy
from nspc.fast_solver import solve_factor_model_fast

_ROOT = Path(__file__).resolve().parents[2]


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, _ROOT / "experiments" / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


_fp = _load("frustrated_packing", "22_frustrated_packing.py")
_sg = _load("spin_glass", "26_spin_glass_ground_state.py")


def measure(run, repeats: int) -> tuple[float, float, int]:
    """Return (median wall ms, median CPU ms, peak memory bytes) for `run`.

    Memory is measured in a separate traced call so tracing overhead never
    contaminates the timing samples.
    """
    run()  # warm-up: imports, caches, first-touch — discarded

    wall = []
    for _ in range(repeats):
        gc.collect()
        w0 = time.perf_counter()
        run()
        wall.append(time.perf_counter() - w0)

    # process_time has ~15.6 ms granularity on Windows, so a single solve is
    # below its resolution. Accumulate solves until the CPU delta is far above
    # the tick, then divide — otherwise every method reports the same tick.
    gc.collect()
    cpu_total, iterations = 0.0, 0
    c0 = time.process_time()
    while cpu_total < 0.25:
        run()
        iterations += 1
        cpu_total = time.process_time() - c0
    cpu = [cpu_total / iterations]

    gc.collect()
    tracemalloc.start()
    baseline = tracemalloc.get_traced_memory()[0]
    run()
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()

    return statistics.median(wall) * 1000.0, statistics.median(cpu) * 1000.0, peak - baseline


METHOD_BUDGETS = {
    "projection": lambda m: solve_factor_model_fast(m, rounds=20, restarts=4, seed=1).states,
    "simulated-annealing": lambda m: simulated_annealing(m, sweeps=25, restarts=2, seed=1)[0],
    "bp-tuned": lambda m: loopy_min_sum_tuned(m, iterations=12)[0],
    "icm": lambda m: multi_start_icm(m, restarts=4, max_sweeps=40, seed=1)[0],
}


def build_instances(problem: str, count: int, seed: int, size: int):
    if problem == "packing":
        return [
            _fp.frustrated_instance(size, 4, 2, 120, 0.5, seed + k) for k in range(count)
        ], f"frustrated packing, {size} variables, q=4, dense contacts, clash 0.5"
    if problem == "spinglass":
        side = int(round(size ** 0.5))
        return [
            _sg.edwards_anderson_2d(side, seed + k) for k in range(count)
        ], f"Edwards-Anderson 2D spin glass, {side}x{side}={side*side} spins, q=2, +-J"
    raise ValueError(f"unknown problem class {problem!r}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--problem", choices=("packing", "spinglass"), default="packing")
    parser.add_argument("--instances", type=int, default=12)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--size", type=int, default=80)
    parser.add_argument("--seed", type=int, default=11011)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    models, description = build_instances(
        args.problem, args.instances, args.seed, args.size
    )
    names = list(METHOD_BUDGETS)

    energy: dict[str, list[float]] = {n: [] for n in names}
    wall: dict[str, list[float]] = {n: [] for n in names}
    cpu: dict[str, list[float]] = {n: [] for n in names}
    mem: dict[str, list[int]] = {n: [] for n in names}

    for name, fn in METHOD_BUDGETS.items():
        for model in models:
            holder: dict[str, np.ndarray] = {}

            def run(m=model, f=fn, h=holder):
                h["s"] = f(m)

            w, c, peak = measure(run, args.repeats)
            wall[name].append(w)
            cpu[name].append(c)
            mem[name].append(peak)
            energy[name].append(total_energy(model, holder["s"]))

    def med(d, n):
        return statistics.median(d[n])

    lines = [
        f"# Measured cost benchmark — {args.problem}",
        "",
        f"One problem class only: {description}. {args.instances} identical "
        f"instances per method, median of {args.repeats} repeats after warm-up, "
        "single thread. Peak memory measured with `tracemalloc` (not estimated); "
        "CPU time with `process_time`. Quality = reached energy, lower better.",
        "",
        "## Measured results",
        "",
        "| method | mean energy | wall (ms) | CPU (ms) | peak memory |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for n in names:
        lines.append(
            f"| `{n}` | {statistics.mean(energy[n]):.2f} | {med(wall, n):.1f} | "
            f"{med(cpu, n):.1f} | {med(mem, n)/1024:.1f} KiB |"
        )

    base_energy = statistics.mean(energy["projection"])
    lines += [
        "",
        "## Cost-normalized comparison (relative to projection = 1.00)",
        "",
        "| method | energy gap vs projection | wall x | CPU x | memory x |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for n in names:
        lines.append(
            f"| `{n}` | {statistics.mean(energy[n]) - base_energy:+.2f} | "
            f"{med(wall, n)/med(wall, 'projection'):.2f} | "
            f"{med(cpu, n)/med(cpu, 'projection'):.2f} | "
            f"{med(mem, n)/med(mem, 'projection'):.2f} |"
        )

    lines += [
        "",
        "## Paired energy differences (projection minus baseline; negative = projection better)",
        "",
    ]
    proj = np.asarray(energy["projection"])
    for n in names:
        if n == "projection":
            continue
        mean, low, high = paired_interval(proj - np.asarray(energy[n]))
        verdict = "projection better" if high < 0 else ("baseline better" if low > 0 else "tie")
        lines.append(f"- vs `{n}`: {mean:+.2f} [{low:+.2f}, {high:+.2f}] — {verdict}")

    lines += [
        "",
        "## Reading",
        "",
        "All four methods solved the *same* instances of *one* class, and every "
        "cost axis is measured rather than derived. A method that is slightly "
        "worse on energy but materially cheaper on memory or CPU may still be "
        "the right choice — that trade-off is now visible instead of implied. "
        "Memory here is the peak Python/numpy allocation of the solve call, so "
        "it includes each method's real temporaries, not just its steady-state "
        "arrays.",
    ]

    report_dir = args.output_dir / "reports"
    data_dir = args.output_dir / "data"
    for d in (report_dir, data_dir):
        d.mkdir(parents=True, exist_ok=True)
    stem = f"cost_benchmark_{args.problem}"
    with (data_dir / f"{stem}.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("method,mean_energy,median_wall_ms,median_cpu_ms,median_peak_bytes\n")
        for n in names:
            h.write(
                f"{n},{statistics.mean(energy[n]):.4f},{med(wall, n):.4f},"
                f"{med(cpu, n):.4f},{med(mem, n)}\n"
            )
    (report_dir / f"{stem}.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
