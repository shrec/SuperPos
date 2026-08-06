#!/usr/bin/env python3
"""Parallel potential: which of these methods can actually use wide hardware?

Every timing in this repository is single-threaded, which hides what may be the
method's largest structural advantage. The projection update is **fully
synchronous** — a round computes every variable's new belief from the previous
round's beliefs alone, so within a round there are no dependencies. Simulated
annealing and iterated conditional modes are the opposite: each proposal is
evaluated against the state the previous proposal produced, so their inner loop
is a dependency chain.

That difference is not an implementation detail; it is a work/depth property of
the algorithms, and it decides what 16 cores or a GPU can do for each.

Two things are measured here, neither of them a claim about a specific machine:

1. **Work and depth**, computed exactly from the algorithm structure. Depth is
   the length of the longest dependency chain — the wall-clock floor no amount
   of hardware can go below. This is the honest statement of parallel
   potential, independent of any implementation.
2. **Batched throughput**, measured. The synchronous update lets B independent
   instances be stacked into one (B, n, q) tensor and advanced in lockstep
   (`src/nspc/batch_solver.py`); single-flip methods cannot be batched that way
   because of their data-dependent branching. The measured speedup of batched
   over sequential projection is the part of the advantage that is already
   real in Python, before any GPU or thread work.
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

from nspc.batch_solver import instance_family, solve_batch
from nspc.factor_solver import total_energy
from nspc.fast_solver import solve_factor_model_fast

_FP = Path(__file__).resolve().parents[0] / "22_frustrated_packing.py"
_spec = importlib.util.spec_from_file_location("frustrated_packing", _FP)
_fp = importlib.util.module_from_spec(_spec)
sys.modules["frustrated_packing"] = _fp
_spec.loader.exec_module(_fp)


def work_depth(n: int, edges: int, q: int, rounds: int, sweeps: int) -> list[dict]:
    """Exact work and dependency depth per method, from the algorithm structure."""
    return [
        {
            "method": "projection (synchronous relaxation)",
            "work": rounds * edges * q * q,
            "depth": rounds,
            "parallel_unit": "all edges and all q states within a round",
            "note": "no intra-round dependencies; one round is one batched op",
        },
        {
            "method": "loopy BP (synchronous schedule)",
            "work": rounds * 2 * edges * q * q,
            "depth": rounds,
            "parallel_unit": "all directed messages within an iteration",
            "note": "parallel like projection, but this is the schedule that oscillates",
        },
        {
            "method": "simulated annealing (single-flip Metropolis)",
            "work": sweeps * n * q,
            "depth": sweeps * n,
            "parallel_unit": "independent chains only",
            "note": "each flip reads the state the previous flip wrote",
        },
        {
            "method": "multi-start ICM (coordinate descent)",
            "work": sweeps * n * q,
            "depth": sweeps * n,
            "parallel_unit": "independent restarts only",
            "note": "same sequential dependency as annealing",
        },
    ]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--variables", type=int, default=80)
    parser.add_argument("--q", type=int, default=8)
    parser.add_argument("--rounds", type=int, default=40)
    parser.add_argument("--restarts", type=int, default=2)
    parser.add_argument("--sweeps", type=int, default=90)
    parser.add_argument("--batches", type=int, nargs="+", default=[1, 2, 4, 8, 16, 32])
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--seed", type=int, default=51051)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    largest = max(args.batches)
    # A batchable family shares one topology and draws independent energies;
    # re-seeding the generator would change the edge list too.
    base = _fp.frustrated_instance(args.variables, args.q, 2, 120, 0.5, args.seed)
    models = instance_family(base, largest, seed=args.seed + 1)
    edges = len(models[0].pairwise_left)

    # --- 1. work / depth ---
    table = work_depth(args.variables, edges, args.q, args.rounds, args.sweeps)

    # --- 2. measured batched throughput ---
    def timed(fn, repeats: int) -> float:
        fn()
        xs = []
        for _ in range(repeats):
            t = time.perf_counter()
            fn()
            xs.append(time.perf_counter() - t)
        return statistics.median(xs)

    rows = []
    for b in args.batches:
        subset = models[:b]

        def sequential(ms=subset):
            for m in ms:
                solve_factor_model_fast(
                    m, rounds=args.rounds, restarts=args.restarts, damping=0.8, seed=1
                )

        def batched(ms=subset):
            solve_batch(
                ms, rounds=args.rounds, restarts=args.restarts, damping=0.8, seed=1
            )

        seq = timed(sequential, args.repeats)
        bat = timed(batched, args.repeats)
        rows.append((b, seq * 1000.0, bat * 1000.0, seq / bat))

    # correctness: batched must reach comparable energies, not just be fast
    check = solve_batch(models[:8], rounds=args.rounds, restarts=args.restarts,
                        damping=0.8, seed=1)
    singles = [
        solve_factor_model_fast(m, rounds=args.rounds, restarts=args.restarts,
                                damping=0.8, seed=1).energy
        for m in models[:8]
    ]
    mean_gap = float(np.mean(check.energies - np.asarray(singles)))

    lines = [
        "# Parallel potential: work, depth, and batched throughput",
        "",
        f"Frustrated packing, {args.variables} variables, q={args.q}, "
        f"{edges} edges. Work and depth are exact algorithm properties; the "
        f"throughput table is measured (median of {args.repeats} repeats after "
        "warm-up, single thread — the batching advantage below is *before* any "
        "thread or GPU parallelism, not because of it).",
        "",
        "## Work and dependency depth",
        "",
        "Depth is the longest chain of operations that must happen in order — "
        "the wall-clock floor no amount of hardware can beat.",
        "",
        "| method | work | depth | what can run in parallel |",
        "| --- | ---: | ---: | :-- |",
    ]
    for row in table:
        lines.append(
            f"| {row['method']} | {row['work']:,} | **{row['depth']:,}** | "
            f"{row['parallel_unit']} |"
        )

    proj_depth = table[0]["depth"]
    sa_depth = table[2]["depth"]
    lines += [
        "",
        f"The gap is structural: projection's depth is the round count "
        f"({proj_depth:,}), annealing's is sweeps x variables ({sa_depth:,}) — "
        f"**{sa_depth / proj_depth:.0f}x longer** on this instance, and it grows "
        "with the variable count while projection's does not. Annealing and ICM "
        "can use extra cores only for independent chains or restarts, which "
        "raises throughput but cannot shorten one solve; projection's entire "
        "round is independent work.",
        "",
        "## Measured batched throughput (single thread)",
        "",
        "| instances | sequential (ms) | batched (ms) | speedup |",
        "| ---: | ---: | ---: | ---: |",
    ]
    for b, seq, bat, speedup in rows:
        lines.append(f"| {b} | {seq:.1f} | {bat:.1f} | **{speedup:.2f}x** |")

    best = max(rows, key=lambda r: r[3])
    lines += [
        "",
        f"Best measured speedup: **{best[3]:.2f}x at batch {best[0]}**, with no "
        f"threads and no GPU — purely from the synchronous update allowing many "
        f"instances to advance as one array operation. Correctness check: mean "
        f"energy difference between batched and sequential solves is "
        f"{mean_gap:+.3e}.",
        "",
        "## What this does and does not establish",
        "",
        "Established: projection has an asymptotically shorter dependency chain "
        "than single-flip search, and that advantage is already measurable as "
        "batched throughput in plain NumPy. This is the property the "
        "architecture was designed around and the one every single-threaded "
        "benchmark in this repository has been hiding.",
        "",
        "Not established: any specific speedup on 16 cores or on a GPU. Those "
        "need a threaded or CUDA backend and their own measurements; depth is a "
        "ceiling on what they could deliver, not a promise. Note also that "
        "synchronous loopy BP shares the same favourable depth — parallelism is "
        "an advantage over *local search*, not over message passing, and BP pays "
        "for it with the oscillation measured in experiments 22-23 and 29.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    for d in (data_dir, report_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "parallel_potential.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("kind,method_or_batch,work_or_sequential_ms,depth_or_batched_ms,speedup\n")
        for row in table:
            h.write(f"workdepth,{row['method']},{row['work']},{row['depth']},\n")
        for b, seq, bat, speedup in rows:
            h.write(f"throughput,{b},{seq:.4f},{bat:.4f},{speedup:.4f}\n")
    (report_dir / "parallel_potential.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
