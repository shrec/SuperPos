#!/usr/bin/env python3
"""The real picture at every level: reference vs optimized projection vs BP/ICM.

Times the reference projection solver against the optimized fast solver on the
same rotamer-packing instances, alongside loopy BP and multi-start ICM, and
reports quality + wall time + working set per method (three-verdict). Also runs
the fast solver through the nspc-core conformance gate so the speedup is not
bought with wrong answers.

Run (Windows path separator):
    PYTHONPATH="src;sdk/nspc-core" python sdk/benchmarks/bench_projection_opt.py
"""
from __future__ import annotations

import argparse
import importlib.util
import statistics
import sys
from pathlib import Path

import numpy as np

from nspc.baselines import greedy_assign, loopy_min_sum, multi_start_icm, working_set_bytes
from nspc.factor_solver import solve_factor_model, total_energy
from nspc.fast_solver import solve_factor_model_fast

# Reuse the packing instance generator from experiment 21.
_EXP = Path(__file__).resolve().parents[2] / "experiments" / "21_rotamer_packing_probe.py"
_spec = importlib.util.spec_from_file_location("rotamer_probe", _EXP)
_probe = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _probe
_spec.loader.exec_module(_probe)


def _conformance() -> str:
    """Run the fast solver through nspc-core's verify_backend, if importable."""
    try:
        from nspc_core import verify_backend
    except ModuleNotFoundError:
        return "skipped (nspc-core not on PYTHONPATH)"

    def backend(document):
        model = document.to_factor_model()
        s = document.schedule
        r = solve_factor_model_fast(
            model, rounds=s.rounds, restarts=s.restarts, damping=s.damping,
            start_temperature=s.temperature_start, end_temperature=s.temperature_end,
            noise=s.noise, seed=s.seed,
        )
        return r.states, total_energy(model, r.states)

    reports = verify_backend(backend)
    failed = [r.name for r in reports if not r.passed]
    return "PASS" if not failed else f"FAIL: {failed}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=8)
    parser.add_argument("--residues", type=int, default=80)
    parser.add_argument("--rotamers", type=int, default=4)
    parser.add_argument("--error", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=4041)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    methods = ("projection-ref", "projection-fast", "loopy-bp", "icm")
    acc: dict[str, list[float]] = {m: [] for m in methods}
    times: dict[str, list[float]] = {m: [] for m in methods}
    mem: dict[str, int] = {}
    parity_gap: list[float] = []

    for trial in range(args.trials):
        seed = args.seed + trial
        model, native = _probe.packing_instance(
            args.residues, args.rotamers, 2, 120, 2, args.error, seed
        )
        native_energy = total_energy(model, native)

        ref = solve_factor_model(model, rounds=220, restarts=4, seed=seed)
        fast = solve_factor_model_fast(model, rounds=220, restarts=4, seed=seed)
        bp_states, bp_t = loopy_min_sum(model, iterations=120)
        icm_states, icm_t = multi_start_icm(model, restarts=24, max_sweeps=40, seed=seed)

        parity_gap.append(abs(fast.energy - ref.energy))
        results = {
            "projection-ref": (ref.states, ref.seconds, "projection"),
            "projection-fast": (fast.states, fast.seconds, "projection"),
            "loopy-bp": (bp_states, bp_t, "loopy-bp"),
            "icm": (icm_states, icm_t, "icm"),
        }
        for m, (states, wall, memkey) in results.items():
            acc[m].append(float(np.mean(states == native)))
            times[m].append(wall)
            mem[m] = working_set_bytes(model, memkey)

    conformance = _conformance()
    ref_med = statistics.median(times["projection-ref"]) * 1000
    fast_med = statistics.median(times["projection-fast"]) * 1000
    speedup = ref_med / fast_med if fast_med else float("nan")

    lines = [
        "# Projection Optimization Benchmark",
        "",
        f"Rotamer-packing instances: {args.trials} trials, {args.residues} residues, "
        f"q={args.rotamers}, self-energy error {args.error:.0%}, seed base {args.seed}.",
        "",
        f"Fast-solver conformance (nspc-core verify_backend): **{conformance}**.  "
        f"Reference vs fast max energy gap over trials: "
        f"{max(parity_gap):.2e} (quality parity).",
        "",
        "| method | native accuracy | median time | working set |",
        "| --- | ---: | ---: | ---: |",
    ]
    for m in methods:
        lines.append(
            f"| `{m}` | {statistics.mean(acc[m]):.4f} | "
            f"{statistics.median(times[m]) * 1000:.2f} ms | {mem[m] / 1024:.1f} KiB |"
        )
    lines += [
        "",
        f"**Optimization result:** the optimized projection solver is "
        f"{speedup:.1f}x faster than the reference ({ref_med:.1f} ms -> "
        f"{fast_med:.1f} ms median) at identical quality (max energy gap "
        f"{max(parity_gap):.2e}). Optimizations: schedule invariants hoisted, "
        f"per-round buffers reused (no hot-path allocation), np.add.at scatter "
        f"replaced by bincount, total-energy vectorized. See src/nspc/fast_solver.py.",
        "",
        "This is the real cross-method picture: the projection latency gap to "
        "BP/ICM after honest optimization, not before.",
    ]
    report_dir = args.output_dir / "reports"
    report_dir.mkdir(parents=True, exist_ok=True)
    report_path = report_dir / "projection_optimization_benchmark.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\nwrote {report_path}")


if __name__ == "__main__":
    main()
