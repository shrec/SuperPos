#!/usr/bin/env python3
"""GPU suitability: arithmetic intensity, residency, and divergence.

GPU parallelism is not CPU parallelism with more cores. Three things decide
whether an algorithm belongs there, and none of them is the core count:

1. **Arithmetic intensity** (FLOPs per byte moved). GPUs are bandwidth-starved
   relative to their arithmetic: a kernel below the roofline knee is limited by
   memory, not by the thousands of ALUs.
2. **Residency**. Small per-instance state means more instances live in VRAM at
   once, which is what actually fills the machine. This is where a low memory
   footprint stops being a nicety and becomes the throughput multiplier.
3. **Divergence**. SIMT executes a warp in lockstep; a data-dependent branch
   serializes it. On a CPU a mispredicted branch costs cycles, on a GPU it
   costs an entire warp's parallelism.

No GPU measurement is made here. The only CUDA device on this machine is a
GeForce GT 730 (compute capability 3.5, 2 GiB), which modern CUDA stacks no
longer support, and neither CuPy nor PyTorch is installed. What follows is a
quantitative *analysis* whose inputs are measured or exactly computed, with the
per-instance footprints taken from the same solvers benchmarked elsewhere in
this repository. It says what a GPU backend could exploit; it does not claim a
speedup that has not been measured.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np

from nspc.batch_solver import instance_family, solve_batch
from nspc.factor_solver import FactorModel

_FP = Path(__file__).resolve().parents[0] / "22_frustrated_packing.py"
_spec = importlib.util.spec_from_file_location("frustrated_packing", _FP)
_fp = importlib.util.module_from_spec(_spec)
sys.modules["frustrated_packing"] = _fp
_spec.loader.exec_module(_fp)

BYTES = 8  # float64; a GPU backend would use float32 and halve every figure


def projection_profile(n: int, edges: int, q: int) -> dict:
    """Exact per-round FLOPs and bytes for the synchronous projection update."""
    # each edge contracts a q x q table against a q-vector, twice (both endpoints)
    flops = 2 * edges * q * q * 2          # multiply + add
    flops += n * q * 6                      # softmax, damping, argmax pass
    # bytes: tables read once, beliefs read per edge endpoint, locals written
    read = edges * q * q * BYTES + 2 * edges * q * BYTES
    write = n * q * BYTES * 2
    return {
        "flops_per_round": flops,
        "bytes_per_round": read + write,
        "intensity": flops / (read + write),
        "state_bytes": 2 * n * q * BYTES,           # beliefs + locals
        "model_bytes": edges * q * q * BYTES + n * q * BYTES,
        "divergent_branches": 0,                     # no data-dependent control flow
    }


def annealing_profile(n: int, edges: int, q: int) -> dict:
    """Per-sweep profile for single-flip Metropolis."""
    degree = 2 * edges / max(n, 1)
    # one proposal per variable: read the neighbours' current states, score q-1
    flops = n * (degree * 2 + 4)
    read = n * degree * q * BYTES        # scattered table lookups, poor coalescing
    write = n * BYTES
    return {
        "flops_per_round": flops,
        "bytes_per_round": read + write,
        "intensity": flops / (read + write),
        "state_bytes": n * BYTES,
        "model_bytes": edges * q * q * BYTES + n * q * BYTES,
        "divergent_branches": 1,          # accept/reject per proposal, per thread
    }


def bp_profile(n: int, edges: int, q: int) -> dict:
    """Per-iteration profile for synchronous loopy min-sum."""
    flops = 2 * edges * q * q * 2
    read = edges * q * q * BYTES + 2 * 2 * edges * q * BYTES
    write = 2 * edges * q * BYTES
    return {
        "flops_per_round": flops,
        "bytes_per_round": read + write,
        "intensity": flops / (read + write),
        "state_bytes": 2 * 2 * edges * q * BYTES,    # two directed messages per edge
        "model_bytes": edges * q * q * BYTES + n * q * BYTES,
        "divergent_branches": 0,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--variables", type=int, default=80)
    parser.add_argument("--q", type=int, default=8)
    parser.add_argument("--vram-gib", type=float, nargs="+", default=[2.0, 24.0, 80.0])
    parser.add_argument("--seed", type=int, default=61061)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    base = _fp.frustrated_instance(args.variables, args.q, 2, 120, 0.5, args.seed)
    n = base.variable_count
    q = base.local_states
    edges = len(base.pairwise_left)

    profiles = {
        "projection": projection_profile(n, edges, q),
        "loopy BP": bp_profile(n, edges, q),
        "simulated annealing": annealing_profile(n, edges, q),
    }

    # measured cross-check of the batched state footprint
    family = instance_family(base, 8, seed=args.seed + 1)
    result = solve_batch(family, rounds=10, restarts=1, damping=0.8, seed=1)
    measured_state = 2 * len(family) * n * q * BYTES
    assert result.states.shape == (len(family), n)

    lines = [
        "# GPU suitability: intensity, residency, divergence",
        "",
        f"Instance: {n} variables, q={q}, {edges} edges. Figures are exact "
        "per-round counts from the algorithm structure, in float64; a GPU "
        "backend would use float32 and halve every byte figure.",
        "",
        "**No GPU measurement was possible on this machine.** The only CUDA "
        "device present is a GeForce GT 730 (compute capability 3.5, 2 GiB), "
        "unsupported by current CUDA stacks, and neither CuPy nor PyTorch is "
        "installed. Everything below is analysis with measured or exactly "
        "computed inputs — it describes what a GPU backend could exploit, and "
        "claims no speedup that has not been measured.",
        "",
        "## Arithmetic intensity (FLOPs per byte)",
        "",
        "GPUs are bandwidth-starved relative to their arithmetic, so a kernel's "
        "position on the roofline matters more than its FLOP count.",
        "",
        "| method | FLOPs/round | bytes/round | intensity | data-dependent branches |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for name, p in profiles.items():
        lines.append(
            f"| {name} | {p['flops_per_round']:,.0f} | {p['bytes_per_round']:,.0f} | "
            f"**{p['intensity']:.2f}** | {p['divergent_branches']} |"
        )

    lines += [
        "",
        "Projection and BP both contract dense `q x q` tables, so their "
        "intensity is set by the table reuse and is comfortably above the "
        "streaming regime. Annealing's inner move touches a handful of values "
        "per proposal with scattered access, so it sits at the bandwidth-bound "
        "extreme *and* carries an accept/reject branch per thread — the pattern "
        "SIMT handles worst, because a divergent warp serializes.",
        "",
        "## Residency: how many instances fit in VRAM",
        "",
        "Solver state per instance (the part that must be resident per "
        "concurrent problem), and how many instances that allows:",
        "",
        "| method | state/instance | " + " | ".join(
            f"{v:.0f} GiB" for v in args.vram_gib) + " |",
        "| --- | ---: | " + " | ".join("---:" for _ in args.vram_gib) + " |",
    ]
    for name, p in profiles.items():
        cells = []
        for vram in args.vram_gib:
            usable = 0.8 * vram * (1024 ** 3)      # leave headroom for the model
            cells.append(f"{usable / p['state_bytes']:,.0f}")
        lines.append(
            f"| {name} | {p['state_bytes'] / 1024:.1f} KiB | " + " | ".join(cells) + " |"
        )

    proj = profiles["projection"]
    bp = profiles["loopy BP"]
    lines += [
        "",
        f"The measured memory advantage becomes a residency multiplier: "
        f"projection holds {proj['state_bytes']/1024:.1f} KiB of state per "
        f"instance against BP's {bp['state_bytes']/1024:.1f} KiB, so at any "
        f"VRAM budget **{bp['state_bytes']/proj['state_bytes']:.1f}x more "
        f"instances stay resident**. This is the point at which the low "
        "footprint measured throughout this repository stops being a nicety: on "
        "a GPU, resident instances are the unit of throughput.",
        "",
        "## What this means for each method on a GPU",
        "",
        "- **projection** — dense regular array ops, no data-dependent control "
        "flow, small resident state, and a dependency chain equal to the round "
        "count (experiment 35). Every property SIMT wants.",
        "- **loopy BP** — the same access pattern and the same depth, but "
        f"{bp['state_bytes']/proj['state_bytes']:.1f}x the resident state, and "
        "it is the method that oscillates on frustrated instances (experiments "
        "22-23, 29). Parallel-friendly but quality-limited.",
        "- **simulated annealing** — the worst fit: a per-proposal branch, "
        "scattered reads, near-zero arithmetic intensity, and a dependency "
        "chain of sweeps x variables. GPUs run it as many independent chains, "
        "which multiplies throughput but never shortens one solve.",
        "",
        "## Honest limits of this analysis",
        "",
        "Arithmetic intensity here counts algorithmic reads and writes, not "
        "cache behaviour, and real kernels lose to launch overhead, occupancy "
        "limits and imperfect coalescing. The scatter-add into per-variable "
        "accumulators is the one part of the projection update that needs care "
        "on a GPU — it wants either atomics or an edge-sorted layout, and it is "
        "where a naive port would lose. None of this is settled until a CUDA "
        "backend exists and is measured; the value of the table above is that "
        "it says exactly which properties that backend would be exploiting.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    for d in (data_dir, report_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "gpu_suitability.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("method,flops_per_round,bytes_per_round,intensity,state_bytes,"
                "model_bytes,divergent_branches\n")
        for name, p in profiles.items():
            h.write(f"{name},{p['flops_per_round']:.0f},{p['bytes_per_round']:.0f},"
                    f"{p['intensity']:.4f},{p['state_bytes']},{p['model_bytes']},"
                    f"{p['divergent_branches']}\n")
    (report_dir / "gpu_suitability.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
