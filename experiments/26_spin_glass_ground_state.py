#!/usr/bin/env python3
"""Edwards-Anderson spin glass: the native physics/materials benchmark.

Spin glasses are where the projection method's structure is most literally at
home: q=2 Ising variables, local couplings, a frustrated energy landscape, and
"find the lowest energy state" as the whole problem. This is the standard hard
benchmark for discrete optimizers in physics and materials (magnetism,
order-disorder, lattice configuration), so it is the fair place to test whether
the frustrated-packing win transfers to a real scientific problem class.

Crucially this experiment adds **simulated annealing** — the canonical
spin-glass baseline the physics literature actually uses — alongside tuned BP
and multi-start ICM. Omitting SA would have made earlier comparisons look
better than they are.

Instances: 2D Edwards-Anderson lattices with periodic boundaries and bimodal
+-J couplings (the classic EA model). Lower reached energy is better; methods
are compared at matched wall-clock with paired 95% CIs, single thread.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import statistics
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from nspc.baselines import (
    loopy_min_sum_tuned,
    multi_start_icm,
    paired_interval,
    simulated_annealing,
    working_set_bytes,
)
from nspc.factor_solver import Factor, FactorModel, total_energy
from nspc.fast_solver import solve_factor_model_fast


def edwards_anderson_2d(side: int, seed: int, gaussian: bool = False) -> FactorModel:
    """2D EA lattice, periodic boundaries, +-J (or Gaussian) couplings."""
    rng = np.random.default_rng(seed)
    n = side * side
    spin = np.array([-1.0, 1.0])
    factors = []
    for r in range(side):
        for c in range(side):
            i = r * side + c
            for dr, dc in ((0, 1), (1, 0)):  # right and down, periodic
                j = ((r + dr) % side) * side + ((c + dc) % side)
                if i == j:
                    continue
                J = rng.normal() if gaussian else float(rng.choice((-1.0, 1.0)))
                factors.append(Factor(variables=(min(i, j), max(i, j)),
                                      energy=J * np.outer(spin, spin)))
    unary = np.zeros((n, 2), dtype=np.float64)
    return FactorModel(n, 2, unary, factors, name=f"EA-2D-{side}x{side}")


def _median_time(run, repeats: int) -> float:
    run()
    xs = []
    for _ in range(repeats):
        t = time.perf_counter()
        run()
        xs.append(time.perf_counter() - t)
    return statistics.median(xs)


# Budgets calibrated (12x12 lattice) so every method lands in the same
# wall-clock band as simulated annealing, the canonical baseline. The actual
# per-method medians are printed in the report so the matching is auditable.
METHODS = {
    "projection": lambda m: solve_factor_model_fast(m, rounds=140, restarts=4, seed=1).states,
    "simulated-annealing": lambda m: simulated_annealing(m, sweeps=60, restarts=3, seed=1)[0],
    "bp-tuned": lambda m: loopy_min_sum_tuned(m, iterations=70)[0],
    "icm": lambda m: multi_start_icm(m, restarts=25, max_sweeps=40, seed=1)[0],
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instances", type=int, default=16)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--sides", type=int, nargs="+", default=[8, 12, 16])
    parser.add_argument("--gaussian", action="store_true")
    parser.add_argument("--seed", type=int, default=9090)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    names = list(METHODS)
    energy: dict[int, dict[str, list[float]]] = {}
    times: dict[int, dict[str, float]] = {}
    memory: dict[int, dict[str, int]] = {}

    for side in args.sides:
        models = [
            edwards_anderson_2d(side, args.seed + k, args.gaussian)
            for k in range(args.instances)
        ]
        energy[side] = {n: [] for n in names}
        times[side] = {}
        memory[side] = {
            "projection": working_set_bytes(models[0], "projection"),
            "bp-tuned": working_set_bytes(models[0], "loopy-bp"),
            "simulated-annealing": working_set_bytes(models[0], "icm"),
            "icm": working_set_bytes(models[0], "icm"),
        }
        for name, fn in METHODS.items():
            ts = []
            for model in models:
                holder: dict[str, np.ndarray] = {}

                def run(m=model, f=fn, h=holder):
                    h["s"] = f(m)

                ts.append(_median_time(run, args.repeats))
                energy[side][name].append(total_energy(model, holder["s"]))
            times[side][name] = statistics.median(ts) * 1000.0

    coupling = "Gaussian" if args.gaussian else "bimodal +-J"
    lines = [
        "# Edwards-Anderson Spin Glass: ground-state search",
        "",
        f"{args.instances} instances per size, 2D periodic lattices with "
        f"{coupling} couplings. Single thread, median of {args.repeats} repeats "
        "after warm-up, budgets calibrated to a common wall-clock band. "
        "Lower reached energy is better. `simulated-annealing` is the canonical "
        "spin-glass baseline.",
        "",
        "## Mean reached energy (lower better)",
        "",
        "| lattice | spins | projection | simulated-annealing | bp-tuned | icm |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for side in args.sides:
        m = {n: statistics.mean(energy[side][n]) for n in names}
        lines.append(
            f"| {side}x{side} | {side*side} | {m['projection']:.2f} | "
            f"{m['simulated-annealing']:.2f} | {m['bp-tuned']:.2f} | {m['icm']:.2f} |"
        )

    lines += [
        "",
        "## Median wall-clock (ms) and working set",
        "",
        "| lattice | projection | simulated-annealing | bp-tuned | icm | proj mem | bp mem |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for side in args.sides:
        t, mem = times[side], memory[side]
        lines.append(
            f"| {side}x{side} | {t['projection']:.1f} | {t['simulated-annealing']:.1f} | "
            f"{t['bp-tuned']:.1f} | {t['icm']:.1f} | "
            f"{mem['projection']/1024:.1f} KiB | {mem['bp-tuned']/1024:.1f} KiB |"
        )

    lines += [
        "",
        "## Paired energy differences (projection minus baseline; negative = projection better)",
        "",
        "| lattice | vs simulated-annealing | vs bp-tuned | vs icm |",
        "| --- | ---: | ---: | ---: |",
    ]
    tally = {"simulated-annealing": [], "bp-tuned": [], "icm": []}
    for side in args.sides:
        proj = np.asarray(energy[side]["projection"])
        cells = []
        for base in ("simulated-annealing", "bp-tuned", "icm"):
            mean, low, high = paired_interval(proj - np.asarray(energy[side][base]))
            tag = "win" if high < 0 else ("loss" if low > 0 else "tie")
            tally[base].append(tag)
            cells.append(f"{mean:+.2f} [{low:+.2f},{high:+.2f}] {tag}")
        lines.append(f"| {side}x{side} | " + " | ".join(cells) + " |")

    lines += [
        "",
        "## Honest reading",
        "",
    ]
    for base in ("simulated-annealing", "bp-tuned", "icm"):
        w = tally[base].count("win")
        l = tally[base].count("loss")
        lines.append(
            f"- vs `{base}`: {w} win / {l} loss / "
            f"{len(args.sides) - w - l} tie across sizes"
        )
    lines += [
        "",
        "Simulated annealing is the method physics actually uses for this "
        "problem; a loss against it is reported as plainly as a win. Ground-"
        "state energies here are reached values, not proven optima (2D EA "
        "ground states are only exactly solvable by specialized planar/matching "
        "algorithms, which is a further baseline worth adding). This measures "
        "the anytime quality frontier on the native physics problem class.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for d in (data_dir, report_dir, figure_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "spin_glass_ground_state.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("side,spins,method,mean_energy,median_time_ms,working_set_bytes\n")
        for side in args.sides:
            for n in names:
                h.write(
                    f"{side},{side*side},{n},{statistics.mean(energy[side][n]):.4f},"
                    f"{times[side][n]:.4f},{memory[side][n]}\n"
                )
    (report_dir / "spin_glass_ground_state.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    fig, ax = plt.subplots(figsize=(7.5, 5))
    x = [s * s for s in args.sides]
    for name, marker in (("projection", "o"), ("simulated-annealing", "s"),
                         ("bp-tuned", "D"), ("icm", "^")):
        ys = [statistics.mean(energy[s][name]) / (s * s) for s in args.sides]
        ax.plot(x, ys, marker=marker, label=name)
    ax.set_xlabel("number of spins")
    ax.set_ylabel("mean energy per spin (lower better)")
    ax.set_title("Edwards-Anderson 2D: energy per spin at matched wall-clock")
    ax.legend()
    fig.tight_layout()
    fig.savefig(figure_dir / "spin_glass_ground_state.png", dpi=150)
    plt.close(fig)

    print("\n".join(lines))


if __name__ == "__main__":
    main()
