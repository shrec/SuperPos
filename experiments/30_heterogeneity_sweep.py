#!/usr/bin/env python3
"""Is heterogeneity the real discriminator, not q?

Experiment 29 found the q-crossover rule failed on real instances: at q>=4 the
projection solver tied rather than won. The recorded hypothesis was that the
synthetic and real families differ in more than q — synthetic edges each carry
an *independent random* clash table, while real Potts edges all share *one
uniform* penalty — so the advantage may track pairwise-table **heterogeneity**
rather than the state count.

This experiment tests that directly and cleanly:

- **fixed q**, **fixed real topology** (a DIMACS colouring graph, so the graph
  structure is not synthetic), **fixed constraint density** — every edge table
  forbids the same number of state pairs at every setting;
- the only variable is `h`, the fraction of edges carrying their *own*
  independently-drawn table. At `h=0` all edges share one common table (the
  uniform-Potts extreme, like the real instances); at `h=1` every edge is
  independent (the synthetic-packing extreme).

If the hypothesis is right, the paired verdict against simulated annealing
should move from loss/tie at `h=0` to a win at `h=1`, at constant q. If the
verdict does not move, heterogeneity is not the discriminator either and the
domain claim has no support left.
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

from nspc.baselines import (
    loopy_min_sum_tuned,
    multi_start_icm,
    paired_interval,
    projection_tuned,
    simulated_annealing,
)
from nspc.factor_solver import Factor, FactorModel, total_energy

_EXP = Path(__file__).resolve().parents[0] / "29_real_instances.py"
_spec = importlib.util.spec_from_file_location("real_instances", _EXP)
_ri = importlib.util.module_from_spec(_spec)
sys.modules["real_instances"] = _ri
_spec.loader.exec_module(_ri)


def build(
    n: int,
    edges: list[tuple[int, int, float]],
    q: int,
    heterogeneity: float,
    forbidden_fraction: float,
    seed: int,
) -> FactorModel:
    """Real topology, fixed q and constraint density, variable heterogeneity.

    Every edge table forbids exactly `round(forbidden_fraction * q * q)` state
    pairs. With `heterogeneity=0` all edges share one common table; with 1.0
    each edge draws its own. Only the *sharing* changes, never the difficulty
    knobs.
    """
    rng = np.random.default_rng(seed)
    forbidden = max(1, int(round(forbidden_fraction * q * q)))

    def random_table() -> np.ndarray:
        table = np.zeros((q, q), dtype=np.float64)
        flat = rng.choice(q * q, size=forbidden, replace=False)
        table.reshape(-1)[flat] = 1.0
        return table

    common = random_table()
    factors = []
    for i, j, _w in edges:
        own = rng.random() < heterogeneity
        table = random_table() if own else common
        factors.append(Factor((min(i, j), max(i, j)), table))
    unary = rng.standard_normal((n, q)) * 0.05
    return FactorModel(n, q, unary, factors, name=f"het-{heterogeneity:.2f}")


def _median_time(run, repeats: int) -> float:
    run()
    xs = []
    for _ in range(repeats):
        t = time.perf_counter()
        run()
        xs.append(time.perf_counter() - t)
    return statistics.median(xs)


METHODS = {
    "projection-tuned": lambda m: projection_tuned(m, rounds=40, restarts=3, seed=1)[0],
    "simulated-annealing": lambda m: simulated_annealing(m, sweeps=90, restarts=2, seed=1)[0],
    "icm": lambda m: multi_start_icm(m, restarts=12, max_sweeps=40, seed=1)[0],
    "bp-tuned": lambda m: loopy_min_sum_tuned(m, iterations=45)[0],
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--topology", type=Path, required=True)
    parser.add_argument("--q", type=int, default=8)
    parser.add_argument("--instances", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--forbidden-fraction", type=float, default=0.5)
    parser.add_argument(
        "--heterogeneity", type=float, nargs="+", default=[0.0, 0.25, 0.5, 0.75, 1.0]
    )
    parser.add_argument("--seed", type=int, default=23023)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    n, edges = _ri.read_dimacs_col(args.topology)
    names = list(METHODS)
    energy: dict[float, dict[str, list[float]]] = {}
    times: dict[float, dict[str, float]] = {}

    for h in args.heterogeneity:
        models = [
            build(n, edges, args.q, h, args.forbidden_fraction, args.seed + k)
            for k in range(args.instances)
        ]
        energy[h] = {m: [] for m in names}
        times[h] = {}
        for name, fn in METHODS.items():
            ts = []
            for model in models:
                holder: dict[str, np.ndarray] = {}

                def run(m=model, f=fn, hh=holder):
                    hh["s"] = f(m)

                ts.append(_median_time(run, args.repeats))
                energy[h][name].append(total_energy(model, holder["s"]))
            times[h][name] = statistics.median(ts) * 1000.0

    lines = [
        "# Heterogeneity sweep at fixed q — testing the experiment-29 hypothesis",
        "",
        f"Real topology `{args.topology.name}` ({n} nodes, {len(edges)} edges), "
        f"fixed q={args.q}, fixed constraint density "
        f"({args.forbidden_fraction:.0%} of state pairs forbidden per edge), "
        f"{args.instances} instances per setting, single thread, median of "
        f"{args.repeats} repeats. The only variable is the fraction of edges "
        "carrying their own independently-drawn table (h=0: all edges share one "
        "table, the uniform-Potts extreme; h=1: every edge independent, the "
        "synthetic-packing extreme). Lower energy is better.",
        "",
        "## Mean reached energy",
        "",
        "| heterogeneity | projection | simulated-annealing | icm | bp-tuned |",
        "| ---: | ---: | ---: | ---: | ---: |",
    ]
    for h in args.heterogeneity:
        m = {k: statistics.mean(energy[h][k]) for k in names}
        lines.append(
            f"| {h:.2f} | {m['projection-tuned']:.1f} | {m['simulated-annealing']:.1f} | "
            f"{m['icm']:.1f} | {m['bp-tuned']:.1f} |"
        )

    lines += [
        "",
        "## Paired verdict vs each baseline (projection minus baseline)",
        "",
        "| heterogeneity | vs simulated-annealing | vs icm | vs bp-tuned |",
        "| ---: | :-- | :-- | :-- |",
    ]
    verdicts = {b: [] for b in ("simulated-annealing", "icm", "bp-tuned")}
    for h in args.heterogeneity:
        proj = np.asarray(energy[h]["projection-tuned"])
        cells = []
        for base in ("simulated-annealing", "icm", "bp-tuned"):
            mean, low, high = paired_interval(proj - np.asarray(energy[h][base]))
            tag = "win" if high < 0 else ("loss" if low > 0 else "tie")
            verdicts[base].append(tag)
            cells.append(f"{mean:+.1f} [{low:+.1f},{high:+.1f}] {tag}")
        lines.append(f"| {h:.2f} | " + " | ".join(cells) + " |")

    sa_trend = verdicts["simulated-annealing"]
    hypothesis_supported = sa_trend[0] in ("loss", "tie") and sa_trend[-1] == "win"

    lines += [
        "",
        "## Verdict on the hypothesis",
        "",
        f"Against simulated annealing across increasing heterogeneity: "
        f"{' -> '.join(sa_trend)}.",
        "",
        (
            "**Supported.** At fixed q, on a real topology, with constraint "
            "density held constant, moving from shared to independent edge "
            "tables turns the verdict against simulated annealing into a win. "
            "Heterogeneity of the pairwise structure — not the state count — is "
            "the discriminator, and the q-crossover seen on synthetic data was "
            "q acting as a proxy for it."
            if hypothesis_supported else
            "**Not supported.** The verdict against simulated annealing does not "
            "turn from loss/tie to win as heterogeneity rises, so heterogeneity "
            "is not the missing discriminator either. Both candidate "
            "explanations for the synthetic-vs-real gap are now spent, and no "
            "domain claim has support until a different mechanism is found and "
            "confirmed."
        ),
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for d in (data_dir, report_dir, figure_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "heterogeneity_sweep.csv").open("w", encoding="utf-8", newline="\n") as f:
        f.write("heterogeneity,method,mean_energy,median_wall_ms\n")
        for h in args.heterogeneity:
            for name in names:
                f.write(
                    f"{h},{name},{statistics.mean(energy[h][name]):.4f},"
                    f"{times[h][name]:.4f}\n"
                )
    (report_dir / "heterogeneity_sweep.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    fig, ax = plt.subplots(figsize=(7.5, 5))
    for name, marker in (("projection-tuned", "o"), ("simulated-annealing", "s"),
                         ("icm", "^"), ("bp-tuned", "D")):
        ax.plot(args.heterogeneity,
                [statistics.mean(energy[h][name]) for h in args.heterogeneity],
                marker=marker, label=name)
    ax.set_xlabel("pairwise-table heterogeneity (fraction of edges with own table)")
    ax.set_ylabel("mean reached energy (lower better)")
    ax.set_title(f"Heterogeneity sweep at fixed q={args.q}, real topology")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(figure_dir / "heterogeneity_sweep.png", dpi=150)
    plt.close(fig)

    print("\n".join(lines))


if __name__ == "__main__":
    main()
