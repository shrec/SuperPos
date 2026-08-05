#!/usr/bin/env python3
"""Real public benchmark instances: does the q-crossover rule hold off-synthetic?

Every comparison in this repository so far used synthetic instances, which is
the standing caveat blocking any domain from being *claimed* rather than
*targeted*. This experiment runs the same solvers on real, published benchmark
graphs and tests the one rule we derived from synthetic data:

    below q=4 this method loses; from q=4 up it wins, and the margin grows.

Instance sources (downloaded, not generated):

- **Gset** (Ye, Stanford) — the standard MaxCut benchmark family. MaxCut is
  q=2, so the rule *predicts a loss here*. A rule that only ever predicts wins
  is not a rule.
- **DIMACS graph-colouring instances** (Trick, CMU) — real graph topologies
  used as q-state Potts / colouring problems, i.e. q >= 4, where the rule
  predicts a win.

Both families are solved as factor models with the identical harness, matched
wall-clock, paired 95% CIs, single thread, measured costs.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import statistics
import time
from pathlib import Path

import numpy as np

from nspc.baselines import (
    loopy_min_sum_tuned,
    multi_start_icm,
    paired_interval,
    projection_tuned,
    simulated_annealing,
)
from nspc.factor_solver import Factor, FactorModel, total_energy


def read_gset(path: Path) -> tuple[int, list[tuple[int, int, float]]]:
    """Gset format: 'n m' then 'i j w' with 1-based node ids."""
    lines = path.read_text().split("\n")
    n, _m = (int(x) for x in lines[0].split()[:2])
    edges = []
    for line in lines[1:]:
        parts = line.split()
        if len(parts) >= 3:
            i, j, w = int(parts[0]) - 1, int(parts[1]) - 1, float(parts[2])
            edges.append((i, j, w))
    return n, edges


def read_dimacs_col(path: Path) -> tuple[int, list[tuple[int, int, float]]]:
    """DIMACS .col format: 'p edge n m' then 'e i j' with 1-based ids."""
    n = 0
    edges = []
    for line in path.read_text().split("\n"):
        if line.startswith("p "):
            n = int(line.split()[2])
        elif line.startswith("e "):
            parts = line.split()
            i, j = int(parts[1]) - 1, int(parts[2]) - 1
            if i != j:
                edges.append((i, j, 1.0))
    return n, edges


def maxcut_model(n: int, edges: list[tuple[int, int, float]]) -> FactorModel:
    """MaxCut as q=2 energy minimization: reward differing endpoints."""
    spin = np.array([-1.0, 1.0])
    factors = []
    for i, j, w in edges:
        # E = +w when equal, -w when different  =>  minimizing maximizes the cut
        factors.append(Factor((min(i, j), max(i, j)), w * np.outer(spin, spin)))
    unary = np.zeros((n, 2), dtype=np.float64)
    return FactorModel(n, 2, unary, factors, name="maxcut")


def potts_model(n: int, edges: list[tuple[int, int, float]], q: int, seed: int) -> FactorModel:
    """q-state Potts on a real topology: penalize equal adjacent labels."""
    rng = np.random.default_rng(seed)
    penalty = np.eye(q, dtype=np.float64)
    factors = [
        Factor((min(i, j), max(i, j)), w * penalty) for i, j, w in edges
    ]
    unary = rng.standard_normal((n, q)) * 0.05  # small field breaks symmetry
    return FactorModel(n, q, unary, factors, name=f"potts-q{q}")


def _median_time(run, repeats: int) -> float:
    run()
    xs = []
    for _ in range(repeats):
        t = time.perf_counter()
        run()
        xs.append(time.perf_counter() - t)
    return statistics.median(xs)


def evaluate(model: FactorModel, budgets: dict, repeats: int) -> dict:
    out = {}
    for name, fn in budgets.items():
        holder: dict[str, np.ndarray] = {}

        def run(f=fn, m=model, h=holder):
            h["s"] = f(m)

        wall = _median_time(run, repeats) * 1000.0
        out[name] = (total_energy(model, holder["s"]), wall)
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--potts-q", type=int, nargs="+", default=[4, 8, 16])
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    budgets = {
        "projection-tuned": lambda m: projection_tuned(m, rounds=40, restarts=3, seed=1)[0],
        "simulated-annealing": lambda m: simulated_annealing(m, sweeps=90, restarts=2, seed=1)[0],
        "bp-tuned": lambda m: loopy_min_sum_tuned(m, iterations=45)[0],
        "icm": lambda m: multi_start_icm(m, restarts=12, max_sweeps=40, seed=1)[0],
    }
    names = list(budgets)

    rows = []

    # --- q=2: real MaxCut instances (rule predicts a loss) ---
    for path in sorted(args.data_dir.glob("G*.txt")):
        n, edges = read_gset(path)
        model = maxcut_model(n, edges)
        res = evaluate(model, budgets, args.repeats)
        rows.append(("maxcut(q=2)", path.stem, n, len(edges), 2, res))

    # --- q>=4: real colouring topologies as Potts (rule predicts a win) ---
    for path in sorted(args.data_dir.glob("*.col")):
        n, edges = read_dimacs_col(path)
        for q in args.potts_q:
            model = potts_model(n, edges, q, seed=1)
            res = evaluate(model, budgets, args.repeats)
            rows.append((f"potts(q={q})", path.stem, n, len(edges), q, res))

    lines = [
        "# Real public benchmark instances",
        "",
        "Downloaded instances, not generated: **Gset** MaxCut graphs (Ye, "
        "Stanford) and **DIMACS** colouring topologies (Trick, CMU). Same "
        "harness, matched budgets, single thread, median of "
        f"{args.repeats} repeats. Lower energy is better. The q-crossover rule "
        "derived from synthetic data predicts a **loss** on the q=2 MaxCut "
        "family and a **win** on the q>=4 Potts family — this is a test of that "
        "prediction, not a demonstration.",
        "",
        "## Per-instance reached energy",
        "",
        "| family | instance | n | edges | q | projection | SA | bp-tuned | icm | best |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :-- |",
    ]
    for family, inst, n, m, q, res in rows:
        best = min(names, key=lambda k: res[k][0])
        lines.append(
            f"| {family} | `{inst}` | {n} | {m} | {q} | "
            f"{res['projection-tuned'][0]:.1f} | {res['simulated-annealing'][0]:.1f} | "
            f"{res['bp-tuned'][0]:.1f} | {res['icm'][0]:.1f} | "
            f"{'**projection**' if best == 'projection-tuned' else best} |"
        )

    lines += ["", "## Verdict by family (paired across instances)", ""]
    families = sorted({r[0] for r in rows})
    for family in families:
        subset = [r for r in rows if r[0] == family]
        proj = np.asarray([r[5]["projection-tuned"][0] for r in subset])
        cells = []
        for base in ("simulated-annealing", "bp-tuned", "icm"):
            other = np.asarray([r[5][base][0] for r in subset])
            mean, low, high = paired_interval(proj - other)
            tag = "win" if high < 0 else ("loss" if low > 0 else "tie")
            cells.append(f"vs {base}: {mean:+.1f} [{low:+.1f},{high:+.1f}] {tag}")
        wins = sum(
            1 for r in subset
            if min(names, key=lambda k: r[5][k][0]) == "projection-tuned"
        )
        lines.append(f"- **{family}** ({len(subset)} instances, projection best on {wins}): "
                     + "; ".join(cells))

    lines += [
        "",
        "## Reading",
        "",
        "These are published instances with published topologies, so the "
        "structure is real even where the Potts objective is constructed on top "
        "of it. If the q=2 rows lose and the q>=4 rows win, the crossover rule "
        "survives contact with real data; if the pattern breaks, the rule was an "
        "artifact of the synthetic generator and must be narrowed. Either way "
        "the outcome is recorded before any domain is promoted from targeted to "
        "claimed.",
    ]

    report_dir = args.output_dir / "reports"
    data_dir = args.output_dir / "data"
    for d in (report_dir, data_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "real_instances.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("family,instance,nodes,edges,q,method,energy,wall_ms\n")
        for family, inst, n, m, q, res in rows:
            for name in names:
                e, w = res[name]
                h.write(f"{family},{inst},{n},{m},{q},{name},{e:.4f},{w:.4f}\n")
    (report_dir / "real_instances.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
