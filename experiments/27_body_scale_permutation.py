#!/usr/bin/env python3
"""Body-scale sweep: is the 12-port dodecahedron body practical to solve?

Experiment 10 (`results/reports/body_algebra_report.md`) measured one
projection algebra from 2 to 20 ports and found the **dodecahedron-face-12**
body optimal by the meaningful figure of merit, `states / port = 5.00` — 12
ports carrying 60 rotational states, minimum distance 10, 4 guaranteed
corrected port errors, 2 separating sensors. Its §4 also recorded that a group
relation between two bodies is a *permutation*, costing `q` accumulations
instead of `q^2` multiply-accumulates.

That leaves a question experiment 10 could not answer: a q=60 body is far above
the q>=4 crossover where the projection solver beats simulated annealing (see
`sdk/benchmarks/bench_q_sweep.py`), but is it *affordable*? A dense solver pays
q^2 per edge, so q=60 costs 3600 per edge — 900x the q=2 coin.

This experiment measures both halves on the real body state counts:

1. **Cost**: dense factor solver vs the permutation solver
   (`src/nspc/permutation_solver.py`), measuring wall time, CPU time and factor
   memory as q grows to the dodecahedron's 60 states.
2. **Quality**: projection vs simulated annealing at each body scale, to check
   the q-crossover advantage still holds at q=60 where the optimal body lives.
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

from nspc.baselines import paired_interval, simulated_annealing
from nspc.factor_solver import Factor, FactorModel, total_energy
from nspc.fast_solver import solve_factor_model_fast
from nspc.permutation_solver import PermutationModel, solve_permutation_model

# (label, rotational states) from results/reports/body_algebra_report.md
BODIES = [
    ("coin-2", 2),
    ("trapezohedron-10", 10),
    ("tetrahedron-4", 12),
    ("cube-face-6", 24),
    ("dodecahedron-face-12", 60),
]


def build_pair(n: int, q: int, degree_extra: int, penalty: float, seed: int):
    """A frustrated group-relation network, built once as both model forms."""
    rng = np.random.default_rng(seed)
    edges = [(i, i + 1) for i in range(n - 1)]
    while len(edges) < (n - 1) + degree_extra:
        i, j = int(rng.integers(0, n)), int(rng.integers(0, n))
        if i != j and (min(i, j), max(i, j)) not in edges:
            edges.append((min(i, j), max(i, j)))
    perms = np.stack([rng.permutation(q) for _ in edges])
    unary = rng.standard_normal((n, q)) * 0.1

    factors = []
    for k, (i, j) in enumerate(edges):
        table = np.full((q, q), penalty, dtype=np.float64)
        table[np.arange(q), perms[k]] = 0.0
        factors.append(Factor(variables=(i, j), energy=table))
    dense = FactorModel(n, q, unary, factors, name=f"body-q{q}")

    permutation = PermutationModel(
        variable_count=n,
        local_states=q,
        unary_energy=unary,
        left=np.array([i for i, _ in edges]),
        right=np.array([j for _, j in edges]),
        permutations=perms,
        penalties=np.full(len(edges), penalty),
        name=f"body-q{q}-perm",
    )
    return dense, permutation


def measure(run, repeats: int) -> tuple[float, float]:
    run()
    wall = []
    for _ in range(repeats):
        t = time.perf_counter()
        run()
        wall.append(time.perf_counter() - t)
    cpu_total, iters = 0.0, 0
    c0 = time.process_time()
    while cpu_total < 0.25:
        run()
        iters += 1
        cpu_total = time.process_time() - c0
    return statistics.median(wall) * 1000.0, cpu_total / iters * 1000.0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instances", type=int, default=6)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--variables", type=int, default=40)
    parser.add_argument("--extra-edges", type=int, default=40)
    parser.add_argument("--rounds", type=int, default=40)
    parser.add_argument("--restarts", type=int, default=3)
    parser.add_argument("--seed", type=int, default=17017)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    rows = []
    for label, q in BODIES:
        pairs = [
            build_pair(args.variables, q, args.extra_edges, 1.0, args.seed + k)
            for k in range(args.instances)
        ]

        dense_w, dense_c, perm_w, perm_c = [], [], [], []
        e_dense, e_perm, e_sa = [], [], []
        for dense, permutation in pairs:
            hd: dict[str, np.ndarray] = {}
            hp: dict[str, np.ndarray] = {}

            def run_dense(m=dense, h=hd):
                h["s"] = solve_factor_model_fast(
                    m, rounds=args.rounds, restarts=args.restarts, seed=1
                ).states

            def run_perm(m=permutation, h=hp):
                h["s"] = solve_permutation_model(
                    m, rounds=args.rounds, restarts=args.restarts, seed=1
                ).states

            w, c = measure(run_dense, args.repeats)
            dense_w.append(w)
            dense_c.append(c)
            w, c = measure(run_perm, args.repeats)
            perm_w.append(w)
            perm_c.append(c)

            e_dense.append(total_energy(dense, hd["s"]))
            e_perm.append(total_energy(dense, hp["s"]))
            sa_states, _ = simulated_annealing(dense, sweeps=25, restarts=2, seed=1)
            e_sa.append(total_energy(dense, sa_states))

        dense_bytes = pairs[0][0].pairwise_energy.nbytes
        perm_bytes = pairs[0][1].factor_bytes()
        rows.append({
            "body": label,
            "q": q,
            "dense_wall": statistics.median(dense_w),
            "dense_cpu": statistics.median(dense_c),
            "perm_wall": statistics.median(perm_w),
            "perm_cpu": statistics.median(perm_c),
            "dense_bytes": dense_bytes,
            "perm_bytes": perm_bytes,
            "e_dense": statistics.mean(e_dense),
            "e_perm": statistics.mean(e_perm),
            "e_sa": statistics.mean(e_sa),
            "paired_vs_sa": paired_interval(np.asarray(e_perm) - np.asarray(e_sa)),
        })

    lines = [
        "# Body-scale sweep: dense vs permutation factors, up to the dodecahedron",
        "",
        f"{args.instances} instances per body, {args.variables} bodies per "
        f"network, {args.extra_edges} extra edges (frustrated), "
        f"{args.rounds} rounds x {args.restarts} restarts, single thread, "
        f"median of {args.repeats} repeats. State counts are the rotation-group "
        "orders measured in experiment 10.",
        "",
        "## Cost: exploiting the permutation structure",
        "",
        "| body | q | dense wall | perm wall | speedup | dense factors | perm factors | memory saved |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in rows:
        lines.append(
            f"| `{r['body']}` | {r['q']} | {r['dense_wall']:.1f} ms | "
            f"{r['perm_wall']:.1f} ms | {r['dense_wall']/r['perm_wall']:.2f}x | "
            f"{r['dense_bytes']/1024:.1f} KiB | {r['perm_bytes']/1024:.1f} KiB | "
            f"{r['dense_bytes']/r['perm_bytes']:.1f}x |"
        )

    lines += [
        "",
        "## Quality at each body scale (mean reached energy, lower better)",
        "",
        "| body | q | projection (perm) | projection (dense) | simulated-annealing | paired proj-SA |",
        "| --- | ---: | ---: | ---: | ---: | :-- |",
    ]
    for r in rows:
        mean, low, high = r["paired_vs_sa"]
        verdict = "projection" if high < 0 else ("SA" if low > 0 else "tie")
        lines.append(
            f"| `{r['body']}` | {r['q']} | {r['e_perm']:.2f} | {r['e_dense']:.2f} | "
            f"{r['e_sa']:.2f} | {mean:+.2f} [{low:+.2f},{high:+.2f}] {verdict} |"
        )

    dodeca = next(r for r in rows if r["q"] == 60)
    lines += [
        "",
        "## Reading",
        "",
        f"The dodecahedron body (12 ports, 60 states, the `states/port = 5.00` "
        f"optimum of experiment 10) is solvable at "
        f"{dodeca['perm_wall']:.1f} ms with permutation factors versus "
        f"{dodeca['dense_wall']:.1f} ms dense "
        f"({dodeca['dense_wall']/dodeca['perm_wall']:.2f}x), storing "
        f"{dodeca['perm_bytes']/1024:.1f} KiB of factors instead of "
        f"{dodeca['dense_bytes']/1024:.1f} KiB "
        f"({dodeca['dense_bytes']/dodeca['perm_bytes']:.0f}x less).",
        "",
        "The two results compose: experiment 10 chose this body for its "
        "representation efficiency, the q sweep showed the solver's advantage "
        "grows with q, and the permutation fast path removes the q^2 penalty "
        "that would otherwise make a 60-state body expensive. Group structure "
        "is not only a coding property of the body — it is a solver "
        "optimization, and the same one in hardware, where a permutation is "
        "routing rather than arithmetic.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for d in (data_dir, report_dir, figure_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "body_scale_permutation.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("body,q,dense_wall_ms,perm_wall_ms,dense_cpu_ms,perm_cpu_ms,"
                "dense_factor_bytes,perm_factor_bytes,energy_perm,energy_dense,energy_sa\n")
        for r in rows:
            h.write(
                f"{r['body']},{r['q']},{r['dense_wall']:.4f},{r['perm_wall']:.4f},"
                f"{r['dense_cpu']:.4f},{r['perm_cpu']:.4f},{r['dense_bytes']},"
                f"{r['perm_bytes']},{r['e_perm']:.4f},{r['e_dense']:.4f},{r['e_sa']:.4f}\n"
            )
    (report_dir / "body_scale_permutation.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    qs = [r["q"] for r in rows]
    axes[0].plot(qs, [r["dense_wall"] for r in rows], marker="o", label="dense factors")
    axes[0].plot(qs, [r["perm_wall"] for r in rows], marker="s", label="permutation factors")
    axes[0].set_xlabel("body states q")
    axes[0].set_ylabel("wall time (ms)")
    axes[0].set_title("Solve cost vs body state count")
    axes[0].legend(fontsize=8)
    axes[1].plot(qs, [r["dense_bytes"] / 1024 for r in rows], marker="o", label="dense")
    axes[1].plot(qs, [r["perm_bytes"] / 1024 for r in rows], marker="s", label="permutation")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("body states q")
    axes[1].set_ylabel("factor memory (KiB, log)")
    axes[1].set_title("Factor storage vs body state count")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(figure_dir / "body_scale_permutation.png", dpi=150)
    plt.close(fig)

    print("\n".join(lines))


if __name__ == "__main__":
    main()
