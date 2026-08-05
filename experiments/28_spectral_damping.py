#!/usr/bin/env python3
"""Spectral stability: derive the damping instead of guessing it.

The solver's damping factor has been 0.4 by convention since the first
experiment. This experiment replaces that guess with an analysis in the
Laplace/z-transform family, and then measures whether the derived value is
actually better.

**Theory.** One relaxation round is a nonlinear map on the belief vector.
Linearizing around a fixed point, the damped update

    b_{t+1} = (1 - d) b_t + d M b_t

has, per eigenvalue `mu` of the linearized response `M`, the z-domain pole

    z(mu) = (1 - d) + d mu

The iteration is stable iff every `|z(mu)| < 1`. The dangerous mode is the
most negative real `mu` (anti-aligned neighbour feedback), which is what makes
undamped synchronous updates oscillate — the exact failure mode measured for
hard synchronous updates in experiment 03 and for loopy BP on frustrated
graphs in experiments 22-23. Requiring `z(mu_min) > -1` gives

    d < 2 / (1 - mu_min)

The linearized response of the mean-field update scales with the coupling
strength and the graph's spectral radius, so `mu_min ~ -rho * w / T`, i.e. the
stability-limited damping is a computable function of the instance and the
temperature schedule rather than a constant.

**Measurement.** For each instance we compute the graph spectral radius,
derive the stability-limited damping, and compare reached energy at equal
wall-clock against the conventional 0.4 and a damping sweep — so the theory is
accepted only if it wins on the same paired-CI terms as everything else here.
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

from nspc.baselines import paired_interval
from nspc.factor_solver import FactorModel, total_energy
from nspc.fast_solver import solve_factor_model_fast

_FP = Path(__file__).resolve().parents[0] / "22_frustrated_packing.py"
_spec = importlib.util.spec_from_file_location("frustrated_packing", _FP)
_fp = importlib.util.module_from_spec(_spec)
sys.modules["frustrated_packing"] = _fp
_spec.loader.exec_module(_fp)


def adjacency_spectral_radius(model: FactorModel) -> float:
    """Largest eigenvalue magnitude of the interaction graph adjacency."""
    n = model.variable_count
    adjacency = np.zeros((n, n), dtype=np.float64)
    for k in range(len(model.pairwise_left)):
        i, j = int(model.pairwise_left[k]), int(model.pairwise_right[k])
        weight = float(np.abs(model.pairwise_energy[k]).max())
        adjacency[i, j] = weight
        adjacency[j, i] = weight
    if n == 0:
        return 0.0
    return float(np.max(np.abs(np.linalg.eigvalsh(adjacency))))


def stability_damping(model: FactorModel, temperature: float, safety: float = 0.7) -> float:
    """Damping from the z-domain stability bound d < 2 / (1 - mu_min).

    The linearized response magnitude is estimated as rho * w / (q * T): the
    spectral radius scales the neighbour feedback, the temperature divides it
    (the softmax slope), and the local normalization spreads it over q states.
    `safety` keeps the pole inside the unit circle rather than on it.
    """
    rho = adjacency_spectral_radius(model)
    q = model.local_states
    mu_min = -rho / (q * max(temperature, 1e-9))
    bound = 2.0 / (1.0 - mu_min)
    return float(np.clip(safety * bound, 0.02, 1.0))


def _median_time(run, repeats: int) -> float:
    run()
    xs = []
    for _ in range(repeats):
        t = time.perf_counter()
        run()
        xs.append(time.perf_counter() - t)
    return statistics.median(xs)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instances", type=int, default=16)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--variables", type=int, default=80)
    parser.add_argument("--q", type=int, default=8)
    parser.add_argument("--clash-prob", type=float, default=0.5)
    parser.add_argument("--rounds", type=int, default=40)
    parser.add_argument("--restarts", type=int, default=4)
    parser.add_argument("--seed", type=int, default=19019)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    sweep = (0.1, 0.2, 0.4, 0.6, 0.8, 1.0)
    models = [
        _fp.frustrated_instance(args.variables, args.q, 2, 120, args.clash_prob, args.seed + k)
        for k in range(args.instances)
    ]

    # geometric-mean temperature of the schedule the solver actually runs
    mid_temperature = float(np.sqrt(3.0 * 0.02))
    derived = [stability_damping(m, mid_temperature) for m in models]

    energies: dict[str, list[float]] = {f"d={d}": [] for d in sweep}
    energies["derived"] = []
    walls: dict[str, list[float]] = {k: [] for k in energies}

    for model, d_derived in zip(models, derived):
        for label, d in [(f"d={d}", d) for d in sweep] + [("derived", d_derived)]:
            holder: dict[str, np.ndarray] = {}

            def run(m=model, damping=d, h=holder):
                h["r"] = solve_factor_model_fast(
                    m, rounds=args.rounds, restarts=args.restarts,
                    damping=damping, seed=1
                )

            walls[label].append(_median_time(run, args.repeats) * 1000.0)
            energies[label].append(total_energy(model, holder["r"].states))

    best_fixed = min(
        (f"d={d}" for d in sweep), key=lambda k: statistics.mean(energies[k])
    )

    lines = [
        "# Spectral damping: deriving the damping factor instead of guessing it",
        "",
        f"{args.instances} frustrated packing instances, {args.variables} "
        f"variables, q={args.q}, clash {args.clash_prob}. "
        f"{args.rounds} rounds x {args.restarts} restarts, single thread, "
        f"median of {args.repeats} repeats. Lower energy is better.",
        "",
        f"Derived damping per instance: mean {statistics.mean(derived):.3f}, "
        f"range [{min(derived):.3f}, {max(derived):.3f}] — computed from each "
        "instance's graph spectral radius via the z-domain stability bound "
        "`d < 2 / (1 - mu_min)`, not tuned on the results.",
        "",
        "## Reached energy by damping",
        "",
        "| damping | mean energy | median wall (ms) |",
        "| --- | ---: | ---: |",
    ]
    for label in [f"d={d}" for d in sweep] + ["derived"]:
        lines.append(
            f"| `{label}` | {statistics.mean(energies[label]):.2f} | "
            f"{statistics.median(walls[label]):.1f} |"
        )

    lines += [
        "",
        "## Paired comparisons (derived minus fixed; negative = derived better)",
        "",
    ]
    derived_e = np.asarray(energies["derived"])
    for label in [f"d={d}" for d in sweep]:
        mean, low, high = paired_interval(derived_e - np.asarray(energies[label]))
        verdict = "derived better" if high < 0 else ("fixed better" if low > 0 else "tie")
        lines.append(f"- vs `{label}`: {mean:+.2f} [{low:+.2f}, {high:+.2f}] — {verdict}")

    mean, low, high = paired_interval(
        derived_e - np.asarray(energies["d=0.4"])
    )
    lines += [
        "",
        "## Reading",
        "",
        f"The conventional damping 0.4 was never derived; this experiment "
        f"computes one from each instance's own spectrum. Against the "
        f"convention the paired difference is {mean:+.2f} [{low:+.2f}, "
        f"{high:+.2f}]. The best fixed value on this family was "
        f"`{best_fixed}` ({statistics.mean(energies[best_fixed]):.2f}), so the "
        "derived rule is judged against the best the sweep can do, not only "
        "against the convention.",
        "",
        "This is the Laplace/z-transform family applied where it actually "
        "bites: the stability of a synchronous iteration. Damping is not a "
        "taste parameter — it is the pole placement that keeps the update map "
        "inside the unit circle, and the same analysis explains why undamped "
        "synchronous updates oscillate (experiment 03) and why loopy BP "
        "plateaus on frustrated graphs (experiments 22-23).",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for d in (data_dir, report_dir, figure_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "spectral_damping.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("damping_label,mean_energy,median_wall_ms\n")
        for label in [f"d={d}" for d in sweep] + ["derived"]:
            h.write(
                f"{label},{statistics.mean(energies[label]):.4f},"
                f"{statistics.median(walls[label]):.4f}\n"
            )
    (report_dir / "spectral_damping.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    fig, ax = plt.subplots(figsize=(7.5, 5))
    ax.plot(sweep, [statistics.mean(energies[f"d={d}"]) for d in sweep],
            marker="o", label="fixed damping")
    ax.axhline(statistics.mean(energies["derived"]), color="#a83232", linestyle="--",
               label=f"derived (mean d={statistics.mean(derived):.2f})")
    ax.set_xlabel("damping")
    ax.set_ylabel("mean reached energy (lower better)")
    ax.set_title("Damping sweep vs spectrally derived damping")
    ax.legend()
    fig.tight_layout()
    fig.savefig(figure_dir / "spectral_damping.png", dpi=150)
    plt.close(fig)

    print("\n".join(lines))


if __name__ == "__main__":
    main()
