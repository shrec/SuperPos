#!/usr/bin/env python3
"""An advantage law: predict the win from the instance, then test the prediction.

Every domain verdict so far in this repository was obtained by running the
benchmark. That is not a law — it says where the method won, not where it will
win next. This experiment attempts the law: fit a simple, readable rule mapping
cheap instance descriptors to the measured advantage, then **test it on
instance families it was not fitted on**.

Method, deliberately structured so it can fail:

1. **Fit set — synthetic only.** A grid over heterogeneity x frustration x q,
   generated so the descriptors vary independently. Each instance gets its
   descriptors (`src/nspc/descriptors.py`, computed without solving) and its
   measured advantage: the paired energy difference against the best baseline,
   normalized by that baseline's energy.
2. **A readable rule**, not a black box: least squares on the two descriptors
   the earlier experiments implicated (heterogeneity, frustration) plus their
   product, so the fitted coefficients can be read as a statement about the
   mechanism.
3. **Held-out test — real instances only.** Real Potts on DIMACS topologies,
   real MaxCut, real PDB packing and real PDB protein design. None of these
   are in the fit. The law predicts each family's advantage sign and rough
   magnitude before the measurement is compared.

A law that only reproduces its training set is worth nothing here, so the
report leads with the held-out result.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import statistics
import sys
from pathlib import Path

import numpy as np

from nspc.baselines import multi_start_icm, projection_tuned, simulated_annealing
from nspc.descriptors import describe
from nspc.factor_solver import Factor, FactorModel, total_energy

_HERE = Path(__file__).resolve().parents[0]


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, _HERE / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


_real = _load("real_instances", "29_real_instances.py")
_pdb = _load("pdb_rotamer_packing", "31_pdb_rotamer_packing.py")
_design = _load("protein_design", "32_protein_design.py")


def synthetic(n, q, edges_extra, heterogeneity, forbidden_fraction, seed):
    """Grid instance: heterogeneity and frustration set independently."""
    rng = np.random.default_rng(seed)
    edges = [(i, i + 1) for i in range(n - 1)]
    while len(edges) < (n - 1) + edges_extra:
        i, j = int(rng.integers(0, n)), int(rng.integers(0, n))
        if i != j and (min(i, j), max(i, j)) not in edges:
            edges.append((min(i, j), max(i, j)))
    forbidden = max(1, int(round(forbidden_fraction * q * q)))

    def table():
        t = np.zeros((q, q))
        t.reshape(-1)[rng.choice(q * q, forbidden, replace=False)] = 1.0
        return t

    common = table()
    factors = [
        Factor((i, j), table() if rng.random() < heterogeneity else common)
        for i, j in edges
    ]
    unary = rng.standard_normal((n, q)) * 0.05
    return FactorModel(n, q, unary, factors, name="grid")


def advantage(model: FactorModel) -> float:
    """Paired advantage: (best baseline - projection) / |best baseline|, in %."""
    proj = total_energy(model, projection_tuned(model, rounds=40, restarts=3, seed=1)[0])
    baselines = [
        total_energy(model, simulated_annealing(model, sweeps=90, restarts=2, seed=1)[0]),
        total_energy(model, multi_start_icm(model, restarts=12, max_sweeps=40, seed=1)[0]),
    ]
    best = min(baselines)
    scale = max(abs(best), 1e-9)
    return 100.0 * (best - proj) / scale


def fit_law(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Least squares with intercept; returns coefficients."""
    design = np.column_stack([np.ones(len(X)), X])
    coeffs, *_ = np.linalg.lstsq(design, y, rcond=None)
    return coeffs


def features(d) -> list[float]:
    return [d.heterogeneity, d.frustration, d.heterogeneity * d.frustration]


FEATURE_NAMES = ["heterogeneity", "frustration", "heterogeneity x frustration"]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb-dir", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--variables", type=int, default=60)
    parser.add_argument("--seed", type=int, default=41041)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    # ---------- fit set: synthetic grid ----------
    fit_rows = []
    for het in (0.0, 0.25, 0.5, 0.75, 1.0):
        for frac in (0.15, 0.35, 0.55):
            for q in (4, 8, 12):
                model = synthetic(args.variables, q, 90, het, frac, args.seed + q)
                d = describe(model)
                fit_rows.append((f"grid-h{het}-f{frac}-q{q}", d, advantage(model)))
    X = np.array([features(d) for _n, d, _a in fit_rows])
    y = np.array([a for _n, _d, a in fit_rows])
    coeffs = fit_law(X, y)
    predicted_fit = np.column_stack([np.ones(len(X)), X]) @ coeffs
    fit_r2 = 1.0 - float(((y - predicted_fit) ** 2).sum() / max(((y - y.mean()) ** 2).sum(), 1e-12))

    def predict(d) -> float:
        return float(coeffs[0] + np.dot(coeffs[1:], features(d)))

    # ---------- held-out set: real instances only ----------
    held = []

    for path in sorted(args.data_dir.glob("*.col")):
        n, edges = _real.read_dimacs_col(path)
        for q in (4, 8):
            model = _real.potts_model(n, edges, q, seed=1)
            held.append((f"potts-{path.stem}-q{q}", describe(model), advantage(model)))

    for path in sorted(args.data_dir.glob("G*.txt")):
        n, edges = _real.read_gset(path)
        model = _real.maxcut_model(n, edges)
        held.append((f"maxcut-{path.stem}", describe(model), advantage(model)))

    pdb_paths = sorted(args.pdb_dir.glob("*.pdb"))[:6]
    for path in pdb_paths:
        try:
            model, _info = _pdb.build_instance(path, 8, 8.0, 3.2)
        except ValueError:
            continue
        held.append((f"packing-{path.stem}", describe(model), advantage(model)))

    library = _design.harvest_library(pdb_paths)
    for path in pdb_paths:
        try:
            model, _info = _design.build_design_instance(
                path, library, 4, 4, 9.0, 3.6, seed=1
            )
        except ValueError:
            continue
        held.append((f"design-{path.stem}", describe(model), advantage(model)))

    pred = np.array([predict(d) for _n, d, _a in held])
    actual = np.array([a for _n, _d, a in held])
    sign_ok = int(np.sum(np.sign(pred) == np.sign(actual)))
    corr = float(np.corrcoef(pred, actual)[0, 1]) if len(held) > 2 else float("nan")
    mae = float(np.mean(np.abs(pred - actual)))
    held_r2 = 1.0 - float(((actual - pred) ** 2).sum()
                          / max(((actual - actual.mean()) ** 2).sum(), 1e-12))

    lines = [
        "# An advantage law: fitted on synthetic, tested on real",
        "",
        "The law predicts the projection solver's advantage -- paired energy "
        "difference against the best of simulated annealing and multi-start "
        "ICM, as a percentage of that baseline -- from descriptors computed "
        "from the instance *without solving it* "
        "(`src/nspc/descriptors.py`). It is fitted on a synthetic grid only "
        "and tested on real instance families it never saw.",
        "",
        "## The fitted law",
        "",
        "```",
        f"advantage(%) = {coeffs[0]:+.2f}",
    ]
    for name, c in zip(FEATURE_NAMES, coeffs[1:]):
        lines.append(f"               {c:+.2f} * {name}")
    lines += [
        "```",
        "",
        f"Fit quality on the synthetic grid it was trained on: R^2 = {fit_r2:.3f} "
        f"({len(fit_rows)} instances).",
        "",
        "## Held-out test on real instances (the part that matters)",
        "",
        f"- families: real Potts, real MaxCut, real PDB packing, real PDB design",
        f"- instances: {len(held)}",
        f"- **sign predicted correctly: {sign_ok}/{len(held)}**",
        f"- correlation predicted vs measured: **{corr:+.3f}**",
        f"- mean absolute error: {mae:.2f} percentage points",
        f"- held-out R^2: {held_r2:+.3f}",
        "",
        "| instance | heterogeneity | frustration | predicted | measured |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for (name, d, a), p in zip(held, pred):
        lines.append(
            f"| `{name}` | {d.heterogeneity:.2f} | {d.frustration:.2f} | "
            f"{p:+.2f}% | {a:+.2f}% |"
        )

    lines += [
        "",
        "## Reading",
        "",
        "A law is only worth the predictions it makes on data it has not seen. "
        "The held-out numbers above, not the fit quality, decide whether this "
        "one is real. If the sign is predicted reliably the descriptors capture "
        "the mechanism well enough to serve as an admission test for new "
        "domains; if the magnitude is also close, the law is quantitative. If "
        "neither holds, the descriptors are the wrong ones and the honest "
        "conclusion is that the advantage is not yet predictable from cheap "
        "instance properties.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    for d in (data_dir, report_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "advantage_law.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("split,instance,q,variables,edges,density,heterogeneity,frustration,"
                "tension,predicted,measured\n")
        for name, d, a in fit_rows:
            h.write(f"fit,{name},{d.q},{d.variables},{d.edges},{d.density:.3f},"
                    f"{d.heterogeneity:.4f},{d.frustration:.4f},{d.tension:.4f},"
                    f"{predict(d):.4f},{a:.4f}\n")
        for (name, d, a), p in zip(held, pred):
            h.write(f"heldout,{name},{d.q},{d.variables},{d.edges},{d.density:.3f},"
                    f"{d.heterogeneity:.4f},{d.frustration:.4f},{d.tension:.4f},"
                    f"{p:.4f},{a:.4f}\n")
    (report_dir / "advantage_law.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
