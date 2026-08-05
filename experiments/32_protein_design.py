#!/usr/bin/env python3
"""Protein design on a fixed backbone: heterogeneity AND real frustration.

Experiment 31 found real side-chain *prediction* is heterogeneous but not hard
-- every competent method reaches the same optimum, because a native sequence
already fits its own backbone and real steric tables are sparse. The remaining
hypothesis was that this method needs heterogeneity **and** genuine
frustration together, and that protein *design* -- where the amino acid at each
position is also chosen -- supplies both.

This experiment builds that problem from real structures only:

- **A side-chain library is harvested from the PDB files themselves.** For
  every residue in every structure, its side-chain atoms are recorded in the
  local orthonormal frame built from that residue's own N, CA and CB, grouped
  by amino acid type. These are real conformations, not idealized ones.
- **At each design position, a candidate is (amino acid type, rotation).** A
  candidate is placed by transforming a harvested template into that
  position's own frame, then rotating about its CA->CB axis. Grafting a
  non-native side chain onto a backbone optimized for a different one creates
  real conflicts -- the frustration experiment 31 lacked.
- **Energies are steric overlaps** between placed atom clouds (pairwise) and
  against the fixed backbone (unary), exactly as in experiment 31, so the two
  experiments differ only in the candidate set.

Honest scope: this is a steric-packing design model. It has no electrostatics,
solvation, or hydrophobic-burial term, so it is not a Rosetta-grade design
objective. It is a genuinely frustrated, genuinely heterogeneous, real-geometry
instance family -- which is what the hypothesis needs to be tested against.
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

from nspc.baselines import (
    loopy_min_sum_tuned,
    multi_start_icm,
    paired_interval,
    projection_tuned,
    simulated_annealing,
)
from nspc.factor_solver import Factor, FactorModel, total_energy

_EXP = Path(__file__).resolve().parents[0] / "31_pdb_rotamer_packing.py"
_spec = importlib.util.spec_from_file_location("pdb_rotamer_packing", _EXP)
_pdb = importlib.util.module_from_spec(_spec)
sys.modules["pdb_rotamer_packing"] = _pdb
_spec.loader.exec_module(_pdb)


def local_frame(n_atom: np.ndarray, ca: np.ndarray, cb: np.ndarray) -> np.ndarray:
    """Orthonormal frame from a residue's own N, CA, CB (columns e1,e2,e3)."""
    e1 = cb - ca
    e1 = e1 / np.linalg.norm(e1)
    v = n_atom - ca
    e2 = v - (v @ e1) * e1
    norm = np.linalg.norm(e2)
    if norm < 1e-8:
        raise ValueError("degenerate residue frame")
    e2 = e2 / norm
    e3 = np.cross(e1, e2)
    return np.stack([e1, e2, e3], axis=1)


def harvest_library(paths: list[Path], min_atoms: int = 2) -> dict[str, list[np.ndarray]]:
    """Collect real side-chain conformations in local coordinates, by residue type."""
    library: dict[str, list[np.ndarray]] = {}
    for path in paths:
        residues, _backbone = _pdb.parse_pdb(path)
        for (resname, _resseq), entry in residues.items():
            side = np.asarray(entry["side"], dtype=np.float64)
            if entry["CA"] is None or entry["CB"] is None or len(side) < min_atoms:
                continue
            if entry.get("N") is None:
                continue
            try:
                frame = local_frame(entry["N"], entry["CA"], entry["CB"])
            except ValueError:
                continue
            local = (side - entry["CA"]) @ frame  # world -> local
            library.setdefault(resname, []).append(local)
    return library


def build_design_instance(
    path: Path,
    library: dict[str, list[np.ndarray]],
    types_per_position: int,
    rotations: int,
    contact_cutoff: float,
    radius: float,
    seed: int,
) -> tuple[FactorModel, dict]:
    rng = np.random.default_rng(seed)
    residues, backbone_list = _pdb.parse_pdb(path)
    backbone = np.asarray(backbone_list, dtype=np.float64)

    positions = []
    for (resname, resseq), entry in sorted(residues.items(), key=lambda kv: kv[0][1]):
        if entry["CA"] is None or entry["CB"] is None or entry.get("N") is None:
            continue
        try:
            frame = local_frame(entry["N"], entry["CA"], entry["CB"])
        except ValueError:
            continue
        positions.append((resname, resseq, entry["CA"], entry["CB"], frame))

    n = len(positions)
    if n < 4:
        raise ValueError(f"{path.name}: too few design positions ({n})")

    # a fixed alphabet of harvested types, largest side chains first so the
    # design problem is genuinely tight rather than trivially satisfiable
    types = sorted(library, key=lambda t: -np.mean([len(c) for c in library[t]]))
    types = types[:types_per_position]
    q = len(types) * rotations

    candidates: list[list[np.ndarray]] = []
    for _resname, _resseq, ca, cb, frame in positions:
        axis = cb - ca
        per_position = []
        for t in types:
            template = library[t][rng.integers(0, len(library[t]))]
            placed = ca + template @ frame.T  # local -> this position's world
            for r in range(rotations):
                angle = r * (2.0 * np.pi / rotations)
                per_position.append(_pdb._rotate(placed, cb, axis, angle))
        candidates.append(per_position)

    unary = np.zeros((n, q), dtype=np.float64)
    for i in range(n):
        for a in range(q):
            unary[i, a] = _pdb._overlap(candidates[i][a], backbone, radius)

    cbs = np.asarray([p[3] for p in positions])
    factors = []
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(cbs[i] - cbs[j]) > contact_cutoff:
                continue
            table = np.zeros((q, q), dtype=np.float64)
            for a in range(q):
                for b in range(q):
                    table[a, b] = _pdb._overlap(candidates[i][a], candidates[j][b], radius)
            if table.max() <= 0.0:
                continue
            factors.append(Factor((i, j), table))

    model = FactorModel(n, q, unary, factors, name=f"{path.stem}-design-q{q}")
    distinct = len({f.energy.tobytes() for f in factors})
    # frustration proxy: fraction of state pairs that clash on a typical edge
    if factors:
        clash_fraction = float(np.mean([(f.energy > 0).mean() for f in factors]))
    else:
        clash_fraction = 0.0
    info = {
        "positions": n,
        "q": q,
        "types": len(types),
        "contacts": len(factors),
        "heterogeneity": distinct / max(len(factors), 1),
        "clash_fraction": clash_fraction,
    }
    return model, info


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
    parser.add_argument("--pdb-dir", type=Path, required=True)
    parser.add_argument("--types", type=int, default=4)
    parser.add_argument("--rotations", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--contact-cutoff", type=float, default=9.0)
    parser.add_argument("--radius", type=float, default=3.6)
    parser.add_argument("--seed", type=int, default=27027)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    paths = sorted(args.pdb_dir.glob("*.pdb"))
    library = harvest_library(paths)
    print(f"harvested {sum(len(v) for v in library.values())} side-chain "
          f"conformations across {len(library)} residue types")

    names = list(METHODS)
    rows = []
    for path in paths:
        try:
            model, info = build_design_instance(
                path, library, args.types, args.rotations,
                args.contact_cutoff, args.radius, args.seed,
            )
        except ValueError as exc:
            print(f"skip {path.name}: {exc}")
            continue
        result = {}
        for name, fn in METHODS.items():
            holder: dict[str, np.ndarray] = {}

            def run(f=fn, m=model, h=holder):
                h["s"] = f(m)

            wall = _median_time(run, args.repeats) * 1000.0
            result[name] = (total_energy(model, holder["s"]), wall)
        rows.append((path.stem, info, result))
        print(f"{path.stem}: {info['positions']} positions, q={info['q']}, "
              f"{info['contacts']} contacts, heterogeneity "
              f"{info['heterogeneity']:.2f}, clash fraction "
              f"{info['clash_fraction']:.2f}")

    lines = [
        "# Protein design on a fixed backbone",
        "",
        "Side-chain library harvested from the PDB files themselves (real "
        "conformations in each residue's own N/CA/CB frame); at every position "
        "a candidate is (harvested amino-acid type, rotation about the real "
        "CA-CB axis). Grafting non-native side chains onto a backbone creates "
        "genuine conflicts, which is the frustration experiment 31 lacked. "
        "Energies are steric overlaps, as in experiment 31 -- the two "
        "experiments differ only in the candidate set. Steric-only objective, "
        "not a Rosetta-grade design force field.",
        "",
        "## Instances",
        "",
        "| structure | positions | q | contacts | heterogeneity | clash fraction |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for stem, info, _res in rows:
        lines.append(
            f"| `{stem}` | {info['positions']} | {info['q']} | {info['contacts']} | "
            f"{info['heterogeneity']:.2f} | {info['clash_fraction']:.2f} |"
        )

    lines += [
        "",
        "## Reached energy (lower better)",
        "",
        "| structure | projection | SA | icm | bp-tuned | best |",
        "| --- | ---: | ---: | ---: | ---: | :-- |",
    ]
    for stem, _info, res in rows:
        best = min(names, key=lambda k: res[k][0])
        lines.append(
            f"| `{stem}` | {res['projection-tuned'][0]:.2f} | "
            f"{res['simulated-annealing'][0]:.2f} | {res['icm'][0]:.2f} | "
            f"{res['bp-tuned'][0]:.2f} | "
            f"{'**projection**' if best == 'projection-tuned' else best} |"
        )

    lines += ["", "## Paired verdict across structures", ""]
    proj = np.asarray([r[2]["projection-tuned"][0] for r in rows])
    wins = sum(1 for r in rows if min(names, key=lambda k: r[2][k][0]) == "projection-tuned")
    for base in ("simulated-annealing", "icm", "bp-tuned"):
        other = np.asarray([r[2][base][0] for r in rows])
        mean, low, high = paired_interval(proj - other)
        tag = "win" if high < 0 else ("loss" if low > 0 else "tie")
        rel = 100.0 * mean / max(float(np.mean(other)), 1e-9)
        lines.append(
            f"- vs `{base}`: {mean:+.2f} [{low:+.2f}, {high:+.2f}] "
            f"({rel:+.2f}% of its energy) -- **{tag}**"
        )
    lines += [
        "",
        f"Projection reached the lowest energy on {wins}/{len(rows)} structures.",
        "",
        "## Reading",
        "",
        "This family has both properties the hypothesis requires: heterogeneous "
        "per-pair tables from real geometry, and real frustration from grafting "
        "non-native side chains (see the clash fraction column against "
        "experiment 31's sparse real tables). If the advantage appears here it "
        "is the first real-instance support for the domain claim; if it does "
        "not, the synthetic margins have failed to reproduce on every real "
        "family tested and the honest description remains competitiveness.",
    ]

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    for d in (data_dir, report_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "protein_design.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("structure,positions,q,contacts,heterogeneity,clash_fraction,method,energy,wall_ms\n")
        for stem, info, res in rows:
            for name in names:
                e, w = res[name]
                h.write(
                    f"{stem},{info['positions']},{info['q']},{info['contacts']},"
                    f"{info['heterogeneity']:.4f},{info['clash_fraction']:.4f},"
                    f"{name},{e:.4f},{w:.4f}\n"
                )
    (report_dir / "protein_design.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print()
    print("\n".join(lines))


if __name__ == "__main__":
    main()
