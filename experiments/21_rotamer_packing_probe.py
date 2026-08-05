#!/usr/bin/env python3
"""Rotamer / side-chain packing probe: projection vs BP vs ICM vs greedy.

First scientific-domain probe (pharma / structural biology). Side-chain
packing is a canonical discrete Markov-random-field problem: each residue
picks one rotamer from a discrete library, pairwise clash energies penalize
colliding rotamers of spatially contacting residues, and belief propagation
is an established baseline in the field. This makes it the most direct place
to test whether SuperPos's BP-competitive-with-less-memory behavior transfers
to a real science problem.

Instances are synthetic but packing-shaped: a denser-than-tree contact graph
(sequence-local + long-range contacts), a planted clash-free native packing,
decoy clash-free pairs to create frustration, and noisy rotamer self-energies.
Not real PDB data; the harness accepts a real contact graph + clash tables
unchanged (drop-in contract documented in the report).

Because packing graphs are denser than the linguistic-slice family, this also
tests the hypothesis that the projection method's working-set advantage grows
with graph density (belief-per-node ~N*q vs BP's two messages per edge).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from nspc.baselines import (
    greedy_assign,
    loopy_min_sum,
    multi_start_icm,
    paired_interval,
    working_set_bytes,
)
from nspc.factor_solver import Factor, FactorModel, solve_factor_model, total_energy


def packing_instance(
    residues: int,
    rotamers: int,
    window: int,
    long_range: int,
    decoys_per_contact: int,
    self_energy_error: float,
    seed: int,
) -> tuple[FactorModel, np.ndarray]:
    """Planted clash-free packing with frustrating decoys and noisy self-energy."""
    rng = np.random.default_rng(seed)
    native = rng.integers(0, rotamers, size=residues)

    contacts: set[tuple[int, int]] = set()
    for i in range(residues):
        for j in range(i + 1, min(i + window + 1, residues)):
            contacts.add((i, j))
    added = 0
    while added < long_range:
        i, j = int(rng.integers(0, residues)), int(rng.integers(0, residues))
        if i != j and (min(i, j), max(i, j)) not in contacts:
            contacts.add((min(i, j), max(i, j)))
            added += 1
    contact_list = sorted(contacts)

    factors = []
    for i, j in contact_list:
        clash = np.ones((rotamers, rotamers), dtype=np.float64)
        clash[native[i], native[j]] = 0.0  # native packing is clash-free
        for _ in range(decoys_per_contact):
            a, b = int(rng.integers(0, rotamers)), int(rng.integers(0, rotamers))
            clash[a, b] = 0.0
        factors.append(Factor(variables=(i, j), energy=clash))

    unary = np.zeros((residues, rotamers), dtype=np.float64)
    for r in range(residues):
        if rng.random() < self_energy_error:
            wrong = (int(native[r]) + 1 + int(rng.integers(0, rotamers - 1))) % rotamers
            unary[r, wrong] = -0.5
        else:
            unary[r, native[r]] = -0.5

    model = FactorModel(
        variable_count=residues,
        local_states=rotamers,
        unary_energy=unary,
        factors=factors,
        name="rotamer-packing",
    )
    return model, native


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=12)
    parser.add_argument("--residues", type=int, default=80)
    parser.add_argument("--rotamers", type=int, default=4)
    parser.add_argument("--window", type=int, default=2)
    parser.add_argument("--long-range", type=int, default=120)
    parser.add_argument("--decoys", type=int, default=2)
    parser.add_argument("--seed", type=int, default=4041)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    error_levels = (0.3, 0.5)
    methods = ("projection", "loopy-bp", "icm", "greedy")

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for directory in (data_dir, report_dir, figure_dir):
        directory.mkdir(parents=True, exist_ok=True)

    rows: list[list[object]] = []
    accuracy: dict[tuple[str, float], list[float]] = {
        (m, e): [] for m in methods for e in error_levels
    }
    energy_gap: dict[tuple[str, float], list[float]] = {
        (m, e): [] for m in methods for e in error_levels
    }
    seconds: dict[str, list[float]] = {m: [] for m in methods}
    memory: dict[str, int] = {}
    degree_samples: list[float] = []

    for error in error_levels:
        for trial in range(args.trials):
            seed = args.seed + 1000 * int(error * 10) + trial
            model, native = packing_instance(
                args.residues, args.rotamers, args.window,
                args.long_range, args.decoys, error, seed,
            )
            native_energy = total_energy(model, native)
            degree_samples.append(2 * len(model.pairwise_left) / model.variable_count)

            outputs: dict[str, tuple[np.ndarray, float]] = {}
            projection = solve_factor_model(model, rounds=220, restarts=4, seed=seed)
            outputs["projection"] = (projection.states, projection.seconds)
            outputs["loopy-bp"] = loopy_min_sum(model, iterations=120)
            outputs["icm"] = multi_start_icm(model, restarts=24, max_sweeps=40, seed=seed)
            outputs["greedy"] = greedy_assign(model)

            for method in methods:
                states, wall = outputs[method]
                node_acc = float(np.mean(states == native))
                gap = total_energy(model, states) - native_energy
                accuracy[(method, error)].append(node_acc)
                energy_gap[(method, error)].append(gap)
                seconds[method].append(wall)
                memory[method] = working_set_bytes(model, method)
                rows.append([
                    method, error, trial, seed, args.residues, args.rotamers,
                    len(model.pairwise_left), node_acc, gap,
                    total_energy(model, states), wall,
                    working_set_bytes(model, method),
                ])

    csv_path = data_dir / "rotamer_packing_probe.csv"
    header = (
        "method,self_energy_error,trial,seed,residues,rotamers,contacts,"
        "native_accuracy,energy_gap_to_native,energy,seconds,working_set_bytes"
    )
    with csv_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(header + "\n")
        for row in rows:
            handle.write(",".join(str(v) for v in row) + "\n")
    print(f"wrote {csv_path}")

    avg_degree = float(np.mean(degree_samples))
    lines = [
        "# Rotamer Packing Probe (first scientific-domain probe)",
        "",
        f"Trials per error level: `{args.trials}`. Residues: `{args.residues}`, "
        f"rotamers: `{args.rotamers}`, mean contact degree: `{avg_degree:.1f}`. "
        f"Base seed: `{args.seed}`.",
        "",
        "Synthetic packing-shaped instances: denser-than-tree contact graph, "
        "planted clash-free native packing, decoy clash-free pairs for "
        "frustration, noisy rotamer self-energies. Not PDB data; the harness "
        "accepts a real contact graph + clash tables unchanged.",
        "",
        "## Native recovery accuracy and energy gap",
        "",
        "| method | acc @30% | acc @50% | gap @30% | gap @50% | median s | working set |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for method in methods:
        acc_cells = " | ".join(
            f"{float(np.mean(accuracy[(method, e)])):.4f}" for e in error_levels
        )
        gap_cells = " | ".join(
            f"{float(np.mean(energy_gap[(method, e)])):.2f}" for e in error_levels
        )
        lines.append(
            f"| `{method}` | {acc_cells} | {gap_cells} | "
            f"{float(np.median(seconds[method])) * 1000:.2f} ms | "
            f"{memory[method] / 1024:.1f} KiB |"
        )
    lines += ["", "## Paired native-accuracy differences (projection minus baseline)", ""]
    for error in error_levels:
        for baseline in ("loopy-bp", "icm", "greedy"):
            diff = np.asarray(accuracy[("projection", error)]) - np.asarray(
                accuracy[(baseline, error)]
            )
            mean, low, high = paired_interval(diff)
            lines.append(
                f"- error {error:.0%}, vs `{baseline}`: "
                f"{mean:+.4f} (95% CI [{low:+.4f}, {high:+.4f}])"
            )
    bp_ratio = memory["loopy-bp"] / memory["projection"]
    lines += [
        "",
        "## Density verdict",
        "",
        f"At mean contact degree {avg_degree:.1f}, the loopy-BP working set is "
        f"{bp_ratio:.2f}x the projection working set (BP holds two directed "
        "messages per contact; projection holds one belief row per residue). "
        "The ratio grows with contact density, so denser packing graphs widen "
        "the projection density advantage.",
        "",
        "## Scope",
        "",
        "Quality is reported with wall time and analytic working set (three "
        "verdicts). Energy gap to the planted native is the domain-faithful "
        "quality metric; native accuracy is the interpretable proxy. Whether "
        "the projection method is *promoted* to a claimed SDK domain depends on "
        "a paired win on real PDB packing instances, not on this synthetic "
        "family.",
    ]
    report_path = report_dir / "rotamer_packing_probe.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {report_path}")

    figure_path = figure_dir / "rotamer_packing_probe.png"
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    positions = np.arange(len(methods))
    width = 0.35
    for offset, error in enumerate(error_levels):
        values = [float(np.mean(accuracy[(m, error)])) for m in methods]
        axes[0].bar(positions + (offset - 0.5) * width, values, width,
                    label=f"self-energy error {error:.0%}")
    axes[0].set_xticks(positions)
    axes[0].set_xticklabels(methods, rotation=15, fontsize=8)
    axes[0].set_ylabel("native recovery accuracy")
    axes[0].set_title("Rotamer packing recovery")
    axes[0].legend(fontsize=8)
    axes[1].bar(positions, [memory[m] / 1024 for m in methods], color="#4878a8")
    axes[1].set_xticks(positions)
    axes[1].set_xticklabels(methods, rotation=15, fontsize=8)
    axes[1].set_ylabel("working set (KiB)")
    axes[1].set_title(f"Working set (mean degree {avg_degree:.1f})")
    fig.tight_layout()
    fig.savefig(figure_path, dpi=150)
    plt.close(fig)
    print(f"wrote {figure_path}")


if __name__ == "__main__":
    main()
