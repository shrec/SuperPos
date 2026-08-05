#!/usr/bin/env python3
"""One projection algebra across bodies with 2 to 20 ports.

The die is only one instance. This experiment runs the identical measurement
pipeline on every body in the suite and answers three questions with numbers:

1. does port count determine the number of simultaneous spatial positions?
2. what do extra ports actually buy?
3. what does an edge relation cost in a transistor datapath?

Nothing here is body-specific: every result is computed from the codebook that
``nspc.bodies`` induces from a rotation group acting on labelled ports.
"""
from __future__ import annotations

import argparse
import itertools
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nspc.bodies import (
    ProjectionBody,
    decoding_accuracy,
    fixed_port_counts,
    minimal_separating_size,
    minimum_distance,
    predicted_minimum_distance,
    separating_subsets,
    standard_bodies,
    standard_dice,
)

# Subset searches are exhaustive when cheap and sampled otherwise; every row
# records which one ran so no sampled number is ever presented as exact.
EXHAUSTIVE_SUBSET_LIMIT = 3_000


def subset_rows(
    body: ProjectionBody,
    probability: float,
    rng: np.random.Generator,
) -> list[dict[str, object]]:
    """Best separating subset at every sensor count, with its distance."""
    rows: list[dict[str, object]] = []
    for size in range(1, body.port_count + 1):
        total = math.comb(body.port_count, size)
        exhaustive = total <= EXHAUSTIVE_SUBSET_LIMIT
        if exhaustive:
            candidates = list(itertools.combinations(range(body.port_count), size))
        else:
            seen: set[tuple[int, ...]] = set()
            while len(seen) < EXHAUSTIVE_SUBSET_LIMIT:
                seen.add(
                    tuple(sorted(rng.choice(body.port_count, size=size, replace=False)))
                )
            candidates = sorted(seen)

        best: tuple[int, ...] | None = None
        best_distance = -1
        separating_count = 0
        for columns in candidates:
            projected = body.codebook[:, list(columns)]
            if len(np.unique(projected, axis=0)) != body.state_count:
                continue
            separating_count += 1
            distance = minimum_distance(projected)
            if distance > best_distance:
                best_distance, best = distance, columns

        if best is None:
            rows.append(
                {
                    "body": body.name,
                    "ports": body.port_count,
                    "sensors": size,
                    "separating_subsets": 0,
                    "subsets_examined": len(candidates),
                    "exhaustive_search": exhaustive,
                    "identifies_all_states": False,
                    "minimum_distance": 0,
                    "guaranteed_corrected_errors": 0,
                    "recovery_at_15_percent": float("nan"),
                    "accuracy_method": "not-applicable",
                }
            )
            continue

        accuracy, method = decoding_accuracy(
            body, probability, columns=best, samples=100_000, seed=size
        )
        rows.append(
            {
                "body": body.name,
                "ports": body.port_count,
                "sensors": size,
                "separating_subsets": separating_count,
                "subsets_examined": len(candidates),
                "exhaustive_search": exhaustive,
                "identifies_all_states": True,
                "best_subset": "|".join(str(c) for c in best),
                "minimum_distance": best_distance,
                "guaranteed_corrected_errors": max(0, (best_distance - 1) // 2),
                "recovery_at_15_percent": accuracy,
                "accuracy_method": method,
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=int, default=100_000)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    data_dir = args.output_dir / "data"
    figure_dir = args.output_dir / "figures"
    report_dir = args.output_dir / "reports"
    for directory in (data_dir, figure_dir, report_dir):
        directory.mkdir(parents=True, exist_ok=True)

    bodies = standard_bodies()
    dice_names = {body.name for body in standard_dice()}

    comparison: list[dict[str, object]] = []
    for body in bodies:
        measured = minimum_distance(body.codebook)
        predicted = predicted_minimum_distance(body)
        counts = fixed_port_counts(body)
        non_identity = counts[counts != body.port_count]
        comparison.append(
            {
                "body": body.name,
                "is_standard_die": body.name in dice_names,
                "ports": body.port_count,
                "states": body.state_count,
                "state_bits": math.log2(body.state_count),
                "readout_bits_one_port": math.log2(body.alphabet_size),
                "states_per_port": body.state_count / body.port_count,
                "minimum_distance": measured,
                "predicted_minimum_distance": predicted,
                "law_holds": measured == predicted,
                "max_fixed_ports_non_identity": (
                    int(non_identity.max()) if len(non_identity) else 0
                ),
                "guaranteed_corrected_errors": max(0, (measured - 1) // 2),
                "guaranteed_detected_errors": max(0, measured - 1),
                "minimal_separating_sensors": minimal_separating_size(body.codebook),
                "dense_edge_multiplies": body.state_count**2,
                "permutation_edge_operations": body.state_count,
                "edge_operation_ratio": body.state_count,
            }
        )
    comparison_df = pd.DataFrame(comparison)
    comparison_df.to_csv(data_dir / "body_algebra_comparison.csv", index=False)

    noise_rows: list[dict[str, object]] = []
    probabilities = np.arange(0.0, 0.46, 0.05)
    for body in bodies:
        for index, probability in enumerate(probabilities):
            accuracy, method = decoding_accuracy(
                body,
                float(probability),
                samples=args.samples,
                seed=5_000 + index,
            )
            noise_rows.append(
                {
                    "body": body.name,
                    "ports": body.port_count,
                    "states": body.state_count,
                    "port_error_probability": float(probability),
                    "state_recovery_probability": accuracy,
                    "accuracy_method": method,
                }
            )
    noise_df = pd.DataFrame(noise_rows)
    noise_df.to_csv(data_dir / "body_algebra_noise.csv", index=False)

    rng = np.random.default_rng(20260805)
    subset_frames = [subset_rows(body, 0.15, rng) for body in bodies]
    subset_df = pd.DataFrame([row for rows in subset_frames for row in rows])
    subset_df.to_csv(data_dir / "body_algebra_sensor_subsets.csv", index=False)

    dice_df = comparison_df[comparison_df["is_standard_die"]].sort_values("ports")
    plt.figure(figsize=(10, 6))
    plt.plot(
        dice_df["ports"],
        dice_df["states"],
        marker="o",
        label="Complete spatial states",
    )
    plt.plot(
        dice_df["ports"],
        dice_df["ports"],
        linestyle="--",
        color="grey",
        label="If states equalled faces",
    )
    for _, row in dice_df.iterrows():
        plt.annotate(
            row["body"],
            (row["ports"], row["states"]),
            textcoords="offset points",
            xytext=(6, 4),
            fontsize=8,
        )
    plt.xlabel("Faces (simultaneously exposed ports)")
    plt.ylabel("Complete spatial states")
    plt.title("Face count does not determine spatial state count")
    plt.legend()
    plt.tight_layout()
    plt.savefig(figure_dir / "body_algebra_states_vs_ports.png", dpi=180)
    plt.close()

    plt.figure(figsize=(11, 6))
    for body in bodies:
        subset = noise_df[noise_df["body"] == body.name]
        plt.plot(
            subset["port_error_probability"],
            subset["state_recovery_probability"],
            marker="o",
            label=f"{body.name} ({body.port_count}p / {body.state_count}s)",
        )
    plt.xlabel("Independent port-label error probability")
    plt.ylabel("Complete state recovery probability")
    plt.title("Same algebra, every body: recovery under independent port noise")
    plt.ylim(0.0, 1.02)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(figure_dir / "body_algebra_noise.png", dpi=180)
    plt.close()

    cube = comparison_df[comparison_df["body"] == "cube-face-6"].iloc[0]
    d10 = comparison_df[comparison_df["body"] == "trapezohedron-10"].iloc[0]
    d12 = comparison_df[comparison_df["body"] == "dodecahedron-face-12"].iloc[0]
    edge12 = comparison_df[comparison_df["body"] == "cube-edge-12"].iloc[0]
    law_holds = bool(comparison_df["law_holds"].all())

    table = comparison_df[
        [
            "body",
            "ports",
            "states",
            "states_per_port",
            "minimum_distance",
            "predicted_minimum_distance",
            "guaranteed_corrected_errors",
            "minimal_separating_sensors",
        ]
    ].to_markdown(index=False, floatfmt=".2f")

    report = f"""# One Projection Algebra From 2 to 20 Ports

## Scope

A projection body is a rotation group acting on labelled observation ports.
Every number below is computed from the induced codebook

`codebook[state, port] = label observed at that world direction`

so the identical pipeline runs on a coin, a d4, a d6, a d8, a d10, a d12 and a
d20. No result in this file is specific to the six-face die.

## Measured comparison

{table}

## 1. Face count does not determine spatial state count

The number of complete spatial positions is the order of the body's proper
rotation group, not its face count. The clearest counterexample is a real,
purchasable die:

- **d6 (cube): {int(cube['ports'])} faces, {int(cube['states'])} states**;
- **d10 (pentagonal trapezohedron): {int(d10['ports'])} faces, {int(d10['states'])} states**.

The ten-faced die has more faces and *fewer* complete positions than the
six-faced die, because its rotation group has order ten while the cube's has
order twenty-four.

Port count does not even determine state count at fixed port count: at twelve
ports, `cube-edge-12` has {int(edge12['states'])} states while
`dodecahedron-face-12` has {int(d12['states'])}.

## 2. What extra ports actually buy

Extra ports do not add states; they add distance. Across all
{len(comparison_df)} bodies the following group-theoretic law held exactly
(`law_holds` for every row: {law_holds}):

    minimum distance = ports - max ports fixed by a non-identity rotation

The subtracted term is the number of ports lying on a rotation axis and is
always 0, 1 or 2 for a three-dimensional body. Robustness therefore grows
essentially linearly with port count, which is the part of the "more faces is
better" intuition that the measurement confirms.

## 3. The useful design ratio

Because states and ports are independent quantities, the meaningful figure of
merit is `states / port`:

- `dodecahedron-face-12`: {d12['states_per_port']:.2f};
- `cube-face-6`: {cube['states_per_port']:.2f};
- `trapezohedron-10`: {d10['states_per_port']:.2f}.

A ratio of 1.0 means the conventional single-value readout loses nothing: the
d10 is a flat body with no hidden structure, and one sensor already identifies
it completely ({int(d10['minimal_separating_sensors'])} separating sensor).
The cube carries `log2(24) = {cube['state_bits']:.2f}` bits while the "top
face" convention reports only `log2(6) = {cube['readout_bits_one_port']:.2f}`
bits, so roughly two bits are discarded by convention rather than by physics.

Selecting a body by face count can therefore select the worst available body.
The correct criterion is a large rotation group relative to the port orbit.

## 4. Edge cost in a transistor datapath

A group relation between two bodies is a permutation of the state vector, not
a general matrix. For a q-state body one edge costs:

- dense pairwise factor: `q^2` multiply-accumulates;
- permutation factor: `q` accumulations and zero multipliers.

For the cube that is {int(cube['dense_edge_multiplies'])} versus
{int(cube['permutation_edge_operations'])} operations per edge per round, a
{int(cube['edge_operation_ratio'])}x reduction. In hardware the permutation is
routing, so it consumes wires rather than gates or latency. The same
optimization is what a software kernel gains by replacing a dense contraction
with an indexed accumulate, which makes the software and hardware tracks the
same piece of work rather than two separate efforts.

## Limitations

- All noise is independent per port; correlated and coherent whole-body faults
  are not modelled here.
- Accuracies marked `monte-carlo` in the CSV files are sampled estimates, not
  exact enumeration; the method is recorded per row.
- Subset searches above {EXHAUSTIVE_SUBSET_LIMIT} combinations are sampled and
  flagged with `exhaustive_search = False`.
- Operation counts are algebraic operation counts, not synthesized gate counts
  or measured wall-clock times.
"""
    (report_dir / "body_algebra_report.md").write_text(report, encoding="utf-8")

    print(comparison_df.to_string(index=False))
    print("\nLaw holds for every body:", law_holds)


if __name__ == "__main__":
    main()
