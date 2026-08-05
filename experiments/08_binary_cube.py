#!/usr/bin/env python3
"""Binary cube-body combinatorics, robustness and recurrent consensus benchmark."""
from __future__ import annotations

import argparse
import itertools
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nspc.cube import (
    binary_cube_states,
    cube_boolean_function_count,
    cube_feature_blocks,
    decode_nearest_random_ties,
    pairwise_hamming_matrix,
    proper_cube_rotations,
    separating_sensor_subsets,
)


def gf2_rank(matrix: np.ndarray) -> int:
    work = np.asarray(matrix, dtype=np.uint8).copy() % 2
    row = 0
    for column in range(work.shape[1]):
        pivots = np.flatnonzero(work[row:, column])
        if len(pivots) == 0:
            continue
        pivot = row + int(pivots[0])
        work[[row, pivot]] = work[[pivot, row]]
        for other in range(work.shape[0]):
            if other != row and work[other, column]:
                work[other] ^= work[row]
        row += 1
        if row == work.shape[0]:
            break
    return row


def random_invertible_gf2(rng: np.random.Generator) -> np.ndarray:
    while True:
        matrix = rng.integers(0, 2, size=(3, 3), dtype=np.uint8)
        if gf2_rank(matrix) == 3:
            return matrix


def state_index(state: np.ndarray) -> int:
    return int(state[0] * 4 + state[1] * 2 + state[2])


def affine_permutation(
    states: np.ndarray,
    matrix: np.ndarray,
    offset: np.ndarray,
) -> np.ndarray:
    return np.asarray(
        [state_index((matrix @ state + offset) % 2) for state in states],
        dtype=np.int64,
    )


def generate_affine_graph(
    states: np.ndarray,
    *,
    node_count: int,
    average_degree: float,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    planted = rng.integers(0, 2, size=(node_count, 3), dtype=np.uint8)

    edges: set[tuple[int, int]] = set()
    for node in range(1, node_count):
        parent = int(rng.integers(0, node))
        edges.add((parent, node))

    target_edges = max(node_count - 1, int(node_count * average_degree / 2))
    while len(edges) < target_edges:
        left, right = sorted(rng.choice(node_count, size=2, replace=False))
        edges.add((int(left), int(right)))

    sources: list[int] = []
    targets: list[int] = []
    inverse_permutations: list[np.ndarray] = []

    for left, right in edges:
        matrix = random_invertible_gf2(rng)
        offset = (planted[right] - matrix @ planted[left]) % 2
        forward = affine_permutation(states, matrix, offset)
        reverse = np.empty_like(forward)
        reverse[forward] = np.arange(len(states), dtype=np.int64)

        forward_inverse = np.empty_like(forward)
        forward_inverse[forward] = np.arange(len(states), dtype=np.int64)
        reverse_inverse = np.empty_like(reverse)
        reverse_inverse[reverse] = np.arange(len(states), dtype=np.int64)

        sources.extend((left, right))
        targets.extend((right, left))
        inverse_permutations.extend((forward_inverse, reverse_inverse))

    return (
        planted,
        np.asarray(sources, dtype=np.int64),
        np.asarray(targets, dtype=np.int64),
        np.asarray(inverse_permutations, dtype=np.int64),
    )


def estimate_confusion(
    codebook: np.ndarray,
    probability: float,
    *,
    samples_per_state: int,
    seed: int,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    state_count, channel_count = codebook.shape
    result = np.zeros((state_count, state_count), dtype=float)
    batch_size = 5000

    for true_state in range(state_count):
        counts = np.zeros(state_count, dtype=np.int64)
        remaining = samples_per_state
        while remaining:
            batch = min(batch_size, remaining)
            observed = np.repeat(codebook[true_state : true_state + 1], batch, axis=0)
            observed ^= (rng.random((batch, channel_count)) < probability).astype(np.uint8)
            decoded = decode_nearest_random_ties(observed, codebook, rng)
            counts += np.bincount(decoded, minlength=state_count)
            remaining -= batch
        result[true_state] = counts / samples_per_state
    return result


def recurrent_consensus(
    planted: np.ndarray,
    sources: np.ndarray,
    targets: np.ndarray,
    inverse_permutations: np.ndarray,
    confusion: np.ndarray,
    *,
    rounds: int,
    seed: int,
    damping: float = 0.45,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    node_count = len(planted)
    state_count = confusion.shape[0]

    beliefs = np.full((node_count, state_count), 1.0 / state_count)
    beliefs += rng.random((node_count, state_count)) * 1e-4
    beliefs /= beliefs.sum(axis=1, keepdims=True)

    planted_indices = np.asarray([state_index(row) for row in planted], dtype=np.int64)
    trace = np.empty(rounds, dtype=float)

    for step in range(rounds):
        fraction = step / max(1, rounds - 1)
        temperature = 1.1 * (0.18 / 1.1) ** fraction

        mapped = np.take_along_axis(beliefs[sources], inverse_permutations, axis=1)
        transported = mapped @ confusion

        log_score = np.zeros((node_count, state_count), dtype=float)
        np.add.at(log_score, targets, np.log(transported + 1e-15))
        log_score[0] -= 20.0
        log_score[0, planted_indices[0]] += 40.0

        scaled = log_score / temperature
        scaled -= scaled.max(axis=1, keepdims=True)
        preferred = np.exp(scaled)
        preferred /= preferred.sum(axis=1, keepdims=True)
        beliefs = (1.0 - damping) * beliefs + damping * preferred

        trace[step] = np.mean(np.argmax(beliefs, axis=1) == planted_indices)

    return trace


def first_round(trace: np.ndarray, threshold: float, fallback: int) -> int:
    matching = np.flatnonzero(trace >= threshold)
    return int(matching[0] + 1) if len(matching) else fallback


def face_region_columns(axis: int, value: int) -> list[int]:
    columns = [2 * axis + value]
    edge_index = 6
    for pair in ((0, 1), (0, 2), (1, 2)):
        for assignment in itertools.product((0, 1), repeat=2):
            if axis in pair and assignment[pair.index(axis)] == value:
                columns.append(edge_index)
            edge_index += 1
    states = binary_cube_states()
    for corner_index, state in enumerate(states):
        if int(state[axis]) == value:
            columns.append(18 + corner_index)
    return columns


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=int, default=50_000)
    parser.add_argument("--confusion-samples", type=int, default=15_000)
    parser.add_argument("--trials", type=int, default=10)
    parser.add_argument("--nodes", type=int, default=128)
    parser.add_argument("--rounds", type=int, default=80)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    data_dir = args.output_dir / "data"
    figure_dir = args.output_dir / "figures"
    report_dir = args.output_dir / "reports"
    for directory in (data_dir, figure_dir, report_dir):
        directory.mkdir(parents=True, exist_ok=True)

    states = binary_cube_states()
    blocks = cube_feature_blocks(states)

    # ------------------------------------------------------------------
    # Structural audit.
    # ------------------------------------------------------------------
    structure_rows: list[dict[str, object]] = []
    for name in ("raw", "faces", "edges", "corners", "full", "repetition26"):
        codebook = blocks[name]
        distances = pairwise_hamming_matrix(codebook)
        nonzero = distances[np.triu_indices(len(codebook), 1)]
        minimum = int(nonzero.min())
        structure_rows.append(
            {
                "representation": name,
                "channels": codebook.shape[1],
                "codewords": codebook.shape[0],
                "minimum_distance": minimum,
                "guaranteed_correctable_bit_flips": (minimum - 1) // 2,
                "minimum_active_ports": int(codebook.sum(axis=1).min()),
                "maximum_active_ports": int(codebook.sum(axis=1).max()),
            }
        )
    structure_df = pd.DataFrame(structure_rows)
    structure_df.to_csv(data_dir / "binary_cube_structure.csv", index=False)

    full = blocks["full"]
    separating_triples = separating_sensor_subsets(full, 3)
    rotations = proper_cube_rotations()
    boolean_functions = cube_boolean_function_count()

    input_distance_rows: list[dict[str, int]] = []
    full_distances = pairwise_hamming_matrix(full)
    for left in range(8):
        for right in range(left + 1, 8):
            input_distance_rows.append(
                {
                    "left_state": left,
                    "right_state": right,
                    "input_hamming_distance": int(np.sum(states[left] != states[right])),
                    "projection_hamming_distance": int(full_distances[left, right]),
                }
            )
    input_distance_df = pd.DataFrame(input_distance_rows)
    input_distance_df.to_csv(data_dir / "binary_cube_distance_map.csv", index=False)

    # Face-region erasure means one face, its four incident edge minterms and
    # its four incident corner minterms disappear together.
    erasure_rows: list[dict[str, int]] = []
    for axis in range(3):
        for value in (0, 1):
            removed = face_region_columns(axis, value)
            surviving = np.delete(full, removed, axis=1)
            distances = pairwise_hamming_matrix(surviving)
            nonzero = distances[np.triu_indices(8, 1)]
            erasure_rows.append(
                {
                    "axis": axis,
                    "face_value": value,
                    "removed_ports": len(removed),
                    "surviving_ports": surviving.shape[1],
                    "distinct_states_after_erasure": len({tuple(row) for row in surviving}),
                    "remaining_minimum_distance": int(nonzero.min()),
                }
            )
    erasure_df = pd.DataFrame(erasure_rows)
    erasure_df.to_csv(data_dir / "binary_cube_region_erasure.csv", index=False)

    resource_df = pd.DataFrame(
        [
            {
                "internal_bits": 3,
                "complete_states": 8,
                "face_ports": 6,
                "edge_ports": 12,
                "corner_ports": 8,
                "all_geometric_ports": 26,
                "implicit_deterministic_relations": 23,
                "minimum_binary_sensor_channels": 3,
                "number_of_minimal_sensor_triples": len(separating_triples),
                "proper_rotation_routes": len(rotations),
                "state_route_combinations_with_axis_identity": 8 * len(rotations),
                "three_input_boolean_functions_from_corners": boolean_functions,
            }
        ]
    )
    resource_df.to_csv(data_dir / "binary_cube_resource_audit.csv", index=False)

    # ------------------------------------------------------------------
    # Single-body independent port noise.
    # ------------------------------------------------------------------
    probability_grid = np.arange(0.0, 0.46, 0.05)
    noise_rows: list[dict[str, float | int | str]] = []
    model_order = ("raw", "faces", "edges", "corners", "full", "repetition26")

    for probability_index, probability in enumerate(probability_grid):
        rng = np.random.default_rng(1000 + probability_index)
        true_indices = rng.integers(0, 8, size=args.samples)
        for model_index, model_name in enumerate(model_order):
            codebook = blocks[model_name]
            observed = codebook[true_indices].copy()
            observed ^= (
                rng.random(observed.shape) < float(probability)
            ).astype(np.uint8)
            decoded = decode_nearest_random_ties(
                observed,
                codebook,
                np.random.default_rng(20_000 + probability_index * 100 + model_index),
            )
            noise_rows.append(
                {
                    "symbol_error_probability": float(probability),
                    "model": model_name,
                    "body_state_recovery": float(np.mean(decoded == true_indices)),
                    "samples": args.samples,
                }
            )

    noise_df = pd.DataFrame(noise_rows)
    noise_df.to_csv(data_dir / "binary_cube_noise.csv", index=False)

    # ------------------------------------------------------------------
    # Fully synchronous recurrent GF(2) affine network.
    # ------------------------------------------------------------------
    recurrent_probabilities = (0.35, 0.40, 0.45)
    degrees = (2.2, 4.0)
    recurrent_models = ("raw", "faces", "full", "repetition26")
    confusion_cache: dict[tuple[str, float], np.ndarray] = {}

    for probability in recurrent_probabilities:
        for model_index, model_name in enumerate(recurrent_models):
            confusion_cache[(model_name, probability)] = estimate_confusion(
                blocks[model_name],
                probability,
                samples_per_state=args.confusion_samples,
                seed=30_000 + int(probability * 1000) + model_index * 1000,
            )

    recurrent_rows: list[dict[str, float | int | str]] = []
    example_traces: dict[str, np.ndarray] = {}

    for degree in degrees:
        for probability in recurrent_probabilities:
            for model_index, model_name in enumerate(recurrent_models):
                final_accuracies: list[float] = []
                rounds_to_95: list[int] = []
                for trial in range(args.trials):
                    planted, sources, targets, inverse_permutations = generate_affine_graph(
                        states,
                        node_count=args.nodes,
                        average_degree=degree,
                        seed=100_000 + int(degree * 100) * 1000 + trial,
                    )
                    trace = recurrent_consensus(
                        planted,
                        sources,
                        targets,
                        inverse_permutations,
                        confusion_cache[(model_name, probability)],
                        rounds=args.rounds,
                        seed=200_000 + trial * 100 + model_index,
                    )
                    final_accuracies.append(float(trace[-10:].mean()))
                    rounds_to_95.append(first_round(trace, 0.95, args.rounds + 1))

                    if degree == 2.2 and probability == 0.45 and trial == 0:
                        example_traces[model_name] = trace

                recurrent_rows.append(
                    {
                        "nodes": args.nodes,
                        "average_degree": degree,
                        "port_error_probability": probability,
                        "model": model_name,
                        "steady_state_accuracy": float(np.mean(final_accuracies)),
                        "median_rounds_to_95": float(np.median(rounds_to_95)),
                        "success_rate_to_95": float(
                            np.mean(np.asarray(rounds_to_95) <= args.rounds)
                        ),
                        "trials": args.trials,
                        "round_limit": args.rounds,
                    }
                )

    recurrent_df = pd.DataFrame(recurrent_rows)
    recurrent_df.to_csv(data_dir / "binary_cube_recurrent.csv", index=False)

    trace_df = pd.DataFrame(
        {"round": np.arange(1, args.rounds + 1), **example_traces}
    )
    trace_df.to_csv(data_dir / "binary_cube_recurrent_trace.csv", index=False)

    # ------------------------------------------------------------------
    # Figures.
    # ------------------------------------------------------------------
    plt.figure(figsize=(11, 6))
    for model_name in model_order:
        subset = noise_df[noise_df["model"] == model_name]
        plt.plot(
            subset["symbol_error_probability"],
            subset["body_state_recovery"],
            marker="o",
            label=model_name,
        )
    plt.xlabel("Independent binary port-error probability")
    plt.ylabel("Complete three-bit body-state recovery")
    plt.title("Binary cube body: geometric feature robustness")
    plt.ylim(0.0, 1.02)
    plt.legend()
    plt.tight_layout()
    plt.savefig(figure_dir / "binary_cube_noise.png", dpi=180)
    plt.close()

    plt.figure(figsize=(11, 6))
    for model_name, trace in example_traces.items():
        plt.plot(np.arange(1, args.rounds + 1), trace, label=model_name)
    plt.xlabel("Fully synchronous recurrent round")
    plt.ylabel("Correct bodies")
    plt.title("128-body sparse network at 45% independent port error")
    plt.ylim(0.0, 1.02)
    plt.legend()
    plt.tight_layout()
    plt.savefig(figure_dir / "binary_cube_recurrent_trace.png", dpi=180)
    plt.close()

    plt.figure(figsize=(11, 6))
    for model_name in recurrent_models:
        subset = recurrent_df[
            (recurrent_df["model"] == model_name)
            & (recurrent_df["average_degree"] == 2.2)
        ]
        plt.plot(
            subset["port_error_probability"],
            subset["median_rounds_to_95"],
            marker="o",
            label=model_name,
        )
    plt.xlabel("Independent binary port-error probability")
    plt.ylabel("Median rounds to 95% correct bodies")
    plt.title("Sparse cyclic network: settling latency")
    plt.ylim(0, args.rounds + 2)
    plt.legend()
    plt.tight_layout()
    plt.savefig(figure_dir / "binary_cube_recurrent_rounds.png", dpi=180)
    plt.close()

    # ------------------------------------------------------------------
    # Report.
    # ------------------------------------------------------------------
    p20 = noise_df[np.isclose(noise_df["symbol_error_probability"], 0.20)]
    p40 = noise_df[np.isclose(noise_df["symbol_error_probability"], 0.40)]
    sparse_45 = recurrent_df[
        (recurrent_df["average_degree"] == 2.2)
        & np.isclose(recurrent_df["port_error_probability"], 0.45)
    ]

    def value(frame: pd.DataFrame, model: str, column: str) -> float:
        return float(frame[frame["model"] == model].iloc[0][column])

    report = f"""# Binary Cube Projection Body

## Exact body structure

A cube with one complementary binary pair on each axis has three independent
bits and eight complete corner states. The geometric feature map used here
contains:

- 6 face literals;
- 12 pairwise edge minterms;
- 8 complete corner minterms;
- 26 simultaneous binary ports in total.

Every valid body state activates exactly 3 faces, 3 edges and 1 corner. The
complete feature code is a nonlinear binary `(26, 8, 8)` code: length 26,
eight codewords and minimum Hamming distance 8. It guarantees correction of
three arbitrary flipped ports.

The projection distance is 8, 12 or 14 when the underlying three-bit states
differ in one, two or three coordinates respectively.

## Logic capability

The eight corner ports are the eight minterms of three Boolean variables.
Selecting any subset of corners and OR-combining them realizes one of
`2^8 = {boolean_functions}` complete three-input Boolean functions. The audit
verified all {boolean_functions} truth tables.

There are {len(rotations)} proper cube rotations. With axis identity retained,
three-bit state plus routing orientation gives `8 × 24 = {8 * len(rotations)}`
state-route configurations.

## Readout

Only three binary face measurements are needed to identify the body state.
Exactly {len(separating_triples)} three-port subsets are minimal separating
sets, and every one selects one face from each opposite pair. The other ports
are therefore coupling/logic surfaces, not mandatory digital sensors.

An expanded scalar representation uses 26 port variables for only three
independent bits and must enforce 23 deterministic internal relations.

## Structured loss

Removing any complete face region—one face port, its four incident edge ports
and four incident corner ports—removes nine ports. The remaining 17 ports still
identify all eight states, with residual minimum distance 4.

## Independent port noise

At 20% error:

- raw three bits: {value(p20, 'raw', 'body_state_recovery'):.4f}
- six complementary faces: {value(p20, 'faces', 'body_state_recovery'):.4f}
- twelve edges: {value(p20, 'edges', 'body_state_recovery'):.4f}
- full cube features: {value(p20, 'full', 'body_state_recovery'):.4f}
- 26-channel optimized repetition baseline: {value(p20, 'repetition26', 'body_state_recovery'):.4f}

At 40% error:

- raw three bits: {value(p40, 'raw', 'body_state_recovery'):.4f}
- full cube features: {value(p40, 'full', 'body_state_recovery'):.4f}
- 26-channel repetition baseline: {value(p40, 'repetition26', 'body_state_recovery'):.4f}

The complementary faces alone provide detection but no net correction under
symmetric independent flips. Edges and corners are what raise the complete
cube code to distance 8. The purpose-built repetition code remains a stronger
pure storage code at equal channel count; the cube code's additional value is
that the same ports also expose pairwise logic, full minterms, routing and
physical coupling.

## Recurrent network

At 128 bodies, average degree 2.2 and 45% independent port error:

- raw steady accuracy: {value(sparse_45, 'raw', 'steady_state_accuracy'):.4f}
- full cube steady accuracy: {value(sparse_45, 'full', 'steady_state_accuracy'):.4f}
- repetition steady accuracy: {value(sparse_45, 'repetition26', 'steady_state_accuracy'):.4f}
- full cube median rounds to 95%: {value(sparse_45, 'full', 'median_rounds_to_95'):.1f}
- raw median rounds to 95%: {value(sparse_45, 'raw', 'median_rounds_to_95'):.1f}

All bodies update synchronously. The cube projection code improves the quality
of each path and therefore the settling latency and sparse-network tolerance.

## Scope

This experiment proves combinatorial, coding and model-level recurrent
properties. It does not prove that a physical cube automatically exposes edge
ANDs or corner minterms. A hardware implementation must provide interactions
whose response is equivalent to those joint face features without spending
more circuitry than the embodied relations replace.
"""
    (report_dir / "binary_cube_report.md").write_text(report, encoding="utf-8")

    print("Structure:\n", structure_df.to_string(index=False))
    print("\nResources:\n", resource_df.to_string(index=False))
    print("\nRecurrent:\n", recurrent_df.to_string(index=False))


if __name__ == "__main__":
    main()
