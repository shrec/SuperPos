#!/usr/bin/env python3
"""One-anchor reconstruction and sparse-check observability study.

This experiment formalizes a key architecture correction: projection ports are
physical coupling channels, not necessarily digitized sensors. For a connected
network of known bijective affine relations, one complete anchor state fixes
all other body states. Extra graph cycles provide redundant checks.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nspc.channels import coherent_shift_table
from nspc.networks import affine_graph_metrics, generate_affine_graph
from nspc.observability import (
    edge_residuals,
    planted_state_indices,
    random_coherent_body_faults,
    reconstruct_from_anchor,
    unique_affine_edges,
)
from nspc.projections import simplex_codebook


def probability_at_least_one_fault_monitored(
    node_count: int,
    fault_count: int,
    sensor_count: int,
) -> float:
    """Exact probability for random node sentinels without replacement."""
    if fault_count <= 0:
        return 0.0
    if sensor_count >= node_count:
        return 1.0
    if sensor_count <= 0:
        return 0.0
    safe = node_count - fault_count
    if safe < sensor_count:
        return 1.0
    return 1.0 - (
        math.comb(safe, sensor_count) / math.comb(node_count, sensor_count)
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=500)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    data_dir = args.output_dir / "data"
    figure_dir = args.output_dir / "figures"
    report_dir = args.output_dir / "reports"
    for directory in (data_dir, figure_dir, report_dir):
        directory.mkdir(parents=True, exist_ok=True)

    states, directions, _ = simplex_codebook(3)
    addition = coherent_shift_table(states)
    dimensions = states.shape[1]
    projection_ports = len(directions)

    sizes = (64, 128, 256, 512)
    degrees = (2.2, 4.0, 6.0)
    resource_rows: list[dict[str, float | int | bool]] = []

    # Exact one-anchor reconstruction and resource scaling.
    for node_count in sizes:
        for degree in degrees:
            graph = generate_affine_graph(
                states,
                node_count=node_count,
                average_degree=degree,
                seed=7_000_000 + node_count * 100 + int(degree * 10),
            )
            planted = planted_state_indices(graph)
            reconstructed = reconstruct_from_anchor(
                graph,
                anchor=0,
                anchor_state_index=int(planted[0]),
            )
            metrics = affine_graph_metrics(graph)
            edge_count = metrics.edge_count
            cycle_rank = edge_count - node_count + 1

            resource_rows.append({
                "nodes": node_count,
                "requested_average_degree": degree,
                "actual_average_degree": metrics.average_degree,
                "edges": edge_count,
                "independent_cycle_rank": cycle_rank,
                "all_nodes_reconstructed": bool(np.all(reconstructed.visited)),
                "reconstruction_consistent": reconstructed.consistent,
                "reconstruction_accuracy": float(np.mean(reconstructed.state_indices == planted)),
                "full_13_port_digitized_channels": node_count * projection_ports,
                "three_basis_channels_per_body": node_count * dimensions,
                "one_anchor_full_state_channels": dimensions,
                "reduction_vs_full_13_port_readout": (node_count * projection_ports) / dimensions,
                "reduction_vs_basis_readout_every_body": node_count,
            })

    resources = pd.DataFrame(resource_rows)
    resources.to_csv(data_dir / "sparse_observability_resources.csv", index=False)

    # Sparse edge monitors detect coherent valid-codeword body faults. These
    # faults are invisible to a local 13-port code decoder, but violate graph
    # relations with healthy neighbours.
    node_count = 128
    fault_counts = (1, 2, 4, 8, 16)
    monitor_fractions = (0.01, 0.02, 0.05, 0.10, 0.20, 0.40, 1.0)
    detection_rows: list[dict[str, float | int]] = []

    for degree in degrees:
        graph = generate_affine_graph(
            states,
            node_count=node_count,
            average_degree=degree,
            seed=8_000_000 + int(degree * 100),
        )
        planted = planted_state_indices(graph)
        edges = unique_affine_edges(graph)
        edge_count = len(edges)

        for fault_count in fault_counts:
            for monitor_fraction in monitor_fractions:
                monitor_count = max(1, int(round(edge_count * monitor_fraction)))
                detected = 0
                inconsistent_fraction: list[float] = []

                for trial in range(args.trials):
                    rng = np.random.default_rng(
                        9_000_000
                        + int(degree * 1000) * 10_000
                        + fault_count * 1000
                        + int(monitor_fraction * 1000) * 10
                        + trial
                    )
                    faulty, _ = random_coherent_body_faults(
                        planted,
                        addition,
                        fault_count=fault_count,
                        rng=rng,
                    )
                    selected = rng.choice(
                        edge_count,
                        size=min(monitor_count, edge_count),
                        replace=False,
                    )
                    residual = edge_residuals(
                        faulty,
                        [edges[int(index)] for index in selected],
                    )
                    detected += int(np.any(residual))
                    inconsistent_fraction.append(float(np.mean(residual)))

                # A same-count node sentinel baseline. An edge monitor often
                # observes two bodies, while a node sentinel directly reads one.
                node_sensor_count = min(monitor_count, node_count)
                detection_rows.append({
                    "nodes": node_count,
                    "average_degree": degree,
                    "faulty_bodies": fault_count,
                    "monitored_edge_fraction": monitor_fraction,
                    "monitored_edges": monitor_count,
                    "edge_monitor_detection_probability": detected / args.trials,
                    "mean_inconsistent_fraction_among_monitored_edges": float(np.mean(inconsistent_fraction)),
                    "same_count_random_node_sentinel_probability": probability_at_least_one_fault_monitored(
                        node_count,
                        fault_count,
                        node_sensor_count,
                    ),
                    "trials": args.trials,
                })

    detection = pd.DataFrame(detection_rows)
    detection.to_csv(data_dir / "sparse_fault_detection.csv", index=False)

    # Resource plot.
    plt.figure(figsize=(11, 6))
    degree_slice = resources[resources["requested_average_degree"] == 4.0]
    plt.plot(
        degree_slice["nodes"],
        degree_slice["full_13_port_digitized_channels"],
        marker="o",
        label="Digitize all 13 ports on every body",
    )
    plt.plot(
        degree_slice["nodes"],
        degree_slice["three_basis_channels_per_body"],
        marker="o",
        label="Read 3 independent channels on every body",
    )
    plt.plot(
        degree_slice["nodes"],
        degree_slice["one_anchor_full_state_channels"],
        marker="o",
        label="Read one anchor; reconstruct the network",
    )
    plt.yscale("log")
    plt.xlabel("Bodies in connected affine network")
    plt.ylabel("Externally digitized ternary channels")
    plt.title("Projection ports can remain physical: external readout scaling")
    plt.legend()
    plt.tight_layout()
    plt.savefig(figure_dir / "sparse_observability_scaling.png", dpi=180)
    plt.close()

    # Fault detection plot for four coherent faulty bodies.
    plt.figure(figsize=(11, 6))
    subset = detection[detection["faulty_bodies"] == 4]
    for degree in degrees:
        values = subset[subset["average_degree"] == degree]
        plt.plot(
            values["monitored_edge_fraction"],
            values["edge_monitor_detection_probability"],
            marker="o",
            label=f"Average degree {degree:g}",
        )
    plt.xlabel("Fraction of physical relations monitored")
    plt.ylabel("Probability of detecting ≥1 coherent body fault")
    plt.title("Sparse relation checks detect locally valid body-state shifts")
    plt.ylim(-0.02, 1.02)
    plt.legend()
    plt.tight_layout()
    plt.savefig(figure_dir / "sparse_fault_detection.png", dpi=180)
    plt.close()

    example = resources[
        (resources["nodes"] == 128)
        & (resources["requested_average_degree"] == 4.0)
    ].iloc[0]
    detect_example = detection[
        (detection["average_degree"] == 4.0)
        & (detection["faulty_bodies"] == 4)
        & np.isclose(detection["monitored_edge_fraction"], 0.10)
    ].iloc[0]

    report = f"""# Sparse Observability and Sensor-Light Readout

## Exact reconstruction theorem used by the experiment

Let each edge of a connected body network carry a known bijection
`f_uv : S -> S`. If the edge maps are cycle-consistent, measuring one anchor
state `s_r` determines every other state by composition along any path:

`s_v = f_path(s_r)`.

Cycle consistency makes the result path-independent. A spanning tree performs
reconstruction; non-tree edges are redundant consistency checks.

For the 27-state body used here, one complete state contains only 3 trits.
The 13 projections are physical coupling ports and do not need to be converted
into 13 external digital sensor values.

## 128-body example

- bodies: 128
- simultaneous physical projection ports: {128 * projection_ports}
- digitized channels if all ports are read: {128 * projection_ports}
- channels if every body is read in an independent 3-trit basis: {128 * dimensions}
- channels needed for one-anchor reconstruction: {dimensions}
- exact reduction versus full 13-port digitization: {example['reduction_vs_full_13_port_readout']:.1f}x
- reconstruction accuracy from one anchor: {example['reconstruction_accuracy']:.3f}
- all states reached: {bool(example['all_nodes_reconstructed'])}
- cycle-consistent: {bool(example['reconstruction_consistent'])}

## Sparse checks for coherent body faults

A coherent body shift is another valid 13-projection codeword, so a local body
decoder cannot identify it as corrupted. Network relations can. At degree 4,
with 4 faulty bodies and 10% of physical edges monitored, the empirical
probability of detecting at least one violated relation was
{detect_example['edge_monitor_detection_probability']:.3f} across
{args.trials} trials.

## Architectural consequence

The preferred architecture is not `13 ADCs x N bodies`. It is:

1. projection ports couple bodies directly in the physical domain;
2. the input or one reference body is clamped/read;
3. only requested outputs are digitized;
4. sparse relation sentinels or selected cycle checks provide diagnostics;
5. the remaining states are reconstructed from the known geometry when a
   full digital snapshot is needed.

This result applies when relations are known, bijective and satisfied. For a
general optimization network with unknown or approximate constraints, one
anchor may not determine the full solution; selected output and diagnostic
readout remains necessary.
"""
    (report_dir / "sparse_observability_report.md").write_text(
        report,
        encoding="utf-8",
    )

    print(resources.to_string(index=False))
    print("\nSparse detection samples:\n", detection.head(20).to_string(index=False))


if __name__ == "__main__":
    main()
