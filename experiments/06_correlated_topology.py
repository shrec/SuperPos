#!/usr/bin/env python3
"""Topology scaling and coherent-noise falsification study.

This experiment separates two error classes:

1. independent projection-symbol noise, which the [13,3,9]_3 body code can
   correct locally;
2. coherent body-state shifts, which change every projection consistently and
   are therefore another valid codeword. Local decoding cannot detect these;
   only network-level redundant constraints can repair them.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nspc.channels import (
    coherent_shift_table,
    raw_trit_confusion,
    simplex_confusion,
)
from nspc.networks import (
    affine_graph_metrics,
    dynamic_belief_consensus,
    generate_affine_graph,
)
from nspc.projections import simplex_codebook


def first_round(trace: np.ndarray, threshold: float, limit: int) -> int:
    reached = np.flatnonzero(trace >= threshold)
    return int(reached[0] + 1) if len(reached) else limit + 1


def pearson(left: np.ndarray, right: np.ndarray) -> float:
    left = np.asarray(left, dtype=float)
    right = np.asarray(right, dtype=float)
    if len(left) < 2 or np.std(left) == 0.0 or np.std(right) == 0.0:
        return float("nan")
    return float(np.corrcoef(left, right)[0, 1])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--rounds", type=int, default=100)
    parser.add_argument("--trials", type=int, default=12)
    parser.add_argument("--confusion-samples", type=int, default=200_000)
    parser.add_argument("--independent-error", type=float, default=0.60)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    data_dir = args.output_dir / "data"
    figure_dir = args.output_dir / "figures"
    report_dir = args.output_dir / "reports"
    for directory in (data_dir, figure_dir, report_dir):
        directory.mkdir(parents=True, exist_ok=True)

    states, _, words = simplex_codebook(3)
    coherent_addition = coherent_shift_table(states)

    models = {
        "13 natural projections": simplex_confusion(
            states,
            words,
            args.independent_error,
            samples=args.confusion_samples,
            seed=62001,
        ),
        "3 raw internal trits": raw_trit_confusion(
            states,
            args.independent_error,
        ),
    }

    sizes = (64, 128, 256)
    degrees = (2.2, 4.0, 6.0)
    coherent_probabilities = (0.0, 0.10, 0.20, 0.30, 0.40)

    trial_rows: list[dict[str, float | int | str | bool]] = []

    for node_count in sizes:
        for average_degree in degrees:
            for trial in range(args.trials):
                graph_seed = 1_000_000 + node_count * 10_000 + int(average_degree * 100) * 100 + trial
                graph = generate_affine_graph(
                    states,
                    node_count=node_count,
                    average_degree=average_degree,
                    seed=graph_seed,
                )
                metrics = affine_graph_metrics(graph)

                for coherent_probability in coherent_probabilities:
                    for model_index, (model_name, confusion) in enumerate(models.items()):
                        trace = dynamic_belief_consensus(
                            states,
                            graph,
                            confusion,
                            coherent_addition,
                            rounds=args.rounds,
                            coherent_probability=coherent_probability,
                            seed=9_000_000 + graph_seed + int(coherent_probability * 1000) + model_index * 100_000,
                        )
                        r95 = first_round(trace, 0.95, args.rounds)
                        r99 = first_round(trace, 0.99, args.rounds)
                        trial_rows.append({
                            "nodes": node_count,
                            "requested_average_degree": average_degree,
                            "actual_average_degree": metrics.average_degree,
                            "edges": metrics.edge_count,
                            "diameter": metrics.diameter,
                            "lazy_random_walk_gap": metrics.lazy_random_walk_gap,
                            "coherent_body_error_probability": coherent_probability,
                            "independent_symbol_error_probability": args.independent_error,
                            "channel_model": model_name,
                            "trial": trial,
                            "steady_state_accuracy_last_20": float(np.mean(trace[-20:])),
                            "best_accuracy": float(np.max(trace)),
                            "final_accuracy": float(trace[-1]),
                            "rounds_to_95_percent": r95,
                            "rounds_to_99_percent": r99,
                            "reached_95_percent": r95 <= args.rounds,
                            "reached_99_percent": r99 <= args.rounds,
                            "all_nodes_active_each_round": True,
                        })

    trials = pd.DataFrame(trial_rows)
    trials.to_csv(data_dir / "correlated_topology_trials.csv", index=False)

    grouped = (
        trials.groupby(
            [
                "nodes",
                "requested_average_degree",
                "coherent_body_error_probability",
                "channel_model",
            ],
            as_index=False,
        )
        .agg(
            mean_steady_state_accuracy=("steady_state_accuracy_last_20", "mean"),
            std_steady_state_accuracy=("steady_state_accuracy_last_20", "std"),
            mean_best_accuracy=("best_accuracy", "mean"),
            probability_reaching_95=("reached_95_percent", "mean"),
            probability_reaching_99=("reached_99_percent", "mean"),
            median_rounds_to_95=("rounds_to_95_percent", "median"),
            median_rounds_to_99=("rounds_to_99_percent", "median"),
            mean_diameter=("diameter", "mean"),
            mean_spectral_gap=("lazy_random_walk_gap", "mean"),
            trials=("trial", "count"),
        )
    )
    grouped.to_csv(data_dir / "correlated_topology_summary.csv", index=False)

    q0 = trials[
        (trials["coherent_body_error_probability"] == 0.0)
        & (trials["channel_model"] == "13 natural projections")
        & (trials["reached_95_percent"])
    ].copy()
    correlations = pd.DataFrame(
        {
            "relationship": [
                "rounds_to_95 vs diameter",
                "rounds_to_95 vs inverse spectral gap",
                "rounds_to_95 vs log2(nodes)",
            ],
            "pearson_correlation": [
                pearson(q0["rounds_to_95_percent"], q0["diameter"]),
                pearson(q0["rounds_to_95_percent"], 1.0 / q0["lazy_random_walk_gap"]),
                pearson(q0["rounds_to_95_percent"], np.log2(q0["nodes"])),
            ],
            "samples": len(q0),
        }
    )
    correlations.to_csv(data_dir / "topology_convergence_correlations.csv", index=False)

    resource_rows = []
    for node_count in sizes:
        for average_degree in degrees:
            edge_count = int(node_count * average_degree / 2)
            resource_rows.extend(
                [
                    {
                        "nodes": node_count,
                        "average_degree": average_degree,
                        "representation": "Natural projection bodies",
                        "physical_state_holders": node_count,
                        "internal_ternary_degrees": 3 * node_count,
                        "exposed_projection_ports": 13 * node_count,
                        "explicit_internal_consistency_relations": 0,
                        "external_projection_channel_couplers": 13 * edge_count,
                    },
                    {
                        "nodes": node_count,
                        "average_degree": average_degree,
                        "representation": "Expanded scalar projection ports",
                        "physical_state_holders": 13 * node_count,
                        "internal_ternary_degrees": 13 * node_count,
                        "exposed_projection_ports": 13 * node_count,
                        "explicit_internal_consistency_relations": 10 * node_count,
                        "external_projection_channel_couplers": 13 * edge_count,
                    },
                ]
            )
    resources = pd.DataFrame(resource_rows)
    resources.to_csv(data_dir / "projection_body_resource_audit.csv", index=False)

    # Figure 1: coherent-error tolerance at N=128.
    focus = grouped[grouped["nodes"] == 128]
    plt.figure(figsize=(11, 6))
    for model_name in models:
        for average_degree in degrees:
            subset = focus[
                (focus["channel_model"] == model_name)
                & (focus["requested_average_degree"] == average_degree)
            ]
            plt.plot(
                subset["coherent_body_error_probability"],
                subset["mean_steady_state_accuracy"],
                marker="o",
                label=f"{model_name}, degree {average_degree:g}",
            )
    plt.xlabel("Coherent body-error probability per round")
    plt.ylabel("Mean steady-state node accuracy")
    plt.title("Network correction of locally undetectable coherent errors")
    plt.ylim(0.0, 1.02)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(figure_dir / "correlated_error_tolerance.png", dpi=180)
    plt.close()

    # Figure 2: clean convergence scaling.
    clean = grouped[grouped["coherent_body_error_probability"] == 0.0]
    plt.figure(figsize=(11, 6))
    for model_name in models:
        for average_degree in degrees:
            subset = clean[
                (clean["channel_model"] == model_name)
                & (clean["requested_average_degree"] == average_degree)
            ]
            plt.plot(
                subset["nodes"],
                subset["median_rounds_to_95"],
                marker="o",
                label=f"{model_name}, degree {average_degree:g}",
            )
    plt.xlabel("Bodies")
    plt.ylabel("Median synchronous rounds to 95% accuracy")
    plt.title("Consensus scaling under 60% independent projection noise")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(figure_dir / "topology_convergence_scaling.png", dpi=180)
    plt.close()

    # Figure 3: topology metric relationship.
    plt.figure(figsize=(10, 6))
    plt.scatter(
        1.0 / q0["lazy_random_walk_gap"],
        q0["rounds_to_95_percent"],
        alpha=0.65,
    )
    plt.xlabel("Inverse lazy-random-walk spectral gap")
    plt.ylabel("Rounds to 95% accuracy")
    plt.title("Convergence slows as graph mixing weakens")
    plt.tight_layout()
    plt.savefig(figure_dir / "spectral_gap_vs_convergence.png", dpi=180)
    plt.close()

    # Select report values.
    def row_for(model: str, degree: float, q: float, nodes: int = 128) -> pd.Series:
        return grouped[
            (grouped["nodes"] == nodes)
            & (grouped["requested_average_degree"] == degree)
            & (grouped["coherent_body_error_probability"] == q)
            & (grouped["channel_model"] == model)
        ].iloc[0]

    natural_sparse = row_for("13 natural projections", 2.2, 0.40)
    natural_dense = row_for("13 natural projections", 6.0, 0.40)
    raw_dense = row_for("3 raw internal trits", 6.0, 0.40)
    natural_clean_sparse = row_for("13 natural projections", 2.2, 0.0)
    natural_clean_dense = row_for("13 natural projections", 6.0, 0.0)

    report = f"""# Correlated Noise and Topology Study

## Exact coherent-error limitation

Let the body's linear projection map be `C(z) = zG` over GF(3). For every
internal displacement `delta`,

`C(z) + C(delta) = C(z + delta)`.

Therefore an error equal to a valid projection word `C(delta)` has zero
internal syndrome: it is indistinguishable from a legitimate new body state.
The `[13,3,9]_3` body corrects independent port corruption, but it cannot
locally detect a coherent body-state shift. The new unit test verifies this
identity for all 27 x 27 state/displacement pairs.

## Experiment

- body counts: 64, 128 and 256
- average graph degrees: 2.2, 4 and 6
- 60% independent ternary-symbol error on every projection channel
- coherent body-error probability: 0 through 40% per round
- fully synchronous updates: every body active every round
- {args.trials} random planted affine graphs per configuration

## Network-level correction

For 128 bodies at 40% coherent body error per round:

- 13 projections, degree 2.2: steady-state accuracy
  `{natural_sparse['mean_steady_state_accuracy']:.4f}`
- 13 projections, degree 6: steady-state accuracy
  `{natural_dense['mean_steady_state_accuracy']:.4f}`
- 3 raw trits, degree 6: steady-state accuracy
  `{raw_dense['mean_steady_state_accuracy']:.4f}`

The local body code cannot identify the coherent shift, but cycles and
independent neighbors provide external consistency. Higher-degree, better-
mixing graphs repair a larger fraction of these body-level errors.

## Clean-no-coherent convergence

At 128 bodies with 60% independent port noise:

- 13 projections, degree 2.2: median rounds to 95%
  `{natural_clean_sparse['median_rounds_to_95']:.1f}`
- 13 projections, degree 6: median rounds to 95%
  `{natural_clean_dense['median_rounds_to_95']:.1f}`

Measured Pearson correlations for solved natural-projection runs:

{correlations.to_markdown(index=False)}

These are empirical correlations, not a proof of an exact convergence law.
They support the expected result that graph diameter and mixing/spectral gap
matter more directly than total node count.

## Resource audit

For `N` bodies, the natural representation embodies:

- `3N` internal ternary degrees;
- `13N` exposed projection ports;
- `10N` independent internal consistency relations enforced by geometry.

An expanded scalar-port representation needs `13N` explicit state holders and
`10N` explicit consistency relations to describe the same valid port set.
Both still need the external ports and couplers. The ports are not free; the
claimed saving is internal state/constraint embodiment, not elimination of
sensor or interconnect cost.

## Conclusion

The new result is deliberately two-sided:

1. the projection body has a mathematically exact coherent-error blind spot;
2. recurrent graph redundancy can correct that blind spot without serializing
   the computation;
3. richer connectivity improves correction and convergence;
4. the advantage is architectural embodiment and distributed correction, not
   a claim that linear codes outperform an optimized digital decoder.
"""
    (report_dir / "correlated_topology_report.md").write_text(report, encoding="utf-8")

    print(grouped.to_string(index=False))
    print("\nCorrelations:\n", correlations.to_string(index=False))


if __name__ == "__main__":
    main()
