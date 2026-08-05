#!/usr/bin/env python3
"""Cyclic recurrent consensus with 13 projections versus 3 raw trits."""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from nspc.channels import raw_trit_confusion, simplex_confusion
from nspc.networks import generate_affine_graph, recurrent_consensus
from nspc.projections import simplex_codebook


def first_round(trace: np.ndarray, threshold: float, limit: int) -> int:
    reached = np.flatnonzero(trace >= threshold)
    return int(reached[0] + 1) if len(reached) else limit + 1


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--nodes", type=int, default=128)
    parser.add_argument("--degree", type=float, default=2.2)
    parser.add_argument("--rounds", type=int, default=80)
    parser.add_argument("--trials", type=int, default=24)
    parser.add_argument("--confusion-samples", type=int, default=100_000)
    parser.add_argument("--output", type=Path, default=Path("results/data/affine_projection_recurrent_results.csv"))
    args = parser.parse_args()

    states, _, words = simplex_codebook(3)
    rows = []
    for p_index, probability in enumerate((0.20, 0.30, 0.40, 0.50, 0.60)):
        models = [
            ("13 natural projections", simplex_confusion(states, words, probability, samples=args.confusion_samples, seed=5000 + p_index)),
            ("3 raw internal trits", raw_trit_confusion(states, probability)),
        ]
        for model_index, (name, confusion) in enumerate(models):
            final, r95, r100 = [], [], []
            for trial in range(args.trials):
                graph = generate_affine_graph(states, node_count=args.nodes, average_degree=args.degree, seed=100_000 * p_index + trial)
                trace = recurrent_consensus(states, graph, confusion, rounds=args.rounds, seed=900_000 + trial + model_index * 1000)
                final.append(float(trace[-1]))
                r95.append(first_round(trace, 0.95, args.rounds))
                r100.append(first_round(trace, 1.0, args.rounds))
            rows.append({
                "symbol_error_probability": probability,
                "channel_model": name,
                "mean_final_node_accuracy": float(np.mean(final)),
                "full_network_success_rate": float(np.mean(np.asarray(final) == 1.0)),
                "median_rounds_to_95_percent": float(np.median(r95)),
                "median_rounds_to_100_percent": float(np.median(r100)),
                "nodes": args.nodes,
                "average_degree": args.degree,
                "all_nodes_active_each_round": True,
                "trials": args.trials,
            })

    frame = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output, index=False)
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
