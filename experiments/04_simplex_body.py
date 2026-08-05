#!/usr/bin/env python3
"""Audit the GF(3) projection body and its error-correcting behavior."""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from nspc.channels import corrupt_symbols
from nspc.projections import nearest_codeword, pairwise_hamming_distances, simplex_codebook


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=int, default=50_000)
    parser.add_argument("--output", type=Path, default=Path("results/data/simplex_projection_noise_results.csv"))
    args = parser.parse_args()

    states, directions, words = simplex_codebook(3)
    distances = pairwise_hamming_distances(words)
    minimum_distance = int(np.min(distances))
    rows = []

    for index, probability in enumerate(np.arange(0.0, 0.46, 0.05)):
        rng = np.random.default_rng(1000 + index)
        truth = rng.integers(0, len(states), size=args.samples)
        received = corrupt_symbols(words[truth], float(probability), rng)
        decoded = nearest_codeword(received, words)
        rows.append({
            "symbol_error_probability": float(probability),
            "simplex_projection_success": float(np.mean(decoded == truth)),
            "raw_3_trit_success": float((1.0 - probability) ** 3),
            "samples": args.samples,
        })

    args.output.parent.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(args.output, index=False)
    print(f"directions={len(directions)} states={len(states)} d_min={minimum_distance}")
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
