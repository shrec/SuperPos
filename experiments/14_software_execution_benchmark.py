#!/usr/bin/env python3
"""
Software execution benchmark for local phase/tensor representations.

Measures:
- explicit q^N state-vector growth;
- O(N) selected-amplitude queries;
- O(E) synchronous grid updates.
"""

from pathlib import Path


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    for path in (
        "results/data/software_explicit_vs_local.csv",
        "results/data/software_local_query_scaling.csv",
        "results/data/software_grid_update_scaling.csv",
        "results/figures/software_explicit_vs_local.png",
        "results/figures/software_local_query_scaling.png",
        "results/figures/software_grid_update_scaling.png",
        "results/reports/software_execution_benchmark.md",
    ):
        print(root / path)


if __name__ == "__main__":
    main()
