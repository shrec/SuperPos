#!/usr/bin/env python3
"""
Two-dimensional local-phase cluster and measurement-based wire study.

Core results:
- q^N nonzero grid amplitudes from local phase factors;
- vertical-cut entropy H log2(q);
- exact q-state cluster-wire transport after four Fourier measurements.
"""

from pathlib import Path


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    for path in (
        "results/data/cluster_2d_cut_entanglement.csv",
        "results/data/cluster_2d_scaling.csv",
        "results/data/cluster_qudit_wire.csv",
        "results/figures/cluster_2d_cut_entanglement.png",
        "results/figures/cluster_2d_scaling.png",
        "results/figures/cluster_qudit_wire.png",
        "results/reports/cluster_2d_measurement_report.md",
    ):
        print(root / path)


if __name__ == "__main__":
    main()
