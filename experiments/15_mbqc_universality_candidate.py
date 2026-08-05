#!/usr/bin/env python3
"""
Measurement-based universality candidate.

Validated:
- X^m H Rz(alpha) cluster teleportation;
- alpha=pi/4 non-Clifford step;
- exact two-wire CZ pattern with local byproducts;
- maximally entangling six-state controlled-phase gate.
"""

from pathlib import Path


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    for path in (
        "results/data/mbqc_single_wire_gates.csv",
        "results/data/mbqc_entangling_gate.csv",
        "results/data/six_state_entangling_phase_gate.csv",
        "results/figures/mbqc_nonclifford_gate.png",
        "results/figures/mbqc_entangling_gate.png",
        "results/reports/mbqc_universality_candidate.md",
    ):
        print(root / path)


if __name__ == "__main__":
    main()
