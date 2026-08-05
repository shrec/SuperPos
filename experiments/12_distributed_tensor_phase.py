#!/usr/bin/env python3
"""Distributed local-phase tensor network, and the exact boundary it does not cross.

The construction is

    psi(s_1..s_N) = q^(-N/2) exp(2 pi i / q * sum_i s_i s_(i+1))

All q^N amplitudes are nonzero, yet the exact bond dimension across every
internal cut is only q, so the state is specified by linear local resources.

This experiment deliberately also measures the opposite case. A generic random
state of the same size reaches the largest bond dimension its size allows.
That contrast is the measurement that decides what this construction is: cheap
for states whose correlation structure is already local and known, and no
cheaper than explicit storage for anything else.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nspc.amplitudes import (
    bond_dimensions,
    cut_entropy,
    entanglement_entropy,
    fourier_gate,
    maximum_possible_bond_dimension,
    phase_chain_local_coefficients,
    phase_chain_state,
    project_measurement,
    random_state,
    schmidt_rank,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    data_dir = args.output_dir / "data"
    figure_dir = args.output_dir / "figures"
    report_dir = args.output_dir / "reports"
    for directory in (data_dir, figure_dir, report_dir):
        directory.mkdir(parents=True, exist_ok=True)

    # ---- 1. validation: every amplitude nonzero, bond dimension constant ---
    validation_rows: list[dict[str, object]] = []
    for q, bodies in ((2, 4), (2, 6), (2, 8), (3, 4), (3, 5), (6, 3), (6, 4)):
        state = phase_chain_state(q, bodies)
        dimensions = bond_dimensions(state, q, bodies)
        entropies = [cut_entropy(state, q, bodies, cut) for cut in range(1, bodies)]
        validation_rows.append(
            {
                "local_states": q,
                "bodies": bodies,
                "explicit_amplitudes": int(state.size),
                "nonzero_amplitudes": int(np.sum(np.abs(state) > 1e-12)),
                "bond_dimensions": "|".join(str(d) for d in dimensions),
                "constant_bond_dimension": len(set(dimensions)) == 1,
                "entropy_per_cut_bits": float(np.mean(entropies)),
                "log2_q": math.log2(q),
            }
        )
    validation_df = pd.DataFrame(validation_rows)
    validation_df.to_csv(data_dir / "distributed_tensor_validation.csv", index=False)

    # ---- 2. the boundary: structured versus generic ----------------------
    boundary_rows: list[dict[str, object]] = []
    for q, sizes in ((2, (4, 6, 8, 10, 12)), (3, (4, 6, 8)), (6, (3, 4, 5))):
        for bodies in sizes:
            chain = phase_chain_state(q, bodies)
            generic = random_state(q, bodies, seed=1000 + bodies)
            ceiling = maximum_possible_bond_dimension(q, bodies)
            generic_bond = max(bond_dimensions(generic, q, bodies))
            boundary_rows.append(
                {
                    "local_states": q,
                    "bodies": bodies,
                    "explicit_amplitudes": q**bodies,
                    "structured_bond_dimension": max(bond_dimensions(chain, q, bodies)),
                    "generic_bond_dimension": generic_bond,
                    "maximum_possible_bond_dimension": ceiling,
                    "generic_is_maximal": generic_bond == ceiling,
                    "structured_local_coefficients": phase_chain_local_coefficients(
                        q, bodies
                    ),
                    "generic_required_coefficients": q**bodies,
                }
            )
    boundary_df = pd.DataFrame(boundary_rows)
    boundary_df.to_csv(data_dir / "distributed_tensor_scaling.csv", index=False)

    # ---- 3. entanglement localization by local measurement ---------------
    localization_rows: list[dict[str, object]] = []
    for q, bodies in ((2, 4), (3, 4), (6, 3), (6, 4)):
        reduced = phase_chain_state(q, bodies)
        remaining = bodies
        measured = 0
        # Repeatedly measure the body just after the first one, so the two
        # original endpoints are what survives.
        while remaining > 2:
            reduced, probability = project_measurement(
                reduced, 1, 0, q, remaining, basis=fourier_gate(q)
            )
            remaining -= 1
            measured += 1
            if probability <= 0.0:
                break
        localization_rows.append(
            {
                "local_states": q,
                "bodies": bodies,
                "interior_bodies_measured": measured,
                "endpoint_schmidt_rank": schmidt_rank(reduced, q, q),
                "endpoint_entropy_bits": entanglement_entropy(reduced, q, q),
                "maximum_entropy_bits": math.log2(q),
            }
        )
    localization_df = pd.DataFrame(localization_rows)
    localization_df.to_csv(data_dir / "distributed_tensor_localization.csv", index=False)

    # ---- 4. entropy per cut ----------------------------------------------
    entanglement_rows: list[dict[str, object]] = []
    for q, bodies in ((2, 8), (3, 6), (6, 4)):
        state = phase_chain_state(q, bodies)
        for cut in range(1, bodies):
            entanglement_rows.append(
                {
                    "local_states": q,
                    "bodies": bodies,
                    "cut": cut,
                    "entropy_bits": cut_entropy(state, q, bodies, cut),
                    "log2_q": math.log2(q),
                }
            )
    entanglement_df = pd.DataFrame(entanglement_rows)
    entanglement_df.to_csv(data_dir / "distributed_tensor_entanglement.csv", index=False)

    # ---- figures ----------------------------------------------------------
    plt.figure(figsize=(10, 6))
    for q in (2, 3, 6):
        subset = boundary_df[boundary_df["local_states"] == q]
        plt.semilogy(
            subset["bodies"],
            subset["generic_bond_dimension"],
            marker="o",
            label=f"generic state, q={q}",
        )
        plt.semilogy(
            subset["bodies"],
            subset["structured_bond_dimension"],
            marker="s",
            linestyle="--",
            label=f"phase chain, q={q}",
        )
    plt.xlabel("Bodies")
    plt.ylabel("Maximum bond dimension (log scale)")
    plt.title("Structured states stay flat; generic states grow exponentially")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(figure_dir / "distributed_tensor_scaling.png", dpi=180)
    plt.close()

    plt.figure(figsize=(10, 5))
    for q, bodies in ((2, 8), (3, 6), (6, 4)):
        subset = entanglement_df[
            (entanglement_df["local_states"] == q)
            & (entanglement_df["bodies"] == bodies)
        ]
        plt.plot(
            subset["cut"],
            subset["entropy_bits"],
            marker="o",
            label=f"q={q}, N={bodies}  (log2 q = {math.log2(q):.3f})",
        )
    plt.xlabel("Cut position")
    plt.ylabel("Entanglement entropy (bits)")
    plt.title("Phase chain: exactly log2(q) bits across every cut")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(figure_dir / "distributed_tensor_entanglement.png", dpi=180)
    plt.close()

    plt.figure(figsize=(10, 6))
    for q in (2, 6):
        subset = boundary_df[boundary_df["local_states"] == q]
        plt.semilogy(
            subset["bodies"],
            subset["generic_required_coefficients"],
            marker="o",
            label=f"generic: q^N coefficients, q={q}",
        )
        plt.semilogy(
            subset["bodies"],
            subset["structured_local_coefficients"],
            marker="s",
            linestyle="--",
            label=f"phase chain: local coefficients, q={q}",
        )
    plt.xlabel("Bodies")
    plt.ylabel("Coefficients required (log scale)")
    plt.title("Linear local resources only cover the structured family")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(figure_dir / "distributed_tensor_localization.png", dpi=180)
    plt.close()

    # ---- report -----------------------------------------------------------
    constant = bool(validation_df["constant_bond_dimension"].all())
    maximal = bool(boundary_df["generic_is_maximal"].all())
    six = boundary_df[
        (boundary_df["local_states"] == 6) & (boundary_df["bodies"] == 5)
    ].iloc[0]
    localized = localization_df[localization_df["local_states"] == 6].iloc[-1]

    report = f"""# Distributed Tensorial Phase State

## Construction

`psi(s_1..s_N) = q^(-N/2) exp(2 pi i / q * sum_i s_i s_(i+1))`

Every one of the `q^N` amplitudes is nonzero, and the coupling on each bond is
the same controlled phase whose `q = 2` case is `CZ`.

## 1. Constant bond dimension

{validation_df.to_markdown(index=False, floatfmt='.6f')}

The bond dimension is constant across every internal cut in every tested case
(true for all rows: {constant}) and the entropy per cut equals `log2(q)`
exactly. The state needs only `q + (N-1)q^2` local coefficients no matter how
many bodies it has.

## 2. The boundary this does not cross

{boundary_df[[
    'local_states', 'bodies', 'explicit_amplitudes', 'structured_bond_dimension',
    'generic_bond_dimension', 'maximum_possible_bond_dimension',
]].to_markdown(index=False)}

A generic random state of the same size reaches the largest bond dimension its
size allows in every tested case ({maximal}). At `q = 6`, `N = 5` the
structured chain needs {int(six['structured_local_coefficients'])} local
coefficients while a generic state of the same size needs
{int(six['generic_required_coefficients'])}.

This is the decisive measurement. The construction is cheap only for states
whose correlation structure is already local and known. It is exactly as
expensive as explicit storage for everything else, and adding bodies does not
change that.

## 3. Entanglement localization

{localization_df.to_markdown(index=False, floatfmt='.6f')}

Measuring the interior bodies in the Fourier basis leaves the two endpoints
with Schmidt rank {int(localized['endpoint_schmidt_rank'])} and
{localized['endpoint_entropy_bits']:.6f} bits, the maximum
`log2(q) = {localized['maximum_entropy_bits']:.6f}` for six-state bodies.
Entanglement is transportable through the chain by local operations.

## 4. What this establishes

Established:

1. exponentially many nonzero global phase paths from linear local resources;
2. exactly `log2(q)` bits of entanglement across every internal cut;
3. endpoint entanglement localization by local Fourier measurements.

Not established:

1. compression of a generic state, measured here to require the full
   exponential bond dimension;
2. any speedup, since every number above was produced on an ordinary CPU;
3. that a transistor implementation would be a quantum computer rather than a
   classical simulator of this algebra.

## Reproduction

`python experiments/12_distributed_tensor_phase.py`
"""
    (report_dir / "distributed_tensor_phase_report.md").write_text(report, encoding="utf-8")

    print(validation_df.to_string(index=False))
    print("\nBoundary (structured vs generic):\n", boundary_df.to_string(index=False))
    print("\nLocalization:\n", localization_df.to_string(index=False))


if __name__ == "__main__":
    main()
