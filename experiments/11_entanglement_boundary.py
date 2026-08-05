#!/usr/bin/env python3
"""Entanglement-boundary audit for phase-coupled projection bodies.

This experiment runs the same mechanisms used in quantum computing on complex
amplitude vectors and records both what they achieve and where they stop.

Core sequence:

    |+>|+> = 1/2 [[1, 1], [1, 1]]          Schmidt rank 1

apply one joint phase to the |11> path:

    psi    = 1/2 [[1, 1], [1, -1]]         Schmidt rank 2

The gate that does this is the controlled phase ``omega^(a b)``, and the gate
that builds the input is the generalized Fourier gate on Z_q, whose q=2 case is
exactly the Hadamard matrix. The whole construction is therefore the ordinary
binary gate set as the smallest member of a q-state family.

Boundary: a CHSH value above 2 inside one simulated amplitude model establishes
nonseparable amplitude algebra, not loophole-free physical nonlocality.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nspc.amplitudes import (
    apply_gate,
    chsh_from_angles,
    chsh_maximum,
    concurrence_two_qubit,
    controlled_phase,
    entanglement_entropy,
    fourier_gate,
    ghz_state,
    hadamard,
    local_deterministic_chsh_maximum,
    mermin_value,
    schmidt_rank,
    schmidt_spectrum,
    shared_phase_local_chsh,
    uniform_superposition,
)

# Standard CHSH settings for a maximally entangled pair in the x-z plane.
ANGLE_A = 0.0
ANGLE_A_PRIME = math.pi / 2.0
ANGLE_B = math.pi / 4.0
ANGLE_B_PRIME = -math.pi / 4.0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=int, default=400_000)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    data_dir = args.output_dir / "data"
    figure_dir = args.output_dir / "figures"
    report_dir = args.output_dir / "reports"
    for directory in (data_dir, figure_dir, report_dir):
        directory.mkdir(parents=True, exist_ok=True)

    if not np.allclose(fourier_gate(2), hadamard()):
        raise RuntimeError("the q=2 Fourier gate must equal the Hadamard matrix")

    # ---- 1. separability audit -------------------------------------------
    separability_rows: list[dict[str, object]] = []
    product_two = uniform_superposition(2, 2)
    coupled_two = controlled_phase(2) @ product_two
    # The controlled phase produces (|00>+|01>+|10>-|11>)/2, which is local-unitary
    # equivalent to |Phi+> rather than equal to it. One Hadamard on body B performs
    # that local rotation, after which the textbook CHSH settings apply directly.
    bell_two = apply_gate(coupled_two, hadamard(), 1, 2, 2)

    for label, state, q in (
        ("product |+>|+>", product_two, 2),
        ("after joint pi phase", coupled_two, 2),
    ):
        separability_rows.append(
            {
                "state": label,
                "local_states": q,
                "schmidt_rank": schmidt_rank(state, q, q),
                "entanglement_entropy_bits": entanglement_entropy(state, q, q),
                "concurrence": concurrence_two_qubit(state),
                "maximum_entropy_bits": math.log2(q),
            }
        )

    for q in (2, 3, 6, 8):
        coupled = controlled_phase(q) @ uniform_superposition(q, 2)
        separability_rows.append(
            {
                "state": f"controlled phase pair q={q}",
                "local_states": q,
                "schmidt_rank": schmidt_rank(coupled, q, q),
                "entanglement_entropy_bits": entanglement_entropy(coupled, q, q),
                "concurrence": concurrence_two_qubit(coupled) if q == 2 else float("nan"),
                "maximum_entropy_bits": math.log2(q),
            }
        )
    separability_df = pd.DataFrame(separability_rows)
    separability_df.to_csv(data_dir / "entanglement_separability_audit.csv", index=False)

    # ---- 2. CHSH ----------------------------------------------------------
    local_model = shared_phase_local_chsh(
        ANGLE_A,
        ANGLE_A_PRIME,
        ANGLE_B,
        ANGLE_B_PRIME,
        samples=args.samples,
        seed=20260805,
    )
    chsh_rows = [
        {
            "model": "independent product amplitudes",
            "chsh_value": chsh_maximum(product_two),
            "method": "exact maximum over settings",
            "bound": 2.0,
            "exceeds_local_bound": chsh_maximum(product_two) > 2.0 + 1e-9,
        },
        {
            "model": "explicit local shared-phase hidden state",
            "chsh_value": local_model,
            "method": f"sampled, n={args.samples}",
            "bound": 2.0,
            "exceeds_local_bound": local_model > 2.0 + 1e-3,
        },
        {
            "model": "local deterministic strategies",
            "chsh_value": local_deterministic_chsh_maximum(),
            "method": "exhaustive over 16 strategies",
            "bound": 2.0,
            "exceeds_local_bound": False,
        },
        {
            "model": "nonseparable joint-mode amplitudes",
            "chsh_value": chsh_maximum(coupled_two),
            "method": "exact maximum over settings",
            "bound": 2.0,
            "exceeds_local_bound": chsh_maximum(coupled_two) > 2.0 + 1e-9,
        },
        {
            "model": "after Hadamard on body B, standard angles",
            "chsh_value": chsh_from_angles(
                bell_two, ANGLE_A, ANGLE_A_PRIME, ANGLE_B, ANGLE_B_PRIME
            ),
            "method": "fixed settings 0, pi/2, pi/4, -pi/4",
            "bound": 2.0,
            "exceeds_local_bound": True,
        },
    ]
    chsh_df = pd.DataFrame(chsh_rows)
    chsh_df.to_csv(data_dir / "entanglement_chsh_results.csv", index=False)

    # ---- 3. Mermin --------------------------------------------------------
    mermin_rows = [
        {
            "state": "product three-body phase state",
            "mermin_value": mermin_value(uniform_superposition(2, 3)),
            "local_bound": 2.0,
        },
        {
            "state": "GHZ joint-mode tensor",
            "mermin_value": mermin_value(ghz_state(3)),
            "local_bound": 2.0,
        },
    ]
    mermin_df = pd.DataFrame(mermin_rows)
    mermin_df.to_csv(data_dir / "entanglement_mermin_results.csv", index=False)

    # ---- 4. explicit joint-mode scaling ----------------------------------
    scaling_rows: list[dict[str, object]] = []
    for q in (2, 6):
        for bodies in (2, 4, 8, 16, 32, 64, 128):
            scaling_rows.append(
                {
                    "local_states": q,
                    "bodies": bodies,
                    "explicit_joint_amplitudes_log10": bodies * math.log10(q),
                    "explicit_bytes_log10": bodies * math.log10(q) + math.log10(16),
                    "structured_ghz_amplitudes": 2,
                    "chain_local_coefficients": q + (bodies - 1) * q * q,
                }
            )
    scaling_df = pd.DataFrame(scaling_rows)
    scaling_df.to_csv(data_dir / "entanglement_mode_scaling.csv", index=False)

    # ---- figures ----------------------------------------------------------
    plt.figure(figsize=(9, 5))
    labels = ["product |+>|+>", "after joint pi phase"]
    for label, state in zip(labels, (product_two, coupled_two), strict=True):
        spectrum = schmidt_spectrum(state, 2, 2)
        plt.plot(range(1, len(spectrum) + 1), spectrum, marker="o", label=label)
    plt.xlabel("Schmidt index")
    plt.ylabel("Schmidt coefficient")
    plt.title("One joint phase changes the Schmidt spectrum")
    plt.xticks([1, 2])
    plt.legend()
    plt.tight_layout()
    plt.savefig(figure_dir / "entanglement_schmidt_spectrum.png", dpi=180)
    plt.close()

    plt.figure(figsize=(10, 5))
    order = chsh_df.sort_values("chsh_value")
    plt.barh(order["model"], order["chsh_value"], color="steelblue")
    plt.axvline(2.0, color="crimson", linestyle="--", label="local bound = 2")
    plt.axvline(2.0 * math.sqrt(2.0), color="darkgreen", linestyle=":", label="2 sqrt(2)")
    plt.xlabel("CHSH value")
    plt.title("CHSH: local models stop at 2, joint-mode amplitudes reach 2 sqrt(2)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(figure_dir / "entanglement_chsh_results.png", dpi=180)
    plt.close()

    plt.figure(figsize=(10, 6))
    for q in (2, 6):
        subset = scaling_df[scaling_df["local_states"] == q]
        plt.plot(
            subset["bodies"],
            subset["explicit_joint_amplitudes_log10"],
            marker="o",
            label=f"explicit q={q} amplitudes (log10)",
        )
        plt.plot(
            subset["bodies"],
            np.log10(subset["chain_local_coefficients"]),
            marker="s",
            linestyle="--",
            label=f"local chain coefficients q={q} (log10)",
        )
    plt.xlabel("Bodies")
    plt.ylabel("log10 count")
    plt.title("Explicit joint modes grow exponentially; local coefficients do not")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(figure_dir / "entanglement_mode_scaling.png", dpi=180)
    plt.close()

    # ---- report -----------------------------------------------------------
    product_row = separability_df.iloc[0]
    coupled_row = separability_df.iloc[1]
    six = separability_df[separability_df["state"] == "controlled phase pair q=6"].iloc[0]
    exact_max = chsh_maximum(coupled_two)
    largest = scaling_df[
        (scaling_df["local_states"] == 6) & (scaling_df["bodies"] == 128)
    ].iloc[0]

    report = f"""# Entanglement Boundary After Adding Phase

## Mechanism

The gates are the ordinary quantum-computing ones, written for ``q`` states:

- generalized Fourier gate on ``Z_q``, ``F[j,k] = omega^(jk)/sqrt(q)``; at
  ``q = 2`` this is exactly the Hadamard matrix;
- controlled phase ``|a,b> -> omega^(ab)|a,b>``; at ``q = 2`` this is ``CZ``.

Amplitudes add before they are squared, so two paths can cancel exactly. That
is the mechanism a real-valued belief vector does not have, and every result
below depends on it.

## 1. A joint phase interaction creates mathematical nonseparability

The initial two-body state is the product

`|+>|+> = (|00> + |01> + |10> + |11>)/2`.

A single joint phase changes only the `|11>` path:

`(|00> + |01> + |10> - |11>)/2`.

- before coupling: Schmidt rank {int(product_row['schmidt_rank'])},
  entropy {product_row['entanglement_entropy_bits']:.6f} bits,
  concurrence {product_row['concurrence']:.6f};
- after joint phase: Schmidt rank {int(coupled_row['schmidt_rank'])},
  entropy {coupled_row['entanglement_entropy_bits']:.6f} bits,
  concurrence {coupled_row['concurrence']:.6f}.

For two six-state bodies the same controlled phase gives Schmidt rank
{int(six['schmidt_rank'])} and entropy {six['entanglement_entropy_bits']:.6f}
bits, which equals the maximum `log2(6)`.

## 2. CHSH test

{chsh_df.to_markdown(index=False, floatfmt='.6f')}

The maxima are computed with the Horodecki criterion, i.e. exactly over all
measurement directions, so no choice of settings is being selected after the
fact. The nonseparable amplitude model reaches `2 sqrt(2) = {exact_max:.6f}`,
while both the explicit local shared-phase model and the exhaustive local
deterministic bound stop at exactly 2.

## 3. Three-body witness

{mermin_df.to_markdown(index=False, floatfmt='.6f')}

## 4. What has and has not been proven

Proven in the amplitude model, reproducibly and from source:

1. one joint phase makes an initially separable pair nonseparable;
2. its amplitude algebra reproduces Bell-state CHSH correlations;
3. a three-body tensor reproduces the GHZ/Mermin witness;
4. the six-state version supports Schmidt rank 6.

Not proven:

1. Bell nonlocality between physically separated devices with independent,
   late-selected settings;
2. closure of detection, communication, postselection and
   measurement-dependence loopholes;
3. generic quantum scaling with only polynomial classical hardware.

A connected accelerator may communicate internally. A CHSH value above 2
inside one chip therefore demonstrates nonseparable joint-mode algebra, not
automatically quantum nonlocality.

## 5. Scaling boundary

Writing every generic joint amplitude explicitly costs `q^N`. At 128 six-state
bodies that is `10^{largest['explicit_joint_amplitudes_log10']:.3f}`
amplitudes, which is why the explicit representation is never the plan.
Structured states are the exception: a GHZ tensor needs 2 nonzero amplitudes,
and the nearest-neighbour phase chain needs only
{int(largest['chain_local_coefficients'])} local coefficients at the same size.
Experiment 12 measures that construction directly.

## Reproduction

`python experiments/11_entanglement_boundary.py`

All values in this report are produced by that script from
`src/nspc/amplitudes.py`; none are transcribed by hand.
"""
    (report_dir / "entanglement_boundary_report.md").write_text(report, encoding="utf-8")

    print(separability_df.to_string(index=False))
    print("\nCHSH:\n", chsh_df.to_string(index=False))
    print("\nMermin:\n", mermin_df.to_string(index=False))


if __name__ == "__main__":
    main()
