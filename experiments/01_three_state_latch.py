#!/usr/bin/env python3
"""
Natural-superposition projection computer: minimal proof-of-concept.

Model
-----
Each element has one physical orientation theta_i, but exposes three
simultaneous projections:

    p_i[k] = cos(theta_i - alpha_k)
    alpha = {0, 2*pi/3, 4*pi/3}

The previous element changes the preferred sensor/field orientation of the
next element. A three-well potential gives three stable latched orientations.
After computation, coupling can be removed and the state remains. A reset
field returns every element to the neutral reference orientation.

This is a classical nonlinear physical-computing model, not a claim of
quantum coherence. Its purpose is to test whether one physical state with
multiple simultaneous projections can be used as a computational primitive.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


@dataclass
class Config:
    n: int = 16
    coupling: float = 2.0
    well_strength: float = 0.15
    anchor_strength: float = 5.0
    dt: float = 0.02
    compute_steps: int = 1400
    latch_steps: int = 400
    reset_steps: int = 500
    reset_strength: float = 4.0
    noise: float = 0.0


ALPHAS = np.array([0.0, 2.0 * np.pi / 3.0, 4.0 * np.pi / 3.0])
B = np.column_stack((np.cos(ALPHAS), np.sin(ALPHAS)))
B_PLUS = (2.0 / 3.0) * B.T


def wrap_angle(theta: np.ndarray) -> np.ndarray:
    return (theta + np.pi) % (2.0 * np.pi) - np.pi


def projections(theta: np.ndarray) -> np.ndarray:
    """Return all three simultaneous projection channels for every element."""
    return np.cos(theta[:, None] - ALPHAS[None, :])


def projection_transfer(delta: float) -> np.ndarray:
    """
    Linear operator that rotates a valid three-channel projection vector
    by delta in the underlying 2D orientation space.
    """
    rot = np.array(
        [[np.cos(delta), -np.sin(delta)],
         [np.sin(delta),  np.cos(delta)]],
        dtype=float,
    )
    return B @ rot @ B_PLUS


def decode_category(theta: np.ndarray) -> np.ndarray:
    return np.mod(
        np.rint((theta % (2.0 * np.pi)) / (2.0 * np.pi / 3.0)).astype(int),
        3,
    )


def build_problem(n: int, rng: np.random.Generator):
    """
    Build a chain of relative orientation constraints.
    delta_i says how node i should be rotated relative to node i-1.
    """
    target = np.empty(n, dtype=int)
    increments = rng.integers(0, 3, size=n)
    increments[0] = 0
    target[0] = int(rng.integers(0, 3))
    for i in range(1, n):
        target[i] = (target[i - 1] + increments[i]) % 3
    target_angles = 2.0 * np.pi * target / 3.0
    deltas = 2.0 * np.pi * increments / 3.0
    return target, target_angles, increments, deltas


def run_compute(cfg: Config, seed: int = 0, record_every: int = 5):
    rng = np.random.default_rng(seed)
    target, target_angles, increments, deltas = build_problem(cfg.n, rng)

    initial_categories = rng.integers(0, 3, size=cfg.n)
    theta = (
        2.0 * np.pi * initial_categories / 3.0
        + rng.normal(0.0, 0.10, size=cfg.n)
    )

    category_history = []
    accuracy_history = []

    for step in range(cfg.compute_steps):
        preferred = np.empty(cfg.n)
        preferred[0] = target_angles[0]
        preferred[1:] = theta[:-1] + deltas[1:]

        torque = np.zeros(cfg.n)
        torque[0] = cfg.anchor_strength * np.sin(preferred[0] - theta[0])
        torque[1:] = cfg.coupling * np.sin(preferred[1:] - theta[1:])

        # Three-well physical potential: minima at 0, 120 and 240 degrees.
        torque += -3.0 * cfg.well_strength * np.sin(3.0 * theta)

        theta += (
            cfg.dt * torque
            + math.sqrt(cfg.dt) * cfg.noise * rng.normal(size=cfg.n)
        )
        theta = wrap_angle(theta)

        if step % record_every == 0:
            decoded = decode_category(theta)
            category_history.append(decoded.copy())
            accuracy_history.append(float(np.mean(decoded == target)))

    return {
        "theta": theta,
        "target": target,
        "target_angles": target_angles,
        "increments": increments,
        "deltas": deltas,
        "initial_categories": initial_categories,
        "category_history": np.asarray(category_history),
        "accuracy_history": np.asarray(accuracy_history),
    }


def run_latch(theta: np.ndarray, cfg: Config) -> np.ndarray:
    """Remove couplings; the local three-well potential holds the result."""
    state = theta.copy()
    for _ in range(cfg.latch_steps):
        torque = -3.0 * cfg.well_strength * np.sin(3.0 * state)
        state = wrap_angle(state + cfg.dt * torque)
    return state


def run_reset(theta: np.ndarray, cfg: Config) -> np.ndarray:
    """Replace the three-well behavior with a single reference well at zero."""
    state = theta.copy()
    for _ in range(cfg.reset_steps):
        torque = -cfg.reset_strength * np.sin(state)
        state = wrap_angle(state + cfg.dt * torque)
    return state


def monte_carlo(noise_levels, trials: int = 100, n: int = 16):
    rows = []
    for noise in noise_levels:
        accuracies = []
        for seed in range(trials):
            cfg = Config(
                n=n,
                noise=float(noise),
                compute_steps=1200,
            )
            result = run_compute(cfg, seed=seed, record_every=20)
            decoded = decode_category(result["theta"])
            acc = float(np.mean(decoded == result["target"]))
            accuracies.append(acc)

        values = np.asarray(accuracies)
        rows.append(
            {
                "noise": noise,
                "mean_node_accuracy": float(values.mean()),
                "full_pattern_success_rate": float(np.mean(values == 1.0)),
                "trials": trials,
            }
        )
    return pd.DataFrame(rows)


def main():
    cfg = Config()
    result = run_compute(cfg, seed=7)
    latched = run_latch(result["theta"], cfg)
    reset = run_reset(latched, cfg)

    computed = decode_category(result["theta"])
    latched_decoded = decode_category(latched)
    reset_decoded = decode_category(reset)

    print("Target: ", result["target"].tolist())
    print("Initial:", result["initial_categories"].tolist())
    print("Final:  ", computed.tolist())
    print("Compute accuracy:", np.mean(computed == result["target"]))
    print("Latch preserved:", np.array_equal(computed, latched_decoded))
    print("Reset to zero:", np.all(reset_decoded == 0))

    print("\nProjection transfer matrices:")
    for steps in (0, 1, 2):
        delta = steps * 2.0 * np.pi / 3.0
        print(f"\ndelta = {steps} * 120 degrees")
        print(np.round(projection_transfer(delta), 6))

    robustness = monte_carlo([0.0, 0.3, 0.5, 0.8, 1.0])
    print("\nRobustness:")
    print(robustness.to_string(index=False))


if __name__ == "__main__":
    main()
