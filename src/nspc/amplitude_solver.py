"""Amplitude relaxation: the same factor models solved with complex amplitudes.

The real-valued runtime in :mod:`nspc.factor_solver` keeps a probability vector
per variable, so evidence can only reinforce. This module keeps a complex
amplitude vector instead and alternates the two layers used by quantum
optimization algorithms:

1. a cost layer ``exp(-i gamma E_local)`` that rotates each alternative by its
   own mean-field energy;
2. a mixer layer ``exp(-i beta M)`` with ``M = (X + X^dagger)/2`` for the
   cyclic shift ``X``, applied in the Fourier basis. At ``q = 2`` this is
   exactly the transverse-field mixer ``exp(-i beta X)``.

Amplitudes are added before they are squared, so two contributions can cancel.
That is the only mechanism this module has that the real-valued solver does
not, and the benchmark exists to find out whether it is worth its cost.

The ansatz is a product state: one amplitude vector per variable, never a joint
tensor. Cost is therefore ``O(N q)`` per layer plus one ``q x q`` transform,
which is the same order as the real-valued solver and keeps the comparison
honest. It is a classical algorithm, not a simulation of quantum hardware.
"""
from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np

from .factor_solver import FactorModel, expected_local_energies, total_energy


@dataclass(slots=True)
class AmplitudeResult:
    states: np.ndarray
    energy: float
    best_round: int
    restart: int
    probabilities: np.ndarray
    seconds: float


def shift_mixer(local_states: int, angle: float) -> np.ndarray:
    """Return ``exp(-i angle M)`` with ``M = (X + X^dagger)/2``.

    ``X`` is the cyclic shift on ``q`` states. Its symmetrized form is
    Hermitian with eigenvalues ``cos(2 pi k / q)`` in the Fourier basis, so the
    mixer is diagonal there. At ``q = 2`` this reduces to ``exp(-i angle X)``.
    """
    indices = np.arange(local_states)
    fourier = np.exp(
        2.0j * np.pi * np.outer(indices, indices) / local_states
    ) / np.sqrt(local_states)
    eigenvalues = np.cos(2.0 * np.pi * indices / local_states)
    return fourier @ np.diag(np.exp(-1.0j * angle * eigenvalues)) @ fourier.conj().T


def solve_amplitude_model(
    model: FactorModel,
    *,
    rounds: int = 500,
    restarts: int = 8,
    start_cost_angle: float = 0.05,
    end_cost_angle: float = 1.2,
    start_mix_angle: float = 1.0,
    end_mix_angle: float = 0.02,
    seed: int = 0,
) -> AmplitudeResult:
    """Solve by alternating cost-phase and mixer layers on complex amplitudes."""
    if rounds < 2:
        raise ValueError("rounds must be at least 2")

    rng = np.random.default_rng(seed)
    q = model.local_states
    best: AmplitudeResult | None = None
    start_time = time.perf_counter()

    for restart in range(restarts):
        amplitudes = (
            rng.normal(size=(model.variable_count, q))
            + 1.0j * rng.normal(size=(model.variable_count, q))
        )
        amplitudes /= np.linalg.norm(amplitudes, axis=1, keepdims=True)

        for round_index in range(rounds):
            fraction = round_index / (rounds - 1)
            cost_angle = start_cost_angle * (
                end_cost_angle / start_cost_angle
            ) ** fraction
            mix_angle = start_mix_angle * (
                end_mix_angle / start_mix_angle
            ) ** fraction

            probabilities = np.abs(amplitudes) ** 2
            probabilities /= probabilities.sum(axis=1, keepdims=True)

            local_energy = expected_local_energies(model, probabilities)
            local_energy = local_energy - local_energy.mean(axis=1, keepdims=True)

            # Cost layer: each alternative picks up a phase set by its energy.
            amplitudes = amplitudes * np.exp(-1.0j * cost_angle * local_energy)
            # Mixer layer: amplitudes of different alternatives are combined
            # additively, so they can cancel.
            amplitudes = amplitudes @ shift_mixer(q, mix_angle).T
            amplitudes /= np.linalg.norm(amplitudes, axis=1, keepdims=True)

            probabilities = np.abs(amplitudes) ** 2
            states = np.argmax(probabilities, axis=1)
            energy = total_energy(model, states)
            if best is None or energy < best.energy:
                best = AmplitudeResult(
                    states=states.copy(),
                    energy=energy,
                    best_round=round_index,
                    restart=restart,
                    probabilities=probabilities
                    / probabilities.sum(axis=1, keepdims=True),
                    seconds=0.0,
                )

    assert best is not None
    best.seconds = time.perf_counter() - start_time
    return best
