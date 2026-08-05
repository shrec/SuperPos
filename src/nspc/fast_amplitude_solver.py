"""Optimized amplitude (product-state QAOA) solver.

Same algorithm as ``amplitude_solver.solve_amplitude_model`` — complex
amplitudes evolved by an alternating cost-phase unitary ``exp(-i gamma E)`` and
a shift-mixer unitary ``exp(-i beta M)`` — but with the same hot-path
optimizations as ``fast_solver`` so that a fair comparison of "what wave
functions add" is not confounded by the amplitude path being unoptimized:

- the Fourier basis of the mixer is precomputed once (invariant in q);
- the cost/mix angle schedules are precomputed arrays;
- the local-energy computation reuses preallocated buffers and a bincount
  scatter instead of ``np.add.at``.

The RNG stream (one complex Gaussian init per restart, no per-round draw) is
preserved, so this is numerically equivalent to the reference amplitude solver
up to floating-point summation order. Product-state ansatz only: one amplitude
vector per variable, O(N q) per layer — a classical algorithm, not a joint-
tensor (entangled) simulation, so it stays on the efficient side of the
exponential wall.
"""
from __future__ import annotations

import time

import numpy as np

from .amplitude_solver import AmplitudeResult
from .factor_solver import FactorModel
from .fast_solver import fast_total_energy


def _fourier_basis(q: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    indices = np.arange(q)
    fourier = np.exp(2.0j * np.pi * np.outer(indices, indices) / q) / np.sqrt(q)
    eigenvalues = np.cos(2.0 * np.pi * indices / q)
    return fourier, fourier.conj().T, eigenvalues


def solve_amplitude_model_fast(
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
    if rounds < 2:
        raise ValueError("rounds must be at least 2")
    if model.higher_factors:
        raise ValueError("fast amplitude solver supports unary + pairwise models only")

    n = model.variable_count
    q = model.local_states
    unary = model.unary_energy
    pl, pr, pe = model.pairwise_left, model.pairwise_right, model.pairwise_energy
    n_edges = len(pl)
    has_pw = n_edges > 0

    fractions = np.arange(rounds, dtype=np.float64) / (rounds - 1)
    cost_angles = start_cost_angle * (end_cost_angle / start_cost_angle) ** fractions
    mix_angles = start_mix_angle * (end_mix_angle / start_mix_angle) ** fractions
    fourier, fourier_h, eigenvalues = _fourier_basis(q)

    local = np.empty((n, q), dtype=np.float64)
    probs = np.empty((n, q), dtype=np.float64)
    left_b = np.empty((n_edges, q)) if has_pw else None
    right_b = np.empty((n_edges, q)) if has_pw else None
    to_left = np.empty((n_edges, q)) if has_pw else None
    to_right = np.empty((n_edges, q)) if has_pw else None

    rng = np.random.default_rng(seed)
    best: AmplitudeResult | None = None
    start_time = time.perf_counter()

    for restart in range(restarts):
        amplitudes = rng.normal(size=(n, q)) + 1.0j * rng.normal(size=(n, q))
        amplitudes /= np.linalg.norm(amplitudes, axis=1, keepdims=True)

        for r in range(rounds):
            np.abs(amplitudes, out=probs)
            probs *= probs
            probs /= probs.sum(axis=1, keepdims=True)

            # optimized expected local energies (mean-field), reused buffers
            np.copyto(local, unary)
            if has_pw:
                np.take(probs, pl, axis=0, out=left_b)
                np.take(probs, pr, axis=0, out=right_b)
                np.einsum("eab,eb->ea", pe, right_b, out=to_left, optimize=True)
                np.einsum("eab,ea->eb", pe, left_b, out=to_right, optimize=True)
                for s in range(q):
                    local[:, s] += np.bincount(pl, weights=to_left[:, s], minlength=n)
                    local[:, s] += np.bincount(pr, weights=to_right[:, s], minlength=n)
            local -= local.mean(axis=1, keepdims=True)

            # cost-phase unitary, then mixer unitary (amplitudes can cancel)
            amplitudes *= np.exp(-1.0j * cost_angles[r] * local)
            mixer = (fourier * np.exp(-1.0j * mix_angles[r] * eigenvalues)) @ fourier_h
            amplitudes = amplitudes @ mixer.T
            amplitudes /= np.linalg.norm(amplitudes, axis=1, keepdims=True)

            final = np.abs(amplitudes) ** 2
            states = np.argmax(final, axis=1)
            energy = fast_total_energy(model, states)
            if best is None or energy < best.energy:
                best = AmplitudeResult(
                    states=states.copy(),
                    energy=energy,
                    best_round=r,
                    restart=restart,
                    probabilities=final / final.sum(axis=1, keepdims=True),
                    seconds=0.0,
                )

    assert best is not None
    best.seconds = time.perf_counter() - start_time
    return best
