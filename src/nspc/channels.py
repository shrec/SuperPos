"""Noise channels for raw trits and correlated projection codewords."""
from __future__ import annotations

import numpy as np

from .gf3 import state_index
from .projections import nearest_codeword


def corrupt_symbols(
    values: np.ndarray,
    probability: float,
    rng: np.random.Generator,
) -> np.ndarray:
    result = np.asarray(values).copy()
    mask = rng.random(result.shape) < probability
    changes = rng.integers(1, 3, size=result.shape)
    result[mask] = (result[mask] + changes[mask]) % 3
    return result


def raw_trit_confusion(
    states: np.ndarray,
    probability: float,
) -> np.ndarray:
    """Exact 27x27 independent-symbol transition matrix."""
    state_count = len(states)
    confusion = np.zeros((state_count, state_count), dtype=float)

    for true_index, true_state in enumerate(states):
        for observed_index, observed_state in enumerate(states):
            value = 1.0
            for true_symbol, observed_symbol in zip(true_state, observed_state):
                value *= (
                    1.0 - probability
                    if true_symbol == observed_symbol
                    else probability / 2.0
                )
            confusion[true_index, observed_index] = value

    return confusion


def simplex_confusion(
    states: np.ndarray,
    words: np.ndarray,
    probability: float,
    *,
    samples: int,
    seed: int,
) -> np.ndarray:
    """Estimate the nearest-codeword transition matrix for a linear code."""
    rng = np.random.default_rng(seed)
    received = np.zeros((samples, words.shape[1]), dtype=np.int8)
    received = corrupt_symbols(received, probability, rng)
    decoded = nearest_codeword(received, words)
    additive_errors = states[decoded]

    state_count = len(states)
    confusion = np.zeros((state_count, state_count), dtype=float)

    for true_index, true_state in enumerate(states):
        observed = (true_state[None, :] + additive_errors) % 3
        observed_indices = np.asarray(
            [state_index(row) for row in observed],
            dtype=np.int64,
        )
        confusion[true_index] = (
            np.bincount(observed_indices, minlength=state_count) / samples
        )

    return confusion


def coherent_shift_table(states: np.ndarray) -> np.ndarray:
    """Return addition table for coherent GF(3) body-state shifts.

    A coherent shift changes the complete internal body state, so every
    projection changes consistently. Such an error is another valid codeword
    and cannot be detected by the local projection decoder alone.
    """
    table = np.empty((len(states), len(states)), dtype=np.int64)
    for left_index, left in enumerate(states):
        for delta_index, delta in enumerate(states):
            table[left_index, delta_index] = state_index((left + delta) % 3)
    return table
