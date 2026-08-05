"""Projection-body constructions used by the experiments."""
from __future__ import annotations

import itertools
import numpy as np

from .gf3 import all_states, state_index


def projective_directions(dimension: int) -> np.ndarray:
    """Return one representative of every 1-D direction in GF(3)^d.

    Vectors that differ by multiplication with 2 represent the same
    projective direction. The first non-zero coordinate is normalized to 1.
    """
    representatives: dict[tuple[int, ...], tuple[int, ...]] = {}

    for raw in itertools.product(range(3), repeat=dimension):
        if not any(raw):
            continue
        vector = np.asarray(raw, dtype=np.int64)
        first = int(np.flatnonzero(vector)[0])
        inverse = 1 if vector[first] == 1 else 2
        normalized = tuple((vector * inverse) % 3)
        representatives[normalized] = normalized

    return np.asarray(sorted(representatives), dtype=np.int8)


def simplex_codebook(dimension: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return states, projective directions and all projection codewords."""
    states = all_states(dimension)
    directions = projective_directions(dimension)
    words = (states @ directions.T) % 3
    return states, directions, words.astype(np.int8)


def pairwise_hamming_distances(words: np.ndarray) -> np.ndarray:
    values: list[int] = []
    for index in range(len(words)):
        values.extend(
            np.sum(words[index] != words[index + 1 :], axis=1).tolist()
        )
    return np.asarray(values, dtype=np.int64)


def affine_permutation(
    states: np.ndarray,
    matrix: np.ndarray,
    offset: np.ndarray,
) -> np.ndarray:
    """Return the state-index permutation induced by z -> Mz + t."""
    output = (states @ np.asarray(matrix).T + offset) % 3
    return np.asarray([state_index(row) for row in output], dtype=np.int64)


def nearest_codeword(observed: np.ndarray, words: np.ndarray) -> np.ndarray:
    """Decode batches of noisy projection words by minimum Hamming distance."""
    observed = np.asarray(observed)
    result = np.empty(len(observed), dtype=np.int64)
    batch_size = 5000
    for start in range(0, len(observed), batch_size):
        stop = min(start + batch_size, len(observed))
        distances = np.sum(
            observed[start:stop, None, :] != words[None, :, :],
            axis=2,
        )
        result[start:stop] = np.argmin(distances, axis=1)
    return result
