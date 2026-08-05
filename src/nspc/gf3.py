"""Small linear-algebra helpers over the finite field GF(3)."""
from __future__ import annotations

import itertools
import numpy as np


def all_states(dimension: int) -> np.ndarray:
    """Return all vectors in GF(3)^dimension in lexicographic order."""
    return np.asarray(
        list(itertools.product(range(3), repeat=dimension)),
        dtype=np.int8,
    )


def state_index(state: np.ndarray) -> int:
    """Encode a GF(3) vector as a base-3 integer."""
    value = 0
    for symbol in np.asarray(state, dtype=int):
        value = value * 3 + int(symbol)
    return value


def rank(matrix: np.ndarray) -> int:
    """Compute matrix rank over GF(3)."""
    a = np.asarray(matrix, dtype=np.int64).copy() % 3
    rows, columns = a.shape
    pivot_row = 0

    for column in range(columns):
        pivots = np.flatnonzero(a[pivot_row:, column])
        if len(pivots) == 0:
            continue

        pivot = pivot_row + int(pivots[0])
        a[[pivot_row, pivot]] = a[[pivot, pivot_row]]

        if a[pivot_row, column] == 2:
            a[pivot_row] = (2 * a[pivot_row]) % 3

        for row in range(rows):
            if row == pivot_row or a[row, column] == 0:
                continue
            factor = int(a[row, column])
            a[row] = (a[row] - factor * a[pivot_row]) % 3

        pivot_row += 1
        if pivot_row == rows:
            break

    return pivot_row


def inverse(matrix: np.ndarray) -> np.ndarray:
    """Invert a square matrix over GF(3), raising ValueError if singular."""
    matrix = np.asarray(matrix, dtype=np.int64) % 3
    n = matrix.shape[0]
    if matrix.shape != (n, n):
        raise ValueError("matrix must be square")

    augmented = np.concatenate(
        [matrix.copy(), np.eye(n, dtype=np.int64)],
        axis=1,
    )
    pivot_row = 0

    for column in range(n):
        pivots = np.flatnonzero(augmented[pivot_row:, column])
        if len(pivots) == 0:
            raise ValueError("matrix is singular over GF(3)")

        pivot = pivot_row + int(pivots[0])
        augmented[[pivot_row, pivot]] = augmented[[pivot, pivot_row]]

        if augmented[pivot_row, column] == 2:
            augmented[pivot_row] = (2 * augmented[pivot_row]) % 3

        for row in range(n):
            if row == pivot_row or augmented[row, column] == 0:
                continue
            factor = int(augmented[row, column])
            augmented[row] = (
                augmented[row] - factor * augmented[pivot_row]
            ) % 3

        pivot_row += 1

    return augmented[:, n:] % 3


def random_invertible(
    rng: np.random.Generator,
    dimension: int = 3,
) -> tuple[np.ndarray, np.ndarray]:
    """Generate a random invertible GF(3) matrix and its inverse."""
    while True:
        candidate = rng.integers(
            0,
            3,
            size=(dimension, dimension),
            dtype=np.int64,
        )
        try:
            return candidate, inverse(candidate)
        except ValueError:
            continue
