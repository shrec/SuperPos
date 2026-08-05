"""Binary cube-body feature codes and exact combinatorial utilities."""
from __future__ import annotations

import itertools
from typing import Literal

import numpy as np

CubeFeatureKind = Literal["raw", "faces", "edges", "corners", "full", "repetition26"]


def binary_cube_states() -> np.ndarray:
    """Return the eight binary states in lexicographic order."""
    return np.asarray(list(itertools.product((0, 1), repeat=3)), dtype=np.uint8)


def cube_feature_blocks(states: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """Return face, edge, corner and full binary features for cube states.

    The construction uses:

    - six face literals: ``not x, x, not y, y, not z, z``;
    - twelve edge minterms: four assignments for each axis pair;
    - eight corner minterms: one for every complete three-bit assignment.
    """
    if states is None:
        states = binary_cube_states()
    states = np.asarray(states, dtype=np.uint8)
    if states.ndim != 2 or states.shape[1] != 3:
        raise ValueError("states must have shape (n, 3)")

    face_columns: list[np.ndarray] = []
    for axis in range(3):
        face_columns.extend((1 - states[:, axis], states[:, axis]))
    faces = np.stack(face_columns, axis=1).astype(np.uint8)

    edge_columns: list[np.ndarray] = []
    for left, right in ((0, 1), (0, 2), (1, 2)):
        for left_value, right_value in itertools.product((0, 1), repeat=2):
            edge_columns.append(
                ((states[:, left] == left_value) & (states[:, right] == right_value))
                .astype(np.uint8)
            )
    edges = np.stack(edge_columns, axis=1)

    corner_columns: list[np.ndarray] = []
    for corner in itertools.product((0, 1), repeat=3):
        corner_columns.append(
            np.all(states == np.asarray(corner, dtype=np.uint8), axis=1).astype(np.uint8)
        )
    corners = np.stack(corner_columns, axis=1)

    return {
        "raw": states.copy(),
        "faces": faces,
        "edges": edges,
        "corners": corners,
        "full": np.concatenate((faces, edges, corners), axis=1),
        "repetition26": np.concatenate(
            (
                np.repeat(states[:, 0:1], 9, axis=1),
                np.repeat(states[:, 1:2], 9, axis=1),
                np.repeat(states[:, 2:3], 8, axis=1),
            ),
            axis=1,
        ),
    }


def pairwise_hamming_matrix(codebook: np.ndarray) -> np.ndarray:
    """Return the full pairwise Hamming-distance matrix."""
    codebook = np.asarray(codebook, dtype=np.uint8)
    return np.sum(codebook[:, None, :] != codebook[None, :, :], axis=2)


def decode_nearest_random_ties(
    observed: np.ndarray,
    codebook: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    """Decode binary observations by nearest Hamming distance.

    Ties are resolved uniformly at random to avoid favoring low-index states.
    """
    observed = np.asarray(observed, dtype=np.uint8)
    codebook = np.asarray(codebook, dtype=np.uint8)
    distances = np.sum(observed[:, None, :] != codebook[None, :, :], axis=2)
    minimum = distances.min(axis=1, keepdims=True)
    ties = distances == minimum
    tie_break = rng.random(ties.shape)
    tie_break[~ties] = -1.0
    return np.argmax(tie_break, axis=1)


def proper_cube_rotations() -> np.ndarray:
    """Return all 24 orientation-preserving signed permutation matrices."""
    rotations: list[np.ndarray] = []
    for permutation in itertools.permutations(range(3)):
        permutation_matrix = np.eye(3, dtype=int)[:, permutation]
        for signs in itertools.product((-1, 1), repeat=3):
            candidate = permutation_matrix @ np.diag(signs)
            if round(float(np.linalg.det(candidate))) == 1:
                rotations.append(candidate)
    return np.asarray(rotations, dtype=int)


def separating_sensor_subsets(
    codebook: np.ndarray,
    subset_size: int,
) -> list[tuple[int, ...]]:
    """Return port subsets whose signatures distinguish every codeword."""
    codebook = np.asarray(codebook, dtype=np.uint8)
    separating: list[tuple[int, ...]] = []
    for columns in itertools.combinations(range(codebook.shape[1]), subset_size):
        signatures = {tuple(row) for row in codebook[:, columns]}
        if len(signatures) == len(codebook):
            separating.append(columns)
    return separating


def cube_boolean_function_count() -> int:
    """Verify that selected corner minterms realize every 3-input Boolean function."""
    states = binary_cube_states()
    corners = cube_feature_blocks(states)["corners"]
    realized: set[tuple[int, ...]] = set()
    for selector_mask in range(1 << 8):
        selected = np.asarray(
            [(selector_mask >> index) & 1 for index in range(8)],
            dtype=np.uint8,
        )
        output = np.any(corners & selected[None, :], axis=1).astype(np.uint8)
        realized.add(tuple(int(value) for value in output))
    return len(realized)
