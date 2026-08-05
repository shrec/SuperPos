"""Ternary cube-body geometry over GF(3).

A body contains three ternary coordinates.  The 26 non-zero vectors in
GF(3)^3 are interpreted as oriented cube directions:

- 6 face directions (support size 1),
- 12 edge directions (support size 2),
- 8 corner directions (support size 3).

Antipodal directions ``v`` and ``-v`` form 13 projective axes.  A port in
direction ``v`` returns ``v dot state (mod 3)``.  Consequently the full
26-port code is a duplicated/antipodal ternary simplex code [26, 3, 18]_3,
while one port per antipodal pair is the standard [13, 3, 9]_3 code.
"""
from __future__ import annotations

import itertools

import numpy as np

from .gf3 import all_states, rank
from .projections import projective_directions


def ternary_cube_states() -> np.ndarray:
    """Return all 27 cube-lattice states in GF(3)^3.

    Symbol convention:

    - 0: neutral/center on an axis,
    - 1: positive side,
    - 2: negative side (equivalent to -1 mod 3).
    """
    return all_states(3)


def oriented_cube_directions() -> np.ndarray:
    """Return all 26 non-zero oriented directions in GF(3)^3.

    Directions are ordered by geometric class (faces, edges, corners) and
    then lexicographically inside each class.
    """
    vectors = [
        vector
        for vector in itertools.product(range(3), repeat=3)
        if any(vector)
    ]
    vectors.sort(key=lambda vector: (sum(value != 0 for value in vector), vector))
    return np.asarray(vectors, dtype=np.int8)


def direction_blocks() -> dict[str, np.ndarray]:
    """Return face, edge, corner, projective and full direction sets."""
    full = oriented_cube_directions()
    support = np.count_nonzero(full, axis=1)
    return {
        "faces": full[support == 1],
        "edges": full[support == 2],
        "corners": full[support == 3],
        "projective13": projective_directions(3),
        "full": full,
    }


def ternary_cube_codebooks(
    states: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Return raw, geometric, projective and repetition codebooks."""
    if states is None:
        states = ternary_cube_states()
    states = np.asarray(states, dtype=np.int8)
    if states.shape != (27, 3):
        raise ValueError("states must contain the 27 GF(3)^3 states")

    directions = direction_blocks()
    result = {"raw": states.copy()}
    for name, block in directions.items():
        result[name] = ((states @ block.T) % 3).astype(np.int8)

    result["repetition26"] = np.concatenate(
        (
            np.repeat(states[:, 0:1], 9, axis=1),
            np.repeat(states[:, 1:2], 9, axis=1),
            np.repeat(states[:, 2:3], 8, axis=1),
        ),
        axis=1,
    ).astype(np.int8)
    return result


def pairwise_hamming_matrix(codebook: np.ndarray) -> np.ndarray:
    """Return the complete pairwise Hamming-distance matrix."""
    values = np.asarray(codebook)
    return np.sum(values[:, None, :] != values[None, :, :], axis=2)


def decode_nearest_random_ties(
    observed: np.ndarray,
    codebook: np.ndarray,
    rng: np.random.Generator,
    *,
    batch_size: int = 5000,
) -> np.ndarray:
    """Decode q-ary observations by Hamming distance with unbiased ties."""
    observed = np.asarray(observed)
    codebook = np.asarray(codebook)
    decoded = np.empty(len(observed), dtype=np.int64)

    for start in range(0, len(observed), batch_size):
        stop = min(start + batch_size, len(observed))
        distances = np.sum(
            observed[start:stop, None, :] != codebook[None, :, :],
            axis=2,
        )
        minimum = distances.min(axis=1, keepdims=True)
        ties = distances == minimum
        random_values = rng.random(ties.shape)
        random_values[~ties] = -1.0
        decoded[start:stop] = np.argmax(random_values, axis=1)

    return decoded


def antipodal_pairs() -> tuple[np.ndarray, np.ndarray]:
    """Return indices pairing each projective axis with its two orientations.

    The result has shape ``(13, 2)``.  Column 0 points to representative
    ``v`` and column 1 to its antipode ``2v`` in the 26-direction array.
    """
    full = oriented_cube_directions()
    lookup = {tuple(int(value) for value in vector): index for index, vector in enumerate(full)}
    representatives = projective_directions(3)
    pairs = np.empty((len(representatives), 2), dtype=np.int64)
    for index, vector in enumerate(representatives):
        pairs[index, 0] = lookup[tuple(int(value) for value in vector)]
        pairs[index, 1] = lookup[tuple(int(value) for value in (2 * vector) % 3)]
    return representatives, pairs


def independent_sensor_triples(
    directions: np.ndarray | None = None,
) -> list[tuple[int, int, int]]:
    """Return all three-port subsets that reconstruct the complete state."""
    if directions is None:
        directions = projective_directions(3)
    directions = np.asarray(directions, dtype=np.int8)
    triples: list[tuple[int, int, int]] = []
    for columns in itertools.combinations(range(len(directions)), 3):
        if rank(directions[list(columns)]) == 3:
            triples.append(columns)
    return triples


def lattice_class_counts(states: np.ndarray | None = None) -> dict[str, int]:
    """Classify 3x3x3 lattice positions as center/face/edge/corner."""
    if states is None:
        states = ternary_cube_states()
    support = np.count_nonzero(states, axis=1)
    return {
        "center": int(np.sum(support == 0)),
        "face_centers": int(np.sum(support == 1)),
        "edge_centers": int(np.sum(support == 2)),
        "corners": int(np.sum(support == 3)),
    }


def face_region_columns(axis: int, value: int) -> np.ndarray:
    """Return the nine oriented ports belonging to one signed cube face.

    For example, ``axis=0, value=1`` selects all directions ``(1, y, z)``.
    It contains one face-normal port, four incident edge directions and four
    incident corner directions.
    """
    if axis not in (0, 1, 2):
        raise ValueError("axis must be 0, 1 or 2")
    if value not in (1, 2):
        raise ValueError("value must be positive (1) or negative (2)")
    directions = oriented_cube_directions()
    return np.flatnonzero(directions[:, axis] == value)


def ternary_function_counts() -> dict[str, int]:
    """Return truth-table counts for functions on three ternary inputs."""
    input_states = 3**3
    return {
        "boolean_output_functions": 2**input_states,
        "ternary_output_functions": 3**input_states,
    }
