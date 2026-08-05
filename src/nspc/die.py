"""Six-face die body: concurrent face outputs and cube-orientation algebra."""
from __future__ import annotations

import itertools
from collections import deque

import numpy as np

from .cube import proper_cube_rotations

FACE_DIRECTIONS = np.asarray(
    [
        [1, 0, 0],
        [-1, 0, 0],
        [0, 1, 0],
        [0, -1, 0],
        [0, 0, 1],
        [0, 0, -1],
    ],
    dtype=int,
)
FACE_NAMES = ("+X", "-X", "+Y", "-Y", "+Z", "-Z")
# One right-handed standard-die convention. Opposite pairs sum to seven.
CANONICAL_LABELS = np.asarray([1, 6, 2, 5, 3, 4], dtype=np.int8)
OPPOSITE_FACE_PAIRS = ((0, 1), (2, 3), (4, 5))


def die_orientation_codebook() -> tuple[np.ndarray, np.ndarray]:
    """Return the 24 proper cube rotations and their six-direction face outputs.

    A rotation maps body-frame face directions into world-frame directions. The
    returned codeword at each row is ordered as ``(+X,-X,+Y,-Y,+Z,-Z)``.
    """
    unique: dict[tuple[int, ...], np.ndarray] = {}
    for rotation in proper_cube_rotations():
        output = np.empty(6, dtype=np.int8)
        for body_index, body_direction in enumerate(FACE_DIRECTIONS):
            world_direction = rotation @ body_direction
            matches = np.flatnonzero(np.all(FACE_DIRECTIONS == world_direction, axis=1))
            if len(matches) != 1:
                raise RuntimeError("rotation did not map a face to a unique cube direction")
            output[int(matches[0])] = CANONICAL_LABELS[body_index]
        unique[tuple(int(value) for value in output)] = rotation

    words = np.asarray(sorted(unique), dtype=np.int8)
    rotations = np.asarray([unique[tuple(int(v) for v in row)] for row in words], dtype=int)
    return rotations, words


def pairwise_hamming_matrix(codebook: np.ndarray) -> np.ndarray:
    codebook = np.asarray(codebook)
    return np.sum(codebook[:, None, :] != codebook[None, :, :], axis=2)


def decode_categorical_nearest(
    observed: np.ndarray,
    codebook: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    """Nearest-Hamming decode over a categorical codebook with random tie-break."""
    observed = np.asarray(observed)
    codebook = np.asarray(codebook)
    distances = np.sum(observed[:, None, :] != codebook[None, :, :], axis=2)
    minimum = distances.min(axis=1, keepdims=True)
    ties = distances == minimum
    random_scores = rng.random(ties.shape)
    random_scores[~ties] = -1.0
    return np.argmax(random_scores, axis=1)


def corrupt_die_readout(
    values: np.ndarray,
    probability: float,
    rng: np.random.Generator,
) -> np.ndarray:
    """Replace each label independently by a uniformly selected different label."""
    result = np.asarray(values, dtype=np.int8).copy()
    mask = rng.random(result.shape) < probability
    increments = rng.integers(1, 6, size=result.shape)
    result[mask] = ((result[mask] - 1 + increments[mask]) % 6) + 1
    return result


def separating_sensor_subsets(
    codebook: np.ndarray,
    subset_size: int,
) -> list[tuple[int, ...]]:
    """Return world-direction subsets that uniquely identify all 24 orientations."""
    codebook = np.asarray(codebook)
    result: list[tuple[int, ...]] = []
    for columns in itertools.combinations(range(codebook.shape[1]), subset_size):
        signatures = {tuple(int(value) for value in row) for row in codebook[:, columns]}
        if len(signatures) == len(codebook):
            result.append(columns)
    return result


def rotation_lookup(rotations: np.ndarray) -> dict[tuple[int, ...], int]:
    """Map a flattened 3x3 rotation matrix to its orientation index."""
    return {
        tuple(int(value) for value in rotation.reshape(-1)): index
        for index, rotation in enumerate(np.asarray(rotations, dtype=int))
    }


def relative_rotation(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    """Return G such that ``right = G @ left`` for body-to-world rotations."""
    return np.asarray(right, dtype=int) @ np.asarray(left, dtype=int).T


def generate_connected_rotation_network(
    node_count: int,
    average_degree: float,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Generate planted orientations and directed relative-rotation constraints."""
    rng = np.random.default_rng(seed)
    rotations, _ = die_orientation_codebook()
    planted_indices = rng.integers(0, len(rotations), size=node_count)
    planted_rotations = rotations[planted_indices]

    undirected: set[tuple[int, int]] = set()
    for node in range(1, node_count):
        parent = int(rng.integers(0, node))
        undirected.add((parent, node))

    target_edges = max(node_count - 1, int(round(node_count * average_degree / 2.0)))
    while len(undirected) < target_edges:
        left, right = sorted(rng.choice(node_count, size=2, replace=False))
        undirected.add((int(left), int(right)))

    sources: list[int] = []
    targets: list[int] = []
    relations: list[np.ndarray] = []
    for left, right in sorted(undirected):
        forward = relative_rotation(planted_rotations[left], planted_rotations[right])
        reverse = forward.T
        sources.extend((left, right))
        targets.extend((right, left))
        relations.extend((forward, reverse))

    return (
        planted_indices,
        np.asarray(sources, dtype=np.int64),
        np.asarray(targets, dtype=np.int64),
        np.asarray(relations, dtype=int),
    )


def reconstruct_from_anchor(
    anchor_index: int,
    sources: np.ndarray,
    targets: np.ndarray,
    relations: np.ndarray,
    rotations: np.ndarray,
    anchor_node: int = 0,
) -> np.ndarray:
    """Reconstruct every connected orientation from one anchor and edge maps."""
    node_count = int(max(np.max(sources), np.max(targets))) + 1
    lookup = rotation_lookup(rotations)
    recovered = np.full(node_count, -1, dtype=np.int64)
    recovered[anchor_node] = int(anchor_index)

    adjacency: list[list[tuple[int, np.ndarray]]] = [[] for _ in range(node_count)]
    for source, target, relation in zip(sources, targets, relations, strict=True):
        adjacency[int(source)].append((int(target), relation))

    queue: deque[int] = deque([anchor_node])
    while queue:
        source = queue.popleft()
        source_rotation = rotations[recovered[source]]
        for target, relation in adjacency[source]:
            candidate_rotation = relation @ source_rotation
            key = tuple(int(value) for value in candidate_rotation.reshape(-1))
            candidate_index = lookup[key]
            if recovered[target] == -1:
                recovered[target] = candidate_index
                queue.append(target)
            elif recovered[target] != candidate_index:
                raise ValueError("cycle-inconsistent relative rotations")

    if np.any(recovered < 0):
        raise ValueError("network is disconnected")
    return recovered


def cube_rotation_noncommuting_witness(rotations: np.ndarray) -> tuple[int, int]:
    """Return indices A,B for which A@B != B@A."""
    rotations = np.asarray(rotations, dtype=int)
    for left in range(len(rotations)):
        for right in range(left + 1, len(rotations)):
            if not np.array_equal(rotations[left] @ rotations[right], rotations[right] @ rotations[left]):
                return left, right
    raise RuntimeError("cube rotation group unexpectedly appeared commutative")
