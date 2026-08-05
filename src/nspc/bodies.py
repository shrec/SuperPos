"""Uniform algebraic model for projection bodies with any port count.

A projection body is described by three objects:

- a finite set of complete internal states (here: proper rotations of a solid);
- a finite set of observation ports closed under those rotations;
- a labelling of the ports in the body frame.

Together they induce one object that every downstream measurement uses:

    codebook[s, u] = label of the body port that points along world direction u
                     when the body is in state s

This is exactly ``r = M(q, u)`` from ``docs/THEORY.md`` written as a matrix. A
coin, a die and an octahedron differ only in which group acts on which ports;
all separation, distance, decoding and transport results below are computed
from the codebook alone and therefore apply unchanged to every body.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import numpy as np

from .cube import proper_cube_rotations

# Enumerating every possible received word costs ``alphabet ** ports``. Above
# this many words the exact computation is replaced by Monte-Carlo sampling and
# the returned method string records which one ran.
EXACT_ENUMERATION_LIMIT = 2_000_000


@dataclass(frozen=True)
class ProjectionBody:
    """One body: a rotation group acting on labelled observation ports."""

    name: str
    rotations: np.ndarray
    port_directions: np.ndarray
    labels: np.ndarray
    codebook: np.ndarray = field(repr=False)

    @property
    def state_count(self) -> int:
        return int(self.codebook.shape[0])

    @property
    def port_count(self) -> int:
        return int(self.codebook.shape[1])

    @property
    def alphabet(self) -> np.ndarray:
        return np.unique(self.labels)

    @property
    def alphabet_size(self) -> int:
        return int(len(self.alphabet))


DIRECTION_TOLERANCE = 1e-9


def _unit_directions(directions: np.ndarray) -> np.ndarray:
    """Return directions as unit vectors so integer and golden-ratio solids match."""
    values = np.asarray(directions, dtype=float)
    norms = np.linalg.norm(values, axis=1, keepdims=True)
    if np.any(norms == 0.0):
        raise ValueError("port directions must be nonzero")
    return values / norms


def _match_direction(
    target: np.ndarray,
    unit_directions: np.ndarray,
    tolerance: float = DIRECTION_TOLERANCE,
) -> int:
    """Return the index of the port closest to ``target``, or -1 if none match.

    Nearest-vector matching with an explicit tolerance is used instead of exact
    key lookup because icosahedral solids have irrational coordinates.
    """
    distances = np.linalg.norm(unit_directions - target[None, :], axis=1)
    best = int(np.argmin(distances))
    return best if distances[best] <= tolerance else -1


def orientation_codebook(
    rotations: np.ndarray,
    port_directions: np.ndarray,
    labels: np.ndarray,
) -> np.ndarray:
    """Return the ``(states, ports)`` label matrix induced by a rotation group.

    ``port_directions`` must be closed under every supplied rotation, otherwise
    a rotated port would leave the observable set and the body would not be
    well defined.
    """
    rotations = np.asarray(rotations, dtype=float)
    units = _unit_directions(port_directions)
    labels = np.asarray(labels)
    if len(units) != len(labels):
        raise ValueError("each port direction needs exactly one label")

    codebook = np.empty((len(rotations), len(units)), dtype=np.int16)

    for state, rotation in enumerate(rotations):
        for port, direction in enumerate(units):
            world = rotation @ direction
            match = _match_direction(world, units)
            if match < 0:
                raise ValueError(
                    f"rotation {state} maps port {port} outside the port set"
                )
            codebook[state, match] = labels[port]

    return codebook


def _subgroup_preserving(rotations: np.ndarray, directions: np.ndarray) -> np.ndarray:
    """Return the rotations that map a direction set onto itself."""
    units = _unit_directions(directions)
    keep: list[np.ndarray] = []
    for rotation in np.asarray(rotations, dtype=float):
        if all(_match_direction(rotation @ unit, units) >= 0 for unit in units):
            keep.append(rotation)
    return np.asarray(keep, dtype=float)


def _build(name: str, rotations: np.ndarray, directions: np.ndarray) -> ProjectionBody:
    directions = np.asarray(directions, dtype=float)
    labels = np.arange(1, len(directions) + 1, dtype=np.int16)
    return ProjectionBody(
        name=name,
        rotations=rotations,
        port_directions=directions,
        labels=labels,
        codebook=orientation_codebook(rotations, directions, labels),
    )


def coin_body() -> ProjectionBody:
    """Two ports, two states: the degenerate flip body."""
    directions = np.asarray([[0, 0, 1], [0, 0, -1]], dtype=int)
    rotations = np.asarray(
        [np.eye(3, dtype=int), np.diag([1, -1, -1])],
        dtype=int,
    )
    return _build("coin-2", rotations, directions)


def tetrahedron_body() -> ProjectionBody:
    """Four ports, twelve states: the tetrahedral group acting on its vertices."""
    directions = np.asarray(
        [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]],
        dtype=int,
    )
    rotations = _subgroup_preserving(proper_cube_rotations(), directions)
    return _build("tetrahedron-4", rotations, directions)


def cube_face_body() -> ProjectionBody:
    """Six ports, twenty-four states: the standard die face body."""
    directions = np.asarray(
        [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]],
        dtype=int,
    )
    return _build("cube-face-6", proper_cube_rotations(), directions)


def octahedron_face_body() -> ProjectionBody:
    """Eight ports, twenty-four states: the d8 face set (cube corners)."""
    directions = np.asarray(list(itertools.product((1, -1), repeat=3)), dtype=int)
    return _build("octahedron-face-8", proper_cube_rotations(), directions)


def cube_edge_body() -> ProjectionBody:
    """Twelve ports, twenty-four states: cube edges, not a standard die.

    Included as a control: it has the same rotation group and therefore the
    same twenty-four states as the six-port cube, but twice as many ports.
    """
    directions = np.asarray(
        [
            direction
            for direction in itertools.product((1, 0, -1), repeat=3)
            if sum(abs(value) for value in direction) == 2
        ],
        dtype=int,
    )
    return _build("cube-edge-12", proper_cube_rotations(), directions)


def _axis_rotation(axis: np.ndarray, angle: float) -> np.ndarray:
    """Rodrigues rotation matrix about a unit axis."""
    axis = np.asarray(axis, dtype=float)
    axis = axis / np.linalg.norm(axis)
    cross = np.asarray(
        [
            [0.0, -axis[2], axis[1]],
            [axis[2], 0.0, -axis[0]],
            [-axis[1], axis[0], 0.0],
        ]
    )
    return (
        np.eye(3)
        + np.sin(angle) * cross
        + (1.0 - np.cos(angle)) * (cross @ cross)
    )


def pentagonal_trapezohedron_body() -> ProjectionBody:
    """Ten ports, ten states: the standard ten-sided die.

    The d10 is the decisive case for the question "do more faces mean more
    spatial positions". Its proper rotation group is the dihedral group of
    order ten, so ten faces come with only ten complete orientations, whereas
    the six-faced cube carries twenty-four.
    """
    tilt = np.deg2rad(35.0)  # any tilt in (0, 90) gives the same orbit structure
    upper = [
        [np.sin(tilt) * np.cos(2.0 * np.pi * k / 5.0),
         np.sin(tilt) * np.sin(2.0 * np.pi * k / 5.0),
         np.cos(tilt)]
        for k in range(5)
    ]
    lower = [
        [np.sin(tilt) * np.cos(2.0 * np.pi * k / 5.0 + np.pi / 5.0),
         np.sin(tilt) * np.sin(2.0 * np.pi * k / 5.0 + np.pi / 5.0),
         -np.cos(tilt)]
        for k in range(5)
    ]
    directions = np.asarray(upper + lower, dtype=float)

    rotations = [_axis_rotation([0.0, 0.0, 1.0], 2.0 * np.pi * k / 5.0) for k in range(5)]
    for k in range(5):
        azimuth = np.pi / 10.0 + k * np.pi / 5.0
        axis = [np.cos(azimuth), np.sin(azimuth), 0.0]
        rotations.append(_axis_rotation(axis, np.pi))

    return _build("trapezohedron-10", np.asarray(rotations, dtype=float), directions)


def _icosahedral_rotations(vertices: np.ndarray) -> np.ndarray:
    """Return the 60 proper rotations of the icosahedron.

    The rotation group acts simply transitively on (vertex, adjacent vertex)
    flags, so one rotation is recovered for each of the sixty flags by mapping
    an orthonormal frame built on the base flag onto the frame of that flag.
    """
    units = _unit_directions(vertices)

    def frame(first: np.ndarray, second: np.ndarray) -> np.ndarray:
        axis = first / np.linalg.norm(first)
        residual = second - np.dot(second, axis) * axis
        residual = residual / np.linalg.norm(residual)
        return np.stack([axis, residual, np.cross(axis, residual)], axis=1)

    separations = np.linalg.norm(units[:, None, :] - units[None, :, :], axis=2)
    positive = separations[separations > 1e-9]
    neighbour_distance = float(positive.min())
    adjacency = np.isclose(separations, neighbour_distance, atol=1e-6)

    base_first = 0
    base_second = int(np.flatnonzero(adjacency[base_first])[0])
    base = frame(units[base_first], units[base_second])

    rotations: list[np.ndarray] = []
    for first in range(len(units)):
        for second in np.flatnonzero(adjacency[first]):
            candidate = frame(units[first], units[int(second)]) @ base.T
            if not any(np.allclose(candidate, existing, atol=1e-9) for existing in rotations):
                rotations.append(candidate)
    return np.asarray(rotations, dtype=float)


def _icosahedron_vertices() -> np.ndarray:
    golden = (1.0 + np.sqrt(5.0)) / 2.0
    vertices: list[list[float]] = []
    for first in (1.0, -1.0):
        for second in (golden, -golden):
            vertices.append([0.0, first, second])
            vertices.append([first, second, 0.0])
            vertices.append([second, 0.0, first])
    return np.asarray(vertices, dtype=float)


def dodecahedron_face_body() -> ProjectionBody:
    """Twelve ports, sixty states: the d12 face set.

    The twelve dodecahedron faces point along the twelve icosahedron vertices,
    which is why the vertex directions are used to generate them.
    """
    vertices = _icosahedron_vertices()
    return _build("dodecahedron-face-12", _icosahedral_rotations(vertices), vertices)


def icosahedron_face_body() -> ProjectionBody:
    """Twenty ports, sixty states: the d20 face set."""
    vertices = _icosahedron_vertices()
    units = _unit_directions(vertices)
    separations = np.linalg.norm(units[:, None, :] - units[None, :, :], axis=2)
    positive = separations[separations > 1e-9]
    adjacency = np.isclose(separations, float(positive.min()), atol=1e-6)

    centres: list[np.ndarray] = []
    for first in range(len(units)):
        for second in range(first + 1, len(units)):
            if not adjacency[first, second]:
                continue
            for third in range(second + 1, len(units)):
                if adjacency[first, third] and adjacency[second, third]:
                    centres.append(units[first] + units[second] + units[third])
    faces = np.asarray(centres, dtype=float)
    return _build("icosahedron-face-20", _icosahedral_rotations(vertices), faces)


def rotation_group(name: str) -> np.ndarray:
    """Return a finite three-dimensional rotation group by name.

    Accepted names: ``tetrahedral``, ``octahedral``, ``icosahedral``,
    ``cyclic-<n>`` and ``dihedral-<n>``. The dihedral group has order ``2n``:
    ``n`` rotations about the main axis and ``n`` half turns about axes in the
    equatorial plane.
    """
    if name == "octahedral":
        return np.asarray(proper_cube_rotations(), dtype=float)
    if name == "tetrahedral":
        vertices = np.asarray(
            [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=int
        )
        return _subgroup_preserving(proper_cube_rotations(), vertices)
    if name == "icosahedral":
        return _icosahedral_rotations(_icosahedron_vertices())
    if name.startswith("cyclic-"):
        order = int(name.split("-", 1)[1])
        return np.asarray(
            [_axis_rotation([0.0, 0.0, 1.0], 2.0 * np.pi * k / order) for k in range(order)],
            dtype=float,
        )
    if name.startswith("dihedral-"):
        order = int(name.split("-", 1)[1])
        elements = [
            _axis_rotation([0.0, 0.0, 1.0], 2.0 * np.pi * k / order) for k in range(order)
        ]
        for k in range(order):
            azimuth = np.pi * k / order
            elements.append(
                _axis_rotation([np.cos(azimuth), np.sin(azimuth), 0.0], np.pi)
            )
        return np.asarray(elements, dtype=float)
    raise ValueError(f"unknown rotation group: {name}")


def direction_orbit(
    direction: np.ndarray,
    group: np.ndarray,
    tolerance: float = 1e-7,
) -> np.ndarray:
    """Return the distinct unit directions reachable from ``direction``."""
    seed = np.asarray(direction, dtype=float)
    seed = seed / np.linalg.norm(seed)
    orbit: list[np.ndarray] = []
    for rotation in np.asarray(group, dtype=float):
        image = rotation @ seed
        if all(np.linalg.norm(image - existing) > tolerance for existing in orbit):
            orbit.append(image)
    return np.asarray(orbit, dtype=float)


def rotation_axes(group: np.ndarray, tolerance: float = 1e-7) -> list[np.ndarray]:
    """Return one representative direction per distinct rotation axis."""
    axes: list[np.ndarray] = []
    for rotation in np.asarray(group, dtype=float):
        if np.allclose(rotation, np.eye(3), atol=tolerance):
            continue
        values, vectors = np.linalg.eig(rotation)
        for value, vector in zip(values, vectors.T, strict=True):
            if abs(value - 1.0) > 1e-6:
                continue
            axis = np.real(vector)
            norm = np.linalg.norm(axis)
            if norm < tolerance:
                continue
            axis = axis / norm
            if all(
                np.linalg.norm(axis - existing) > tolerance
                and np.linalg.norm(axis + existing) > tolerance
                for existing in axes
            ):
                axes.append(axis)
            break
    return axes


def orbit_body(name: str, group: np.ndarray, seed_direction: np.ndarray) -> ProjectionBody:
    """Build a body whose ports are the orbit of one seed direction."""
    return _build(name, np.asarray(group, dtype=float), direction_orbit(seed_direction, group))


def enumerate_orbit_bodies(group_name: str) -> list[ProjectionBody]:
    """Return one body per distinct port orbit of a rotation group.

    Every rotation axis contributes a special orbit with a nontrivial
    stabilizer, and one generic direction contributes the free orbit. Orbits
    whose directions do not span three dimensions are dropped because they
    cannot distinguish rotations about their own axis.
    """
    group = rotation_group(group_name)
    seeds = list(rotation_axes(group))
    generic = np.asarray([0.3121, 0.5677, 0.7613])
    seeds.append(generic / np.linalg.norm(generic))

    bodies: list[ProjectionBody] = []
    seen: set[tuple[int, int]] = set()
    for seed in seeds:
        ports = direction_orbit(seed, group)
        if np.linalg.matrix_rank(ports, tol=1e-7) < 3:
            continue
        key = (len(group), len(ports))
        if key in seen:
            continue
        seen.add(key)
        bodies.append(
            orbit_body(f"{group_name}-orbit-{len(ports)}", group, seed)
        )
    return sorted(bodies, key=lambda body: body.port_count)


def standard_bodies() -> list[ProjectionBody]:
    """Return the comparison suite ordered by port count."""
    return [
        coin_body(),
        tetrahedron_body(),
        cube_face_body(),
        octahedron_face_body(),
        pentagonal_trapezohedron_body(),
        cube_edge_body(),
        dodecahedron_face_body(),
        icosahedron_face_body(),
    ]


def standard_dice() -> list[ProjectionBody]:
    """Return only the bodies that correspond to real dice, by face count."""
    return [
        coin_body(),
        tetrahedron_body(),
        cube_face_body(),
        octahedron_face_body(),
        pentagonal_trapezohedron_body(),
        dodecahedron_face_body(),
        icosahedron_face_body(),
    ]


def pairwise_distance_matrix(codebook: np.ndarray) -> np.ndarray:
    """Return the full pairwise Hamming-distance matrix of a codebook."""
    codebook = np.asarray(codebook)
    return np.sum(codebook[:, None, :] != codebook[None, :, :], axis=2)


def minimum_distance(codebook: np.ndarray) -> int:
    """Return the minimum distance, or 0 when two states share a codeword."""
    codebook = np.asarray(codebook)
    if len(np.unique(codebook, axis=0)) != len(codebook):
        return 0
    distances = pairwise_distance_matrix(codebook)
    return int(distances[distances > 0].min())


def fixed_port_counts(body: ProjectionBody) -> np.ndarray:
    """Return, for every rotation, how many ports it leaves in place."""
    units = _unit_directions(body.port_directions)
    counts = np.empty(len(body.rotations), dtype=np.int64)
    for position, rotation in enumerate(body.rotations):
        fixed = 0
        for port, direction in enumerate(units):
            fixed += _match_direction(rotation @ direction, units) == port
        counts[position] = fixed
    return counts


def predicted_minimum_distance(body: ProjectionBody) -> int:
    """Group-theoretic prediction ``d = ports - max non-identity fixed ports``.

    Two orientations ``g`` and ``h`` disagree exactly on the ports that are not
    fixed by ``g^-1 h``. Because the labels are distinct, the closest pair of
    codewords therefore corresponds to the non-identity rotation with the most
    fixed ports. The prediction is independent of which distinct labels are
    assigned to the ports.
    """
    counts = fixed_port_counts(body)
    identity = counts == body.port_count
    if not np.any(identity):
        raise ValueError("rotation set does not contain the identity")
    non_identity = counts[~identity]
    if len(non_identity) == 0:
        return body.port_count
    return body.port_count - int(non_identity.max())


def separating_subsets(codebook: np.ndarray, subset_size: int) -> list[tuple[int, ...]]:
    """Return port subsets whose joint readout distinguishes every state."""
    codebook = np.asarray(codebook)
    separating: list[tuple[int, ...]] = []
    for columns in itertools.combinations(range(codebook.shape[1]), subset_size):
        signatures = {tuple(int(v) for v in row) for row in codebook[:, columns]}
        if len(signatures) == len(codebook):
            separating.append(columns)
    return separating


def minimal_separating_size(codebook: np.ndarray) -> int:
    """Return the smallest port count that still identifies every state."""
    for size in range(1, np.asarray(codebook).shape[1] + 1):
        if separating_subsets(codebook, size):
            return size
    raise ValueError("no port subset separates all states")


def corrupt_labels(
    values: np.ndarray,
    probability: float,
    rng: np.random.Generator,
    alphabet: np.ndarray,
) -> np.ndarray:
    """Replace each label independently by a uniformly chosen different label."""
    alphabet = np.asarray(alphabet)
    size = len(alphabet)
    if size < 2:
        return np.asarray(values).copy()
    positions = np.searchsorted(alphabet, np.asarray(values))
    mask = rng.random(positions.shape) < probability
    increments = rng.integers(1, size, size=positions.shape)
    positions[mask] = (positions[mask] + increments[mask]) % size
    return alphabet[positions]


def decode_nearest(
    observed: np.ndarray,
    codebook: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    """Nearest-Hamming decoding over a categorical codebook, ties broken uniformly."""
    observed = np.asarray(observed)
    codebook = np.asarray(codebook)
    distances = np.sum(observed[:, None, :] != codebook[None, :, :], axis=2)
    minimum = distances.min(axis=1, keepdims=True)
    ties = distances == minimum
    scores = rng.random(ties.shape)
    scores[~ties] = -1.0
    return np.argmax(scores, axis=1)


def decoding_accuracy(
    body: ProjectionBody,
    probability: float,
    *,
    columns: tuple[int, ...] | None = None,
    samples: int = 200_000,
    seed: int = 0,
    exact_limit: int = EXACT_ENUMERATION_LIMIT,
) -> tuple[float, str]:
    """Return state-recovery probability and the method that produced it.

    Exact enumeration is used whenever ``alphabet ** ports`` stays within
    ``exact_limit``; otherwise the value is a Monte-Carlo estimate. The method
    string is returned so that reports never present a sampled number as exact.
    """
    columns = tuple(range(body.port_count)) if columns is None else columns
    projected = body.codebook[:, list(columns)]
    alphabet = body.alphabet
    size = len(alphabet)
    length = len(columns)

    if size**length <= exact_limit:
        received = np.asarray(
            list(itertools.product(alphabet, repeat=length)),
            dtype=projected.dtype,
        )
        distance = np.sum(received[:, None, :] != projected[None, :, :], axis=2)
        minimum = distance.min(axis=1, keepdims=True)
        ties = distance == minimum
        share = ties / ties.sum(axis=1, keepdims=True)

        wrong = probability / (size - 1) if size > 1 else 0.0
        total = 0.0
        for state in range(body.state_count):
            mismatches = np.sum(received != projected[state][None, :], axis=1)
            weight = (1.0 - probability) ** (length - mismatches) * wrong**mismatches
            total += float(np.dot(weight, share[:, state]))
        return total / body.state_count, "exact"

    rng = np.random.default_rng(seed)
    chunk = max(1, min(samples, 2_000_000 // max(1, body.state_count * length)))
    correct = 0
    processed = 0
    while processed < samples:
        block = min(chunk, samples - processed)
        true_states = rng.integers(0, body.state_count, size=block)
        observed = corrupt_labels(projected[true_states], probability, rng, alphabet)
        decoded = decode_nearest(observed, projected, rng)
        correct += int(np.sum(decoded == true_states))
        processed += block
    return correct / samples, f"monte-carlo:{samples}"
