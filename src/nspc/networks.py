"""Fully synchronous projection-network dynamics."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .gf3 import random_invertible, state_index
from .projections import affine_permutation


@dataclass(frozen=True)
class AffineGraph:
    planted: np.ndarray
    incoming: list[list[tuple[int, np.ndarray]]]


def generate_affine_graph(
    states: np.ndarray,
    *,
    node_count: int,
    average_degree: float,
    seed: int,
) -> AffineGraph:
    """Generate a connected cyclic graph with planted affine GF(3) relations."""
    rng = np.random.default_rng(seed)
    dimension = states.shape[1]
    planted = rng.integers(0, 3, size=(node_count, dimension))

    edge_pairs: set[tuple[int, int]] = set()
    for node in range(1, node_count):
        parent = int(rng.integers(0, node))
        edge_pairs.add((parent, node))

    target_edges = max(node_count - 1, int(node_count * average_degree / 2))
    while len(edge_pairs) < target_edges:
        left, right = sorted(rng.choice(node_count, size=2, replace=False))
        edge_pairs.add((int(left), int(right)))

    incoming: list[list[tuple[int, np.ndarray]]] = [
        [] for _ in range(node_count)
    ]

    for left, right in edge_pairs:
        matrix, inverse = random_invertible(rng, dimension)
        offset = (planted[right] - matrix @ planted[left]) % 3
        forward = affine_permutation(states, matrix, offset)

        reverse_offset = (-inverse @ offset) % 3
        reverse = affine_permutation(states, inverse, reverse_offset)

        incoming[right].append((left, forward))
        incoming[left].append((right, reverse))

    return AffineGraph(planted=planted, incoming=incoming)


def transport_distribution(
    source_distribution: np.ndarray,
    permutation: np.ndarray,
    confusion: np.ndarray,
) -> np.ndarray:
    mapped = np.zeros_like(source_distribution)
    mapped[permutation] = source_distribution
    return mapped @ confusion


def recurrent_consensus(
    states: np.ndarray,
    graph: AffineGraph,
    confusion: np.ndarray,
    *,
    rounds: int,
    seed: int,
    damping: float = 0.45,
    start_temperature: float = 1.2,
    end_temperature: float = 0.25,
) -> np.ndarray:
    """Run fully synchronous damped belief dynamics on all bodies."""
    rng = np.random.default_rng(seed)
    node_count = len(graph.incoming)
    state_count = len(states)

    beliefs = np.full((node_count, state_count), 1.0 / state_count)
    beliefs += rng.random((node_count, state_count)) * 1e-4
    beliefs /= np.sum(beliefs, axis=1, keepdims=True)

    targets = np.asarray([state_index(row) for row in graph.planted])
    trace = np.empty(rounds, dtype=float)

    for step in range(rounds):
        fraction = step / max(1, rounds - 1)
        temperature = start_temperature * (
            end_temperature / start_temperature
        ) ** fraction

        log_score = np.zeros((node_count, state_count), dtype=float)
        log_score[0] -= 20.0
        log_score[0, targets[0]] += 40.0

        for target_body in range(node_count):
            for source_body, permutation in graph.incoming[target_body]:
                transported = transport_distribution(
                    beliefs[source_body],
                    permutation,
                    confusion,
                )
                log_score[target_body] += np.log(transported + 1e-15)

        scaled = log_score / temperature
        scaled -= np.max(scaled, axis=1, keepdims=True)
        preferred = np.exp(scaled)
        preferred /= np.sum(preferred, axis=1, keepdims=True)
        beliefs = (1.0 - damping) * beliefs + damping * preferred

        prediction = np.argmax(beliefs, axis=1)
        trace[step] = np.mean(prediction == targets)

    return trace


@dataclass(frozen=True)
class GraphMetrics:
    node_count: int
    edge_count: int
    average_degree: float
    diameter: int
    lazy_random_walk_gap: float


def flatten_affine_graph(
    graph: AffineGraph,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Flatten directed affine edges for vectorized field simulations."""
    sources: list[int] = []
    targets: list[int] = []
    permutations: list[np.ndarray] = []
    for target, incoming_edges in enumerate(graph.incoming):
        for source, permutation in incoming_edges:
            sources.append(source)
            targets.append(target)
            permutations.append(permutation)
    return (
        np.asarray(sources, dtype=np.int64),
        np.asarray(targets, dtype=np.int64),
        np.asarray(permutations, dtype=np.int64),
    )


def affine_graph_metrics(graph: AffineGraph) -> GraphMetrics:
    """Compute exact small-graph diameter and lazy random-walk spectral gap."""
    node_count = len(graph.incoming)
    adjacency = np.zeros((node_count, node_count), dtype=float)
    for target, incoming_edges in enumerate(graph.incoming):
        for source, _ in incoming_edges:
            adjacency[target, source] = 1.0

    degree = adjacency.sum(axis=1)
    edge_count = int(adjacency.sum() // 2)

    diameter = 0
    neighbors = [np.flatnonzero(adjacency[node]).tolist() for node in range(node_count)]
    for start in range(node_count):
        distance = np.full(node_count, -1, dtype=int)
        distance[start] = 0
        queue = [start]
        cursor = 0
        while cursor < len(queue):
            node = queue[cursor]
            cursor += 1
            for neighbor in neighbors[node]:
                if distance[neighbor] >= 0:
                    continue
                distance[neighbor] = distance[node] + 1
                queue.append(neighbor)
        diameter = max(diameter, int(distance.max()))

    inv_sqrt_degree = np.diag(1.0 / np.sqrt(np.maximum(degree, 1.0)))
    normalized = inv_sqrt_degree @ adjacency @ inv_sqrt_degree
    lazy_symmetric = 0.5 * (np.eye(node_count) + normalized)
    eigenvalues = np.linalg.eigvalsh(lazy_symmetric)
    second = float(eigenvalues[-2]) if node_count > 1 else 0.0
    gap = max(0.0, 1.0 - second)

    return GraphMetrics(
        node_count=node_count,
        edge_count=edge_count,
        average_degree=float(degree.mean()),
        diameter=diameter,
        lazy_random_walk_gap=gap,
    )


def dynamic_field_consensus(
    states: np.ndarray,
    graph: AffineGraph,
    confusion: np.ndarray,
    coherent_addition: np.ndarray,
    *,
    rounds: int,
    coherent_probability: float,
    seed: int,
    damping: float = 0.42,
    start_temperature: float = 0.9,
    end_temperature: float = 0.15,
    anchor_strength: float = 8.0,
) -> np.ndarray:
    """Run fully synchronous message-field dynamics with dynamic noise.

    Independent projection/readout errors are represented by ``confusion``.
    A coherent body error shifts the complete source state before every
    outgoing message in that round. All outgoing projections therefore change
    consistently, modelling a body-level perturbation rather than isolated
    port corruption.
    """
    rng = np.random.default_rng(seed)
    node_count = len(graph.incoming)
    state_count = len(states)
    sources, targets, permutations = flatten_affine_graph(graph)
    confusion_cdf = np.cumsum(confusion, axis=1)
    confusion_cdf[:, -1] = 1.0

    planted_indices = np.asarray([state_index(row) for row in graph.planted])
    beliefs = np.full((node_count, state_count), 1.0 / state_count)
    beliefs += rng.random((node_count, state_count)) * 1e-4
    beliefs /= beliefs.sum(axis=1, keepdims=True)

    trace = np.empty(rounds, dtype=float)
    nonzero_shifts = np.arange(1, state_count, dtype=np.int64)

    for step in range(rounds):
        fraction = step / max(1, rounds - 1)
        temperature = start_temperature * (
            end_temperature / start_temperature
        ) ** fraction

        current = np.argmax(beliefs, axis=1)
        effective = current.copy()
        coherent_mask = rng.random(node_count) < coherent_probability
        coherent_mask[0] = False
        if np.any(coherent_mask):
            deltas = rng.choice(nonzero_shifts, size=int(coherent_mask.sum()))
            effective[coherent_mask] = coherent_addition[
                effective[coherent_mask], deltas
            ]

        expected = permutations[np.arange(len(sources)), effective[sources]]
        random_values = rng.random(len(sources))
        observed = np.sum(
            random_values[:, None] > confusion_cdf[expected],
            axis=1,
        )

        field = np.zeros((node_count, state_count), dtype=float)
        np.add.at(field, (targets, observed), 1.0)
        field[0, planted_indices[0]] += anchor_strength

        scaled = field / temperature
        scaled -= scaled.max(axis=1, keepdims=True)
        preferred = np.exp(scaled)
        preferred /= preferred.sum(axis=1, keepdims=True)
        beliefs = (1.0 - damping) * beliefs + damping * preferred

        prediction = np.argmax(beliefs, axis=1)
        trace[step] = np.mean(prediction == planted_indices)

    return trace


def dynamic_belief_consensus(
    states: np.ndarray,
    graph: AffineGraph,
    confusion: np.ndarray,
    coherent_addition: np.ndarray,
    *,
    rounds: int,
    coherent_probability: float,
    seed: int,
    damping: float = 0.45,
    start_temperature: float = 1.2,
    end_temperature: float = 0.25,
) -> np.ndarray:
    """Exact synchronous belief dynamics with coherent body perturbations.

    Unlike :func:`dynamic_field_consensus`, this function transports complete
    state distributions through every edge. Independent port noise is averaged
    through the channel transition matrix, while coherent shifts are sampled
    once per source body and affect all of its outgoing edges in that round.
    """
    rng = np.random.default_rng(seed)
    node_count = len(graph.incoming)
    state_count = len(states)
    sources, targets, permutations = flatten_affine_graph(graph)
    inverse_permutations = np.argsort(permutations, axis=1)
    target_starts = np.flatnonzero(
        np.concatenate(([True], targets[1:] != targets[:-1]))
    )
    unique_targets = targets[target_starts]

    shift_inverse = np.empty((state_count, state_count), dtype=np.int64)
    for delta_index in range(state_count):
        shift_inverse[delta_index] = np.argsort(
            coherent_addition[:, delta_index]
        )

    targets_planted = np.asarray([state_index(row) for row in graph.planted])
    beliefs = np.full((node_count, state_count), 1.0 / state_count)
    beliefs += rng.random((node_count, state_count)) * 1e-4
    beliefs /= beliefs.sum(axis=1, keepdims=True)

    trace = np.empty(rounds, dtype=float)
    nonzero_shifts = np.arange(1, state_count, dtype=np.int64)

    for step in range(rounds):
        fraction = step / max(1, rounds - 1)
        temperature = start_temperature * (
            end_temperature / start_temperature
        ) ** fraction

        deltas = np.zeros(node_count, dtype=np.int64)
        coherent_mask = rng.random(node_count) < coherent_probability
        coherent_mask[0] = False
        if np.any(coherent_mask):
            deltas[coherent_mask] = rng.choice(
                nonzero_shifts,
                size=int(coherent_mask.sum()),
            )

        effective = np.take_along_axis(
            beliefs,
            shift_inverse[deltas],
            axis=1,
        )
        edge_sources = effective[sources]
        mapped = np.take_along_axis(
            edge_sources,
            inverse_permutations,
            axis=1,
        )
        transported = mapped @ confusion

        log_transport = np.log(transported + 1e-15)
        log_score = np.zeros((node_count, state_count), dtype=float)
        log_score[unique_targets] = np.add.reduceat(
            log_transport,
            target_starts,
            axis=0,
        )
        log_score[0] -= 20.0
        log_score[0, targets_planted[0]] += 40.0

        scaled = log_score / temperature
        scaled -= scaled.max(axis=1, keepdims=True)
        preferred = np.exp(scaled)
        preferred /= preferred.sum(axis=1, keepdims=True)
        beliefs = (1.0 - damping) * beliefs + damping * preferred

        prediction = np.argmax(beliefs, axis=1)
        trace[step] = np.mean(prediction == targets_planted)

    return trace
