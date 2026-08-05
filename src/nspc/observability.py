"""Observability and sparse readout for affine projection networks."""
from __future__ import annotations

from collections import deque
from dataclasses import dataclass
import numpy as np

from .gf3 import state_index
from .networks import AffineGraph


@dataclass(frozen=True)
class ReconstructionResult:
    """State reconstruction from one measured anchor body."""

    state_indices: np.ndarray
    visited: np.ndarray
    consistent: bool


def planted_state_indices(graph: AffineGraph) -> np.ndarray:
    return np.asarray([state_index(row) for row in graph.planted], dtype=np.int64)


def reconstruct_from_anchor(
    graph: AffineGraph,
    *,
    anchor: int,
    anchor_state_index: int,
) -> ReconstructionResult:
    """Reconstruct every connected body from one anchor state.

    Every graph edge stores a bijective state permutation from its source body
    to its target body. A breadth-first traversal composes those maps. Extra
    cyclic edges are not needed for reconstruction; they are used as exact
    consistency checks.
    """
    node_count = len(graph.incoming)
    result = np.full(node_count, -1, dtype=np.int64)
    visited = np.zeros(node_count, dtype=bool)
    result[anchor] = int(anchor_state_index)
    visited[anchor] = True

    queue: deque[int] = deque([anchor])
    consistent = True

    # graph.incoming[target] contains (source, source->target permutation).
    outgoing: list[list[tuple[int, np.ndarray]]] = [
        [] for _ in range(node_count)
    ]
    for target, incoming_edges in enumerate(graph.incoming):
        for source, permutation in incoming_edges:
            outgoing[source].append((target, permutation))

    while queue:
        source = queue.popleft()
        for target, permutation in outgoing[source]:
            predicted = int(permutation[result[source]])
            if not visited[target]:
                result[target] = predicted
                visited[target] = True
                queue.append(target)
            elif result[target] != predicted:
                consistent = False

    return ReconstructionResult(
        state_indices=result,
        visited=visited,
        consistent=consistent,
    )


def unique_affine_edges(
    graph: AffineGraph,
) -> list[tuple[int, int, np.ndarray]]:
    """Return each undirected relation once with a source->target map."""
    edges: list[tuple[int, int, np.ndarray]] = []
    for target, incoming_edges in enumerate(graph.incoming):
        for source, permutation in incoming_edges:
            if source < target:
                edges.append((source, target, permutation))
    return edges


def edge_residuals(
    state_indices: np.ndarray,
    edges: list[tuple[int, int, np.ndarray]],
) -> np.ndarray:
    """Boolean residual for every monitored affine relation."""
    state_indices = np.asarray(state_indices, dtype=np.int64)
    residual = np.empty(len(edges), dtype=bool)
    for index, (source, target, permutation) in enumerate(edges):
        residual[index] = (
            int(permutation[state_indices[source]]) != state_indices[target]
        )
    return residual


def random_coherent_body_faults(
    state_indices: np.ndarray,
    addition_table: np.ndarray,
    *,
    fault_count: int,
    rng: np.random.Generator,
    protected: tuple[int, ...] = (0,),
) -> tuple[np.ndarray, np.ndarray]:
    """Apply non-zero valid body-state shifts to randomly selected bodies."""
    output = np.asarray(state_indices, dtype=np.int64).copy()
    candidates = np.setdiff1d(
        np.arange(len(output), dtype=np.int64),
        np.asarray(protected, dtype=np.int64),
        assume_unique=False,
    )
    fault_count = min(int(fault_count), len(candidates))
    faults = rng.choice(candidates, size=fault_count, replace=False)
    nonzero = np.arange(1, addition_table.shape[1], dtype=np.int64)
    shifts = rng.choice(nonzero, size=fault_count, replace=True)
    output[faults] = addition_table[output[faults], shifts]
    return output, np.asarray(faults, dtype=np.int64)
