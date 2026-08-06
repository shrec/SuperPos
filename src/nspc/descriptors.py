"""Cheap instance descriptors: the inputs to an advantage law.

Every domain verdict in this repository so far was obtained by running the
benchmark. That is expensive and, more importantly, not predictive: it says
where the method won, not *why* or *where it will win next*. These descriptors
are the candidate right-hand side of a law that predicts the advantage from the
instance alone.

All are computed from the factor model without solving it, in time linear in
the number of edges, so a law built on them is usable as an admission test.

- ``heterogeneity`` — how much the pairwise tables differ from one another.
  1.0 means every edge carries its own structure; 0.0 means one table repeated.
  This is the property experiment 30 identified as necessary.
- ``frustration`` — how constrained a typical edge is: the fraction of state
  pairs that are not among that edge's cheapest options. Experiment 31 showed
  heterogeneity without this is not enough.
- ``tension`` — how much the edges disagree about what a variable should do:
  the mean disagreement between the per-edge preferred states at a variable.
  This is the quantity a single-flip move cannot see and a soft simultaneous
  update can.
- ``density`` — mean degree, which sets the memory advantage over message
  passing and the loopiness that hurts belief propagation.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np

from .factor_solver import FactorModel


@dataclass(frozen=True)
class Descriptors:
    q: int
    variables: int
    edges: int
    density: float
    heterogeneity: float
    frustration: float
    tension: float

    def as_dict(self) -> dict:
        return asdict(self)


def _normalized_tables(model: FactorModel, sample: int, rng) -> np.ndarray:
    """Zero-mean, unit-norm edge tables, flattened, for shape comparison."""
    count = len(model.pairwise_left)
    idx = np.arange(count) if count <= sample else rng.choice(count, sample, replace=False)
    tables = model.pairwise_energy[idx].reshape(len(idx), -1).astype(np.float64)
    tables -= tables.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(tables, axis=1, keepdims=True)
    norms[norms < 1e-12] = 1.0
    return tables / norms


def heterogeneity(model: FactorModel, *, sample: int = 256, seed: int = 0) -> float:
    """1 - mean cosine similarity between edge tables (0 = identical, 1 = unrelated)."""
    if len(model.pairwise_left) < 2:
        return 0.0
    rng = np.random.default_rng(seed)
    tables = _normalized_tables(model, sample, rng)
    gram = tables @ tables.T
    off_diagonal = gram[~np.eye(len(tables), dtype=bool)]
    return float(np.clip(1.0 - off_diagonal.mean(), 0.0, 1.0))


def frustration(model: FactorModel, *, tolerance: float = 1e-9) -> float:
    """Mean fraction of state pairs that are not among an edge's cheapest."""
    if not len(model.pairwise_left):
        return 0.0
    tables = model.pairwise_energy
    minima = tables.min(axis=(1, 2), keepdims=True)
    above = (tables > minima + tolerance).mean(axis=(1, 2))
    return float(above.mean())


def tension(model: FactorModel, *, seed: int = 0) -> float:
    """How much a variable's incident edges disagree about its state.

    For each edge and each endpoint, the edge's preferred state for that
    endpoint is the one minimizing its best-case cost. Tension is the mean
    probability that two edges at the same variable prefer different states —
    the local conflict a single-flip proposal cannot resolve and a
    simultaneous soft update can.
    """
    n = model.variable_count
    if not len(model.pairwise_left):
        return 0.0
    preferences: list[list[int]] = [[] for _ in range(n)]
    for k in range(len(model.pairwise_left)):
        i = int(model.pairwise_left[k])
        j = int(model.pairwise_right[k])
        table = model.pairwise_energy[k]
        preferences[i].append(int(np.argmin(table.min(axis=1))))
        preferences[j].append(int(np.argmin(table.min(axis=0))))
    scores = []
    for prefs in preferences:
        if len(prefs) < 2:
            continue
        counts = np.bincount(prefs, minlength=model.local_states).astype(np.float64)
        share = counts / counts.sum()
        scores.append(1.0 - float((share ** 2).sum()))  # 0 = unanimous
    return float(np.mean(scores)) if scores else 0.0


def describe(model: FactorModel, *, seed: int = 0) -> Descriptors:
    edges = len(model.pairwise_left)
    return Descriptors(
        q=model.local_states,
        variables=model.variable_count,
        edges=edges,
        density=2.0 * edges / max(model.variable_count, 1),
        heterogeneity=heterogeneity(model, seed=seed),
        frustration=frustration(model),
        tension=tension(model, seed=seed),
    )
