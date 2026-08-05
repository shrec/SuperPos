"""Problem-specific mappings for the projection/factor runtime."""
from __future__ import annotations

import itertools
from dataclasses import dataclass

import numpy as np

from .factor_solver import Factor, FactorModel, equality_factor, spin_factor


@dataclass(slots=True)
class ColoringInstance:
    model: FactorModel
    planted: np.ndarray
    edges: list[tuple[int, int]]


@dataclass(slots=True)
class MaxCutInstance:
    model: FactorModel
    edges: list[tuple[int, int]]
    weights: np.ndarray


@dataclass(slots=True)
class AssignmentInstance:
    model: FactorModel
    costs: np.ndarray


@dataclass(slots=True)
class LatinInstance:
    model: FactorModel
    planted: np.ndarray
    clue_mask: np.ndarray


@dataclass(slots=True)
class MoleculeInstance:
    model: FactorModel
    atom_types: list[str]
    edges: list[tuple[int, int]]
    valences: np.ndarray


@dataclass(slots=True)
class MemoryInstance:
    model: FactorModel
    target_spins: np.ndarray
    known_mask: np.ndarray
    patterns: np.ndarray


def planted_coloring(
    *,
    nodes: int = 30,
    colors: int = 3,
    average_degree: float = 5.0,
    seed: int = 0,
) -> ColoringInstance:
    rng = np.random.default_rng(seed)
    planted = rng.integers(0, colors, size=nodes)
    probability = min(
        1.0,
        average_degree / max(1.0, nodes - 1.0) * colors / (colors - 1.0),
    )
    edges: list[tuple[int, int]] = []
    for left in range(nodes):
        for right in range(left + 1, nodes):
            if planted[left] != planted[right] and rng.random() < probability:
                edges.append((left, right))

    factor_energy = equality_factor(colors, 1.0)
    factors = [Factor(edge, factor_energy) for edge in edges]
    model = FactorModel(
        variable_count=nodes,
        local_states=colors,
        unary_energy=np.zeros((nodes, colors)),
        factors=factors,
        name="planted-coloring",
    )
    return ColoringInstance(model, planted, edges)


def weighted_maxcut(
    *,
    nodes: int = 60,
    average_degree: float = 7.0,
    seed: int = 0,
) -> MaxCutInstance:
    rng = np.random.default_rng(seed)
    probability = min(1.0, average_degree / max(1.0, nodes - 1.0))
    edges: list[tuple[int, int]] = []
    weights: list[float] = []
    factors: list[Factor] = []

    for left in range(nodes):
        for right in range(left + 1, nodes):
            if rng.random() < probability:
                weight = float(rng.uniform(0.5, 1.5))
                edges.append((left, right))
                weights.append(weight)
                factors.append(Factor((left, right), equality_factor(2, weight)))

    model = FactorModel(
        variable_count=nodes,
        local_states=2,
        unary_energy=np.zeros((nodes, 2)),
        factors=factors,
        name="weighted-maxcut",
    )
    return MaxCutInstance(model, edges, np.asarray(weights))


def assignment_problem(
    *,
    size: int = 8,
    seed: int = 0,
    collision_penalty: float = 10.0,
) -> AssignmentInstance:
    rng = np.random.default_rng(seed)
    costs = rng.uniform(0.0, 1.0, size=(size, size))
    factors = [
        Factor(pair, equality_factor(size, collision_penalty))
        for pair in itertools.combinations(range(size), 2)
    ]
    model = FactorModel(
        variable_count=size,
        local_states=size,
        unary_energy=costs.copy(),
        factors=factors,
        name="linear-assignment",
    )
    return AssignmentInstance(model, costs)


def latin_square(
    *,
    order: int = 5,
    clue_fraction: float = 0.25,
    seed: int = 0,
    collision_penalty: float = 5.0,
    clue_penalty: float = 20.0,
) -> LatinInstance:
    rng = np.random.default_rng(seed)
    row_permutation = rng.permutation(order)
    column_permutation = rng.permutation(order)
    symbol_permutation = rng.permutation(order)

    planted = np.empty((order, order), dtype=np.int64)
    for row in range(order):
        for column in range(order):
            planted[row, column] = symbol_permutation[
                (row_permutation[row] + column_permutation[column]) % order
            ]

    unary = np.zeros((order * order, order))
    clue_mask = rng.random((order, order)) < clue_fraction
    for row, column in zip(*np.where(clue_mask), strict=True):
        variable = row * order + column
        unary[variable] = clue_penalty
        unary[variable, planted[row, column]] = 0.0

    factor_energy = equality_factor(order, collision_penalty)
    factors: list[Factor] = []
    for row in range(order):
        variables = [row * order + column for column in range(order)]
        factors.extend(
            Factor(pair, factor_energy)
            for pair in itertools.combinations(variables, 2)
        )
    for column in range(order):
        variables = [row * order + column for row in range(order)]
        factors.extend(
            Factor(pair, factor_energy)
            for pair in itertools.combinations(variables, 2)
        )

    model = FactorModel(
        variable_count=order * order,
        local_states=order,
        unary_energy=unary,
        factors=factors,
        name="latin-square",
    )
    return LatinInstance(model, planted, clue_mask)


def molecular_valence_toy(*, seed: int = 0) -> MoleculeInstance:
    """C2H6O toy structure search using binary candidate bonds."""
    rng = np.random.default_rng(seed)
    atom_types = ["C", "C", "O"] + ["H"] * 6
    target_valence = {"C": 4, "O": 2, "H": 1}
    atoms = len(atom_types)

    edges: list[tuple[int, int]] = []
    edges.extend(itertools.combinations(range(3), 2))
    for hydrogen in range(3, atoms):
        for heavy in range(3):
            edges.append((hydrogen, heavy))

    unary = np.zeros((len(edges), 2))
    for edge_index, (left, right) in enumerate(edges):
        heavy_pair = atom_types[left] != "H" and atom_types[right] != "H"
        base = 0.20 if heavy_pair else 0.40
        unary[edge_index, 1] = base + float(rng.uniform(0.0, 0.20))

    factors: list[Factor] = []
    valences = np.asarray([target_valence[atom] for atom in atom_types])
    for atom_index, valence in enumerate(valences):
        incident = [
            edge_index
            for edge_index, edge in enumerate(edges)
            if atom_index in edge
        ]
        energy = np.zeros((2,) * len(incident))
        for assignment in itertools.product((0, 1), repeat=len(incident)):
            energy[assignment] = 5.0 * (sum(assignment) - int(valence)) ** 2
        factors.append(Factor(tuple(incident), energy))

    model = FactorModel(
        variable_count=len(edges),
        local_states=2,
        unary_energy=unary,
        factors=factors,
        name="molecular-valence",
    )
    return MoleculeInstance(model, atom_types, edges, valences)


def associative_memory(
    *,
    bits: int = 64,
    stored_patterns: int = 4,
    known_fraction: float = 0.45,
    seed: int = 0,
    clamp_penalty: float = 8.0,
) -> MemoryInstance:
    rng = np.random.default_rng(seed)
    patterns = rng.choice((-1, 1), size=(stored_patterns, bits))
    target = patterns[int(rng.integers(stored_patterns))]
    weights = patterns.T @ patterns / bits
    np.fill_diagonal(weights, 0.0)

    known_mask = rng.random(bits) < known_fraction
    unary = np.zeros((bits, 2))
    for variable in np.flatnonzero(known_mask):
        correct = 1 if target[variable] == 1 else 0
        unary[variable] = clamp_penalty
        unary[variable, correct] = 0.0

    factors: list[Factor] = []
    for left in range(bits):
        for right in range(left + 1, bits):
            if abs(weights[left, right]) > 0.05:
                factors.append(
                    Factor(
                        (left, right),
                        spin_factor(float(weights[left, right])),
                    )
                )

    model = FactorModel(
        variable_count=bits,
        local_states=2,
        unary_energy=unary,
        factors=factors,
        name="associative-memory",
    )
    return MemoryInstance(model, target, known_mask, patterns)
