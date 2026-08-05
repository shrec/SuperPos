"""Specialized projection/factor-graph solver runtime.

The runtime is intentionally small and generic: each variable keeps all q
local alternatives active as a probability/projection vector. Local factors
continuously contribute expected energies, all variables update synchronously,
and annealing plus damping eventually latches a discrete configuration.

This is a software research runtime, not a claim that one solver is optimal for
all domains. Problem builders should choose compact variables and local factors
that match their own geometry.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable

import numpy as np


@dataclass(slots=True)
class Factor:
    """Small local energy factor over a tuple of q-state variables."""

    variables: tuple[int, ...]
    energy: np.ndarray
    assignments: np.ndarray = field(init=False, repr=False)
    flat_energy: np.ndarray = field(init=False, repr=False)

    def __post_init__(self) -> None:
        values = np.asarray(self.energy, dtype=np.float64)
        if values.ndim != len(self.variables):
            raise ValueError("factor rank must match variable count")
        if len(set(values.shape)) != 1:
            raise ValueError("all factor axes must use the same local arity")
        self.energy = values
        self.assignments = (
            np.indices(values.shape, dtype=np.int16)
            .reshape(values.ndim, -1)
            .T
        )
        self.flat_energy = values.reshape(-1)


@dataclass(slots=True)
class FactorModel:
    """Uniform-q discrete factor model."""

    variable_count: int
    local_states: int
    unary_energy: np.ndarray
    factors: list[Factor]
    name: str = "factor-model"
    pairwise_left: np.ndarray = field(init=False, repr=False)
    pairwise_right: np.ndarray = field(init=False, repr=False)
    pairwise_energy: np.ndarray = field(init=False, repr=False)
    higher_factors: list[Factor] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        unary = np.asarray(self.unary_energy, dtype=np.float64)
        expected = (self.variable_count, self.local_states)
        if unary.shape != expected:
            raise ValueError(f"unary_energy must have shape {expected}")
        for factor in self.factors:
            if any(variable < 0 or variable >= self.variable_count for variable in factor.variables):
                raise ValueError("factor contains out-of-range variable")
            if factor.energy.shape[0] != self.local_states:
                raise ValueError("factor arity does not match model")
        self.unary_energy = unary

        pairwise = [factor for factor in self.factors if len(factor.variables) == 2]
        self.higher_factors = [
            factor for factor in self.factors if len(factor.variables) != 2
        ]
        if pairwise:
            self.pairwise_left = np.asarray(
                [factor.variables[0] for factor in pairwise], dtype=np.int64
            )
            self.pairwise_right = np.asarray(
                [factor.variables[1] for factor in pairwise], dtype=np.int64
            )
            self.pairwise_energy = np.stack(
                [factor.energy for factor in pairwise], axis=0
            )
        else:
            self.pairwise_left = np.empty(0, dtype=np.int64)
            self.pairwise_right = np.empty(0, dtype=np.int64)
            self.pairwise_energy = np.empty(
                (0, self.local_states, self.local_states), dtype=np.float64
            )


@dataclass(slots=True)
class SolveResult:
    states: np.ndarray
    energy: float
    best_round: int
    restart: int
    beliefs: np.ndarray
    seconds: float


def softmax_rows(values: np.ndarray) -> np.ndarray:
    shifted = values - np.max(values, axis=1, keepdims=True)
    exponent = np.exp(shifted)
    return exponent / np.sum(exponent, axis=1, keepdims=True)


def total_energy(model: FactorModel, states: np.ndarray) -> float:
    states = np.asarray(states, dtype=np.int64)
    energy = float(model.unary_energy[np.arange(model.variable_count), states].sum())
    for factor in model.factors:
        energy += float(factor.energy[tuple(states[list(factor.variables)])])
    return energy


def expected_local_energies(model: FactorModel, beliefs: np.ndarray) -> np.ndarray:
    """Mean-field expected energy of every local alternative.

    A factor is kept local. For one target variable, all other variables in the
    factor are marginalized under the current soft beliefs.
    """

    local = model.unary_energy.copy()

    # Compiled/vectorized pairwise kernel.  Every edge computes all q local
    # alternatives in one batched contraction, then scatters to its endpoints.
    if len(model.pairwise_left):
        left_beliefs = beliefs[model.pairwise_left]
        right_beliefs = beliefs[model.pairwise_right]
        to_left = np.einsum(
            "eab,eb->ea", model.pairwise_energy, right_beliefs, optimize=True
        )
        to_right = np.einsum(
            "eab,ea->eb", model.pairwise_energy, left_beliefs, optimize=True
        )
        np.add.at(local, model.pairwise_left, to_left)
        np.add.at(local, model.pairwise_right, to_right)

    # Higher-order factors remain explicit; their scope is intentionally small.
    for factor in model.higher_factors:
        for target_position, target_variable in enumerate(factor.variables):
            product = np.ones(len(factor.flat_energy), dtype=np.float64)
            for position, variable in enumerate(factor.variables):
                if position == target_position:
                    continue
                product *= beliefs[variable, factor.assignments[:, position]]

            contribution = factor.flat_energy * product
            np.add.at(
                local[target_variable],
                factor.assignments[:, target_position],
                contribution,
            )

    return local


def solve_factor_model(
    model: FactorModel,
    *,
    rounds: int = 500,
    restarts: int = 8,
    damping: float = 0.4,
    start_temperature: float = 3.0,
    end_temperature: float = 0.02,
    noise: float = 0.1,
    seed: int = 0,
) -> SolveResult:
    """Solve by fully synchronous soft projection relaxation."""

    import time

    if rounds < 2:
        raise ValueError("rounds must be at least 2")
    if not 0.0 < damping <= 1.0:
        raise ValueError("damping must be in (0, 1]")

    rng = np.random.default_rng(seed)
    best: SolveResult | None = None
    start_time = time.perf_counter()

    for restart in range(restarts):
        beliefs = rng.dirichlet(
            np.ones(model.local_states, dtype=np.float64),
            size=model.variable_count,
        )

        for round_index in range(rounds):
            fraction = round_index / (rounds - 1)
            temperature = start_temperature * (
                end_temperature / start_temperature
            ) ** fraction

            local_energy = expected_local_energies(model, beliefs)
            logits = -local_energy / temperature
            if noise:
                logits += (
                    noise
                    * (1.0 - fraction)
                    * rng.normal(size=logits.shape)
                )

            preferred = softmax_rows(logits)
            beliefs = (1.0 - damping) * beliefs + damping * preferred

            states = np.argmax(beliefs, axis=1)
            energy = total_energy(model, states)
            if best is None or energy < best.energy:
                best = SolveResult(
                    states=states.copy(),
                    energy=energy,
                    best_round=round_index,
                    restart=restart,
                    beliefs=beliefs.copy(),
                    seconds=0.0,
                )

    assert best is not None
    best.seconds = time.perf_counter() - start_time
    return best


def equality_factor(local_states: int, penalty: float = 1.0) -> np.ndarray:
    """Energy penalty when two local states are equal."""
    return np.eye(local_states, dtype=np.float64) * penalty


def spin_factor(weight: float) -> np.ndarray:
    """Binary Ising/Hopfield factor E=-w*s_i*s_j."""
    spins = np.array([-1.0, 1.0])
    return -weight * np.outer(spins, spins)


def exact_constraint_violations(model: FactorModel, states: np.ndarray) -> int:
    """Count positive-energy factors for zero/non-zero constraint models."""
    count = 0
    states = np.asarray(states, dtype=np.int64)
    for factor in model.factors:
        count += factor.energy[tuple(states[list(factor.variables)])] > 1e-12
    return int(count)
