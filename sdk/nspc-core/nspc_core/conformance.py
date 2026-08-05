"""Conformance fixtures and the backend-verification helper.

A backend is any callable ``fn(IRDocument) -> (states, energy)``. It conforms
when, on every fixture, it (a) returns an energy no worse than the reference
by more than ``energy_tolerance`` and consistent with the document, and
(b) is deterministic for a fixed document+seed. Fixtures are small, exactly
solvable models so a conforming backend has an unambiguous target.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

from .ir import Factor, IRDocument, Readout, Schedule
from .reference import document_energy, reference_solve


@dataclass(slots=True)
class Fixture:
    name: str
    document: IRDocument
    optimal_energy: float  # known global minimum


def _equality_chain(n: int, q: int, seed: int) -> IRDocument:
    """Chain where each edge penalizes equal states; unary points at a planted
    proper labeling. Global optimum energy is 0 (planted is realizable)."""
    rng = np.random.default_rng(seed)
    planted = np.zeros(n, dtype=np.int64)
    for i in range(1, n):
        planted[i] = (planted[i - 1] + 1 + rng.integers(0, q - 1)) % q
    unary = np.zeros((n, q), dtype=np.float64)
    for i in range(n):
        unary[i, planted[i]] = -1.0
    factors = []
    penalty = np.eye(q, dtype=np.float64)  # +1 when equal
    for i in range(n - 1):
        factors.append(Factor(vars=(i, i + 1), energy=penalty.copy()))
    return IRDocument(
        q=q,
        n=n,
        unary=unary,
        factors=factors,
        schedule=Schedule(rounds=200, restarts=4, seed=7),
        readout=Readout(policy="argmax", outputs="all"),
        name=f"equality-chain-{n}-{q}",
    )


def _ising_agreement(n: int, seed: int) -> IRDocument:
    """Binary ferromagnetic chain E=-s_i*s_j; all-equal is optimal. Unary breaks
    the tie toward state 1 so the global optimum is the all-1 assignment."""
    q = 2
    spins = np.array([-1.0, 1.0])
    bond = -np.outer(spins, spins)  # -s_i s_j
    factors = [Factor(vars=(i, i + 1), energy=bond.copy()) for i in range(n - 1)]
    unary = np.zeros((n, q), dtype=np.float64)
    unary[:, 1] = -0.1
    return IRDocument(
        q=q,
        n=n,
        unary=unary,
        factors=factors,
        schedule=Schedule(rounds=200, restarts=4, seed=3),
        name=f"ising-agreement-{n}",
    )


def fixtures() -> list[Fixture]:
    items: list[Fixture] = []

    doc = _equality_chain(8, 3, seed=1)
    items.append(Fixture("equality-chain-8x3", doc, optimal_energy=-8.0))

    doc = _ising_agreement(6, seed=2)
    # all-1: 5 bonds * (-1) + 6 * (-0.1) = -5.6
    items.append(Fixture("ising-agreement-6", doc, optimal_energy=-5.6))

    return items


Backend = Callable[[IRDocument], "tuple[np.ndarray, float]"]


@dataclass(slots=True)
class ConformanceReport:
    name: str
    passed: bool
    backend_energy: float
    reference_energy: float
    optimal_energy: float
    deterministic: bool
    detail: str


def verify_backend(
    backend: Backend,
    *,
    energy_tolerance: float = 1e-9,
    check_determinism: bool = True,
) -> list[ConformanceReport]:
    """Run every fixture through ``backend`` and compare against the reference.

    A backend passes a fixture when its returned energy is consistent with the
    document, is no worse than the reference energy beyond tolerance, and (if
    checked) is reproducible on a second identical call.
    """
    reports: list[ConformanceReport] = []
    for fx in fixtures():
        ref = reference_solve(fx.document)

        states, reported = backend(fx.document)
        states = np.asarray(states, dtype=np.int64)
        recomputed = document_energy(fx.document, states)

        consistent = abs(recomputed - float(reported)) <= 1e-6
        not_worse = recomputed <= ref.energy + energy_tolerance

        deterministic = True
        if check_determinism:
            states2, _ = backend(fx.document)
            deterministic = np.array_equal(states, np.asarray(states2, dtype=np.int64))

        passed = consistent and not_worse and deterministic
        detail = []
        if not consistent:
            detail.append("reported energy disagrees with document energy")
        if not not_worse:
            detail.append("energy worse than reference beyond tolerance")
        if not deterministic:
            detail.append("non-deterministic for fixed document+seed")
        reports.append(
            ConformanceReport(
                name=fx.name,
                passed=passed,
                backend_energy=recomputed,
                reference_energy=ref.energy,
                optimal_energy=fx.optimal_energy,
                deterministic=deterministic,
                detail="; ".join(detail) or "ok",
            )
        )
    return reports
