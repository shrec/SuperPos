"""Reference solver: the correctness anchor for every optimized backend.

Wraps the proven research runtime (nspc.factor_solver) behind the IR. The
reference is defined by behavior, not by speed: an optimized backend conforms
when it matches the reference's total energy within tolerance on the fixtures
and reproduces (document, seed).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from nspc.factor_solver import solve_factor_model, total_energy

from .ir import IRDocument


@dataclass(slots=True)
class ReferenceResult:
    states: np.ndarray  # full assignment over all n variables
    outputs: np.ndarray  # states restricted to readout.outputs
    energy: float
    seconds: float


def reference_solve(document: IRDocument) -> ReferenceResult:
    document.validate()
    model = document.to_factor_model()
    s = document.schedule
    result = solve_factor_model(
        model,
        rounds=s.rounds,
        restarts=s.restarts,
        damping=s.damping,
        start_temperature=s.temperature_start,
        end_temperature=s.temperature_end,
        noise=s.noise,
        seed=s.seed,
    )
    states = np.asarray(result.states, dtype=np.int64)
    energy = total_energy(model, states)
    idx = document.output_indices()
    return ReferenceResult(
        states=states,
        outputs=states[idx],
        energy=float(energy),
        seconds=float(result.seconds),
    )


def document_energy(document: IRDocument, states: np.ndarray) -> float:
    """Total energy of an externally produced assignment, for cross-checking."""
    model = document.to_factor_model()
    return float(total_energy(model, np.asarray(states, dtype=np.int64)))
