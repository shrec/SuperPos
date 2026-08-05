"""nspc-domains: user-facing problem APIs that lower to the nspc IR.

Each domain turns a familiar problem statement into a factor model / IR
document, solves it with the reference or optimized solver, and returns the
solution in the problem's own terms. The flagship domain is discrete quadratic
optimization (QUBO / Ising) — the format the validated frustrated-optimization
results use and the same format a quantum backend (QAOA / annealer) consumes.
"""
from .qubo import (
    ising_to_factor_model,
    qubo_energy,
    qubo_to_factor_model,
    solve_ising,
    solve_qubo,
)

__all__ = [
    "qubo_to_factor_model",
    "ising_to_factor_model",
    "solve_qubo",
    "solve_ising",
    "qubo_energy",
]
