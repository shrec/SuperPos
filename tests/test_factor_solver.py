import numpy as np

from nspc.factor_solver import solve_factor_model
from nspc.specialized_tasks import assignment_problem, planted_coloring


def test_projection_solver_finds_small_coloring():
    instance = planted_coloring(nodes=18, average_degree=4.0, seed=7)
    result = solve_factor_model(
        instance.model,
        rounds=250,
        restarts=6,
        seed=9,
    )
    assert all(
        result.states[left] != result.states[right]
        for left, right in instance.edges
    )


def test_projection_solver_finds_valid_assignment():
    instance = assignment_problem(size=5, seed=11)
    result = solve_factor_model(
        instance.model,
        rounds=350,
        restarts=10,
        seed=12,
    )
    assert len(set(result.states.tolist())) == 5
