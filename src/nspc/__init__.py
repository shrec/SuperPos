"""Natural Superposition Computing research toolkit."""

from .cube import (
    binary_cube_states,
    cube_boolean_function_count,
    cube_feature_blocks,
    proper_cube_rotations,
    separating_sensor_subsets,
)

from .gf3 import all_states, inverse, random_invertible, rank, state_index
from .projections import (
    affine_permutation,
    nearest_codeword,
    pairwise_hamming_distances,
    projective_directions,
    simplex_codebook,
)

__all__ = [
    "separating_sensor_subsets",
    "proper_cube_rotations",
    "cube_feature_blocks",
    "cube_boolean_function_count",
    "binary_cube_states",
    "affine_permutation",
    "all_states",
    "inverse",
    "nearest_codeword",
    "pairwise_hamming_distances",
    "projective_directions",
    "random_invertible",
    "rank",
    "simplex_codebook",
    "state_index",
]

from .factor_solver import Factor, FactorModel, SolveResult, solve_factor_model, total_energy

__all__ += [
    "Factor",
    "FactorModel",
    "SolveResult",
    "solve_factor_model",
    "total_energy",
]
