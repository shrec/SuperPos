import numpy as np

from nspc.cube import (
    binary_cube_states,
    cube_boolean_function_count,
    cube_feature_blocks,
    pairwise_hamming_matrix,
    proper_cube_rotations,
    separating_sensor_subsets,
)


def test_full_cube_code_properties() -> None:
    states = binary_cube_states()
    blocks = cube_feature_blocks(states)
    full = blocks["full"]

    assert full.shape == (8, 26)
    assert np.all(full.sum(axis=1) == 7)

    distances = pairwise_hamming_matrix(full)
    nonzero = distances[np.triu_indices(8, 1)]
    assert set(nonzero.tolist()) == {8, 12, 14}
    assert int(nonzero.min()) == 8


def test_cube_observability_and_rotations() -> None:
    full = cube_feature_blocks()["full"]
    assert len(separating_sensor_subsets(full, 2)) == 0
    triples = separating_sensor_subsets(full, 3)
    assert len(triples) == 8
    assert all(all(column < 6 for column in triple) for triple in triples)
    assert proper_cube_rotations().shape == (24, 3, 3)


def test_cube_corner_universality() -> None:
    assert cube_boolean_function_count() == 256
