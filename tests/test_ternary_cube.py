import numpy as np

from nspc.ternary_cube import (
    antipodal_pairs,
    direction_blocks,
    face_region_columns,
    independent_sensor_triples,
    lattice_class_counts,
    pairwise_hamming_matrix,
    ternary_cube_codebooks,
    ternary_cube_states,
    ternary_function_counts,
)


def test_ternary_cube_geometry_and_codes() -> None:
    states = ternary_cube_states()
    blocks = direction_blocks()
    codebooks = ternary_cube_codebooks(states)

    assert states.shape == (27, 3)
    assert lattice_class_counts(states) == {
        "center": 1,
        "face_centers": 6,
        "edge_centers": 12,
        "corners": 8,
    }
    assert blocks["faces"].shape == (6, 3)
    assert blocks["edges"].shape == (12, 3)
    assert blocks["corners"].shape == (8, 3)
    assert blocks["projective13"].shape == (13, 3)
    assert blocks["full"].shape == (26, 3)

    projective_distances = pairwise_hamming_matrix(codebooks["projective13"])
    full_distances = pairwise_hamming_matrix(codebooks["full"])
    upper = np.triu_indices(27, 1)
    assert set(projective_distances[upper]) == {9}
    assert set(full_distances[upper]) == {18}


def test_antipodal_ports_and_sensor_triples() -> None:
    codebooks = ternary_cube_codebooks()
    _, pairs = antipodal_pairs()
    full = codebooks["full"]

    assert pairs.shape == (13, 2)
    assert np.all((full[:, pairs[:, 0]] + full[:, pairs[:, 1]]) % 3 == 0)
    assert len(independent_sensor_triples()) == 234


def test_face_region_erasure_and_function_counts() -> None:
    full = ternary_cube_codebooks()["full"]
    removed = face_region_columns(0, 1)
    surviving = np.delete(full, removed, axis=1)
    distances = pairwise_hamming_matrix(surviving)
    upper = np.triu_indices(27, 1)

    assert len(removed) == 9
    assert len({tuple(row) for row in surviving}) == 27
    assert int(distances[upper].min()) == 9
    assert ternary_function_counts() == {
        "boolean_output_functions": 134_217_728,
        "ternary_output_functions": 7_625_597_484_987,
    }
