import numpy as np

from nspc.die import (
    die_orientation_codebook,
    generate_connected_rotation_network,
    pairwise_hamming_matrix,
    reconstruct_from_anchor,
    separating_sensor_subsets,
)


def test_die_has_24_orientations_and_distance_four():
    rotations, words = die_orientation_codebook()
    assert rotations.shape == (24, 3, 3)
    assert words.shape == (24, 6)
    assert len(np.unique(words, axis=0)) == 24
    distances = pairwise_hamming_matrix(words)
    assert int(distances[distances > 0].min()) == 4
    assert set(np.unique(distances)) == {0, 4, 6}


def test_two_adjacent_face_sensors_identify_orientation():
    _, words = die_orientation_codebook()
    separating = separating_sensor_subsets(words, 2)
    assert len(separating) == 12
    assert (0, 2) in separating
    assert (0, 1) not in separating


def test_one_anchor_reconstructs_rotation_network():
    rotations, _ = die_orientation_codebook()
    planted, sources, targets, relations = generate_connected_rotation_network(
        node_count=128,
        average_degree=4.0,
        seed=1234,
    )
    recovered = reconstruct_from_anchor(
        int(planted[0]),
        sources,
        targets,
        relations,
        rotations,
    )
    assert np.array_equal(recovered, planted)
