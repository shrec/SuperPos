import numpy as np
import pytest

from nspc.bodies import (
    coin_body,
    cube_edge_body,
    cube_face_body,
    decoding_accuracy,
    dodecahedron_face_body,
    icosahedron_face_body,
    minimal_separating_size,
    minimum_distance,
    octahedron_face_body,
    orientation_codebook,
    pentagonal_trapezohedron_body,
    predicted_minimum_distance,
    standard_bodies,
    tetrahedron_body,
)
from nspc.die import die_orientation_codebook, pairwise_hamming_matrix

EXPECTED = {
    "coin-2": (2, 2, 2),
    "tetrahedron-4": (4, 12, 3),
    "cube-face-6": (6, 24, 4),
    "octahedron-face-8": (8, 24, 6),
    "trapezohedron-10": (10, 10, 10),
    "cube-edge-12": (12, 24, 10),
    "dodecahedron-face-12": (12, 60, 10),
    "icosahedron-face-20": (20, 60, 18),
}


def test_every_body_matches_recorded_ports_states_and_distance():
    for body in standard_bodies():
        ports, states, distance = EXPECTED[body.name]
        assert body.port_count == ports
        assert body.state_count == states
        assert minimum_distance(body.codebook) == distance


def test_group_theoretic_distance_law_holds_for_every_body():
    for body in standard_bodies():
        assert minimum_distance(body.codebook) == predicted_minimum_distance(body)


def test_general_algebra_reproduces_the_die_module():
    _, words = die_orientation_codebook()
    distances = pairwise_hamming_matrix(words)
    cube = cube_face_body()
    assert cube.state_count == len(words)
    assert minimum_distance(cube.codebook) == int(distances[distances > 0].min())


def test_face_count_does_not_determine_state_count():
    """The d10 has more faces than the d6 and strictly fewer spatial states."""
    cube = cube_face_body()
    d10 = pentagonal_trapezohedron_body()
    assert d10.port_count > cube.port_count
    assert d10.state_count < cube.state_count

    # Equal port count, different rotation group, different state count.
    assert cube_edge_body().port_count == dodecahedron_face_body().port_count
    assert cube_edge_body().state_count != dodecahedron_face_body().state_count


def test_extra_ports_buy_distance_not_states():
    cube = cube_face_body()
    octahedron = octahedron_face_body()
    edges = cube_edge_body()
    assert cube.state_count == octahedron.state_count == edges.state_count
    assert (
        minimum_distance(cube.codebook)
        < minimum_distance(octahedron.codebook)
        < minimum_distance(edges.codebook)
    )


def test_every_codeword_is_a_permutation_of_the_port_labels():
    for body in standard_bodies():
        for row in body.codebook:
            assert np.array_equal(np.sort(row), np.sort(body.labels))


def test_icosahedral_group_has_sixty_proper_rotations():
    for body in (dodecahedron_face_body(), icosahedron_face_body()):
        assert len(body.rotations) == 60
        determinants = np.linalg.det(body.rotations)
        assert np.allclose(determinants, 1.0)


def test_rotation_sets_are_closed_under_composition():
    for body in (coin_body(), tetrahedron_body(), cube_face_body()):
        rotations = np.asarray(body.rotations, dtype=float)
        product = rotations[0] @ rotations[-1]
        assert any(np.allclose(product, candidate) for candidate in rotations)


def test_minimum_distance_is_independent_of_the_chosen_labels():
    body = cube_face_body()
    shuffled = np.asarray([3, 1, 6, 2, 5, 4], dtype=np.int16)
    relabelled = orientation_codebook(body.rotations, body.port_directions, shuffled)
    assert minimum_distance(relabelled) == minimum_distance(body.codebook)


def test_two_ports_identify_every_body_except_the_degenerate_ones():
    for body in standard_bodies():
        size = minimal_separating_size(body.codebook)
        assert size <= 2
        # A body whose states equal its ports needs only one sensor.
        expected = 1 if body.state_count == body.port_count else 2
        assert size == expected


def test_exact_and_sampled_decoding_agree_on_a_small_body():
    body = tetrahedron_body()
    exact, exact_method = decoding_accuracy(body, 0.2)
    sampled, sampled_method = decoding_accuracy(
        body, 0.2, samples=200_000, seed=3, exact_limit=0
    )
    assert exact_method == "exact"
    assert sampled_method.startswith("monte-carlo")
    assert exact == pytest.approx(sampled, abs=0.01)


def test_noiseless_decoding_is_perfect_for_separating_bodies():
    for body in (cube_face_body(), pentagonal_trapezohedron_body()):
        accuracy, _ = decoding_accuracy(body, 0.0, samples=20_000, seed=1)
        assert accuracy == pytest.approx(1.0)
