import math

import numpy as np
import pytest

from nspc.amplitudes import (
    apply_controlled_phase,
    apply_gate,
    chsh_from_angles,
    chsh_maximum,
    concurrence_two_qubit,
    controlled_phase,
    cut_entropy,
    entanglement_entropy,
    fourier_gate,
    ghz_state,
    hadamard,
    is_product_state,
    local_deterministic_chsh_maximum,
    mermin_value,
    phase_chain_state,
    schmidt_rank,
    shared_phase_local_chsh,
    uniform_superposition,
)


def test_q2_fourier_gate_is_exactly_the_hadamard_matrix():
    expected = np.asarray([[1.0, 1.0], [1.0, -1.0]]) / math.sqrt(2.0)
    assert np.allclose(fourier_gate(2), expected)
    assert np.allclose(hadamard(), expected)


@pytest.mark.parametrize("q", [2, 3, 4, 6, 8])
def test_fourier_gate_is_unitary(q):
    gate = fourier_gate(q)
    assert np.allclose(gate.conj().T @ gate, np.eye(q))


@pytest.mark.parametrize("q", [2, 3, 6])
def test_controlled_phase_is_unitary_and_diagonal(q):
    gate = controlled_phase(q)
    assert gate.shape == (q * q, q * q)
    assert np.allclose(gate.conj().T @ gate, np.eye(q * q))
    assert np.allclose(gate, np.diag(np.diag(gate)))


def test_one_joint_phase_turns_a_product_into_a_nonseparable_pair():
    product = uniform_superposition(2, 2)
    assert is_product_state(product, 2, 2)
    assert entanglement_entropy(product, 2, 2) == pytest.approx(0.0, abs=1e-12)
    assert concurrence_two_qubit(product) == pytest.approx(0.0, abs=1e-12)

    coupled = controlled_phase(2) @ product
    assert schmidt_rank(coupled, 2, 2) == 2
    assert entanglement_entropy(coupled, 2, 2) == pytest.approx(1.0)
    assert concurrence_two_qubit(coupled) == pytest.approx(1.0)


@pytest.mark.parametrize("q", [2, 3, 6, 8])
def test_controlled_phase_pair_is_maximally_nonseparable(q):
    coupled = controlled_phase(q) @ uniform_superposition(q, 2)
    assert schmidt_rank(coupled, q, q) == q
    assert entanglement_entropy(coupled, q, q) == pytest.approx(math.log2(q))


def test_chsh_separates_local_models_from_joint_mode_amplitudes():
    product = uniform_superposition(2, 2)
    coupled = controlled_phase(2) @ product

    assert chsh_maximum(product) <= 2.0 + 1e-9
    assert chsh_maximum(coupled) == pytest.approx(2.0 * math.sqrt(2.0))
    assert local_deterministic_chsh_maximum() == pytest.approx(2.0)

    sampled = shared_phase_local_chsh(
        0.0, math.pi / 2.0, math.pi / 4.0, -math.pi / 4.0, samples=100_000, seed=3
    )
    assert sampled <= 2.0 + 0.01


def test_hadamard_maps_the_coupled_pair_onto_the_standard_bell_state():
    """The controlled phase gives a state local-unitary equivalent to |Phi+>.

    One Hadamard on body B performs that local rotation, after which the
    textbook CHSH settings reach 2 sqrt(2) directly.
    """
    coupled = controlled_phase(2) @ uniform_superposition(2, 2)
    bell = apply_gate(coupled, hadamard(), 1, 2, 2)

    expected = np.zeros(4, dtype=complex)
    expected[0] = expected[3] = 1.0 / math.sqrt(2.0)
    assert np.allclose(bell, expected)

    value = chsh_from_angles(bell, 0.0, math.pi / 2.0, math.pi / 4.0, -math.pi / 4.0)
    assert value == pytest.approx(2.0 * math.sqrt(2.0))


def test_mermin_witness_separates_ghz_from_a_product_state():
    assert mermin_value(uniform_superposition(2, 3)) <= 2.0
    assert mermin_value(ghz_state(3)) == pytest.approx(4.0)


@pytest.mark.parametrize(("q", "bodies"), [(2, 6), (3, 5), (6, 4)])
def test_phase_chain_has_all_amplitudes_nonzero_and_bond_dimension_q(q, bodies):
    state = phase_chain_state(q, bodies)
    assert state.size == q**bodies
    assert np.all(np.abs(state) > 1e-12)
    assert np.linalg.norm(state) == pytest.approx(1.0)
    for cut in range(1, bodies):
        assert schmidt_rank(state, q**cut, q ** (bodies - cut)) == q
        assert cut_entropy(state, q, bodies, cut) == pytest.approx(math.log2(q))


def test_apply_gate_matches_an_explicit_kronecker_product():
    q, bodies = 3, 3
    rng = np.random.default_rng(4)
    state = rng.normal(size=q**bodies) + 1j * rng.normal(size=q**bodies)
    state /= np.linalg.norm(state)
    gate = fourier_gate(q)

    for target in range(bodies):
        operators = [np.eye(q, dtype=complex)] * bodies
        operators[target] = gate
        expected = operators[0]
        for operator in operators[1:]:
            expected = np.kron(expected, operator)
        assert np.allclose(apply_gate(state, gate, target, q, bodies), expected @ state)


def test_apply_controlled_phase_matches_the_two_body_gate():
    q = 3
    state = uniform_superposition(q, 2)
    assert np.allclose(
        apply_controlled_phase(state, 0, 1, q, 2), controlled_phase(q) @ state
    )


def test_a_local_gate_cannot_change_entanglement():
    """Local unitaries rotate the basis but never create or destroy entanglement."""
    coupled = controlled_phase(2) @ uniform_superposition(2, 2)
    for target in (0, 1):
        rotated = apply_gate(coupled, hadamard(), target, 2, 2)
        assert schmidt_rank(rotated, 2, 2) == 2
        assert entanglement_entropy(rotated, 2, 2) == pytest.approx(1.0)
        assert chsh_maximum(rotated) == pytest.approx(2.0 * math.sqrt(2.0))
