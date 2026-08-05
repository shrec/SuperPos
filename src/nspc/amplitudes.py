"""Complex-amplitude algebra for phase-coupled projection bodies.

This module implements the same mechanisms used in quantum computing, on
complex amplitude vectors:

- the generalized Fourier gate on ``Z_q``, whose ``q = 2`` case is exactly the
  Hadamard matrix;
- the controlled-phase gate ``omega^(a*b)``, which is the ``CZ`` gate at
  ``q = 2``;
- Schmidt decomposition, entanglement entropy and two-qubit concurrence;
- CHSH and Mermin correlation witnesses;
- an explicit local hidden-variable model for the classical boundary;
- the nearest-neighbour phase chain and its exact bond dimension.

Amplitudes combine by addition and are only then squared, so two paths can
cancel exactly. That is the single mechanism a real-valued belief vector does
not have, and it is what every function here depends on.

Scope note: reproducing a CHSH value above 2 inside one simulated amplitude
model demonstrates nonseparable amplitude algebra. It is not a loophole-free
demonstration of physical nonlocality, which requires spacelike-separated
devices with independently chosen settings.
"""
from __future__ import annotations

import itertools

import numpy as np

PAULI_X = np.asarray([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
PAULI_Y = np.asarray([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
PAULI_Z = np.asarray([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
PAULI_I = np.eye(2, dtype=complex)


def root_of_unity(q: int) -> complex:
    """Return the primitive q-th root of unity ``exp(2 pi i / q)``."""
    return np.exp(2.0j * np.pi / q)


def fourier_gate(q: int) -> np.ndarray:
    """Generalized Hadamard: ``F[j,k] = omega^(jk) / sqrt(q)``.

    At ``q = 2`` this is exactly the Hadamard matrix, so the binary gate set is
    recovered as the smallest case of the same construction.
    """
    indices = np.arange(q)
    exponents = np.outer(indices, indices)
    return root_of_unity(q) ** exponents / np.sqrt(q)


def hadamard() -> np.ndarray:
    """The ordinary Hadamard gate, i.e. ``fourier_gate(2)``."""
    return fourier_gate(2)


def phase_gate(q: int, power: int = 1) -> np.ndarray:
    """Diagonal local phase ``diag(omega^(power * k))``."""
    return np.diag(root_of_unity(q) ** (power * np.arange(q)))


def rotation_z(angle: float) -> np.ndarray:
    """Single-qubit ``Rz(angle)`` up to global phase."""
    return np.diag([1.0, np.exp(1.0j * angle)]).astype(complex)


def controlled_phase(q: int) -> np.ndarray:
    """Two-body controlled phase ``|a,b> -> omega^(a b) |a,b>``.

    At ``q = 2`` this is the standard ``CZ`` gate.
    """
    values = np.arange(q)
    exponents = np.outer(values, values).reshape(-1)
    return np.diag(root_of_unity(q) ** exponents)


def uniform_superposition(q: int, bodies: int = 1) -> np.ndarray:
    """Return the equal-amplitude state of ``bodies`` q-state systems."""
    return np.full(q**bodies, q ** (-bodies / 2.0), dtype=complex)


def normalize(state: np.ndarray) -> np.ndarray:
    state = np.asarray(state, dtype=complex)
    return state / np.linalg.norm(state)


def coefficient_matrix(state: np.ndarray, dim_a: int, dim_b: int) -> np.ndarray:
    """Reshape a joint amplitude vector into its bipartite coefficient matrix."""
    state = np.asarray(state, dtype=complex)
    if state.size != dim_a * dim_b:
        raise ValueError("state size does not match the requested bipartition")
    return state.reshape(dim_a, dim_b)


def schmidt_spectrum(state: np.ndarray, dim_a: int, dim_b: int) -> np.ndarray:
    """Return the Schmidt coefficients across the given bipartition."""
    return np.linalg.svd(
        coefficient_matrix(state, dim_a, dim_b), compute_uv=False
    )


def schmidt_rank(
    state: np.ndarray,
    dim_a: int,
    dim_b: int,
    tolerance: float = 1e-9,
) -> int:
    spectrum = schmidt_spectrum(state, dim_a, dim_b)
    return int(np.sum(spectrum > tolerance))


def entanglement_entropy(
    state: np.ndarray,
    dim_a: int,
    dim_b: int,
    tolerance: float = 1e-12,
) -> float:
    """Von Neumann entropy of the reduced state, in bits."""
    weights = schmidt_spectrum(state, dim_a, dim_b) ** 2
    weights = weights[weights > tolerance]
    return float(-np.sum(weights * np.log2(weights)))


def concurrence_two_qubit(state: np.ndarray) -> float:
    """Pure two-qubit concurrence ``2 |det M|``."""
    matrix = coefficient_matrix(state, 2, 2)
    return float(2.0 * abs(np.linalg.det(matrix)))


def is_product_state(
    state: np.ndarray,
    dim_a: int,
    dim_b: int,
    tolerance: float = 1e-9,
) -> bool:
    return schmidt_rank(state, dim_a, dim_b, tolerance) == 1


def spin_observable(theta: float) -> np.ndarray:
    """Measurement direction in the x-z plane: ``cos(theta) Z + sin(theta) X``."""
    return np.cos(theta) * PAULI_Z + np.sin(theta) * PAULI_X


def correlation(state: np.ndarray, first: np.ndarray, second: np.ndarray) -> float:
    """Expectation ``<psi| A (x) B |psi>`` for two single-qubit observables."""
    state = np.asarray(state, dtype=complex)
    operator = np.kron(first, second)
    return float(np.real(np.vdot(state, operator @ state)))


def correlation_matrix(state: np.ndarray) -> np.ndarray:
    """Return ``T[i,j] = <sigma_i (x) sigma_j>`` for a two-qubit state."""
    paulis = (PAULI_X, PAULI_Y, PAULI_Z)
    return np.asarray(
        [[correlation(state, left, right) for right in paulis] for left in paulis]
    )


def chsh_from_angles(
    state: np.ndarray,
    angle_a: float,
    angle_a_prime: float,
    angle_b: float,
    angle_b_prime: float,
) -> float:
    """CHSH value ``E(a,b) + E(a,b') + E(a',b) - E(a',b')``."""
    a = spin_observable(angle_a)
    a_prime = spin_observable(angle_a_prime)
    b = spin_observable(angle_b)
    b_prime = spin_observable(angle_b_prime)
    return (
        correlation(state, a, b)
        + correlation(state, a, b_prime)
        + correlation(state, a_prime, b)
        - correlation(state, a_prime, b_prime)
    )


def chsh_maximum(state: np.ndarray) -> float:
    """Exact maximum CHSH over all measurement directions (Horodecki criterion).

    ``S_max = 2 sqrt(l1 + l2)`` where ``l1 >= l2`` are the two largest
    eigenvalues of ``T^T T``. This is angle-independent, so no optimization
    over settings can be accused of cherry-picking.
    """
    matrix = correlation_matrix(state)
    eigenvalues = np.sort(np.linalg.eigvalsh(matrix.T @ matrix))[::-1]
    return float(2.0 * np.sqrt(max(eigenvalues[0] + eigenvalues[1], 0.0)))


def local_deterministic_chsh_maximum() -> float:
    """Maximum CHSH reachable by any local hidden-variable model.

    Shared randomness is a convex mixture of deterministic strategies, so the
    maximum over the sixteen deterministic assignments is the local bound.
    """
    best = 0.0
    for outcomes in itertools.product((-1, 1), repeat=4):
        a, a_prime, b, b_prime = outcomes
        value = a * b + a * b_prime + a_prime * b - a_prime * b_prime
        best = max(best, abs(float(value)))
    return best


def shared_phase_local_chsh(
    angle_a: float,
    angle_a_prime: float,
    angle_b: float,
    angle_b_prime: float,
    samples: int = 200_000,
    seed: int = 0,
) -> float:
    """CHSH of an explicitly local model driven by one shared random phase.

    Both parties see the same hidden phase and answer ``sign(cos(setting -
    phase))`` using only their own setting. No information crosses between
    them, so the result must respect the local bound.
    """
    rng = np.random.default_rng(seed)
    hidden = rng.uniform(0.0, 2.0 * np.pi, size=samples)

    def response(setting: float) -> np.ndarray:
        return np.sign(np.cos(setting - hidden) + 1e-18)

    a = response(angle_a)
    a_prime = response(angle_a_prime)
    b = response(angle_b)
    b_prime = response(angle_b_prime)
    return float(
        np.mean(a * b) + np.mean(a * b_prime) + np.mean(a_prime * b) - np.mean(a_prime * b_prime)
    )


def ghz_state(bodies: int = 3) -> np.ndarray:
    """Return the ``(|0...0> + |1...1>)/sqrt(2)`` state."""
    state = np.zeros(2**bodies, dtype=complex)
    state[0] = state[-1] = 1.0 / np.sqrt(2.0)
    return state


def mermin_value(state: np.ndarray) -> float:
    """Mermin witness ``<XXX> - <XYY> - <YXY> - <YYX>``; local bound is 2."""
    state = np.asarray(state, dtype=complex)

    def expectation(first, second, third) -> float:
        operator = np.kron(np.kron(first, second), third)
        return float(np.real(np.vdot(state, operator @ state)))

    return (
        expectation(PAULI_X, PAULI_X, PAULI_X)
        - expectation(PAULI_X, PAULI_Y, PAULI_Y)
        - expectation(PAULI_Y, PAULI_X, PAULI_Y)
        - expectation(PAULI_Y, PAULI_Y, PAULI_X)
    )


def phase_chain_state(q: int, bodies: int) -> np.ndarray:
    """Nearest-neighbour phase chain.

    ``psi(s_1..s_N) = q^(-N/2) exp(2 pi i / q * sum_i s_i s_(i+1))``

    Every one of the ``q^N`` amplitudes is nonzero, yet the exact Schmidt rank
    across any internal cut is only ``q``.
    """
    configurations = np.asarray(
        list(itertools.product(range(q), repeat=bodies)), dtype=np.int64
    )
    couplings = np.sum(
        configurations[:, :-1] * configurations[:, 1:], axis=1
    )
    return root_of_unity(q) ** couplings * q ** (-bodies / 2.0)


def cut_entropy(state: np.ndarray, q: int, bodies: int, cut: int) -> float:
    """Entanglement entropy across the cut after the first ``cut`` bodies."""
    return entanglement_entropy(state, q**cut, q ** (bodies - cut))


def bond_dimensions(
    state: np.ndarray,
    q: int,
    bodies: int,
    tolerance: float = 1e-9,
) -> list[int]:
    """Exact Schmidt rank at every internal cut, i.e. the MPS bond dimensions.

    This is the quantity that decides whether a state is cheap or expensive to
    hold classically. A constant profile means linear local resources; a
    profile that grows with the cut position means exponential ones.
    """
    return [
        schmidt_rank(state, q**cut, q ** (bodies - cut), tolerance)
        for cut in range(1, bodies)
    ]


def maximum_possible_bond_dimension(q: int, bodies: int) -> int:
    """Largest bond dimension any state of this size could have."""
    return max(
        min(q**cut, q ** (bodies - cut)) for cut in range(1, bodies)
    )


def random_state(q: int, bodies: int, seed: int = 0) -> np.ndarray:
    """Haar-like random state, used as the generic worst case."""
    rng = np.random.default_rng(seed)
    size = q**bodies
    state = rng.normal(size=size) + 1.0j * rng.normal(size=size)
    return normalize(state)


def phase_chain_local_coefficients(q: int, bodies: int) -> int:
    """Local coefficients needed to specify the phase chain.

    One local vector of length ``q`` plus one ``q x q`` phase table per bond.
    """
    return q + (bodies - 1) * q * q


def cluster_grid_state(q: int, rows: int, columns: int) -> np.ndarray:
    """Two-dimensional q-state cluster: a controlled phase on every grid edge."""
    bodies = rows * columns
    state = uniform_superposition(q, bodies)
    for row in range(rows):
        for column in range(columns):
            index = row * columns + column
            if column + 1 < columns:
                state = apply_controlled_phase(state, index, index + 1, q, bodies)
            if row + 1 < rows:
                state = apply_controlled_phase(
                    state, index, index + columns, q, bodies
                )
    return state


def vertical_cut_entropy(q: int, rows: int, columns: int, cut: int) -> float:
    """Entropy of a 2D cluster across a vertical cut after ``cut`` columns.

    The columns are contiguous in the flattened index only after a transpose,
    so the state is reshaped and reordered before the bipartition is taken.
    """
    state = cluster_grid_state(q, rows, columns)
    tensor = state.reshape((q,) * (rows * columns))
    order = [
        row * columns + column
        for column in range(columns)
        for row in range(rows)
    ]
    tensor = np.transpose(tensor, order)
    left = q ** (rows * cut)
    return entanglement_entropy(tensor.reshape(-1), left, tensor.size // left)


def project_measurement(
    state: np.ndarray,
    target: int,
    outcome: int,
    q: int,
    bodies: int,
    basis: np.ndarray | None = None,
) -> tuple[np.ndarray, float]:
    """Measure one body in the given basis and return the normalized remainder.

    The default basis is the Fourier basis, which is the phase-basis
    measurement used by measurement-based computation.
    """
    basis = fourier_gate(q) if basis is None else basis
    rotated = apply_gate(state, basis.conj().T, target, q, bodies)
    tensor = rotated.reshape((q,) * bodies)
    slices: list[object] = [slice(None)] * bodies
    slices[target] = outcome
    branch = np.asarray(tensor[tuple(slices)]).reshape(-1)
    probability = float(np.vdot(branch, branch).real)
    if probability < 1e-15:
        return branch, 0.0
    return branch / np.sqrt(probability), probability


def apply_gate(
    state: np.ndarray,
    gate: np.ndarray,
    target: int,
    q: int,
    bodies: int,
) -> np.ndarray:
    """Apply a single-body gate to one body of a q-state register."""
    tensor = np.asarray(state, dtype=complex).reshape((q,) * bodies)
    tensor = np.tensordot(gate, tensor, axes=([1], [target]))
    tensor = np.moveaxis(tensor, 0, target)
    return tensor.reshape(-1)


def apply_controlled_phase(
    state: np.ndarray,
    control: int,
    target: int,
    q: int,
    bodies: int,
) -> np.ndarray:
    """Apply ``omega^(a b)`` between two bodies of a q-state register."""
    tensor = np.asarray(state, dtype=complex).reshape((q,) * bodies)
    values = np.arange(q)
    phases = root_of_unity(q) ** np.outer(values, values)
    shape = [1] * bodies
    shape[control] = q
    shape[target] = q
    broadcast = np.ones((q,) * bodies, dtype=complex)
    broadcast = broadcast * np.moveaxis(
        phases.reshape([q, q] + [1] * (bodies - 2)),
        [0, 1],
        [control, target],
    )
    return (tensor * broadcast).reshape(-1)
