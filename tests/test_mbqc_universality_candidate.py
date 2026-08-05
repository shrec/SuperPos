import math
import numpy as np


def test_nonclifford_phase_is_not_pauli_normalizing():
    X = np.array([[0, 1], [1, 0]], complex)
    H = np.array([[1, 1], [1, -1]], complex) / math.sqrt(2)
    R = np.diag([
        np.exp(-1j * math.pi / 8),
        np.exp(1j * math.pi / 8),
    ])
    U = H @ R
    transformed = U @ X @ U.conj().T
    paulis = [
        np.eye(2),
        X,
        np.diag([1, -1]),
        X @ np.diag([1, -1]),
    ]
    distances = []
    for P in paulis:
        overlap = np.trace(P.conj().T @ transformed)
        phase = overlap / abs(overlap) if abs(overlap) > 1e-15 else 1
        distances.append(np.linalg.norm(transformed - phase * P))
    assert min(distances) > 1e-6


def test_six_state_controlled_phase_is_maximally_entangling():
    q = 6
    omega = np.exp(2j * np.pi / q)
    plus = np.ones(q) / math.sqrt(q)
    CZ = np.diag([
        omega ** (a * b)
        for a in range(q)
        for b in range(q)
    ])
    state = (CZ @ np.kron(plus, plus)).reshape(q, q)
    singular = np.linalg.svd(state, compute_uv=False)
    assert np.allclose(
        singular,
        np.full(q, 1 / math.sqrt(q)),
        atol=1e-12,
    )
