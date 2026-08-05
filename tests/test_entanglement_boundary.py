import math
import numpy as np


def test_joint_pi_phase_creates_rank_two():
    plus = np.array([1.0, 1.0]) / math.sqrt(2.0)
    state = np.outer(plus, plus)
    state[1, 1] *= -1.0
    singular = np.linalg.svd(state, compute_uv=False)
    assert np.sum(singular > 1e-12) == 2
    assert np.allclose(singular, [1 / math.sqrt(2), 1 / math.sqrt(2)])


def test_six_state_max_correlation_has_rank_six():
    state = np.eye(6) / math.sqrt(6.0)
    singular = np.linalg.svd(state, compute_uv=False)
    assert np.sum(singular > 1e-12) == 6
    assert np.allclose(singular, np.full(6, 1 / math.sqrt(6)))
