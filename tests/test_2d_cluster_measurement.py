import itertools
import math
import numpy as np


def operators(q):
    omega = np.exp(2j * np.pi / q)
    fourier = omega ** np.outer(
        np.arange(q), np.arange(q)
    ) / math.sqrt(q)
    shift = np.zeros((q, q), complex)
    for column in range(q):
        shift[(column + 1) % q, column] = 1
    phase = np.diag(omega ** np.arange(q))
    return fourier, shift, phase


def test_six_state_four_measurement_wire():
    q = 6
    fourier, shift, phase = operators(q)

    for outcomes in itertools.product(range(q), repeat=4):
        operator = np.eye(q, dtype=complex)
        for outcome in outcomes:
            operator = (
                np.linalg.matrix_power(shift, outcome)
                @ fourier
            ) @ operator

        a = (outcomes[3] - outcomes[1]) % q
        b = (outcomes[2] - outcomes[0]) % q
        correction = (
            np.linalg.matrix_power(phase, (-b) % q)
            @ np.linalg.matrix_power(shift, (-a) % q)
        )
        combined = correction @ operator
        scalar = combined[0, 0]
        assert np.max(
            np.abs(combined - scalar * np.eye(q))
        ) < 1e-11


def test_vertical_cut_capacity_formula():
    for q, rows in ((2, 4), (3, 3), (6, 2)):
        assert q ** rows == int(
            round(2 ** (rows * math.log2(q)))
        )
