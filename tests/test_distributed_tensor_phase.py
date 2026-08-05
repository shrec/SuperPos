import itertools
import math
import numpy as np


def amplitude(configuration, q):
    omega = np.exp(2j * np.pi / q)
    exponent = sum(
        configuration[i] * configuration[i + 1]
        for i in range(len(configuration) - 1)
    )
    return omega**exponent / q ** (len(configuration) / 2)


def mps(q, n):
    omega = np.exp(2j * np.pi / q)
    tensors = []
    first = np.zeros((1, q, q), complex)
    for s in range(q):
        first[0, s, s] = 1 / math.sqrt(q)
    tensors.append(first)
    for _ in range(1, n - 1):
        tensor = np.zeros((q, q, q), complex)
        for a in range(q):
            for s in range(q):
                tensor[a, s, s] = omega ** (a * s) / math.sqrt(q)
        tensors.append(tensor)
    last = np.zeros((q, q, 1), complex)
    for a in range(q):
        for s in range(q):
            last[a, s, 0] = omega ** (a * s) / math.sqrt(q)
    tensors.append(last)
    return tensors


def contract(tensors, configuration):
    value = np.array([1 + 0j])
    for tensor, state in zip(tensors, configuration):
        value = value @ tensor[:, state, :]
    return value[0]


def test_six_state_mps_exact():
    q = 6
    n = 4
    tensors = mps(q, n)
    for configuration in itertools.product(range(q), repeat=n):
        assert abs(
            amplitude(configuration, q)
            - contract(tensors, configuration)
        ) < 1e-12


def test_all_phase_chain_amplitudes_nonzero():
    q = 6
    n = 4
    assert all(
        abs(amplitude(configuration, q)) > 0
        for configuration in itertools.product(range(q), repeat=n)
    )
