import numpy as np

from nspc.gf3 import inverse, rank


def test_inverse_over_gf3() -> None:
    matrix = np.asarray([[1, 1, 0], [0, 1, 1], [1, 0, 1]])
    inv = inverse(matrix)
    assert np.array_equal((matrix @ inv) % 3, np.eye(3, dtype=int))


def test_rank() -> None:
    matrix = np.asarray([[1, 0, 0], [0, 1, 0], [1, 1, 0]])
    assert rank(matrix) == 2
