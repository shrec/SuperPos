import numpy as np

from nspc.projections import pairwise_hamming_distances, simplex_codebook


def test_ternary_simplex_parameters() -> None:
    states, directions, words = simplex_codebook(3)
    distances = pairwise_hamming_distances(words)
    assert states.shape == (27, 3)
    assert directions.shape == (13, 3)
    assert words.shape == (27, 13)
    assert np.min(distances) == 9
    assert np.max(distances) == 9
