import numpy as np

from nspc.channels import coherent_shift_table
from nspc.projections import simplex_codebook


def test_coherent_projection_shift_is_another_valid_codeword() -> None:
    states, directions, words = simplex_codebook(3)
    addition = coherent_shift_table(states)

    for state_index in range(len(states)):
        for delta_index in range(len(states)):
            shifted_index = addition[state_index, delta_index]
            observed = (words[state_index] + words[delta_index]) % 3
            assert np.array_equal(observed, words[shifted_index])
            assert np.array_equal(
                (states[state_index] + states[delta_index]) % 3,
                states[shifted_index],
            )
