from __future__ import annotations

import numpy as np

from nspc.networks import generate_affine_graph
from nspc.observability import planted_state_indices, reconstruct_from_anchor
from nspc.projections import simplex_codebook


def test_one_anchor_reconstructs_connected_affine_graph() -> None:
    states, _, _ = simplex_codebook(3)
    graph = generate_affine_graph(
        states,
        node_count=64,
        average_degree=4.0,
        seed=12345,
    )
    planted = planted_state_indices(graph)
    result = reconstruct_from_anchor(
        graph,
        anchor=0,
        anchor_state_index=int(planted[0]),
    )
    assert np.all(result.visited)
    assert result.consistent
    assert np.array_equal(result.state_indices, planted)
