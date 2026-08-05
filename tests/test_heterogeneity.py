"""Heterogeneity sweep generator: the controls must actually be controlled."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

EXPERIMENT = Path(__file__).resolve().parents[1] / "experiments" / "30_heterogeneity_sweep.py"
spec = importlib.util.spec_from_file_location("heterogeneity_sweep", EXPERIMENT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)

EDGES = [(i, i + 1, 1.0) for i in range(19)] + [(0, 10, 1.0), (3, 15, 1.0)]


def _tables(model):
    return [f.energy for f in model.factors]


def test_constraint_density_is_constant_across_heterogeneity() -> None:
    """Every edge forbids the same number of pairs at every h — the control."""
    q, frac = 8, 0.5
    expected = round(frac * q * q)
    for h in (0.0, 0.5, 1.0):
        model = module.build(20, EDGES, q, h, frac, seed=3)
        for table in _tables(model):
            assert int(table.sum()) == expected


def test_h_zero_shares_one_table_across_all_edges() -> None:
    model = module.build(20, EDGES, 8, 0.0, 0.5, seed=5)
    tables = _tables(model)
    for table in tables[1:]:
        assert np.array_equal(table, tables[0])


def test_h_one_gives_almost_every_edge_a_distinct_table() -> None:
    model = module.build(20, EDGES, 8, 1.0, 0.5, seed=7)
    tables = _tables(model)
    distinct = {table.tobytes() for table in tables}
    assert len(distinct) >= len(tables) - 1  # independent draws collide at most rarely


def test_intermediate_h_is_between_the_extremes() -> None:
    counts = []
    for h in (0.0, 0.5, 1.0):
        model = module.build(20, EDGES, 8, h, 0.5, seed=11)
        counts.append(len({t.tobytes() for t in _tables(model)}))
    assert counts[0] < counts[1] < counts[2]


def test_generator_is_deterministic() -> None:
    a = module.build(20, EDGES, 8, 0.5, 0.5, seed=13)
    b = module.build(20, EDGES, 8, 0.5, 0.5, seed=13)
    assert np.array_equal(a.unary_energy, b.unary_energy)
    for x, y in zip(_tables(a), _tables(b)):
        assert np.array_equal(x, y)
