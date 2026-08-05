"""Parsers and model builders for real benchmark instance formats."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

from nspc.factor_solver import total_energy

EXPERIMENT = Path(__file__).resolve().parents[1] / "experiments" / "29_real_instances.py"
spec = importlib.util.spec_from_file_location("real_instances", EXPERIMENT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)


def test_gset_parser_reads_header_and_edges(tmp_path: Path) -> None:
    path = tmp_path / "G_test.txt"
    path.write_text("4 3\n1 2 1\n2 3 -1\n3 4 1\n")
    n, edges = module.read_gset(path)
    assert n == 4
    assert edges == [(0, 1, 1.0), (1, 2, -1.0), (2, 3, 1.0)]  # 1-based -> 0-based


def test_dimacs_parser_skips_comments_and_selfloops(tmp_path: Path) -> None:
    path = tmp_path / "t.col"
    path.write_text("c comment\np edge 3 3\ne 1 2\ne 2 3\ne 3 3\n")
    n, edges = module.read_dimacs_col(path)
    assert n == 3
    assert edges == [(0, 1, 1.0), (1, 2, 1.0)]  # self-loop dropped


def test_maxcut_energy_equals_negative_cut_weight() -> None:
    # 3-cycle, unit weights: any assignment cuts exactly 2 of 3 edges
    n, edges = 3, [(0, 1, 1.0), (1, 2, 1.0), (0, 2, 1.0)]
    model = module.maxcut_model(n, edges)
    states = np.array([0, 1, 0])  # cuts edges (0,1) and (1,2)
    # E = sum w*s_i*s_j = (-1) + (-1) + (+1) = -1, i.e. cut 2 - uncut 1
    assert np.isclose(total_energy(model, states), -1.0)


def test_potts_energy_counts_equal_adjacent_pairs() -> None:
    n, edges = 3, [(0, 1, 1.0), (1, 2, 1.0)]
    model = module.potts_model(n, edges, q=4, seed=0)
    same = np.array([2, 2, 2])          # both edges violated
    different = np.array([0, 1, 2])     # neither violated
    pair_cost = total_energy(model, same) - total_energy(model, different)
    # unary terms cancel only approximately, so check the dominant pairwise gap
    assert pair_cost > 1.5
