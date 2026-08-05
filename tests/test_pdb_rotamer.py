"""PDB parsing, rotamer geometry, and instance construction."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

EXPERIMENT = Path(__file__).resolve().parents[1] / "experiments" / "31_pdb_rotamer_packing.py"
spec = importlib.util.spec_from_file_location("pdb_rotamer_packing", EXPERIMENT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)

PDB = Path(__file__).resolve().parents[1] / "data" / "real_instances" / "1CRN.pdb"


def test_parses_backbone_and_sidechains() -> None:
    residues, backbone = module.parse_pdb(PDB)
    assert len(residues) > 20
    assert len(backbone) > 100
    # every residue that has a CA must have a coordinate triple
    for entry in residues.values():
        if entry["CA"] is not None:
            assert entry["CA"].shape == (3,)


def test_rotation_preserves_distances_and_axis_points() -> None:
    rng = np.random.default_rng(0)
    points = rng.standard_normal((6, 3))
    origin = np.zeros(3)
    axis = np.array([0.0, 0.0, 1.0])
    rotated = module._rotate(points, origin, axis, 0.7)
    # rigid motion: pairwise distances unchanged
    before = np.linalg.norm(points[:, None] - points[None], axis=2)
    after = np.linalg.norm(rotated[:, None] - rotated[None], axis=2)
    assert np.allclose(before, after, atol=1e-9)
    # a point on the axis is fixed
    on_axis = np.array([[0.0, 0.0, 2.0]])
    assert np.allclose(module._rotate(on_axis, origin, axis, 1.3), on_axis, atol=1e-9)


def test_full_turn_is_identity() -> None:
    rng = np.random.default_rng(1)
    points = rng.standard_normal((5, 3))
    origin, axis = rng.standard_normal(3), rng.standard_normal(3)
    turned = module._rotate(points, origin, axis, 2 * np.pi)
    assert np.allclose(turned, points, atol=1e-8)


def test_overlap_is_zero_when_far_and_positive_when_close() -> None:
    a = np.array([[0.0, 0.0, 0.0]])
    far = np.array([[100.0, 0.0, 0.0]])
    near = np.array([[1.0, 0.0, 0.0]])
    assert module._overlap(a, far, radius=3.2) == 0.0
    assert module._overlap(a, near, radius=3.2) > 0.0


def test_instance_tables_are_fully_heterogeneous() -> None:
    model, info = module.build_instance(PDB, q=4, contact_cutoff=8.0, radius=3.2)
    assert info["residues"] > 10
    assert info["contacts"] > 10
    # real geometry: every residue pair gets its own table
    assert info["heterogeneity"] == pytest.approx(1.0)
    assert model.local_states == 4
