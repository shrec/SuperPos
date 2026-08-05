"""Protein-design instance construction: frames, harvesting, frustration."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

EXPERIMENT = Path(__file__).resolve().parents[1] / "experiments" / "32_protein_design.py"
spec = importlib.util.spec_from_file_location("protein_design", EXPERIMENT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)

DATA = Path(__file__).resolve().parents[1] / "data" / "real_instances"
PDBS = sorted(DATA.glob("*.pdb"))


def test_local_frame_is_orthonormal_and_right_handed() -> None:
    rng = np.random.default_rng(0)
    for _ in range(5):
        n_atom, ca, cb = rng.standard_normal((3, 3))
        frame = module.local_frame(n_atom, ca, cb)
        assert np.allclose(frame.T @ frame, np.eye(3), atol=1e-9)
        assert np.isclose(np.linalg.det(frame), 1.0, atol=1e-9)


def test_frame_round_trip_preserves_geometry() -> None:
    """world -> local -> world with the same frame is the identity."""
    rng = np.random.default_rng(1)
    n_atom, ca, cb = rng.standard_normal((3, 3))
    frame = module.local_frame(n_atom, ca, cb)
    points = rng.standard_normal((7, 3))
    local = (points - ca) @ frame
    back = ca + local @ frame.T
    assert np.allclose(back, points, atol=1e-9)


def test_degenerate_frame_is_rejected() -> None:
    ca = np.zeros(3)
    cb = np.array([1.0, 0.0, 0.0])
    n_collinear = np.array([2.0, 0.0, 0.0])  # N on the CA->CB line
    with pytest.raises(ValueError):
        module.local_frame(n_collinear, ca, cb)


def test_harvest_library_returns_real_conformations() -> None:
    library = module.harvest_library(PDBS)
    assert len(library) >= 5           # several residue types present
    for conformations in library.values():
        for local in conformations:
            assert local.ndim == 2 and local.shape[1] == 3


def test_design_instance_is_heterogeneous_and_frustrated() -> None:
    library = module.harvest_library(PDBS)
    model, info = module.build_design_instance(
        PDBS[0], library, types_per_position=3, rotations=3,
        contact_cutoff=9.0, radius=3.6, seed=1,
    )
    assert info["q"] == 9
    assert info["heterogeneity"] == pytest.approx(1.0)
    # the property experiment 31 lacked: a substantial share of pairs conflict
    assert info["clash_fraction"] > 0.1
    assert model.local_states == 9
