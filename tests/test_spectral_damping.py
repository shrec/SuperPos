"""Spectral damping analysis and the symmetric tuned-projection baseline."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

from nspc.baselines import projection_tuned
from nspc.factor_solver import total_energy
from nspc.fast_solver import solve_factor_model_fast

EXPERIMENT = Path(__file__).resolve().parents[1] / "experiments" / "28_spectral_damping.py"
spec = importlib.util.spec_from_file_location("spectral_damping", EXPERIMENT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)

_FP = Path(__file__).resolve().parents[1] / "experiments" / "22_frustrated_packing.py"
_fspec = importlib.util.spec_from_file_location("frustrated_packing", _FP)
_fp = importlib.util.module_from_spec(_fspec)
sys.modules["frustrated_packing"] = _fp
_fspec.loader.exec_module(_fp)


def test_spectral_radius_is_positive_and_symmetric_in_edges() -> None:
    model = _fp.frustrated_instance(30, 4, 2, 40, 0.5, 3)
    rho = module.adjacency_spectral_radius(model)
    assert rho > 0.0
    # a denser graph cannot have a smaller adjacency spectral radius here
    denser = _fp.frustrated_instance(30, 4, 2, 90, 0.5, 3)
    assert module.adjacency_spectral_radius(denser) >= rho


def test_derived_damping_stays_in_valid_range() -> None:
    for seed in range(4):
        model = _fp.frustrated_instance(24, 6, 2, 30, 0.5, seed)
        for temperature in (0.05, 0.25, 1.0, 3.0):
            d = module.stability_damping(model, temperature)
            assert 0.0 < d <= 1.0


def test_hotter_temperature_permits_more_damping() -> None:
    # the bound d < 2/(1-mu_min) grows with temperature because mu_min -> 0
    model = _fp.frustrated_instance(24, 6, 2, 30, 0.5, 5)
    cold = module.stability_damping(model, 0.05)
    hot = module.stability_damping(model, 3.0)
    assert hot >= cold


def test_tuned_projection_is_never_worse_than_a_grid_member() -> None:
    model = _fp.frustrated_instance(40, 8, 2, 60, 0.5, 7)
    states, seconds = projection_tuned(
        model, rounds=30, restarts=2, seed=1, dampings=(0.2, 0.4, 0.8)
    )
    assert seconds > 0.0
    tuned_energy = total_energy(model, states)
    for damping in (0.2, 0.4, 0.8):
        single = solve_factor_model_fast(
            model, rounds=30, restarts=2, damping=damping, seed=1
        )
        assert tuned_energy <= single.energy + 1e-9
