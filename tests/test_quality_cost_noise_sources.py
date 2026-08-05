from pathlib import Path


def test_quality_cost_noise_native_sources_exist():
    root = Path(__file__).resolve().parents[1]
    diagnostic = root / "cpp" / "nspc_quality_cost_noise_benchmark.cpp"
    pareto = root / "cpp" / "nspc_multistart_cost_benchmark.cpp"
    assert diagnostic.exists()
    assert pareto.exists()
    assert "algorithm_noise != 0.0" in diagnostic.read_text(encoding="utf-8")
    assert "solve_bp_fixed" in pareto.read_text(encoding="utf-8")
