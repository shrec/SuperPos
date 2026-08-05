from pathlib import Path


def test_native_effectiveness_benchmark_exists():
    root = Path(__file__).resolve().parents[1]
    source = root / 'cpp' / 'nspc_effectiveness_benchmark.cpp'
    assert source.exists()
    text = source.read_text(encoding='utf-8')
    assert 'solve_projection' in text
    assert 'solve_loopy_bp' in text
    assert 'hungarian' in text
