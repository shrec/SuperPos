# Reproducibility

Recorded CSV and PNG artifacts are committed under `results/`.

Validation performed before repository handoff:

```text
pytest: 5 passed
Python compileall: passed
experiment 04 simplex body: passed
experiment 05 affine recurrent: passed
experiment 06 correlated topology: passed
experiment 07 sparse observability: passed
```

Representative commands:

```bash
python experiments/04_simplex_body.py
python experiments/05_affine_recurrent.py --trials 24
python experiments/06_correlated_topology.py --trials 12 --confusion-samples 200000
python experiments/07_sparse_observability.py --trials 300
```

The full recorded experiments use deterministic graph/noise seeds but Monte
Carlo estimates. Re-running with the same NumPy version should reproduce the
stored values; different numerical-library versions may produce small floating
point or random-stream differences.

## Multi-domain solver suite

```bash
PYTHONPATH=src python experiments/16_multidomain_solver_suite.py
```

## Native C++ backend benchmark

Requires a C++17 compiler:

```bash
PYTHONPATH=src python experiments/17_native_backend_benchmark.py
```

The experiment compiles `cpp/nspc_native.cpp` as a shared library with
`-O3 -march=native` and benchmarks it against the Python pairwise kernel.
