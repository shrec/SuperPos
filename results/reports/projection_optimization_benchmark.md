# Projection Optimization Benchmark

Rotamer-packing instances: 8 trials, 80 residues, q=4, self-energy error 50%, seed base 4041.

Fast-solver conformance (nspc-core verify_backend): **PASS**.  Reference vs fast max energy gap over trials: 0.00e+00 (quality parity).

| method | native accuracy | median time | working set |
| --- | ---: | ---: | ---: |
| `projection-ref` | 1.0000 | 510.88 ms | 5.0 KiB |
| `projection-fast` | 1.0000 | 125.42 ms | 5.0 KiB |
| `loopy-bp` | 1.0000 | 19.29 ms | 37.1 KiB |
| `icm` | 1.0000 | 42.81 ms | 0.6 KiB |

**Optimization result:** the optimized projection solver is 4.1x faster than the reference (510.9 ms -> 125.4 ms median) at identical quality (max energy gap 0.00e+00). Optimizations: schedule invariants hoisted, per-round buffers reused (no hot-path allocation), np.add.at scatter replaced by bincount, total-energy vectorized. See src/nspc/fast_solver.py.

This is the real cross-method picture: the projection latency gap to BP/ICM after honest optimization, not before.
