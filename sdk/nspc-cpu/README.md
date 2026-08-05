# nspc-cpu

SIMD-optimized CPU kernels (C++17, AVX2/AVX-512, ARM NEON).

Priority targets measured in `results/reports/quality_cost_noise_diagnostic.md`:

- edge accumulation (~76% of Max-8-Cut hot path): CSR/SOA layout, SIMD edge
  batching, incremental/residual updates, topology partitioning;
- softmax/projection (~65% of pattern-completion hot path): cheap simplex
  transform, float/bfloat/fixed-point variants, early stopping, saturation
  detection.

Rules learned from the diagnostic: no manual unrolling without an
assembly/vectorization report (measured q=8 unroll regression 1.17-1.52x);
no hidden RNG in zero-noise paths (measured 2x cost).
