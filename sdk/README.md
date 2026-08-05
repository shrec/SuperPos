# NSPC SDK

Productization track of the Natural Superposition Computing research tree.
Three distinct products with different customers and release cadences:

| # | Product | Folder(s) | Status |
|---|---------|-----------|--------|
| 1 | Classical-processor algorithmic accelerator | `nspc-core`, `nspc-cpu`, `nspc-cuda`, `nspc-domains`, `nspc-sim` | active, ships first |
| 2 | Hardware SDK (device compiler/runtime) | `ir` now; `hw` later | IR design only; rest gated |
| 3 | Physical accelerator | — (see `docs/HARDWARE.md`) | gated by go/no-go below |

## Layout

- `ir/` — versioned intermediate representation: factor graph + schedule +
  readout spec. The single contract every backend consumes. Designed now so
  the future hardware SDK is another backend, not another product.
- `nspc-core/` — IR + algebra + portable reference solver.
- `nspc-cpu/` — SIMD kernels (AVX2/AVX-512/NEON): CSR/SOA edge layout,
  incremental updates, fixed-point variants.
- `nspc-cuda/` — GPU backend.
- `nspc-domains/` — domain APIs (coloring, MaxCut, assignment, Latin square,
  molecular valence, associative memory) + custom factor builder.
- `nspc-sim/` — MPS/local-phase simulator module (GPU-friendly).
- `benchmarks/` — paired equal-cost benchmarks against strong baselines,
  including real datasets (research chat record, open question 9).
- `hw/` — hardware SDK placeholder. Do not populate before the gate.

## Hardware go/no-go gate

Populate `hw/` and start device work only when all three hold:

1. sustained SDK advantage on at least one real dataset domain;
2. profiling shows the winning workload is edge-accumulation-bound;
3. a material-specific simulation (oscillator or I/Q current-mode) preserves
   the embodied-code gain under correlated noise and measured settling time.

## Relationship to the research tree

`src/nspc`, `experiments/`, `cpp/` remain the research harness and stay
import-stable. SDK packages consume and harden that code; research results
are the evidence base for every SDK claim. No quantum-speedup claims
anywhere in SDK docs — positioning is "quantum-inspired projection solver"
(see `docs/LIMITATIONS.md` and the separated CHSH audit).
