# GPU suitability: intensity, residency, divergence

Instance: 80 variables, q=8, 277 edges. Figures are exact per-round counts from the algorithm structure, in float64; a GPU backend would use float32 and halve every byte figure.

**No GPU measurement was possible on this machine.** The only CUDA device present is a GeForce GT 730 (compute capability 3.5, 2 GiB), unsupported by current CUDA stacks, and neither CuPy nor PyTorch is installed. Everything below is analysis with measured or exactly computed inputs — it describes what a GPU backend could exploit, and claims no speedup that has not been measured.

## Arithmetic intensity (FLOPs per byte)

GPUs are bandwidth-starved relative to their arithmetic, so a kernel's position on the roofline matters more than its FLOP count.

| method | FLOPs/round | bytes/round | intensity | data-dependent branches |
| --- | ---: | ---: | ---: | ---: |
| projection | 74,752 | 187,520 | **0.40** | 0 |
| loopy BP | 70,912 | 248,192 | **0.29** | 0 |
| simulated annealing | 1,428 | 36,096 | **0.04** | 1 |

Projection and BP both contract dense `q x q` tables, so their intensity is set by the table reuse and is comfortably above the streaming regime. Annealing's inner move touches a handful of values per proposal with scattered access, so it sits at the bandwidth-bound extreme *and* carries an accept/reject branch per thread — the pattern SIMT handles worst, because a divergent warp serializes.

## Residency: how many instances fit in VRAM

Solver state per instance (the part that must be resident per concurrent problem), and how many instances that allows:

| method | state/instance | 2 GiB | 24 GiB | 80 GiB |
| --- | ---: | ---: | ---: | ---: |
| projection | 10.0 KiB | 167,772 | 2,013,266 | 6,710,886 |
| loopy BP | 69.2 KiB | 24,227 | 290,724 | 969,081 |
| simulated annealing | 0.6 KiB | 2,684,355 | 32,212,255 | 107,374,182 |

The measured memory advantage becomes a residency multiplier: projection holds 10.0 KiB of state per instance against BP's 69.2 KiB, so at any VRAM budget **6.9x more instances stay resident**. This is the point at which the low footprint measured throughout this repository stops being a nicety: on a GPU, resident instances are the unit of throughput.

## What this means for each method on a GPU

- **projection** — dense regular array ops, no data-dependent control flow, small resident state, and a dependency chain equal to the round count (experiment 35). Every property SIMT wants.
- **loopy BP** — the same access pattern and the same depth, but 6.9x the resident state, and it is the method that oscillates on frustrated instances (experiments 22-23, 29). Parallel-friendly but quality-limited.
- **simulated annealing** — the worst fit: a per-proposal branch, scattered reads, near-zero arithmetic intensity, and a dependency chain of sweeps x variables. GPUs run it as many independent chains, which multiplies throughput but never shortens one solve.

## Honest limits of this analysis

Arithmetic intensity here counts algorithmic reads and writes, not cache behaviour, and real kernels lose to launch overhead, occupancy limits and imperfect coalescing. The scatter-add into per-variable accumulators is the one part of the projection update that needs care on a GPU — it wants either atomics or an edge-sorted layout, and it is where a naive port would lose. None of this is settled until a CUDA backend exists and is measured; the value of the table above is that it says exactly which properties that backend would be exploiting.
