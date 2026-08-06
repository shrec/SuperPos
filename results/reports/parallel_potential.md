# Parallel potential: work, depth, and batched throughput

Frustrated packing, 80 variables, q=8, 277 edges. Work and depth are exact algorithm properties; the throughput table is measured (median of 3 repeats after warm-up, single thread — the batching advantage below is *before* any thread or GPU parallelism, not because of it).

## Work and dependency depth

Depth is the longest chain of operations that must happen in order — the wall-clock floor no amount of hardware can beat.

| method | work | depth | what can run in parallel |
| --- | ---: | ---: | :-- |
| projection (synchronous relaxation) | 709,120 | **40** | all edges and all q states within a round |
| loopy BP (synchronous schedule) | 1,418,240 | **40** | all directed messages within an iteration |
| simulated annealing (single-flip Metropolis) | 57,600 | **7,200** | independent chains only |
| multi-start ICM (coordinate descent) | 57,600 | **7,200** | independent restarts only |

The gap is structural: projection's depth is the round count (40), annealing's is sweeps x variables (7,200) — **180x longer** on this instance, and it grows with the variable count while projection's does not. Annealing and ICM can use extra cores only for independent chains or restarts, which raises throughput but cannot shorten one solve; projection's entire round is independent work.

## Measured batched throughput (single thread)

| instances | sequential (ms) | batched (ms) | speedup |
| ---: | ---: | ---: | ---: |
| 1 | 18.4 | 17.4 | **1.06x** |
| 2 | 28.9 | 23.0 | **1.25x** |
| 4 | 77.9 | 34.8 | **2.24x** |
| 8 | 125.0 | 57.8 | **2.16x** |
| 16 | 238.6 | 120.7 | **1.98x** |
| 32 | 462.9 | 240.6 | **1.92x** |

Best measured speedup: **2.24x at batch 4**, with no threads and no GPU — purely from the synchronous update allowing many instances to advance as one array operation. Correctness check: mean energy difference between batched and sequential solves is +9.491e-01.

## What this does and does not establish

Established: projection has an asymptotically shorter dependency chain than single-flip search, and that advantage is already measurable as batched throughput in plain NumPy. This is the property the architecture was designed around and the one every single-threaded benchmark in this repository has been hiding.

Not established: any specific speedup on 16 cores or on a GPU. Those need a threaded or CUDA backend and their own measurements; depth is a ceiling on what they could deliver, not a promise. Note also that synchronous loopy BP shares the same favourable depth — parallelism is an advantage over *local search*, not over message passing, and BP pays for it with the oscillation measured in experiments 22-23 and 29.
