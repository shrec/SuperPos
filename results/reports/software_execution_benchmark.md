# Classical Software Execution Benchmark

## Central answer

The same computation can be fast in software only if it is executed in its
local tensor/phase representation. Expanding all q^N amplitudes destroys the
advantage.

## Explicit state versus local tensors

At q=6 and N=8:

- explicit amplitudes: 1,679,616;
- explicit memory: 26,873,856 bytes;
- local memory: 4,128 bytes;
- measured memory ratio:
  6510.1x.

The explicit representation grows as 6^N. The exact local phase-chain
representation grows as 36N-30 complex coefficients.

## Selected global amplitude queries

For N=256 bodies, the implicit state contains

10^199.207

global amplitudes.

The benchmark evaluated 100,000 selected
amplitudes in 0.068375 seconds on the current CPU,
processing approximately

3.729e+08

local body-edge contributions per second.

This does not enumerate the complete distribution. It demonstrates that
individual structured global paths are accessible in O(N) time.

## Grid dynamics

At 65,536 nodes and 130,560 local
edges, one fully synchronous software round took

0.003249 seconds,

or approximately

4.018e+07

edge interactions per second in NumPy CPU code.

A GPU/CUDA implementation maps naturally to one thread or warp per edge/node
and should improve throughput substantially. However, unlike physical
hardware, software still pays for every edge update in executed instructions
and memory traffic.

## Boundary

- 1D constant-bond tensor networks: exact simulation is linear in N.
- 2D tensor networks: local dynamics remain O(E) per round, but exact
  contraction of arbitrary observables can become exponential in grid width.
- The current cluster/phase states have special algebraic structure, so many
  measurements and amplitudes are efficiently calculable.
- Adaptive non-Clifford measurement patterns are the point where exact
  classical simulation may become difficult.

Thus the software version is valuable as a fast simulator and potentially as
a CPU/GPU accelerator itself, but the electrical physical version still has
a distinct advantage: all local interactions occur continuously and
concurrently without instruction fetch or tensor-memory traffic.
