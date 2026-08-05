# SDK Development Rules (strict)

These rules are mandatory for every kernel and backend in `sdk/`. They come
from measured incidents in this repository, not from taste. Violations are
review blockers.

## 1. Memory: hot paths allocate nothing

- All buffers are allocated once at setup and reused across rounds.
  A solver loop performs zero heap allocations — verified, not assumed
  (debug counting allocator / allocation-tracking test per kernel).
- In-place updates everywhere aliasing permits; double-buffering only where
  the update rule genuinely requires the previous round's full state.
- Contiguous layouts only on hot paths: SOA/CSR for edges, dense `N x q`
  belief buffers. No pointer-chasing structures inside round loops.
- No hidden temporaries: research NumPy may allocate per expression;
  production kernels may not. The C++ port of a formula is not done until
  its temporaries are gone.

## 2. Invariants: computed once, never a thousand times

Anything constant across rounds is computed at setup/compile time and stored:

- topology, degree and weight sums, edge blocks;
- repeated factor tables and legal-state masks;
- domain-specific transition kernels;
- temperature/noise/mix schedules.

Review rule: every subexpression inside a round loop must be either
round-dependent or explicitly justified in the PR. "Recomputed because it
was easier" is a blocker.

## 3. Precompute potential: assessed in every kernel PR

Every kernel PR contains a short "Precompute" section answering:

- what else could move from round time to setup time;
- the memory-traffic cost of storing it versus the cycles of recomputing it;
- the measured decision (precompute is not free: a table that misses cache
  can be slower than recomputation — decide by measurement, not intuition).

Known negative result to respect: schedule precompute bought little because
the schedule was small and the hot path was elsewhere — profile first.

## 4. Measurement discipline (from the recorded diagnostic)

- No optimization claim without a profile before and a paired benchmark
  after, at equal budgets. The diagnostic found a hidden Gaussian RNG on a
  zero-noise path costing up to 2.01x — invisible without profiling.
- RNG is instantiated only where the noise multiplier is nonzero. Zero-noise
  paths are RNG-free by construction.
- No manual unrolling or hand "specialization" without an assembly or
  vectorization report: the measured q=8 manual unroll was 1.17-1.52x
  SLOWER than the compiler's generic loop.
- Runtime differences under ~2% are noise at the measured jitter
  (CV 0.65-0.78%); they require many repetitions before being reported.
- Quality is compared only at equal wall-clock / cycles / memory budgets,
  paired instances, 95% CIs (see `sdk/benchmarks/README.md`).

## 5. Correctness gates

- Every optimized kernel reproduces the reference solver (`nspc-core`) on
  the shared conformance fixtures, bit-tolerance documented.
- Determinism: same IR + same seed = identical output on the same backend.
- Fixed-point/bfloat variants ship with a quality-degradation curve, not a
  claim.

## 6. Boundary rule

The hot path never crosses a language or FFI boundary per element. Python
and other bindings expose batch operations only; per-round callbacks into
interpreted code are forbidden.

## 7. Honest scope

The breadth of useful acceleration is an open empirical question. The SDK
claims a domain only after `sdk/benchmarks/` shows a sustained paired win on
it; everything else is listed as unresolved or lost. Losing benchmarks are
published with the same prominence as winning ones.

## 8. Victory is time AND computation cost

A "win" is never latency alone. Comparisons issue three verdicts: latency,
density (cost-normalized throughput: solved instances per GB-second, per
joule, per currency unit; per-node concurrency at fixed RAM), and
feasibility (largest instance solvable under fixed memory ceilings —
N_max(memory) curves). Being within ~2% on latency while using several
times less memory or energy is a win: the same hardware then carries
several times more computation. Bringing a problem under a memory ceiling
that the baseline exceeds is the strongest win of all: it turns an
unreachable task into a reachable one.
See `sdk/benchmarks/README.md` for the reporting contract.
