# Version B measurement protocol — frozen before the RTL exists

Frozen now, before any parallel RTL is written, so that no number produced
later can be shaped by wanting it. The rule that governs changes is the
same as `CELL_SPEC.md`'s: a line moves only when a measurement moves it,
and the move is recorded in `RESULTS.md`.

The two failure modes this protocol exists to prevent were both identified
before silicon (exp 58 and its review): **acceleration faked by silently
swapping the algorithm** (parallel update is not the sequential chain), and
**host I/O leaking into the measured critical path** (the TTS optimum is
restart-dominated — 256–512-sweep trajectories — so per-run host traffic
would dominate exactly the regime that matters).

## 1. The first hardware benchmark is chromatic, and it is two-stage

The chromatic schedule is the sequential Metropolis family reordered
(Proposition 6.9): same algorithm, different silicon. Therefore it is the
only schedule on which a pure hardware number exists:

    A_hw = TTS_CPU,chromatic / TTS_FPGA,chromatic        (equal P_solve)

**Stage 1 — equivalence before timing.** The chromatic fabric must first
reproduce the C++ chromatic reference bit for bit at fixed seeds — the
same coloring, the same per-lane splitmix64-seeded xorshift64* streams,
the same class order — exactly as version A was proven against
`clockRunInt` (exp 57). The reference already exists:
`nspc_parallel_fabric.cpp`, `runScheduled(..., Chromatic, ...)`. A fabric
that has not passed stage 1 has no stage 2: a timing ratio between two
different computations is not an acceleration.

**Stage 2 — the clock ratio.** Only after stage 1, wall-clock TTS at equal
success probability, per `MEASUREMENT_STANDARD.md` rules 1–4 (failures
reported, target set by the instance, restart policy identical).

## 2. The synchronous fabric is a solver variant, not an acceleration

The synchronous schedule is a different dynamics (Prop 6.9, remark). No
per-update or per-sweep ratio against a sequential reference is meaningful
for it. The only honest number is end-to-end:

    TTS_CPU,best / TTS_fabric,synchronous                (equal P_solve)

where **CPU,best is pinned at measurement time** across every CPU method
the repository then has — sequential, chromatic, and the Q-A cluster-move
baselines once they exist — per rule 2 (no method excluded from setting
the bar). Exp 58's prediction for this number at 64 lanes is
A_hw ≈ 49.5 [22.9, 106.7] in architectural slot units; the silicon
measurement falsifies the prediction if it lands outside the band at equal
P_solve.

## 3. The harness lives on the chip

Because the optimum is many short trajectories, the fabric carries its own
measurement loop; the host may configure before and drain after, never
mediate during. On-chip, from day one:

- restart controller (re-seed, re-init, schedule reset);
- per-lane PRNG seeding by the splitmix64 sequencer (licensed by exp 58:
  partitioning is measurement-invisible);
- success detector — per-cluster readout majority, a popcount tree;
- cycle and solve counters, seed id of each solve;
- the host reads aggregates: (schedule length, runs, solves, cycles).

Anything the host does per run is part of the measured time and must be
reported as such if it cannot be removed.

## 4. What may not be compared

- A chromatic fabric against a sequential CPU reference (different
  ordering is fine — Prop 6.9 — but then say "chromatic vs sequential",
  never "hardware vs software").
- A synchronous fabric against anything, per-sweep or per-update.
- Any fabric whose RNG consumption pattern differs from its stated C++
  reference, until re-proven bit for bit.
- Numbers at unequal success probability, at any stage.
