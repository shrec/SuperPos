# Cyclone IV — the Collective-State primitive in RTL

Two engines, both running on an **EP4CE6E22C8N core board**, both proven bit
for bit against their C++ reference before any number was taken from them.

| | version A (`cs_engine.v`) | version B (`cs_fabric.v`) |
|---|---|---|
| schedule | sequential, one shared stream | chromatic, 8 lanes, per-node streams |
| reference | `clockRunInt` (exp 53) | `runScheduled(·, Chromatic, ·)` (exp 58) |
| logic | 1,339 LE (21%) | 4,985 LE (79%) |
| memory | 93,304 bits (34%) | 99,584 bits (36%) |
| multipliers | — | 20 of 30 nine-bit elements |
| clock | 12.5 MHz (osc/4) | **50 MHz** (full oscillator) |
| slack | +9.0 ns | +3.349 ns at 85 °C |
| cost | 20.07 cycles/node-update | **3.99** cycles/node-update |
| equivalence | exact, 2 checkpoints | exact, 10 checkpoints |

Version A exists to prove the primitive survives translation to real digital
hardware. Version B exists to find out what the hardware is worth. The answers
are experiments 59 and 60, and the second one is not flattering:

> At equal success probability the fabric is **19.8× faster than version A on
> the same part** and **3.27× slower than one core of an i5-14400F**
> (`A_hw = 0.306`).

## What is here

| file | role |
|---|---|
| `cs_rng64.v` | xorshift64*, bit-exact twin of the C++ `Rng` (version A) |
| `cs_engine.v` | version A: 3-bit state, 8-entry cosine table, integer ΔE accumulator, midpoint acceptance ROM |
| `cs_mul64.v` | pipelined 64×64 → low 64, tagged, one result per cycle — the fabric's single shared multiplier |
| `cs_fabric.v` | version B: P lanes on the chromatic schedule, shared PRNG service, three-stage edge path |
| `cs_board_top.v` | version A on the board, UART report |
| `cs_fabric_top.v` | version B on the board, UART report including the cycle counter |
| `cs_harness_top.v` | the restart harness on the board: runs, solves, per-run outcome word, total cycles |
| `tb_cs_engine.v`, `tb_cs_fabric.v` | the equivalence benches |
| `tb_cs_harness.v` | the restart bench: the same runs must solve, on chip and in the reference |
| `BOARD_NOTES.md` | the measured pin map, the flash path, and the three traps this board sets |

Rebuild and re-verify version B (any machine with Icarus Verilog):

```bash
g++ -O3 -std=c++17 -o nspc_fabric cpp/nspc_parallel_fabric.cpp
./nspc_fabric --self-check
mkdir -p run && cd run && ../nspc_fabric --vectors --vec-seed 700 --vec-sweeps 8192
cp ../hw/cyclone4/{cs_fabric.v,cs_mul64.v,tb_cs_fabric.v} .
iverilog -g2005 -o tb tb_cs_fabric.v cs_fabric.v cs_mul64.v && vvp tb
```

Everything the schedule depends on — the colouring, the lane assignment, the
padded per-class edge tables — is emitted by `--vectors`. The RTL derives none
of it, so what silicon runs is provably the schedule the C++ measured.

## What the two builds taught, in the order it hurt

- **The RNG advance had to be combinational, not registered** (version A). The
  first version stepped the generator one cycle late, so back-to-back consumers
  each read their predecessor's draw. It produced *plausible* dynamics — 43 of
  64 nodes wrong, no crash, no warning. Only bit-for-bit comparison catches
  that class of bug.
- **M9K memories read synchronously** (version A). A `reg` array reads
  combinationally in simulation and becomes a block with a cycle of latency on
  the chip. The design met timing with 19.7 ns to spare and did nothing.
- **The 64×64 PRNG multiply misses setup at 50 MHz** by 10.7 ns
  combinationally. Version A ran on osc/4 because of it; version B cut it into
  three registered stages and shares one copy, which is why the fabric gets the
  full clock back.
- **The edge chain is 21.0 ns as one combinational path** (version B): memory
  out, neighbour-state lookup, cosine table, multiply, accumulate. Split into
  three stages it costs two cycles per class and nothing in class-step time,
  because the RNG chain is longer either way — the cycle count did not move.
- **`(* multstyle = "logic" *)` propagates down the hierarchy.** Put on the
  fabric, it pushed the multiplier submodule's ten 16×16 products into LEs and
  grew the design to 121% of the part. It has to be stated at both ends.
- **A mid-schedule checkpoint must live inside the schedule.** Comparing
  against a separate shorter run reports mismatches at a correct fabric,
  because `romRow` depends on the total length: the first M sweeps of an
  8192-sweep anneal are not the M sweeps of an M-sweep anneal.

## Where version B's cycles go — and what would be worth building next

Measured over 65,536 class steps, per step of 8 node updates: CLS 1.00,
**RUN 14.00**, SEL 1.00, **ACC 13.96**, COM 1.00, NXT 1.00 — total 31.96.

**87.5% of every class step serializes through the one shared multiplier.**
This corrects the plan version B was carrying. The first planned optimization
was a fused `(J, Δs)` LUT "to drop the multiply" — but the edge multiply is
not the bottleneck; the three-stage edge pipeline already hides it completely.
The **PRNG** multiply is, and it is shared because 30 nine-bit multiplier
elements cannot give eight lanes a 64×64 unit each (one needs 20).

Nor can width help on this landscape: the cascade's chromatic number is 8 and
the fabric already has 8 lanes, so under the chain-preserving schedule extra
lanes buy exactly nothing (exp 58, result 3). Remaining, in value order:

1. **Per-lane generators and a wider edge fetch** — the cycle budget bounds
   this at about 1.7× on this graph, so it does not on its own reach parity.
2. **The synchronous double-buffered fabric** — the only route past `n/χ`, and
   the design point exp 58 identified (`A_hw ≈ 49×` at 64 lanes in slot units).
   It is a different dynamics, so `VERSION_B_PROTOCOL.md` §2 governs it: it may
   be measured only end-to-end against CPU-best pinned at measurement time.
3. ~~The on-chip restart/success-detect harness~~ — **built, exp 61.** 417
   extra logic elements (86% of the part in total) buy a restart controller, a
   splitmix64 re-seeder and the exp-45 success criterion in gates. Over 400
   independent 256-sweep trajectories the board reported 21 solves *and the
   same 21 runs* as the reference (`solve_vec = 0x80480001`), with a cycle
   counter exactly equal to simulation's over all 26.6 million cycles. That
   turned `A_hw` from a composition into a direct measurement: 532.28 ms on the
   board against 164.74 ms on one CPU core, `A_hw = 0.310`.
4. **The per-cluster causal corrector** (front detect, coherence, Z
   accumulator, lock timer → local unlock), which exp 55 measured as strictly
   better than checkpoint rollback. `z_crit` is already a port and deliberately
   unused, because the threshold is empirical (queue item Q-H) and must stay
   firmware-settable.

Power is the one axis where a 95 mW part might beat the core it loses to on
time. Exp 60 could not settle it — the CPU-side RAPL meter varied eight-fold
between identical repetitions on a contended host — and it is queue item Q-M.
