# Level-2 cell specification — frozen

This is the hardware boundary the measurements support, frozen at the scope
they were measured in. Every number here has an experiment behind it; nothing
is a design preference. The rule that governs changes: **a number moves only
when a measurement moves it**, and the move is recorded in `RESULTS.md`.

## What the cell must do (and what it need not)

The computational primitive is not a phase, an oscillator, or anything
analog. It is **state-graph connectivity**: with enough local states, a
cluster of coupled nodes can rotate together through intermediate states
instead of breaking apart, which converts a volume barrier into a boundary
barrier (`MATHEMATICS.md` §4). Everything below follows from that and from
nothing else.

The cell therefore does **not** need: continuous dynamics, floating point,
phase detection, oscillator locking, or analog coupling. It needs a small
multi-state node, cheap local coupling, and a stochastic update.

## The frozen boundary

| element | width | evidence |
|---|---|---|
| node state `c ∈ [0,q)`, `q = 8` | **3 bits** | exp 48: `q* = 6–8` is the volume→boundary crossover; `q = 4` fails (1/25), `q = 8` reaches the plateau |
| interaction table `cos(2πj/q)` | **3–4 bits** signed | exp 53: cbits 3 → 60/200, cbits 4 → 75/200 against float 63/200; cbits 2 degrades (41/200) |
| `ΔE` accumulator | **8–9 bits** signed | exp 50/53: measured width `⌈log₂(2C(deg_max+|h|))⌉+1` at those cbits |
| acceptance | **16-bit threshold ROM**, indexed by (`ΔE`, 32 temperature plateaus), built at **plateau midpoints** | exp 52: plateau-start ROMs bias `E[P_float−P_ROM]` by −0.03 exactly in the critical band `ΔE/T ∈ [0.5,2)` |
| coupling `J` | ±1 (or small signed int) | as measured |
| update | single node, ±1 step, Metropolis-accept | exp 48: the clock Metropolis needs no continuous dynamics |
| readout | index-based, strict tie convention: down iff the angle is strictly inside `(π/2, 3π/2)` | exp 52: value-based readout gave float and integer cells different tie conventions and flattered float by six completions in 25 |

Table storage is **8 entries** at `q = 8`. There is no other memory per node
beyond the 3-bit state (plus double-buffering if the fabric updates
synchronously).

**Measured standing:** at these widths the fully-integer cell is at parity
with the float clock — 60–87 of 200 cascades against float's 63 (exp 53).
No architecture-level penalty for integer arithmetic exists at `cbits ≥ 3`.

## Instrumentation (in the cell from day one)

The diagnostics that made experiments 49–56 possible are cheap counters, and
the controller below needs them anyway:

- **flip/event counter** per node or per group;
- **local coherence** `C_τ = |Σ τ| / Σ|τ|` over a short sliding window —
  two accumulators and a ring buffer;
- **front-arrival timestamp** — the step at which a neighbouring group
  changed sign;
- **lock timestamp** — the step at which the pinning schedule crossed this
  group's rigid-mode threshold;
- **delivered directed impulse** `Z` (below) — one accumulator;
- optionally, **checkpoint state**: node states + schedule position + PRNG
  state. At 3 bits per node a million nodes is ~375 KB, so full snapshots
  are affordable and replay is exact.

## The controller: always-on local correction

Experiment 55 measured two ways to apply the causal correction and they are
not equal:

- **online local rewind** (detector fires → reopen *this* group's pinning for
  a window → rejoin the global schedule): 34/50 → **46/50**, at ~zero extra
  compute;
- **checkpoint rollback** with a future-derived correction: 34/50 → 37/50, at
  **+61%** compute, because in a cascade lateness compounds downstream faster
  than single-target rollbacks chase it.

So the cell carries its own detector-corrector, always on:

    if (upstream group flipped) and (this group has not) and
       (rotation time k/(b·W_b) elapsed):
           hold this group's pinning open for one window, then rejoin

Rollback stays in the design for non-local mistakes only, and its value is
that the replay is exact — state plus PRNG snapshot.

## The three dimensionless numbers a designer computes

| number | meaning | use |
|---|---|---|
| `cutwidth(G_C)` | binary difficulty | if small, use binary — simpler and faster |
| `X = W_int·λ₂(G_C)/W_b` | rigidity against boundary shear | must be large enough, or `Y` must compensate |
| `Y = T·b·W_b/k` | rotation time available | trades smoothly against `X` |
| `Z = ∫ τ_∥ dt / π` over causally valid windows | delivered directed impulse | the *runtime* diagnostic: it separates completed from stalled groups (0.401 vs 0.150) |

`X` and `Y` are design-time; `Z` is what the running cell measures about
itself, and it is the controller's trigger.

## Scope — what this spec is NOT yet backed by

Measured on the cascade landscape family at `q = 8`, 200 seeds, one
instance; the clock cell has not been measured on the geometric,
triangle-frustrated or irregular families, nor at other `q`. The detector
thresholds (300-step detection, 400-step window, 3 rescues per group) are
first values tried, not tuned. Fan-in beyond the tested degree, timing
closure, and any physical implementation are outside everything measured
here.
