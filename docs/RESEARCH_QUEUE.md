# Research queue

Open threads, recorded so the work survives the session that produced it. Each
item states what is to be measured and what would count as an answer, because
an item that cannot fail is not an experiment.

---

## Queue status (August 2026)

The register/relational chapter (experiments 40–52) resolved or superseded
part of this queue and added new items. Current standing:

**Closed by measurement**
- Item 1 (compiled CPU baseline) — closed negative, exp 39; see its section.
- Item 4 (body geometries) — measured through exp 38/39; superseded by the
  relational program, where geometry became the *cluster graph* and its two
  invariants (cutwidth, λ₂) rather than an instance decoration.

**Active, highest value first**
- **Q-A. Cluster-move binary baseline** (new, from 42b): Swendsen–Wang /
  Houdayer, plus a generic online cluster-discovery variant, against the
  relational solver on the barrier and irregular families. Score the three
  costs separately — cluster **discovery** + move **construction** + move
  **execution** — because in the relational dynamics the three are one
  process (exp 45). Decides the price of what phase dynamics gets natively.
  Falsified for the relational side if a generic cluster-move binary solver
  matches it at equal wall-clock.
- **Q-B. CLOSED by exp 45**: on interacting landscapes the (X, Y) law
  predicts as a tendency and a time-response signature (schedule lifts
  low-X clusters most; binary defects frozen), while strict per-cluster
  ordering blurs with neighbor state. Successor item — **Q-B′, the stall
  predictor**: Conjecture 5.4's ledger is four failed operationalizations
  (45b, 47, 49, 51) and one inversion (stalls are LATE drive); the fifth,
  conditioned on drive direction and front arrival, is the falsifiable
  next test.
- **Q-F. CLOSED by exp 53**: at 200 seeds the integer-cell gap was noise
  (integer 60–87/200 vs float 63/200 at cbits ≥ 3; only cbits = 2
  degrades). The level-2 cell spec stands at float parity.
- **Q-G. The prior-art residual** (PRIOR_ART.md risks 1–2):
  forward-citation enumeration of the two cutwidth papers and the Cummins
  thesis. Until done, novelty phrasing stays "not found".
- **Q-J. Version B, the parallel fabric** (from exp 57): the simulation leg
  is CLOSED by exp 58 — the schedule question is answered before any
  parallel RTL exists. Measured (400 seeds, RTL-anchored cell): the
  mechanism is schedule-robust; the chain-preserving chromatic fabric caps
  at `n/χ` (exactly 8× on the cascade, χ forced by the complete-8
  interiors); the synchronous double-buffered fabric loses only ×1.29 in
  sweeps (point estimate) and predicts `A_hw ≈ 49× [23, 107]` at 64 lanes;
  per-lane RNG streams are licensed; TTS is restart-dominated (optimum
  256–512 sweeps), so the fabric needs an on-chip restart harness.
  *(The RTL to-do list that stood here — "fused `(J, Δs)` LUT to remove the
  multiply" first — was **wrong**, and is superseded by the exp-60 paragraph
  below. It is deleted rather than left with a correction twenty lines
  later, because a reader working top-down would have built the wrong
  thing.)*
  Falsified for the prediction if the silicon fabric's TTS ratio to
  version A lands outside the recorded `A_hw` bands at equal `P_solve`.
  The measurement rules are frozen in `VERSION_B_PROTOCOL.md`: chromatic
  first (bit-exact equivalence against the C++ chromatic reference, then
  the clock ratio); the synchronous fabric is a solver variant measured
  only end-to-end against CPU-best pinned at measurement time; the
  restart/TTS harness lives on the chip.
  **The chromatic leg is CLOSED by exp 60**, and it confirmed the
  prediction: 8 lanes, bit-exact at ten checkpoints, 19.8× version A at
  equal `P_solve` against the recorded architectural band of 8.00×
  [3.4, 18.7] in slot units — the extra factor is the 4× clock the
  pipelined multiplier bought, which the slot-unit prediction explicitly
  excluded. It also *corrected* this item's stated first optimization: the
  edge multiply is not the bottleneck (the edge pipeline hides it entirely
  behind the RNG chain), the **PRNG** multiply is, at 87.5% of every class
  step. What remains: (i) per-lane generators and a wider edge fetch, which
  the cycle budget bounds at about 1.7× on this graph; (ii) the synchronous
  double-buffered fabric, the only route past `n/χ` and the design point
  exp 58 identified; (iii) **DONE by exp 61**: the on-chip
  restart/success-detect harness, which reproduced the reference run for run
  (21 solves of 400, per-run word `0x80480001`) and turned `A_hw` from a
  composition into a direct measurement; (iv) the per-cluster causal
  corrector.
  **The headline standing: `A_hw = 0.310`** — this part loses to one desktop
  core by 3.23×. Two numbers appear in the record and they are not the same
  measurement: exp 60's **0.306** composes the FPGA cycle count with the CPU's
  solve statistics via Prop 7.6, exp 61's **0.310** measures both sides
  directly on the same 400 trajectories. The direct one is the standing
  figure; their 1.2% agreement is a check on the composition, not a
  disagreement. And no amount of width fixes it, because χ = 8 is already
  saturated.
  **Bound on this part - RETRACTED by exp 65.** It said tying one core needs
  <= 10.05 cycles per class step and the edge fetch floors a class step at 10,
  so the part could never win. The first half stands; the second was wrong. It
  assumed every node fetches all ten slots (threshold acceptance decides at
  7.52 on average, measured) and that the fetch is one slot per cycle (true
  only while eleven M9K blocks were spent on the acceptance ROM, which exp 64
  freed - memory is now at 3%). With a five-slot-wide fetch and overlapped
  class steps the arithmetic gives ~7.5 cycles and `A_hw ~ 1.26`. **Parity is
  reachable on this part**; that is arithmetic, not yet a board measurement.
- **Q-L. The interaction ISA** (new, from the exp-58 discussion): candidate
  channels beyond phase — distance coupling, orientation/visibility,
  polarity, inertia — searched in software under the binding gate of
  `INTERACTION_ISA_GATE.md`: equal-bit null (`q' = q·2^b`), five-entry
  cost ledger, separable-kernel default, lifting before native
  higher-order primitives, programmable MODE-unit only after two
  independent survivors. Each channel is an experiment with a
  falsification stage; a channel that cannot beat plain resolution at
  equal bits is discarded regardless of what it improves in isolation.
- **Q-K. CLOSED by exp 59**: board bring-up complete — the engine runs on
  the EP4CE6E22C8N and its output is byte-exact against the reference. The
  pin map, the flash path and the three traps are in
  `hw/cyclone4/BOARD_NOTES.md`. (Recorded late: the commit that added exp 59
  to the other three layers claimed this closure in its message, but the
  script that would have written it here had already failed on an earlier
  edit. The claim was true of the work and false of the file until now.)
- **Q-M. Energy per solve** (new, from exp 60): the one axis on which a
  95 mW FPGA might beat a desktop core it loses to on time. Needs what exp
  60 did not have: a quiet host for RAPL (marginal power there varied
  1.57 W against 12.56 W across identical repetitions under the owner's
  background load) and a board-side meter rather than a PowerPlay
  vectorless estimate. Answered by joules per solve at equal `P_solve`, on
  both sides measured rather than estimated; falsified for the FPGA if it
  loses on energy as well as on time.
- **Q-H. Derive Z's threshold** (from 56): Z separates flipped from stalled
  groups 0.401 vs 0.150 and predicts at 0.891 held out, but its constant is
  fitted. The right object is NOT full-rotation work but **separatrix-crossing
  work**: on the reduced rigid-cluster angle φ with effective potential
  U_eff(φ,t) = U_lock(φ, K_s(t)) + U_boundary(φ,t), find the directed work
  needed to push φ past the unstable separator, after which internal
  relaxation carries it into the target basin — which is why the measured
  Z ≈ 0.4 is entirely reasonable. Falsified if no closed form reproduces the
  fitted threshold across k and W_b.
- **Q-I. Validate the frozen cell spec off its home family** (from
  `CELL_SPEC.md` scope): run the clock cell on the geometric,
  triangle-frustrated and irregular families at q = 8, and at other q. The
  spec's numbers are measured on the cascade family only.
- **Q-C. GPU port of the relational dynamics** (new): the Jacobi phase update
  is embarrassingly parallel; the 42-referee noted its vectorizability is
  part of the claim. Measure against GPU annealing at matched wall-clock.
- Item 5 (second real domain, CELAR/FAP) and the real-data ports of exps
  31/32 — still the only route to confirming any real-data CPU story.
- **Q-D. B2 vector search** (from ADVANTAGE_MAP): recall-at-cost against
  binary/ternary LSH on public benchmarks in the reduced-dimension regime
  where the fused kernel holds 2.9–5.8×.
- **Q-E. B5 group-restricted orientations**: arithmetic as gather; one
  accuracy-versus-time trade decides it.

**Unchanged below**: items 2 (symmetry), 3 (permutation factors on GPU),
6 (exact bounds), 7 (marginal polytope), 8 (trajectory geometry) remain
open as written.

Ordered by what most changes the project's standing, not by how interesting it
is. Items 1–3 concern claims already made; items 4–6 are new directions.

---

## 1. Compiled CPU annealing baseline — CLOSED, and the answer was negative

**Answered by experiment 39** (`cpp/nspc_fair_bench.cpp`). The CPU verdicts do
not hold. Compiled at matched wall-clock, annealing is level or ahead of
projection on every synthetic geometry family; measured as time-to-solution it
solves 12/12 instances everywhere against projection's 5–10/12, at two to three
orders of magnitude better PAR10 and 17× less memory. Experiments 22, 23, 26,
30 and 38 are retracted on their CPU-versus-annealing claims.

**What replaces it — port the real-data families to the compiled harness.** The
protein-design win (experiment 32) and the PDB packing tie (experiment 31) are
the only CPU results not yet re-tested, because their generators are Python-only.
They are neither confirmed nor retracted, and this is now the highest-value open
item in the repository: it is the one place a CPU win might survive.

**Answer.** Either the real-data win reproduces in the compiled time-to-solution
harness — in which case the honest claim becomes "no advantage on synthetic
instances, advantage on real heterogeneous ones", which is what experiment 30's
heterogeneity discriminator already predicted — or it does not, and the CPU story
closes entirely and the project's case rests on the GPU and on structure.

---

## 2. Symmetry: measure it, then exploit or break it

**Why.** Symmetry cuts both ways here and the two directions land on opposite
instance families. Where the energy is invariant under permuting states — Potts
and colouring, where any relabelling of colours gives an equivalent solution —
the solution space carries `q!` redundant copies (2×10¹³ at q=16), and symmetry
breaking removes them. But a symmetric landscape also has a symmetric fixed
point where every belief is equal, which is exactly where soft relaxation
stalls; the generators already add a small random field to avoid it. Real
packing and design instances have almost no symmetry, because every rotamer and
amino acid is geometrically distinct — which is the heterogeneity experiment 30
identified as the discriminator.

So symmetry is present precisely on the families this method *loses* on, and
absent where it wins.

**Measure.** Automorphism group size and orbit counts for the instance families
in use; then a symmetry-broken Potts variant against the same baselines.

**Answer.** Either symmetry breaking rescues the Potts/MaxCut family (where we
currently tie or lose), or it does not and the loss there is not a symmetry
artifact.

---

## 3. Permutation factors on the GPU

**Why.** The CUDA kernel is at 96% of DRAM throughput with zero divergence and
95% occupancy, so instruction-level work is exhausted; the only remaining lever
is moving less data. Permutation factors store `q` integers instead of `q²`
floats — 59× smaller at the dodecahedron's q=60 (experiment 27). The fused
kernel also lost to the scatter kernel *because* dense tables dominate traffic;
with permutation factors that trade should reverse.

**Measure.** Port `permutation_solver` to CUDA, compare against the dense
kernel, and re-run the fused-versus-scatter comparison in that representation.

**Answer.** A recorded prediction to confirm or refute: permutation factors
should make fusion win.

---

## 4. Body geometries: spiral, cone, helix

**Why.** Everything measured so far uses one topology family — a chain plus
random long-range contacts. But the project's original thesis is that the
*body* and its arrangement determine what projections are available, and
experiment 27 already showed that a body's structure (the dodecahedron's
rotation group) changes both representation cost and solver behaviour. The
arrangement of bodies in space is the same question one level up.

**Build and measure.**

- **Spiral / helix** — bodies on a helical path, so each body has near
  neighbours along the strand and periodic contacts across turns. This is a
  bounded-width structure: its separator should stay small (see experiment 37),
  which predicts that exact methods remain feasible where the packing graphs
  are hopeless.
- **DNA-like double strand** — two coupled helices with rung couplings between
  them. Adds a second interaction scale and a natural pairing constraint;
  the interesting question is whether the two-strand coupling creates
  frustration that a single strand does not.
- **Cone / stacked rings** — rings of decreasing size, so degree varies
  systematically along the axis. This is the cleanest way to vary local density
  *within one instance* rather than across instances, which none of the current
  generators do.

For each: separator and treewidth (experiment 37's method), heterogeneity and
frustration descriptors, and the anytime comparison against the baselines.

**Answer.** Whether topology alone moves the verdict at fixed q, fixed density
and fixed table statistics. If it does, arrangement is a design variable and not
just a source of instances; if it does not, the discriminator remains
heterogeneity plus frustration and geometry is neutral.

---

## 5. A second real domain

**Why.** One real-data win (protein design) on one family. The risk is that it
is protein-specific.

**Measure.** Frequency assignment (CELAR/FAP) — real, public, with genuinely
heterogeneous per-pair interference tables and known best values. Same harness,
same three verdicts.

**Answer.** Either the win generalizes across unrelated real domains, or it is
domain-specific and should be described that way.

---

## 6. Exact bounds beyond singles DEE

**Why.** Experiment 33's absolute optimality claims were retracted; with sound
dead-end elimination only the 17-position structure could be proved, and the
residual space is 10²⁵–10⁴⁵. Without bounds, every comparison stays relative.

**Measure.** Pairs elimination, split-DEE, or an ILP/MPLP dual bound, to get a
lower bound rather than a proof.

**Answer.** A number for how far every method sits from optimal on real
instances — which is what turns relative wins into absolute ones.

---

## Housekeeping carried forward

- Restructure `cpp/nspc_projection_cuda.cu` into header-only `.cuh` plus a thin
  driver, matching the UltrafastSecp256k1 layout (`include/`, `src/`, `bench/`).
- `sdk/nspc-cpu` and `sdk/nspc-cuda` are still README-only; the kernels live in
  `cpp/` and should move once the header split happens.

---

## 7. One geometry, many shapes — and the prediction it makes

**The observation.** Every domain touched in this repository — packing, design,
colouring, MaxCut, Potts, spin glass, sense disambiguation — lowers to the same
object: a factor graph over q-state variables with an energy. That is literally
the IR. But there is a sharper statement available, and it is an exact
identity rather than an analogy:

> every one of these problems is the minimization of a linear functional over
> the **marginal polytope**, and its solution is a vertex of that polytope.

**What this reframes.** The methods compared throughout this repository are not
different algorithms for different problems. They are different *approximations
of the same polytope*:

| method | works in | consequence |
|---|---|---|
| projection (ours) | **inner** approximation — product distributions | always feasible, non-convex; cannot diverge, can stall |
| loopy BP | **outer** approximation — local consistency polytope | can be inconsistent → oscillation |
| SA / ICM | walks the vertices | local moves, blocked by barriers |

This is not decoration: it retro-explains the measurements. BP's oscillation on
frustrated cycles (experiments 03, 22–23) and its outright collapse on real
MaxCut (experiment 29) are what an outer relaxation does when it leaves the
region where a consistent solution exists. Our method never oscillates because
an inner approximation cannot leave it — and stalls instead, which is the
failure mode we actually observe.

**The prediction, which is what makes this an item and not a remark.** If the
advantage comes from working inside rather than outside, it should appear
exactly where the outer approximation fails. That is measurable: compute BP's
local-consistency violation on each instance and test whether it predicts the
projection-minus-BP margin.

**Answer.** Either the violation predicts the margin — in which case this is
the law experiment 34 failed to find, with the right variable, and it would also
say *why* rather than only *when* — or it does not, and the unifying picture
stays a description rather than a predictor.

Note this is a sharper hypothesis than experiment 34's: that one used static
descriptors of the tables (heterogeneity, frustration) and found no signal
(7/23 sign, correlation −0.273). This one uses a property of the *relaxation*,
which is closer to the mechanism.

---

## 8. Each problem is a different body, and solving is a path inside it

**Sharper than item 7.** Item 7 said "one geometry, many shapes"; that
understates it. The marginal polytope `M(G)` is a *specific body* for a
specific problem: its vertices are the `q^N` assignments and its facets,
dimension and vertex structure are determined by the graph. A different problem
is a different body, not a different region of one body.

And solving is motion inside it. The belief vector at each round is a point in
that polytope; a run is a **curve** from near the barycenter to a vertex. The
three method families draw three different kinds of curve in the same body:

- **projection** — a smooth interior path, annealed from the barycenter toward
  a vertex, confined to the product manifold;
- **loopy BP** — a path in the outer relaxation, which can leave the true
  polytope entirely; leaving it *is* the oscillation measured in experiments
  03, 22–23 and 29;
- **SA / ICM** — a walk on the vertices and edges of the body itself.

Everything measured in this repository turns out to be a property of that body:
separator and treewidth describe how thin its structure is (bounded treewidth
means polynomially many facets, hence exact solvability — experiment 37);
frustration describes how far the optimal vertex sits from the barycenter;
heterogeneity describes whether the facets resemble each other.

**What has never been recorded: the trajectory itself.** If a run is a curve,
the curve is data. Measurable, with the solvers already built:

- path length in belief space, and how it scales with instance difficulty;
- curvature or directness — whether the path goes straight to its vertex or
  detours;
- whether independent restarts converge into the same region (basin structure)
  or spread out;
- where along the path the final assignment is effectively decided.

**The prediction worth testing.** Experiment 34 looked for a law in *static*
descriptors of the model and found nothing (7/23 sign, correlation −0.273). The
trajectory is a property of the *dynamics*, one step closer to the mechanism.
If trajectory geometry predicts the projection-minus-baseline margin where
static descriptors did not, that is the law — and unlike a fitted correlation it
would carry an explanation, because the same curve is what the method actually
does.

**Answer.** Either some trajectory statistic predicts the margin out of sample,
or it does not and the honest conclusion is that outcome is not predictable from
the run either — which would itself be worth knowing, because it would mean the
advantage is decided by the landscape and not by anything observable in the
solve.
