# Findings — the canonical current state

`RESULTS.md` is the chronological log: every experiment, every reversal, every
retraction left in place. This file is the other view — **what currently
stands**, what was withdrawn, and what is open. When the two disagree, the log
wins and this file is out of date; update it.

Status labels: **established** (measured, self-checked, survives its referee
pass), **retracted** (published then withdrawn, see log for where), **open**
(named but not measured).

---

## Established

### 1. The measurement discipline
`MEASUREMENT_STANDARD.md` — eight binding rules born from three real
unequal-budget failures. The question is always time-to-solution at stated
quality with stated resources; fixed-work grids cannot report failure. Every
harness ships a `--self-check`; results without it are not results. The
standard is not decoration: its checks caught two inverted-sign bugs, one
integrator instability, and one wrong-reference bug before anything was
published, and its referee passes reversed one experiment's design before it
ran.

### 2. The projection register (`cpp/nspc_projection_register.cpp`)
The project's primitive, implemented as stated: a body whose value is not
stored but produced by the direction it is read from.

- **The reading is relational** — rotating body and observer together changes
  nothing (measured over 512 directions × 16 rotations).
- **The ternary band is physics, not a parameter**: a coin reads its rim when
  `tan θ > πr/4h`; measured rim share matches `1/√(1+(πr/4h)²)` at four aspect
  ratios to 0.01.
- **One body is one qubit, exactly**: Born rule to 3×10⁻¹⁶, gates as
  rotations, `HH|0⟩ = |0⟩` at P = 1.000000 (real interference). This is a
  theorem (single qubits admit local hidden-variable models), stated as such.
- **The ceiling is CHSH 2, measured**: settings search converges
  1.73 → 1.99 toward 2 and never passes it. No entanglement; the correlation
  between bodies is shared geometry, and no-signalling holds.
- **Capacity**: `k` reading directions produce `capacity(1)^k` distinct words
  (measured 477 ≈ 22² at N=2) at constant storage — but those words carry only
  polynomially much extractable information (`O(D²)` cells per body). Stated
  as: exponentially many distinct readings, polynomially much information.

### 3. The fused projection kernel (`cpp/nspc_projection_kernel.cu`, exp 40)
`ternary(Q·Aᵀ)` against cuBLAS-plus-quantize on an RTX 5060 Ti: **10.2× at
D=3**, decaying as 1/D to parity past D≈384, zero disagreements through D=256.
183–211 billion readings/s, linear in body count. **Past 4M bodies the
baseline cannot run at all** (its score matrix exceeds the card); the fused
kernel never materializes it. Advantage region: low-dimensional,
many-query, symbol-output workloads — 3D geometry, beamforming, hashing after
dimension reduction, correlated sampling.

### 4. CPU solver verdicts (exp 39, the compiled fair harness)
On sparse local Ising/MRF families, compiled and budget-matched:
simulated annealing solves 84/84, projection relaxation 54/84 at worse PAR10
and 17× the memory. Projection > ICM and BP survives everywhere. The
factor-graph solver line is closed on CPU; what survives of it is the
structural work (treewidth/separator results, exp 27/37/38).

### 5. Weight and gravity (`cpp/nspc_weighted_dynamics.cpp`, exp 41)
- **Uniform mass buys nothing** — equivalence principle, verified to 2×10⁻¹⁷.
- **Displaced weight is a programmable Born rule**: P(face) ∝ area × e^(−E/kT),
  Langevin matching closed-form quadrature at all temperatures.
- **Displaced weight is why orientational coupling exists**: the first
  non-separable term is dipole-dipole at δ²/s³, carried by the weights.
- **Hardware audit** (referee-confirmed): desk-scale coin–coin gravity beats
  kT by 10⁵ but oscillates on a 54-hour period; Earth-field bias runs at Hz;
  magnets give the same 1/s³ algebra ten orders stronger. Gravity is the
  model; magnets are the implementation.

### 6. The relational computation law (exps 42–48)
`RELATIONAL_COMPUTATION.md` — the consolidated statement. In brief:

- On locally-navigable landscapes, simulating relations is pure overhead:
  binary annealing wins 24–102× (42, tuned and refereed).
- On landscapes requiring collective moves, the relational representation is
  the only one of the two that works: **0/75 vs 75/75** (42b).
- The mechanism is measured (43): binary pays a volume barrier
  (`~W_int·k²/2`, confirmed 30 vs 32 at k=8), relational pays a boundary
  barrier (0.25–3 across all k and W_int) because the rigid rotation is the
  Laplacian zero mode and the trap is a ridge of the continuous landscape.
- Two invariants govern it (44): **cutwidth** for binary, **spectral
  stiffness W·λ₂** for relational; success collapses onto two dimensionless
  axes X = W_int·λ₂/W_b, Y = T·b·W_b/k across five topologies including the
  dumbbell stress test. Softness is a time multiplier, not a wall.
- **Collective coordinates are discovered, not designed**: on irregular
  hierarchical instances the dynamics rigidifies exactly the planted clusters
  (R ≈ 0.95 vs 0.30 null) knowing only the couplings.
- Momentum is not the mechanism (inertia null, twice). Precision is not
  either: 4-bit phase state — sixteen levels — preserves escape, cascades
  and discovery (exp 46), and the minimal alphabet is q* = 6–8: a pure
  3-bit clock Metropolis with an eight-entry cosine table carries the
  collective-move topology with no continuous dynamics at all (exp 48).

### 7. The full landscape and the cascade (exp 45, `cpp/nspc_multicluster.cpp`)
On a ten-cluster heterogeneous ring the static (X, Y) law survives blurred:
the time-response signature holds (schedule lifts low-X clusters most, rings
0.52 → 0.96), binary's per-cluster failures are frozen at 0.44–0.52
regardless of schedule, and identical-X clusters differ by up to 0.28 with
neighbor state. The cascade instance — eight stiff clusters, only the first
field-anchored, every cluster a verified single-flip local minimum — is
completed by the relational dynamics 16/25 against binary's 0/25, with flip
times forming a temporally ordered front: discovery, construction and
execution of each collective move are one dynamics.

### 8. The minimal alphabet and its mechanism (exps 46, 48)
The mechanism is not a precision phenomenon: 4-bit phase state leaves
cascade completion, landscape resolution and coherence flat (exp 46). It is
a state-connectivity phenomenon with a measured threshold: both dynamics
transition at q* = 6–8 local states, the clock barrier follows
B(2)(1 − cos 2π/q)/2 and floors at the boundary barrier ≈ 5.5, and the
functional threshold coincides with the predicted volume→boundary crossover
q* ≈ 7.5 (Prop 6.5, fixed before measurement). The pure q-state clock
Metropolis — a 3-bit integer node with ±1 proposals — is the digital
primitive, and it out-completes the snapped continuous dynamics.

### 9. The integer cell, corrected by its own bisection (exps 50, 52)
The fully-integer cell (3-bit state, ≥4-bit cosine table, 9-bit accumulator,
acceptance as a 16-bit ROM) carries the mechanism. The bisection protocol
found two harness biases: the ROM ran systematically hot (plateau-start
temperatures; bias −0.03 exactly in the critical ΔE/T band; fixed with
midpoint ROMs) and a readout tie convention that flattered the FLOAT cell —
under a unified strict convention the float reference drops 19/25 → 13/25.
Corrected comparison: float 13/25, integer ~8/25 (cbits 3–12); the residual
~2σ gap is open.

### 10. The causal corrector (exp 55)
The stall mechanism is confirmed by intervention: an always-on local
detector-corrector (upstream flipped ∧ no motion ∧ rotation time elapsed →
reopen that cluster's Ks) lifts cascade completion 34/50 → 46/50 at ~zero
extra cost, while checkpoint rollback with future-derived correction —
exact state+PRNG replay — converts only 3 stalls at +61% compute, because
lateness compounds downstream. The correction belongs inside the cell,
always on: the level-2 hardware's per-cell controller, measured before it
is built.

### 11. The frozen cell specification (`docs/CELL_SPEC.md`)
Everything above converges on a hardware boundary with a measurement behind
every number: 3-bit node state (q = 8, the measured crossover), 3–4-bit
interaction table, 8–9-bit ΔE accumulator, a midpoint-built 16-bit
acceptance ROM, ±1 local update, strict index-based readout, and an
always-on local detector-corrector. At those widths the integer cell is at
float parity. The designer's numbers are cutwidth (binary difficulty), X and
Y (design-time feasibility), and Z (the runtime self-diagnostic and the
corrector's trigger).

### 12. The primitive in RTL (exp 57, `hw/cyclone4/`)
The frozen cell written as Verilog reproduces the C++ integer reference
bit-for-bit: 0 mismatches of 64 nodes at both the 1024-sweep and 8192-sweep
checkpoints, over ~525,000 stochastic decisions on a shared RNG stream. The
mechanism is not a software artifact. A registered-RNG timing bug that
produced plausible-but-wrong dynamics was caught only by the bit-for-bit
comparison. Board bring-up is blocked on a JTAG programmer and Quartus, not
on the design.

### 13. The parallel fabric, simulated before built (exp 58)
Version B's question — does parallel update change the algorithm? — was
answered in simulation on the RTL-anchored integer cell. The mechanism is
schedule-robust: chromatic (provably the same Metropolis family,
Prop 6.9) and fully-synchronous (a different dynamics) update both carry
the cascade within binomial noise of the sequential reference across a
2048× range of schedule lengths, at 400 seeds. The chain-preserving fabric
is capped by the graph, not the silicon, at `n/χ` — exactly 8× on the
cascade family (χ = 8, forced by the complete-8 cluster interiors); only
the synchronous fabric passes it, paying ×1.29 in sweeps (point estimate)
for an 8× lane advantage: predicted architectural speedup **49.5×
[22.9, 106.7] at 64 lanes**. TTS is restart-dominated (optimum at 256–512
sweeps, per-run solve 5–10%), so version B's harness is a restart engine
first. Per-lane RNG streams are licensed: partitioning is
measurement-invisible.

### 14. Byte-exact on silicon (exp 59, `hw/cyclone4/`)
The engine runs on an EP4CE6E22C8N and its output matches the C++ reference
byte for byte — 64 node states, sweep 8191, three reproductions, 37 identical
frames. Reaching it required fixing two divergences no simulation can show:
synchronous M9K read latency, and a 10.7 ns setup violation on the PRNG
multiply at the oscillator rate. The mechanism is therefore not an artifact of
floating point, language, simulator memory semantics or ideal timing. No
performance claim: version A is a correctness vehicle.

### 15. The parallel fabric, built and measured (exp 60, `hw/cyclone4/cs_fabric.v`)
Eight lanes on the chromatic schedule, bit-exact against the C++ reference at
ten checkpoints, running on the board at the full 50 MHz. It is 19.8× faster
than version A on the same part at equal success probability, and still
**3.27× slower than one desktop core** (`A_hw = 0.306`). The deficit is
located, not guessed: 87.5% of each class step serializes through the single
shared 64×64 multiplier, because the part has 30 nine-bit multiplier elements
and one pipelined unit needs 20. Width cannot help — the cascade's chromatic
number is 8 and the fabric already has 8 lanes. Bit-exactness also removes the
solve-statistics band from the ratio entirely (Prop 7.6). No energy claim: the
CPU meter was invalid under host contention.

### 16. The board became a solver (exp 61, `cs_harness_top.v`)
A restart controller, a splitmix64 re-seeder and the exp-45 success criterion in
gates, all on chip, for 417 extra logic elements. Over 400 independent 256-sweep
trajectories it reported 21 solves **and the same 21 runs** as the reference
(`solve_vec = 0x80480001`) — a per-run pattern match, not a statistical one —
and its cycle counter read exactly the simulated 26,614,053 over the whole
measurement. Measured end to end on identical work: 532.28 ms on the board
against 164.74 ms on one CPU core, `A_hw = 0.310`, within 1.2% of the composed
estimate. The board solves; it is still 3.2× slower than a desktop core.

### 17. Randomness, ablated (exp 62)
A 32-bit LFSR matches xorshift64* on time-to-solution, so the 64x64 multiply —
20 of the part's 30 multiplier elements and 87.5% of every class step — is dead
weight. But the acceptance randomness is not: a constant threshold at r >= 0.5
solves 0 of 400 at every schedule length, and only recovers when the cutoff
becomes permissive (r = 0.0078 matches the reference). The constant-threshold
family is Dueck and Scheuer's Threshold Accepting (1990), not ours.

### 18. The cascade separation, correctly funded (exp 63)
An audit of our own record found the most-cited separation was funded at equal
PASSES, and a relational pass costs 11.87× a binary pass — so the relational
side had 11.9× the wall clock, for the fourth time in this repository, in the
direction that flatters us. Re-run at equal measured wall clock over 16
instances instead of one: relational 64.1% [60.7, 67.4], binary 1.75%
[1.05, 2.92]. The verdict survives and its interval narrowed fourfold. Still
unfixed: the binary side is single-spin-flip on one schedule (Q-A).

### 19. The lean fabric (exp 64, `hw/cyclone4/cs_fabric_lean.v`)
Exp 62's ablation, built. Per-lane LFSRs, a threshold cutoff instead of the
acceptance ROM, multiply-free seeding: bit-exact at 8 checkpoints, and on the
board 1.80x fewer cycles for the identical 400-restart measurement with the
same 14 solves on the same runs. `A_hw` 0.310 -> 0.526 — still 1.90x slower
than one core, exactly as the pre-registered floor predicted. What it really
bought is resources: memory 36% -> 3%, the 64x64 multiplier gone, restarts 10x
cheaper.

### 20. The early projection-code results (experiments 01–09)
The simplex `[13,3,9]₃` body, the binary cube `(26,8,8)` code, the six-face
die orientation code, and the synchronous-relaxation results stand as stated
in the log and the README.

---

## Retracted — and where the retraction lives

| claim | where retracted |
|---|---|
| CPU projection beats annealing on synthetic families (exps 22, 23, 26, 30, 38) | exp 39 entry |
| exp 33's absolute optimality claims (DEE bugs) | exp 33/35 entries |
| GPU "annealing wins" (a 4× restart handicap I introduced) | GPU entries |
| "The state space is polynomial, full stop" — incomplete | capacity-law section, QUANTUM_CORRESPONDENCE |
| "N^{2N} words ≈ quantum-scale state" — misleading as a state comparison | correction section, QUANTUM_CORRESPONDENCE |
| Exponential-capacity-per-body (3^D) — never true; O(D²) cells | exp 41 referee correction |
| "mass as inertia" in first-order dynamics — it is mobility | exp 42/42b entries |
| exp 48/50's float-clock reference 19/25 — six completions were a lenient readout tie convention; corrected to 13/25 | exp 52 entry |

## Open

1. **Cluster-move binary baseline** (Swendsen–Wang / Houdayer, plus generic
   online cluster discovery) against the relational solver on the barrier and
   irregular families — the comparison that prices what the phase dynamics
   gets natively. Named in 42b; the single most important open fairness item.
2. **The stall predictor** (Conjecture 5.4): five operationalizations
   tested; the fifth — the causal window (upstream flipped ∧ coherent ∧
   directed, before t_lock) — is the first above the base rate (0.857 vs
   0.806, exp 54); the sixth — Z, the delivered directed impulse — is the
   best separator measured (0.401 vs 0.150) and reaches 0.891 held out
   (exp 56). What remains open is narrow: **deriving** Z's threshold
   instead of calibrating it.
3. **Real-data ports**: protein design (exp 32 win) and PDB packing (exp 31
   tie) remain Python-only — neither confirmed nor retracted.
4. **B2 vector search** against LSH incumbents on public benchmarks, in the
   reduced-dimension regime where the kernel holds 2.9–5.8×.
5. **B5 group-restricted orientations** — arithmetic as lookup; one
   accuracy-versus-time trade decides it.
6. **GPU port of the relational dynamics** (the 42-referee's SIMD note:
   the Jacobi loop's vectorizability is part of the relational claim).
7. Research-queue items 2 and 5–8 (symmetry, CELAR/FAP, exact bounds,
   marginal-polytope prediction, trajectory geometry).
8. ~~The integer-vs-float residual~~ **CLOSED by exp 53**: at 200 seeds
   the gap was noise — integer 60–87/200 vs float 63/200 at cbits ≥ 3.
   The level-2 cell spec (3-bit state, 3–4-bit table, 8–9-bit accumulator,
   midpoint ROM) stands at float parity.
9. **The prior-art residual** (PRIOR_ART.md risks 1–2): forward-citation
   enumeration of Anglès d'Auriac 1997 / Montanari–Semerjian 2006, and the
   unread Cummins thesis — until done, the dual-law novelty phrasing stays
   "not found", never "new".

## Where things live

| document | role |
|---|---|
| `RESULTS.md` | chronological log, retractions in place |
| `FINDINGS.md` | this file — current state |
| `MEASUREMENT_STANDARD.md` | the eight rules and the pre-run checklist |
| `VERSION_B_PROTOCOL.md` | the frozen fabric-measurement rules: chromatic first, equivalence before timing, on-chip harness |
| `INTERACTION_ISA_GATE.md` | the binding gate for new interaction channels: equal-bit null, cost ledger, lifting rule |
| `RELATIONAL_COMPUTATION.md` | the exp 42–44 law, consolidated |
| `QUANTUM_CORRESPONDENCE.md` | the quantum dictionary, exact/partial/absent, with corrections |
| `ADVANTAGE_MAP.md` | advantages, bridges, and their statuses |
| `RESEARCH_QUEUE.md` | open threads with falsification criteria |
| `MATHEMATICS.md` | the formal layer: numbered propositions, measured facts, conjectures; owns the notation table |
| `DOCUMENTATION_STANDARD.md` | the four-layer rule and the three statement classes |
| `PRIOR_ART.md` | the adversarial novelty sweep: what is known, the narrow candidate, residual risks |
| `cpp/` | all compiled experiments; every binary has `--self-check`. Map: exp 39 `nspc_fair_bench`; 40 `nspc_projection_kernel.cu`; 41 `nspc_weighted_dynamics`; 42/42b `nspc_relational_bench`; 43/44 `nspc_barrier_mechanism` (`--scan/--discover/--phase/--cutwidth`); 45–52 `nspc_multicluster` (`--predict/--cascade/--stall/--bits/--qscan/--datapath/--timing/--bisect`); 58 `nspc_parallel_fabric` (`--self-check/--ceiling/--schedulers`) |
