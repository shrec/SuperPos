# Results and Interpretation

## Three-state latch

The 16-element cascade converged to its planted ternary pattern, preserved it after coupling removal, and returned every element to zero under a reset landscape. Noise values in this experiment are normalized simulation units.

## Parallel tree

A 511-element binary tree reached the complete planted state in 8 synchronous rounds. At 8,191 elements, ideal dependency depth is 12 rounds versus 8,190 for a chain. The ratio is architectural and assumes bounded per-round physical settling time.

## Recurrent coloring

Across planted 3-colorable graphs:

- soft projection, 100% active: 63.3% complete success at 96 nodes;
- hard ternary, 100% active: 0% due to synchronous oscillation;
- hard ternary, 75% active: 78.3%, but with lower occupancy and slower successful convergence.

The basic three-vector geometry is an affine re-encoding of the 3-state Potts model. The observed difference comes from continuous channel occupancy, damping, and update dynamics—not from three fixed vectors alone.

## Rich body code

For `[13,3,9]_3`, every pair of body configurations differs in exactly 9 projections. At 20% independent channel error, the recorded nearest-codeword body recovery was about 95.5%, versus 51.2% for reading three raw trits without redundancy.

A 64-body representation exposes 832 port values from 192 internal trits. Treating all ports as independent scalars requires 640 additional independent consistency relations to recover the same valid-state manifold.

## Affine recurrent network

The network used:

- 128 bodies;
- 27 states per body;
- average graph degree 2.2;
- one anchor;
- all bodies active every round;
- cyclic affine GF(3) relations.

At 60% symbol error, the recorded median rounds to 95% correct bodies were:

- 13 projection code: 11.5 rounds;
- 3 raw trits: 28 rounds.

Both eventually recovered in the tested probabilistic model because cyclic paths repeatedly reinforce weak information. The projection code improved information quality per path and therefore settling latency.

## What is proved at model level

- correlated projection fan-out can be expressed rigorously;
- full spatial occupancy can reduce dependency depth;
- continuous recurrent dynamics can suppress hard synchronous oscillation;
- rich body projections can form an error-correcting code;
- body geometry can replace explicit consistency constraints in the representation;
- cyclic recurrent coupling can combine noisy paths into consensus.

## What remains unproved

- a fabricable body with 13 sufficiently independent ports;
- constant-time fan-out as port count grows;
- favorable energy after sensor, routing and reset overhead;
- robustness under realistic correlated noise and fabrication mismatch;
- superiority against optimized digital, analog, Ising, reservoir, or coding hardware;
- any quantum computational advantage.


## Sparse observability and readout

For connected affine networks with known bijective, cycle-consistent edge
maps, one measured anchor state reconstructed every body exactly in all tested
64–512 body graphs.

At 128 bodies:

- physical projection ports exposed by the bodies: 1,664;
- independent basis channels if every body is digitized: 384;
- channels required for exact one-anchor reconstruction: 3;
- reduction versus digitizing all projection ports: 554.7×.

This corrects an important architectural overestimate: the 13 ports are
coupling surfaces, not mandatory ADC channels.

Coherent valid-state faults remain invisible to local body decoding, but they
violate relations to healthy neighbours. In a 128-body degree-4 graph with
four faulty bodies, monitoring 10% of edges detected at least one fault in
81.7% of 300 trials; at degree 6 the corresponding result was 93.0%.

The exact reconstruction result only applies when the relative maps are known,
bijective and satisfied. General constraint/optimization networks may require
selected output readout because one anchor does not necessarily identify the
chosen global solution.


## Correlated body faults and topology

The `[13,3,9]_3` projection code corrects independent port corruption but
cannot locally detect a coherent whole-body shift, because that shift produces
another valid codeword. Cyclic affine constraints provide the missing
network-level redundancy.

At 128 bodies with 60% independent symbol error and 40% per-round coherent
body-error probability:

- average degree 2.2: projection steady-state accuracy 70.8%;
- average degree 4: projection steady-state accuracy 94.8%;
- average degree 6: projection steady-state accuracy 98.9%;
- degree-6 raw three-trit baseline: 79.8%.

Across 72 successful zero-coherent-noise samples, rounds to 95% accuracy had
Pearson correlation 0.922 with graph diameter and 0.926 with inverse spectral
gap, but only 0.239 with `log2(nodes)`. In this model, topology quality is a
stronger latency predictor than body count alone.

## Binary cube body

A three-axis binary cube was expanded into 6 face literals, 12 pairwise edge
minterms and 8 complete corner minterms. The resulting nonlinear binary code
has parameters `(26, 8, 8)`: 26 ports, eight complete states and minimum
Hamming distance 8. It guarantees correction of three arbitrary flipped ports.

Exact structural results:

- every state activates 3 faces, 3 edges and 1 corner;
- underlying bit Hamming distances 1, 2 and 3 map to feature distances 8, 12
  and 14;
- the eight corner ports realize all 256 three-input Boolean functions by
  subset selection and OR;
- exactly eight minimal three-sensor readout sets exist, each choosing one face
  from every opposite pair;
- removing an entire nine-port face region still leaves all eight states
  distinguishable with residual minimum distance 4;
- the 24 proper cube rotations provide spatial routing/permutation states.

At 20% independent port error, complete body recovery was 89.84% for the full
cube feature code, versus 51.55% for raw three-bit readout. A purpose-built
26-channel repetition code reached 92.73%, showing that the cube code is not an
optimal pure storage code. Its value is multifunctionality: the same ports also
embody literals, pair minterms, complete minterms, routing and physical coupling.

In the 128-body average-degree-2.2 recurrent network at 45% port error, the
full cube feature model reached 100% steady-state accuracy in all 10 recorded
trials and a median 56.5 rounds to 95%. The raw three-bit model had 46.2%
steady-state accuracy and never reached 95% within 80 rounds.


## Six-face die body

A standard labelled die exposes six face values simultaneously while its full
spatial configuration lies in the 24-element proper cube-rotation group. The
24 six-direction readout vectors have minimum Hamming distance 4, so the full
six-face readout guarantees correction of one arbitrary face-label error. Two
adjacent directional sensors uniquely determine the complete orientation; one
directional sensor leaves four rotations unresolved. In connected networks
with known bijective relative rotations, a two-sensor anchor reconstructs all
die orientations exactly, while extra graph cycles act as consistency checks.
The orientation algebra is non-commutative, making ordered rotations a richer
routing primitive than a scalar six-state variable.

## Multi-domain specialized solvers

See `results/reports/multidomain_solver_report.md`. One local projection/factor
runtime was specialized for graph coloring, MaxCut, assignment, Latin squares,
molecular valence and associative pattern completion. All recorded trials in
the final suite met their task-specific success criteria.

## Native backend

See `results/reports/native_backend_benchmark.md`. The C++17 pairwise backend
measured 87.9× to 221.6× faster than the vectorized Python harness on the
current machine. These are environment-specific measurements, not universal
hardware claims.

## Separated CHSH audit

Experiment 19 turns the qubit-boundary question into a separated CHSH audit. The strictly local rows - shared hidden phase, shared randomness, zero-trit communication, and mode-correlated classical fields - are local hidden-variable carriers. Their maximal CHSH value is $2$ within numerical tolerance.

The joint-mode amplitude state reproduces $2\sqrt{2} \approx 2.828427124746$, matching the entanglement-boundary algebra from experiment 11. Bounded classical communication is listed separately: one trit is enough to transmit a binary setting and reach the algebraic value $4$, but that is not a separated Bell model.

Boundary result: projection/phase fan-out by itself hosts qubit algebra, not a physical qubit. To exceed $2$ while measurements remain separated and settings are not exchanged, the roadmap requires a nonclassical carrier state shared across the separated bodies.

## Linguistic-slice disambiguation (bridge toward BitNN v2)

Experiment 20 models typed-graph sense disambiguation: planted senses on a
sparse cyclic graph, agreement factors with decoy-compatible pairs, noisy
unary evidence. Twelve paired instances per noise level, 96 nodes, q=4.

Decisive finding: every soft global inference method beats one-pass
deterministic navigation by a wide margin — projection over greedy
navigation is +13.2 pp at 30% evidence error and +25.4 pp at 50%
(95% CIs excluding zero). The value of adding a relaxation layer on top of
strongest-local-signal routing is unambiguous on this family.

Between soft methods the comparison is statistically unresolved: projection
vs loopy min-sum BP and vs multi-start ICM confidence intervals cross zero
at both noise levels, and at the fixed structural budgets used here BP and
ICM reached that quality in less wall time. The pattern-completion
advantage did not automatically transfer to this sparse decoy-agreement
family; which solver wins on a real BitNN slice remains an open, directly
testable question — the harness accepts a real typed-graph slice unchanged.

## Rotamer packing probe (first scientific-domain probe)

Experiment 21 tests the projection method on side-chain packing, a canonical
discrete Markov-random-field problem in structural biology where belief
propagation is an established baseline. Instances are synthetic but
packing-shaped: a denser-than-tree contact graph, a planted clash-free native
packing, decoy clash-free pairs, and noisy rotamer self-energies. 12 paired
trials per noise level, 80 residues, q=4, mean contact degree 6.9.

Two findings, both honest:

1. **Density verdict confirmed and scaling.** At mean degree 6.9 the loopy-BP
   working set is 7.4× the projection working set; at degree 9.4 (harder
   regime) it grows to 9.9×. BP holds two directed messages per contact,
   projection one belief row per residue, so the projection memory advantage
   over BP widens monotonically with contact density — the opposite of the
   sparse linguistic-slice family (3×). This is the strongest transferable
   result: on dense packing graphs projection is BP-quality at an order of
   magnitude less memory.

2. **Quality tie on satisfiable instances.** Because the planted native is
   clash-free (globally realizable), projection, BP and ICM all recover it at
   100% native accuracy at both noise levels; only one-pass greedy loses
   (−1 to −3 pp, positive energy gap). The three soft methods are quality-tied
   here and BP/ICM reach it in less wall time. Multi-start ICM is a strong
   low-memory competitor (0.6 KiB) and must be respected.

The generator is satisfiable by construction, so it measures *recovery* (where
soft methods tie) rather than *frustrated optimization* (where energy reached
would differentiate them). Promotion of packing to a claimed SDK domain
requires (a) genuinely frustrated instances with no clash-free native, and
(b) real PDB packing benchmarks against a field baseline (SCWRL/BP, dead-end
elimination). Neither is claimed here; the measured, transferable result so far
is the density advantage, not a quality win.

### Projection optimization — the real latency picture

Before comparing latency verdicts, the projection solver was optimized per
`sdk/DEVELOPMENT_RULES.md`: temperature/noise schedules hoisted to precomputed
arrays, all per-round buffers preallocated and reused (zero hot-path
allocation), the slow `np.add.at` scatter replaced by `np.bincount`, and total
energy vectorized. The optimized solver (`src/nspc/fast_solver.py`) preserves
the reference RNG stream, so it is numerically equivalent — it passes the
nspc-core `verify_backend` conformance gate and, on the packing benchmark,
reproduced the reference energy with a maximum gap of `0.00e+00`.

At the same 220-round × 4-restart budget, the optimized solver is a
**4.1× latency reduction at identical quality** over the reference
(510.9 ms → 125.4 ms median, max energy gap `0.00e+00`). That is the fair
before/after of the optimization itself: same method, same budget.

The **cross-method** comparison must be apple-to-apple, which the fixed-budget
numbers above are not — different algorithms do different work per iteration,
so a fixed round/iteration count handicaps whichever method was over-budgeted
(projection was given 220 rounds when 5 already solve). The fair comparison
(`sdk/benchmarks/bench_fair.py`) sweeps each method over a budget grid, times
each configuration as the **median of repeated runs after a warm-up**, pins
threads to 1, and reads fairness at equal wall-clock. On satisfiable instances
every soft method reaches the optimum, so the fair summary is time-to-solution
(smallest median wall-clock reaching ≥99.9% native), 6 instances, 5 repeats:

| method | fair time-to-solution | working set | CV at that point |
|---|---:|---:|---:|
| loopy BP | 0.76 ms | 37.1 KiB | ~6% |
| multi-start ICM | 1.90 ms | 0.6 KiB | ~5% |
| projection (optimized) | 2.75 ms | 5.0 KiB | ~6% |

The honest fair reading: projection reaches the solution within ~1.4× of ICM
and ~3.6× of BP — far closer than the unfair fixed-budget comparison implied,
and projection still over-solves at the grid's smallest budget so its true
floor is lower. Quality does not differentiate here (all 100% on satisfiable
instances); at these sub-3 ms times the coefficient of variation is 4–11%, so
only the coarse ranking is above jitter. Projection's durable advantage remains
the 7.4× working-set (density) edge over BP, not latency. Quality-at-equal-time
differentiation needs frustrated instances (no clash-free native) and is the
stated next step; closing the latency gap further is a native-backend task
under the same conformance gate.

## Frustrated packing — first quality win at equal wall-clock

Experiment 22 removes the planted clash-free native: contact clash tables are
random (clash probability 0.5), so most instances have no conflict-free packing
and methods settle into different local minima. Lower reached energy is
strictly better, and the fair question is who reaches lower energy at equal
wall-clock. Fair conditions: single thread, each solver budget-swept and timed
as the median of repeated runs after warm-up, 8 paired instances, 80 residues,
q=4.

Across the whole energy-vs-wall-clock frontier the optimized projection solver
reaches lower energy than both baselines. At a matched wall-clock target
(≤ 15 ms):

| method | budget | time | mean reached energy |
|---|---:|---:|---:|
| projection | 20 rounds | 11.5 ms | **41.9** |
| multi-start ICM | 4 restarts | 11.8 ms | 45.5 |
| loopy BP | 40 iters | 7.3 ms | 49.0 |

Paired energy differences (projection minus baseline; negative = projection
better), 95% CIs:

- vs loopy BP: **−7.13** (CI [−13.33, −0.93]) — projection better;
- vs multi-start ICM: **−3.57** (CI [−4.85, −2.28]) — projection better.

Both CIs exclude zero. Loopy BP plateaus near energy 48–50 regardless of
budget — the oscillation-limited behavior of hard/loopy message passing on
frustrated cyclic graphs, exactly the failure mode experiment 03 recorded for
hard synchronous updates; projection's damped soft dynamics avoid it and keep
descending. This is the first domain where projection shows **both** a quality
win (here) and a density win (the 7.4× working-set edge from experiment 21).

Caveats, stated plainly: the BP baseline is a basic damped min-sum, not a
maximally message-scheduled BP; the frustration level (clash prob 0.5) is a
single point, not a sweep; and instances are synthetic. Experiment 23 below
stress-tests exactly these two caveats (a damping-tuned BP and a full
frustration sweep) and revises the picture honestly: against a *tuned* BP this
0.5-level advantage narrows to a statistical tie, so part of the −7.13 here was
BP under-tuning. Promotion of packing to a *claimed* SDK domain still requires
real PDB packing instances against a field baseline (SCWRL / dead-end
elimination).

## Frustration sweep with a stronger BP — the calibrated picture

Experiment 23 removes the two experiment-22 caveats together: it sweeps clash
probability over 0.2–0.8 and adds `bp-tuned`, a generously-tuned BP that takes
the best energy over a damping grid (0.1–0.9) with the tuning cost charged into
its wall-clock. 24 paired instances per level, single thread, budgets
calibrated to ~11 ms (per-method medians reported so the matching is auditable;
`bp-tuned` in fact received somewhat *more* wall-clock — ~13–16 ms — which is
conservative for projection).

Mean reached energy (lower better) — projection is lowest at **every**
frustration level:

| clash prob | projection | bp-default | bp-tuned | icm |
|---:|---:|---:|---:|---:|
| 0.20 | −3.11 | −1.47 | −2.39 | −2.23 |
| 0.35 | 11.90 | 19.76 | 16.00 | 16.42 |
| 0.50 | 42.47 | 47.06 | 46.30 | 46.58 |
| 0.65 | 83.45 | 91.08 | 86.66 | 86.73 |
| 0.80 | 134.83 | 138.64 | 135.81 | 138.65 |

Paired 95%-CI verdicts (win = CI excludes zero in projection's favour at
matched wall-clock). With 24 instances the wide-CI ties from the six-instance
run resolved, almost all toward projection:

- vs `simulated-annealing` (the canonical frustrated-optimization baseline,
  added after experiment 26 exposed its absence): **5/5 wins**, while SA was
  given ~40% *more* wall-clock (15.3 ms vs 10.7 ms) — the most conservative
  and most important of these comparisons;
- vs `bp-default`: **5/5 wins** — projection reaches lower energy at every
  frustration level;
- vs `bp-tuned` (the strong baseline): **3/5 wins** at the interesting
  mid-frustration range (0.35, 0.50, 0.65), 2/5 ties at the extremes (0.20 CI
  [−1.48, +0.04]; 0.80 CI [−2.14, +0.18]) — and `bp-tuned` was given more
  wall-clock, so these wins are conservative;
- vs `icm`: **5/5 wins** — projection beats multi-start ICM at matched
  wall-clock across the whole range.

Honest conclusion, now on firmer ground: projection reaches the **lowest mean
energy at every frustration level**, beats both default BP and multi-start ICM
**5/5** at matched wall-clock, and beats even a **damping-tuned BP 3/5** (across
the mid-frustration range, while ICM/tuned-BP received equal-or-more time),
tying only at the frustration extremes — all while holding the 7.4× working-set
advantage. The stress test (tuned BP + sweep + 24 instances) did not overturn
the experiment-22 quality win; it sharpened and largely confirmed it, with the
overclaim ("dominates BP") replaced by a precise, defended statement. The
remaining honest step is real PDB packing against a field baseline (SCWRL /
dead-end elimination) before packing is promoted from probe to claimed SDK
domain.

## Wave functions in the process — measured, not asserted

Experiment 24 answers a direct question: if the process uses wave functions
(complex amplitudes) and unitary operators instead of real-valued relaxation,
what happens? The repository already has a classically-efficient version of
this — `amplitude_solver` evolves one complex amplitude vector per variable
with an alternating cost-phase unitary `exp(-i γ E)` and a shift-mixer unitary
`exp(-i β M)` (a product-state QAOA), where amplitudes of a variable's
alternatives add and can cancel (interference). Both solvers were given the
same optimized hot path and compared at matched wall-clock (~12 ms) on
frustrated packing across the clash sweep, 24 paired instances.

Result — the amplitude solver is dramatically **worse** here, at every
frustration level (mean reached energy, lower better):

| clash prob | projection | amplitude | bp-tuned |
|---:|---:|---:|---:|
| 0.20 | −2.86 | 41.74 | −2.29 |
| 0.35 | 13.78 | 82.34 | 16.68 |
| 0.50 | 43.11 | 121.57 | 45.60 |
| 0.65 | 82.57 | 164.13 | 84.76 |
| 0.80 | 134.04 | 207.42 | 134.55 |

Paired (amplitude − projection): projection better **5/5**, every CI excluding
zero by a wide margin, with amplitude given equal-or-more wall-clock.

Why, and why it matters. The classically-affordable wave-function version is a
*product state*: one amplitude vector per variable, no entanglement between
variables, O(N q). Its interference is single-site — it cannot represent the
correlated low-energy configurations a frustrated landscape requires — and a
unitary process does not dissipate, so it lacks the monotone energy descent
that makes the real-valued relaxation effective. The genuine power of a
wave-function optimizer would come from *entanglement* (a joint amplitude
tensor), but that costs exponentially to simulate classically for unstructured
problems (the experiment 10–11 wall) and needs real quantum hardware. So there
is no free lunch: the classically-cheap wave-function version loses to plain
relaxation here, and the version that could win is classically intractable —
an empirical restatement, inside our own solver comparison, of the boundary the
separated-CHSH audit drew.

Caveats: the QAOA angle schedule was a simple geometric anneal, not separately
optimized (a schedule sweep is the fair follow-up, though the product-state
ansatz is a fundamental, not a tuning, limit), and this is one problem class.
The honest headline stands: on frustrated packing, introducing classically-
efficient wave functions and unitary operators did not help — it hurt.

## And if we create entanglement? Measured at small N, with the wall

Experiment 25 answers the natural follow-up to experiment 24: the product-state
wave-function solver (no entanglement) lost badly — what if we create genuine
entanglement? Classically that means the full 2^N joint amplitude tensor, only
tractable at small N, so the question is settled by measurement. Full-state
QAOA (cost unitary `exp(-i γ H_C)` whose pairwise terms genuinely entangle the
qubits + transverse-field mixer, angles random-searched, best of 256 samples)
is compared against projection and the product-state solver on small frustrated
Ising instances, versus the exact brute-force optimum. Gap to optimum (0 =
optimal):

| method | mean gap (N=16, 12 instances) | exact-optimum rate |
|---|---:|---:|
| projection | 0.000 | 12/12 |
| product-QAOA (no entanglement) | 2.131 | 0/12 |
| entangled-QAOA (p=2) | 0.000 | 12/12 |

Two things are now measured, not asserted:

1. **Entanglement is the active ingredient.** It lifts the wave-function method
   from *much worse than projection* (product state, gap 2.13, 0/12) up to
   *reaching the exact optimum* (p=2, 12/12). The power the user's intuition
   pointed to is real — and it is specifically entanglement, not "wave
   functions," that supplies it.

2. **But it only ties the strong classical solver, at exponential cost.**
   Projection already solves these instances optimally (12/12), so entangled
   QAOA matches it rather than beating it — while paying the full 2^N price. The
   wall, measured on this 80 GiB machine (one QAOA-layer wall time):

   | N | state-vector memory | one-layer time |
   |---:|---:|---:|
   | 16 | 1.0 MiB | 10 ms |
   | 20 | 16 MiB | 379 ms |
   | 24 | 256 MiB | 7086 ms |

   Each +2 in N multiplies both by ~4. Extrapolated: N=32 needs 64 GiB (the
   state vector alone fills this machine); N=80 (the packing size) needs
   2^80 × 16 ≈ 1.9×10⁷ YiB — more memory than there are atoms to build it from.

The complete, honest picture across experiments 24–25: wave functions *without*
entanglement are worse than classical relaxation; *with* entanglement they reach
the optimum but only match a good classical solver, at a cost that doubles with
every added variable. A genuine advantage would require problems where classical
heuristics fail *and* entanglement still helps — and for optimization that
quantum advantage remains unproven. This is the separated-CHSH boundary drawn
one more time, now measured inside the solver comparison and priced against 80
GiB of real memory: entanglement is real power, affordable only where N is tiny
or the hardware is quantum.

## The q crossover — where this method wins, and where it does not

Experiment 26 (Edwards–Anderson spin glass) produced the first clear **loss**:
against simulated annealing — the canonical baseline the physics literature
actually uses, which earlier benchmarks in this repo had omitted — the
projection solver lost at every lattice size (8×8 tie, 12×12 −5.0, 16×16 −11.5
paired energy, SA given equal-or-more wall-clock). Adding SA to the frustrated
*packing* sweep, however, showed the opposite: projection beat SA **5/5**
frustration levels while SA had ~40% more wall-clock.

Two opposite results on two problem classes demanded an explanation, and a
controlled sweep found it: the discriminator is **q, the number of local
alternatives per variable** (`sdk/benchmarks/bench_q_sweep.py`, one problem
class, only q varied, all costs measured):

| q | projection | simulated-annealing | icm | winner |
|---:|---:|---:|---:|:--|
| 2 | 79.92 | **79.33** | 81.00 | SA |
| 3 | 55.66 | **54.48** | 57.84 | SA |
| 4 | **41.13** | 45.11 | 46.57 | projection |
| 6 | **28.02** | 33.81 | 32.80 | projection |
| 8 | **17.63** | 28.58 | 23.24 | projection |
| 12 | **10.86** | 25.24 | 14.42 | projection |
| 16 | **6.42** | 23.45 | 11.65 | projection |

The crossover sits between q=3 and q=4, and the projection margin grows
monotonically above it — at q=16 the reached energy is 3.7× lower than SA's.
This retro-explains experiment 26 exactly: a spin glass is q=2, precisely the
regime where single-spin-flip annealing is at its best and soft multi-state
beliefs have nothing extra to represent.

The mechanism is straightforward. Single-flip local search proposes one of
q−1 alternatives at a time, so its per-move information is diluted as q grows,
while the projection solver evaluates **all q alternatives simultaneously** in
one soft update — an advantage that by construction increases with q.

Cost of a larger q (projection, measured): from q=2 to q=16, wall 2.03×, CPU
1.89×, peak memory 4.66×. So the extra alternatives are paid for roughly
linearly in memory and sub-linearly in time, while the quality advantage over
baselines grows — but a larger q is only justified when the *task* genuinely
has that many alternatives (rotamers, senses, labels, colors). There is no
q-independent "optimal q".

### Measured cost, one class, all axes

Earlier tables in this repo reported *analytic* working sets and no CPU cost.
`sdk/benchmarks/bench_cost.py` measures all axes on a single problem class
(peak memory via `tracemalloc`; CPU via `process_time` accumulated past the
Windows 15.6 ms tick, which had made an earlier run report an identical bogus
15.6 ms for every method). Frustrated packing, q=4, 12 identical instances:

| method | mean energy | wall (ms) | CPU (ms) | peak memory |
|---|---:|---:|---:|---:|
| projection | **42.48** | **11.8** | **12.5** | **75.0 KiB** |
| bp-tuned | 42.57 | 16.3 | 16.7 | 376.9 KiB |
| simulated-annealing | 44.22 | 16.5 | 17.8 | 124.9 KiB |
| icm | 46.12 | 13.2 | 13.9 | 131.7 KiB |

At q=4 projection is best on **every** measured axis simultaneously — energy,
wall time, CPU time and peak memory (5.0× less than tuned BP) — with the
bp-tuned energy difference itself a statistical tie. Measured peak memory
confirms the analytic density estimates used earlier rather than replacing
them.

## The 12-port body, priced: permutation structure makes q=60 affordable

Experiment 10 measured one projection algebra from 2 to 20 ports and found the
**dodecahedron-face-12** body optimal by the meaningful figure of merit —
`states / port = 5.00`: twelve ports carrying **60** rotational states, minimum
distance 10, four guaranteed corrected port errors, two separating sensors. Its
§4 also recorded that a group relation between two bodies is a *permutation* of
the state vector, costing `q` accumulations rather than `q²` multiply-
accumulates.

That left an open question: the q sweep above shows the solver's advantage
grows with q, so a 60-state body should be excellent — but a dense solver pays
q² per edge, i.e. 3600 for q=60 against 4 for a coin. Experiment 27 closes it
by implementing the permutation fast path (`src/nspc/permutation_solver.py`,
bit-identical to the dense solver on every tested instance) and measuring both
halves on the real rotation-group orders:

| body | q | dense wall | perm wall | dense factors | perm factors | memory saved |
|---|---:|---:|---:|---:|---:|---:|
| coin-2 | 2 | 10.5 ms | 6.5 ms | 2.5 KiB | 1.9 KiB | 1.3× |
| trapezohedron-10 | 10 | 15.4 ms | 9.8 ms | 61.7 KiB | 6.8 KiB | 9.1× |
| tetrahedron-4 | 12 | 18.4 ms | 11.4 ms | 88.9 KiB | 8.0 KiB | 11.1× |
| cube-face-6 | 24 | 23.9 ms | 17.9 ms | 355.5 KiB | 15.4 KiB | 23.0× |
| **dodecahedron-face-12** | **60** | 52.8 ms | **36.8 ms** | 2221.9 KiB | **37.6 KiB** | **59.0×** |

Factor storage saving grows exactly as q (59× at q=60), turning the quadratic
penalty into a linear one; wall time improves 1.3–1.6× on top.

And the quality advantage keeps widening at exactly these scales — paired
energy difference against simulated annealing on the same instances:

| body | q | projection | simulated-annealing | paired difference |
|---|---:|---:|---:|:--|
| coin-2 | 2 | 12.09 | 12.18 | −0.09 [−1.12, +0.94] tie |
| trapezohedron-10 | 10 | 30.30 | 35.09 | −4.79 [−7.54, −2.05] projection |
| tetrahedron-4 | 12 | 30.34 | 37.32 | −6.99 [−9.06, −4.91] projection |
| cube-face-6 | 24 | 35.10 | 46.31 | −11.22 [−12.87, −9.57] projection |
| **dodecahedron-face-12** | **60** | **36.80** | 54.41 | **−17.61 [−20.47, −14.75] projection** |

Three independently-derived results converge on the same body. Experiment 10
selected the dodecahedron for representation efficiency (states per port); the
q sweep showed the solver's advantage over annealing grows monotonically with
q, and at q=60 it is the largest measured (−17.61, the widest margin in the
table); and the permutation fast path removes the q² cost that would otherwise
make a 60-state body expensive. The group structure is not only a coding
property of the body — it is a solver optimization, and the *same* optimization
in hardware, where a permutation is routing rather than arithmetic.

## Spectral damping: a failed derivation that exposed a real benchmark flaw

The damping factor had been 0.4 by convention since the first experiment.
Experiment 28 tried to *derive* it from the Laplace/z-transform family: one
relaxation round, linearized around a fixed point, has per-eigenvalue pole
`z(mu) = (1-d) + d*mu`, so stability requires `d < 2 / (1 - mu_min)` where
`mu_min` is the most negative linearized response — the mode that makes
undamped synchronous updates oscillate (experiment 03) and loopy BP plateau on
frustrated graphs (experiments 22–23).

**The derivation failed, and is reported as such.** The rule produced d ≈ 0.29,
and measured against a damping sweep on 16 frustrated instances (q=8) it was
*worse* than the convention:

| damping | 0.1 | 0.2 | **0.4** | 0.6 | **0.8** | 1.0 | derived (0.29) |
|---|---:|---:|---:|---:|---:|---:|---:|
| mean energy | 21.10 | 19.42 | 18.35 | 17.80 | **17.08** | 19.78 | 19.06 |

Paired: derived vs d=0.4 is **+0.72 [+0.26, +1.17]** — the fixed convention
wins. The stability bound is real but the constants in the response estimate
(the q divisor, the safety factor) are not; a correct derivation would need the
actual Jacobian of the softmax-damped update, not a scaling argument. Recorded
as a negative result.

Two genuinely useful things came out of it anyway:

1. **The 0.4 convention is suboptimal.** d=0.8 reaches 17.08 against 18.35 — a
   ~7% quality improvement available for free, and d=1.0 (undamped) is worse
   again, so there is a real interior optimum. Damping had never been swept.

2. **It exposed an asymmetry in our own benchmarks.** Loopy BP had been given a
   damping grid (`bp-tuned`, tuning cost charged), while the projection solver
   was pinned to a single conventional value. The baseline was tuned and our
   method was not.

### The fairness correction: tuned vs tuned

`sdk/benchmarks/bench_tuned_vs_tuned.py` gives both methods the same treatment
— best energy over a damping grid with the tuning cost charged into each
method's own wall-clock — and gives SA and ICM proportionally larger budgets so
all four sit in one band. Frustrated packing, q=8, 12 identical instances:

| method | mean energy | wall (ms) | CPU (ms) | peak memory |
|---|---:|---:|---:|---:|
| **projection-tuned** | **17.68** | 55.0 | 56.2 | **134.7 KiB** |
| simulated-annealing | 20.02 | 52.7 | 54.7 | 125.3 KiB |
| multi-start ICM | 21.21 | 48.7 | 51.6 | 131.6 KiB |
| bp-tuned | 23.84 | 62.9 | 62.5 | 846.8 KiB |

Paired differences (projection-tuned − baseline): vs bp-tuned **−6.16
[−9.91, −2.41]**; vs SA **−2.34 [−4.08, −0.60]**; vs ICM **−3.53
[−5.15, −1.92]** — all three CIs exclude zero.

Note what changed: at q=4 with our damping pinned to 0.4, bp-tuned was a
statistical *tie*. Under symmetric tuning at q=8 it becomes a clear loss for
BP, at 6.3× more memory. The earlier tie was partly an artifact of tuning only
one side — which is exactly the kind of flaw a failed theory experiment is
worth finding.

## Real public instances: the q-crossover rule does not survive intact

Every result above used synthetic instances. Experiment 29 runs the same
solvers on downloaded published benchmarks — **Gset** MaxCut graphs (Ye,
Stanford) and **DIMACS** colouring topologies (Trick, CMU) used as q-state
Potts problems — to test the rule derived from synthetic data: *lose below
q=4, win from q=4 up with a growing margin*.

**The rule half-held, and the half that failed is the half we claimed.**

| family | instances | vs simulated-annealing | vs bp-tuned | vs ICM | projection best on |
|---|---:|:--|:--|:--|---:|
| MaxCut (q=2) | 4 | +146.0 [+41.4, +250.6] **loss** | −13975.5 **win** | −43.0 tie | 0/4 |
| Potts q=4 | 5 | +8.4 [+0.1, +16.7] **loss** | −82.0 tie | −5.5 tie | 0/5 |
| Potts q=8 | 5 | −0.6 [−4.1, +2.9] tie | −66.0 tie | −2.8 tie | 1/5 |
| Potts q=16 | 5 | −3.8 [−7.7, +0.1] tie | −31.7 tie | −1.8 tie | 2/5 |

- The **q=2 prediction held**: simulated annealing wins on real MaxCut, as the
  rule said it would.
- The **q≥4 prediction did not**. On real topologies projection is *competitive*
  — ties against every baseline at q=8 and q=16 — but it does not win, and at
  q=4 it loses to SA. The decisive 5/5 wins seen on synthetic instances did not
  reproduce.

The *direction* of the trend does survive: against SA the paired difference
moves monotonically our way with q (+8.4 → −0.6 → −3.8, the q=16 interval
[−7.7, +0.1] just touching zero). What does not survive is the magnitude and
the verdict. On synthetic frustrated packing the q=16-equivalent margin was
+17.0; on real Potts topologies it is −3.8 and not significant.

**Most likely cause, stated as a hypothesis rather than a conclusion.** The two
families differ in more than q. The synthetic generator gives every edge an
independent random clash table — roughly half of all state pairs forbidden,
each edge different. Real Potts instances give every edge the *same* uniform
equality penalty. Our advantage may therefore come from **heterogeneous, rich
pairwise structure** (where evaluating all q alternatives jointly pays) rather
than from q alone, with q acting as a proxy for it in the synthetic family.
That is directly testable: sweep pairwise-table heterogeneity at fixed q.

One incidental real finding: **loopy BP collapses on real MaxCut** — it returns
energies equal to the full edge weight (every edge violated) on three of four
Gset graphs, i.e. it fails outright rather than merely losing, which is the
oscillation failure mode at its most extreme.

**Consequence for claims.** The q-crossover is downgraded from an admission
rule to a synthetic-family observation with a real-data trend but no real-data
win. No domain is promoted. `sdk/DOMAINS.md` is updated accordingly.

## Heterogeneity, not q: the discriminator identified

Experiment 30 tests the hypothesis experiment 29 left open, under tight
control: a **real topology** (DIMACS `miles500`, 128 nodes, 2340 edges),
**fixed q=8**, **fixed constraint density** (50% of state pairs forbidden on
every edge at every setting). The only variable is `h`, the fraction of edges
carrying their *own* independently-drawn table — `h=0` is the uniform-Potts
extreme (all edges share one table, like the real benchmarks), `h=1` is the
synthetic-packing extreme (every edge independent).

| h | projection | simulated-annealing | icm | bp-tuned | verdict vs SA |
|---:|---:|---:|---:|---:|:--|
| 0.00 | −3.5 | 5.4 | −2.7 | −3.9 | −8.9 [−25.2, +7.4] tie |
| 0.25 | 179.9 | 198.7 | 193.6 | 181.8 | −18.8 [−40.2, +2.7] tie |
| 0.50 | 405.9 | 423.0 | 422.0 | 416.1 | **−17.2 [−30.3, −4.0] win** |
| 0.75 | 610.9 | 628.6 | 634.7 | 630.0 | **−17.7 [−26.1, −9.4] win** |
| 1.00 | 701.9 | 719.8 | 729.4 | 761.4 | **−17.8 [−23.6, −12.1] win** |

At `h=1` the wins are simultaneous and large: vs SA −17.8, vs ICM −27.4, vs
bp-tuned −59.5, all CIs excluding zero. At `h=0` there is no win against
anything — and a small loss to bp-tuned.

**The discriminator is heterogeneity of the pairwise structure, not the state
count.** The q-crossover measured on synthetic data was q acting as a proxy:
the generator gave every edge an independent random clash table, so raising q
also raised how much distinct per-edge structure there was to exploit. Holding
that structure fixed and varying only q (real Potts, experiment 29) produced
ties; holding q fixed and varying only heterogeneity (here) flips the verdict
from tie to decisive win.

This also explains experiment 29 exactly. Real Potts instances are `h=0` by
construction — one uniform equality penalty on every edge — and that is
precisely where we measured ties. Real MaxCut is likewise structurally uniform,
and we lost. Those benchmarks are not weak tests; they are tests of a *different
problem family* from the one this method is suited to.

### What this means for the domain claim

The corrected statement, narrower and better supported than the q rule:

> This method's advantage is on **frustrated constraint problems whose pairwise
> tables differ from edge to edge**. Uniform-penalty models (Potts, Ising,
> MaxCut) are not its domain regardless of q.

It also rehabilitates the synthetic packing generator in the one respect that
matters: real side-chain packing genuinely *does* have a different clash table
for every residue pair, determined by actual geometry, so `h≈1` is faithful to
that problem rather than convenient for us. The same is true of learned-weight
constraint graphs (each edge a different learned table) and of scheduling
problems with per-pair compatibility rules.

**The claim is still not promoted.** What is now needed is not another
synthetic sweep but *real heterogeneous instances* — real PDB rotamer packing
with geometric clash tables being the obvious first target. Experiment 29's
public benchmarks cannot serve that role because they are the uniform family.

## Real PDB packing: heterogeneous, but not hard — the advantage does not transfer

Experiment 31 builds packing instances directly from downloaded PDB structures
(1CRN, 1L2Y, 1PGB, 1UBQ, 2GB1): real backbones, rotamer candidates generated by
rotating each residue's real side chain about its real CA→CB axis, and pairwise
tables computed as steric overlap between rotamer atom clouds. This is the test
experiment 30 said was required — instances whose every table comes from that
specific residue pair's geometry.

**The heterogeneity condition is met perfectly.** Measured heterogeneity is
**1.00** on every structure: 68/68, 30/30, 75/75, 143/143 and 81/81 distinct
pairwise tables. These are exactly the family the corrected domain statement
names.

**And the advantage still does not transfer.** At q=8:

| structure | projection | SA | icm | bp-tuned | best |
|---|---:|---:|---:|---:|:--|
| 1CRN | **167.55** | 167.82 | 167.55 | 167.55 | tied |
| 1L2Y | **78.43** | 78.52 | 78.43 | 78.43 | tied |
| 1PGB | 215.73 | 215.93 | 215.79 | **215.72** | bp-tuned |
| 1UBQ | 304.76 | 304.98 | **304.71** | 304.71 | icm |
| 2GB1 | **220.10** | 220.24 | 220.62 | **220.10** | tied |

Paired: vs SA −0.18 [−0.24, −0.12] a statistically significant win but ~0.1% of
the energy; vs ICM tie; vs bp-tuned tie. Raising the difficulty (q=16, larger
clash radius, wider contact cutoff) does not open the gap — it closes it
further: projection, ICM and bp-tuned then reach *identical* energies on all
five structures (paired difference exactly 0.00), with only SA slightly behind.

**Diagnosis.** Heterogeneity was necessary but not sufficient. Real steric
geometry produces tables that are heterogeneous *and sparse*: most rotamer
pairs do not clash at all, and the pairs that do are strongly determined, so
the landscape decomposes and every competent method finds the same optimum. The
synthetic generator's ~50%-forbidden random tables create a level of
frustration that real side-chain geometry does not. The synthetic instances
were not unrealistically *structured* — experiment 30 settled that — they were
unrealistically *hard*.

**Consequence, stated plainly: there is no measured practical advantage on real
side-chain packing.** The method is competitive there — lowest or tied-lowest
on 5/5 hard and 3/5 easy instances, never worse — but the large synthetic
margins do not appear, so "competitive with the best of SA, ICM and BP" is the
honest description, not superiority. Side-chain packing is therefore not
promoted to a claimed SDK domain, and the flagship domain claim rests on
synthetic evidence that real instances of the same family do not reproduce.

What would constitute a genuine test of the remaining hypothesis — that the
advantage needs heterogeneity *and* real frustration together — is a real
problem that has both. Side-chain *prediction* (fixed sequence) is not it.
Protein *design*, where the sequence varies too, is genuinely frustrated and
would be the honest next target; so would scheduling and assignment problems
with dense per-pair incompatibility. Until such a case is measured, the
defensible statement is competitiveness, not advantage.

## Protein design: the first real-data win

Experiment 31 left one hypothesis alive: the advantage needs heterogeneity
**and** real frustration together, and real side-chain *prediction* has only
the first. Experiment 32 builds the problem that has both, still from real
structures only.

Construction: a side-chain library is **harvested from the PDB files
themselves** — every residue's side-chain atoms recorded in the orthonormal
frame built from its own N, CA and CB, grouped by amino acid type, so the
conformations are real rather than idealized. At each design position a
candidate is *(harvested amino-acid type, rotation about the real CA–CB axis)*,
placed by transforming a template into that position's own frame. Energies are
steric overlaps exactly as in experiment 31, so the two experiments differ only
in the candidate set. Grafting non-native side chains onto a backbone optimized
for different ones is what creates the missing frustration.

The instances confirm both properties: **heterogeneity 1.00** on all 20
structures (every pairwise table distinct) and **clash fraction 0.28–0.31** —
roughly a third of all state pairs conflict on a typical edge, against the
sparse, easily-decomposed tables of experiment 31.

**Result across 20 real structures** (1AKI, 1BDD, 1CRN, 1CSP, 1ENH, 1FKB,
1HHP, 1IGD, 1L2Y, 1MJC, 1PGB, 1PIN, 1SHG, 1TEN, 1UBQ, 1VII, 2CI2, 2GB1, 2PTL,
5PTI; 17–139 design positions, q=16):

| baseline | paired difference | relative | verdict |
|---|---:|---:|:--|
| simulated annealing | −20.11 [−28.48, −11.74] | −2.78% | **win** |
| multi-start ICM | −8.24 [−14.40, −2.09] | −1.16% | **win** |
| tuned loopy BP | −58.95 [−86.27, −31.62] | −7.73% | **win** |

Projection reached the lowest energy on **16/20** structures. All three
confidence intervals exclude zero.

**This is the first real-instance win in the repository**, and it lands exactly
where the refined hypothesis predicted: real geometry, heterogeneous per-pair
tables, and genuine frustration together. The same solver on the same real
backbones with a *non-frustrated* candidate set (experiment 31) ties; adding
frustration turns it into a win.

A power caveat, recorded because it nearly changed the conclusion: an initial
run on only the five original structures gave three *ties* with all point
estimates already favouring projection (−8.52, −1.33, −44.25). Widening to 20
structures resolved them into wins. Five paired instances were simply not
enough to separate a real effect from noise — a reminder that a tie at low n is
not evidence of equivalence.

**Scope, stated plainly.** The objective is steric-only: no electrostatics, no
solvation, no hydrophobic-burial term, and rotamers come from single-axis
rotation of harvested conformations rather than a full chi-angle library. So
this is not a claim to beat Rosetta at protein design. It is a claim that on
**real, heterogeneous, frustrated instances derived from real protein
geometry**, this method reaches lower energies than simulated annealing,
multi-start ICM and tuned belief propagation at comparable budgets.

**Domain status.** This is the first evidence that survives contact with real
data, so the corrected domain statement now has real-instance support:
*frustrated constraint problems with heterogeneous per-edge tables.* Promotion
to a fully claimed SDK domain should still wait for a field-standard objective
(a real design force field, scored against a real design tool), but the
targeted status is now backed by measurement rather than by synthetic evidence
alone.

## Optimality gaps: a retracted result, and what the correct tool shows

This section originally reported proved optima for 12 design structures and a
headline that projection sat ~8x closer to optimal than simulated annealing.
**That result is retracted.** It was produced by a dead-end elimination
implementation with two soundness bugs, both later caught by the tests written
for it: the Goldstein criterion is a sum over all neighbours but the loop
tested the running total and stopped as soon as it went positive (later terms
can be negative, so candidates that are in fact optimal were eliminated), and
the branch-and-bound completion bound ignored negative pairwise terms. Over-
elimination made instances look solved and produced "optima" that were not
optima.

With the corrected implementation (`src/nspc/dee.py`, now vectorized and
verified against brute force on random models), the same 12 structures at q=16
look completely different:

| | buggy DEE (retracted) | corrected DEE |
|---|---|---|
| candidates eliminated | 93–94% | 52–88% |
| residual search space | 10^0 (one per position) | **10^25 – 10^45** |
| instances proved | 12/12 | **1/12** (1L2Y, 17 positions) |

The corrected criterion was implemented twice — once as a direct loop and once
vectorized over all (r, t) pairs — and the two agree exactly on this run
(1/12 proved, the same optimum, the same per-method gaps), so the retraction
rests on agreement between independent implementations rather than on a single
rewrite.

Only the smallest structure can be proved within the time limit. On it,
projection, ICM and tuned BP all reach the proved optimum exactly and
simulated annealing is 0.12% above — a single instance, so no verdict follows.

Two things this changes, and one it does not:

- **Retracted:** every absolute optimality-gap claim. This repository cannot
  currently establish how far any method is from optimal on real design
  instances larger than ~17 positions.
- **Strengthened, unexpectedly:** these instances are far harder than the buggy
  run implied. After *sound* pruning the search space is still 10^25–10^45,
  so the family is genuinely difficult rather than trivially decomposable —
  which is exactly the property experiment 32's win needs in order to be
  interesting.
- **Unaffected:** experiment 32's result, which is a paired relative comparison
  across 20 structures and never depended on DEE at all.

Establishing real optimality gaps on this family would need a stronger exact
approach than Goldstein singles plus branch-and-bound — pairs elimination,
split-DEE, or an ILP/MPLP dual bound. That is the honest open item.


## An advantage law: attempted, and it failed

The domain verdicts in this repository were all obtained by running the
benchmark, which says where the method won but not where it will win next.
Experiment 34 attempted the missing law: predict the advantage from descriptors
computed from the instance *without solving it* (`src/nspc/descriptors.py` —
heterogeneity, frustration, tension, density), fit on a synthetic grid only,
then test on real families the fit never saw.

**It failed, decisively.**

| | value |
|---|---:|
| fit R² on the synthetic grid | 0.110 |
| held-out instances (real Potts, MaxCut, packing, design) | 23 |
| **sign predicted correctly** | **7/23** |
| correlation predicted vs measured | **−0.273** |
| held-out R² | **−2.614** |

Predicting the sign correctly 7 times in 23 is worse than a coin flip, and a
negative correlation means the law is not merely uninformative but
anti-correlated on this held-out set. Even on its own training grid it
explained 11% of the variance.

Two things this rules out and one it suggests:

- **Ruled out:** that heterogeneity and frustration — the two properties
  experiments 30 and 31 identified — are *sufficient* to predict advantage.
  They were established as necessary by controlled sweeps, and that stands; but
  as a quantitative predictor across families they carry almost no signal.
- **Ruled out:** an admission test for new domains based on these descriptors.
  A rule that mispredicts the sign two times in three cannot gate anything.
- **Suggested:** the descriptors are measured per-instance averages, while the
  advantage plausibly depends on *landscape* properties — barrier structure,
  basin sizes, the correlation between local and global optima — which no
  cheap static statistic of the tables captures. Recovering a law would mean
  descriptors of the search landscape, not of the model.

The honest position is therefore unchanged from before the attempt: this method
has one real-data win on one family, and no validated way to predict where the
next one will be. Domain selection remains empirical.

## Parallel potential: the advantage every single-threaded benchmark hid

Every timing in this repository is single-threaded, which conceals a structural
property of the method. The projection update is **fully synchronous**: a round
computes every variable's new belief from the previous round's beliefs alone,
so within a round nothing depends on anything else. Single-flip search is the
opposite — each proposal is evaluated against the state the previous proposal
wrote.

That is a work/depth property of the algorithms, not an implementation detail,
and it decides what wide hardware can do for each. Depth is the longest chain
of operations that must happen in order — the wall-clock floor no number of
cores can beat.

Measured instance: 80 variables, q=8, 277 edges, 40 rounds / 90 sweeps.

| method | work | depth | what can run in parallel |
|---|---:|---:|:--|
| projection (synchronous relaxation) | 709,120 | **40** | every edge and every state within a round |
| loopy BP (synchronous schedule) | 1,418,240 | **40** | every directed message within an iteration |
| simulated annealing | 57,600 | **7,200** | independent chains only |
| multi-start ICM | 57,600 | **7,200** | independent restarts only |

Projection's depth is the round count; annealing's is sweeps × variables —
**180× longer here, and the gap grows with problem size** while projection's
depth does not. Annealing and ICM can spend extra cores only on independent
chains or restarts, which raises throughput but cannot shorten a single solve.

The consequence is already measurable without any parallel hardware. Because
the update is synchronous, B independent instances sharing a topology can be
stacked into one `(B, n, q)` tensor and advanced in lockstep
(`src/nspc/batch_solver.py`); single-flip methods cannot be batched that way
because of their data-dependent branching:

| instances | sequential | batched | speedup |
|---:|---:|---:|---:|
| 1 | 18.4 ms | 17.4 ms | 1.06× |
| 4 | 77.9 ms | 34.8 ms | **2.24×** |
| 8 | 125.0 ms | 57.8 ms | 2.16× |
| 32 | 462.9 ms | 240.6 ms | 1.92× |

Roughly 2× throughput on one thread with no GPU, purely from the algorithmic
shape. Note the honest ceiling: this is NumPy, so batching mostly amortizes
interpreter and memory overhead; the depth figure is what a real parallel
backend would be able to exploit, and it has not been built.

### The synthesis, stated precisely

This is not a blanket parallelism win, and the nuance matters:

| | quality on frustrated instances | parallel depth |
|---|---|---|
| simulated annealing, ICM | good | **poor** (O(sweeps × n)) |
| loopy BP | **poor** (oscillates) | good |
| **projection** | **good** | **good** |

Loopy BP shares the same favourable depth — parallelism is an advantage over
*local search*, not over message passing. But BP pays for its parallel schedule
with the oscillation measured in experiments 22–23 and its outright collapse on
real MaxCut in experiment 29. Projection is the only one of the four that has
both properties at once: a short dependency chain **and** competitive quality
on frustrated problems. On wide hardware that combination, not either half
alone, is the argument.

A caveat worth keeping: the batchable-family contract requires instances to
share a topology. A soundness bug in the first implementation checked only that
edge *counts* matched, which would have silently paired one instance's tables
with another's graph; it was caught by a test and the contract is now enforced.

## CUDA backend measured on an RTX 5060 Ti

Experiments 35 and 36 argued from structure that the synchronous update is what
wide hardware wants and that the low memory footprint becomes a residency
multiplier on a GPU. `cpp/nspc_projection_cuda.cu` is the backend that tests
it: a CUDA/HIP-portable batched projection kernel, built and run on a real
RTX 5060 Ti (16 GiB, driver 580.173, PTX-JIT from `compute_75` because the
box's CUDA 12.0 predates Blackwell).

The layout decision is the substance of the kernel. State is
structure-of-arrays with the **batch dimension innermost** —
`belief(v,s,b) = beliefs[(v*Q + s)*B + b]` — so the 32 threads of a warp read 32
consecutive floats of the same element across 32 different instances, fully
coalesced, while the topology indices `left[e]`/`right[e]` are warp-uniform and
broadcast. The array-of-structures alternative, with each instance's q-vector
contiguous, strides the table read by Q between adjacent threads and wastes
most of every transaction.

Correctness first: `--self-check` recomputes each returned assignment's energy
on the host through the same addressing and compares. All eight instances match
with gap `0.00e+00`.

Measured (80 nodes, q=8, 197 edges, 40 rounds × 4 restarts):

| batch | total | per instance | throughput |
|---:|---:|---:|---:|
| 64 | 4.00 ms | 0.063 ms | 16 inst/ms |
| 256 | 7.83 ms | **0.031 ms** | **33 inst/ms** |
| 1024 | 34.51 ms | 0.034 ms | 30 inst/ms |
| 4096 | 145.48 ms | 0.036 ms | 28 inst/ms |
| 16384 | 710.88 ms | 0.043 ms | 23 inst/ms |

Two honest readings, one favourable and one not:

**The bandwidth analysis was right.** At batch 16384 the tables alone are
197 × 8 × 8 × 16384 × 4 B = 826 MB, re-read once per round; 160 rounds move
≈132 GB in 711 ms, i.e. **≈186 GB/s against the card's ≈448 GB/s peak, about
42%**. The kernel is bandwidth-bound exactly as experiment 36 predicted, which
is the regime where the small per-instance state is supposed to pay.

**Throughput falls as the batch grows** — 33 inst/ms at 256 down to 23 at
16384 — which is the opposite of what a well-tuned kernel should do, and it
marks this as a first implementation rather than a tuned one. Two causes are
identifiable without profiling: the energy accumulation has `N` threads per
instance doing `atomicAdd` into a single float (80-way contention per
instance), and a round issues six separate kernel launches, so a solve costs
960 launches. Fusing the update and folding the energy reduction into a
per-block partial sum are the obvious next steps.

No CPU-versus-GPU speedup is quoted here. The host solver is NumPy, and this
repository has already measured that the Python-to-C++ gap on the same algebra
is 88–222×, so comparing CUDA against Python would attribute the language gap
to the hardware. The fair comparison needs the C++ CPU backend, which does not
exist yet; what this section establishes is that the CUDA kernel is correct,
that it is bandwidth-bound as predicted, and where its own headroom is.

### Kernel optimization: what helped, what did not

The first CUDA kernel was a first cut, and its own numbers said so — throughput
fell from 33 to 23 instances/ms as the batch grew. Applying the same rules this
repository applies to CPU hot paths (invariants hoisted, values kept in
registers, branchless, unrolled) plus two structural fixes:

- **energy scored on an interval, not every round.** Scoring cost four of six
  launches and its atomics contended heavily; the last round of every restart is
  still always scored, so the returned best is unchanged;
- **one thread per (edge, instance) instead of per (edge, state, instance).**
  The old mapping re-read both endpoint belief columns once for every state,
  Q times more traffic than needed. Each thread now loads both columns into
  registers once and does all Q² products from there;
- **one global read per value in the update.** The previous version re-read
  `local + unary` for the max pass, the sum pass and the write pass;
- **compile-time Q** through a template dispatch, so every loop bound is
  constant and unrolls, with `fmaxf` and predicated selects replacing branches.

Measured effect (80 nodes, q=8, 40 rounds × 4 restarts):

| batch | before | after |
|---:|---:|---:|
| 256 | 0.0225 ms | **0.0191 ms** |
| 16384 | 0.0434 ms | 0.0387 ms |
| 65536 | 0.0437 ms | 0.0416 ms |

**A 15% gain at small batch and 5% at large — and that small return is itself
the finding.** Register and branch work barely moves a kernel that is
bandwidth-bound, which is what experiment 36 predicted and what the ~180 GB/s
against a 448 GB/s peak confirms.

### Fused versus scatter, measured

The scatter path issues 2Q `atomicAdd`s per (edge, instance) — about 200M
read-modify-writes per round at batch 65536, roughly a third of all traffic.
A fused variant removes them entirely: one thread owns a node, gathers over its
incident edges through a CSR index, and does the softmax and belief write in the
same kernel — no accumulator buffer, no atomics, three launches collapsed into
one. The trade is that every table is then read from both endpoints.

Both paths pass the self-check and reach identical energies. The timing:

| batch | scatter | fused |
|---:|---:|---:|
| 1024 | **0.0273 ms** | 0.0303 ms |
| 16384 | **0.0387 ms** | 0.0426 ms |
| 65536 | **0.0419 ms** | 0.0505 ms |

**Fused loses here, by 11% to 20%.** With dense `q × q` tables the table read is
the dominant term, so doubling it costs more than the atomics it saves. That is
a property of this factor representation, not a verdict on fusion: for
**permutation factors** — where a "table" is q integers rather than q² floats,
the representation experiment 27 showed is 59× smaller at the dodecahedron's
q=60 — the doubled read is nearly free while the atomics saved are not, so
fusion should win there. That is a concrete prediction, and it is measurable
with the same binary once the permutation path is ported.

### Profiled on the device: divergence, occupancy, ILP, bandwidth

Instruction-level work only pays where instructions are the limit, so the next
step was to measure rather than keep tuning. Nsight Compute on the RTX 5060 Ti,
batch 4096:

| kernel | warp exec efficiency | occupancy | DRAM throughput | ILP |
|---|---:|---:|---:|---:|
| `edgeMessagesT` (dominant) | **32 / 32** | 95.45% | **96.01%** | 0.19 inst/cyc |
| `updateBeliefsT` | **32 / 32** | 94.85% | 93.31% | 0.34 inst/cyc |
| `argmaxAndUnaryT` | 32 / 32 | 94.26% | 91.44% | 0.32 inst/cyc |
| `pairwiseEnergy` | 32 / 32 | 89.42% | 66.48% | 0.30 inst/cyc |

Three of these settle open questions:

- **Divergence is zero.** `smsp__thread_inst_executed_per_inst_executed` is
  exactly 32 on every kernel — all 32 lanes of every warp active on every
  instruction. The branchless design (`fmaxf`, predicated argmax, no
  data-dependent control flow in a round) did what it was meant to.
- **The layout works.** 96% of peak DRAM throughput on the dominant kernel is
  what coalesced access looks like; a strided array-of-structures layout could
  not reach it.
- **Occupancy is not the limit** at ~95%, and **ILP is low by consequence, not
  by fault**: 0.19–0.34 instructions per active cycle means the SMs are waiting
  on memory, which is precisely what a kernel at 96% of bandwidth should look
  like.

**This is the ceiling for instruction-level tuning.** A kernel that is
divergence-free, ~95% occupied and at 96% of DRAM throughput has no room left in
its code — the only remaining lever is to *move less data*. That makes the
permutation-factor prediction above the concrete next step rather than an
aside: at the dodecahedron's q=60 a permutation factor is 59× smaller than the
dense table (experiment 27), and 59× less traffic is the one change that can
still matter here.

One honest note on two different bandwidth figures in this document: the ~180
GB/s computed earlier is end-to-end over a whole solve, including the scoring
kernels and the gaps between launches; the 96% here is the dominant kernel's own
sustained throughput while it runs. Both are correct measurements of different
things, and the gap between them is exactly the launch and scoring overhead that
`--energy-every` reduced but did not remove.

## Head-to-head on the GPU: annealing wins, and it exposes a confound

The parallelism argument so far was structural — projection's dependency depth
is the round count, annealing's is sweeps × variables, 180× longer — so the
next step was to put both on the same device, the same instances and the same
clock. A single-flip Metropolis kernel was added to the same binary
(`--anneal`), one thread per instance, and profiled alongside.

**Raw throughput (batch 16384, RTX 5060 Ti):**

| method | time | per instance | mean energy |
|---|---:|---:|---:|
| projection, 40 rounds × 4 restarts | 635.9 ms | 0.0388 ms | 5.204 |
| annealing, 90 sweeps | 168.7 ms | 0.0103 ms | 6.772 |

Annealing is **3.8× faster per instance** and reaches worse energy, so the fair
question is quality at matched wall-clock. Giving annealing the extra time:

| annealing sweeps | time | mean energy |
|---:|---:|---:|
| 90 | 168.7 ms | 6.772 |
| 180 | 337.1 ms | **5.183** |
| 360 | 674.2 ms | **4.105** |
| 540 | 1024.9 ms | **3.613** |

**Annealing reaches projection's energy (5.204) in 337 ms against projection's
636 ms — about half the time — and given equal time reaches 4.105 against
5.204, a 21% better solution.** On this device, in this regime, projection
loses.

Why the structural argument did not translate: depth bounds the latency of a
*single* solve, and a GPU running 16384 independent instances is not in that
regime at all. There, both methods are throughput-bound, and annealing simply
does far less work per instance — 57k FLOPs per sweep against projection's
709k per round, and projection is additionally bandwidth-bound reading dense
`q × q` tables while annealing touches a handful of values per move. Its
measured warp efficiency is 31.00/32, so the divergence I expected to punish it
costs about 3%, not the collapse the SIMT argument implied.

### The confound this exposes, stated plainly

Every CPU comparison in this repository ran projection as **vectorized NumPy**
against a simulated annealing baseline written as a **Python loop over nodes and
neighbours**. Those are not comparable implementations: the interpreter
overhead per annealing move is enormous, while the projection update is a
handful of array operations in C. The GPU comparison above is the first time
both algorithms have been written in the same compiled language at similar
effort — and the verdict reverses.

That casts doubt on the CPU quality-at-equal-time results against annealing in
experiments 22, 23, 26, 30, 31 and 32. They were run in good faith with matched
wall-clock and paired CIs, but matched wall-clock does not correct for one side
being interpreted. **The honest status of every projection-versus-annealing
comparison in this repository is now "unresolved pending a fair CPU
implementation."** Comparisons against loopy BP and ICM are affected less
severely — both are also vectorized NumPy — but the same question applies to
ICM, which is likewise a Python loop.

What survives unchanged: the kernel engineering results (zero divergence, 96%
of DRAM peak, 95% occupancy), the structural depth analysis as a statement about
single-solve latency, the working-set and residency measurements, and every
comparison against loopy BP. What does not survive is the claim that projection
beats simulated annealing on quality at equal cost. Establishing that would
require a compiled CPU annealing baseline of comparable quality to the compiled
projection kernel — which is now the most important open item in this
repository, ahead of any new domain.

### "Never trust the compiler" — tested at the SASS level

Two objections were raised against the kernel's addressing: that calling
`beliefIndex`/`tableIndex` per access adds call overhead, and that `v * Q` is
loop-invariant and should not be recomputed. Both are the right things to
suspect, so both were checked in the generated SASS rather than argued.

`edgeMessagesT<8>`, instruction mix:

| | FFMA | LDG | RED | IMAD | IADD3 | CAL |
|---|---:|---:|---:|---:|---:|---:|
| with index helpers | 128 | 82 | 16 | 64 | 201 | 1 |
| rewritten with walking pointers | 128 | 82 | 16 | 64 | 201 | 1 |

**Identical.** nvcc had already inlined the helpers and hoisted the invariant
`(v*Q)*B`; the rewrite changed nothing, and wall-clock confirmed it
(640.1 ms against 635.9 ms at batch 16384, inside run-to-run noise). The 64
remaining IMADs are `IMAD.WIDE`, which is simply how 64-bit addressing is
encoded on this architecture — not redundant index math.

The FFMA count is worth reading, though: exactly **128 = 2·Q²**, with no
register spills. That did **not** come for free — it exists because `Q` is a
compile-time template parameter and the loops carry `#pragma unroll`. Without
that the compiler emits a loop and spills the accumulators.

So the principle "never rely on the compiler" is right, and the way to act on
it is neither to trust it nor to distrust it but to read the SASS: on this
kernel it had already won the addressing argument and lost the unrolling one.
Source-level "optimizations" that are not verified at that level are as likely
to be theatre as improvement — this one was.

## Why not split the space and meet in the middle?

Splitting the variables in half and solving from both ends is a real method,
not a naive idea: it is meet-in-the-middle, and its general form — tree
decomposition, junction tree, bucket elimination — is the standard *exact*
algorithm for factor graphs. So the question is not whether it applies but what
it costs.

The cost is not set by the number of variables. It is set by the **separator**:
the variables the two halves share. Each half's optimum depends on how the
separator is assigned, so every one of its `q^|separator|` assignments must be
enumerated before either side can be solved. The best separator achievable over
all decompositions is the treewidth, and exact inference costs `q^(treewidth+1)`.

Measured on the instances this repository actually uses (experiment 37 —
spectral bisection for the literal "cut it in half" plan, min-fill elimination
for the treewidth bound):

| instance | vars | q | bisection separator | cost | treewidth bound | cost |
|---|---:|---:|---:|---:|---:|---:|
| synthetic frustrated packing | 80 | 8 | 30 | 10²⁷ | 27 | 10²⁵ |
| protein design 1AKI | 117 | 16 | 25 | 10³⁰ | 29 | 10³⁶ |
| protein design 1BDD | 59 | 16 | 15 | 10¹⁸ | 15 | 10¹⁹ |
| protein design 1CRN | 42 | 16 | 10 | 10¹² | 12 | 10¹⁶ |

**The separator, not the variable count, is the wall.** A balanced split of a
117-residue design instance leaves 25 shared variables, and enumerating their
10³⁰ assignments is worse than brute-forcing many smaller problems outright.
The treewidth bound says the same about the best possible decomposition rather
than one particular cut.

This is the same wall experiment 33 hit from the other side: after sound
dead-end elimination the residual space was 10²⁵–10⁴⁵ and only the
17-position structure could be proved. Both measurements are describing one
property of these graphs — long-range contacts destroy any small separator.

Where the idea does work is where the separator is small by construction:
chains and trees (separator 1), grids of bounded width, and the linear-chain
phase constructions of experiments 12–13, whose *constant bond dimension* is
precisely the statement that their separator does not grow with length. That is
the honest general rule — **sparse structure, not a cleverer choice of which end
to start from, is what makes meeting in the middle affordable** — and it is also
why these instances are worth attacking heuristically at all: a graph with a
small separator would simply be solved exactly, and there would be nothing to
benchmark.

## Correction: the GPU head-to-head was decided by my configuration, not the algorithms

The section above concluded that annealing beats projection on the GPU and that
this exposed a language confound in every CPU comparison. **The first half of
that is wrong and is retracted here.**

The projection runs in that comparison used **4 restarts**. Measuring the
anytime curve showed those restarts bought essentially nothing: 40 rounds × 4
restarts reaches 5.204 in 636 ms, while 40 rounds × **1** restart reaches 5.215
in 205 ms — the same energy for a third of the time. I had handed projection a
4× handicap and then reported the result as an algorithmic verdict.

Re-run with matched wall-clock and one restart (batch 16384, RTX 5060 Ti):

| wall-clock | projection | annealing | winner |
|---:|---:|---:|:--|
| ~207 ms | **5.215** | 6.236 | projection |
| ~347 ms | **4.560** | 5.126 | projection |
| ~620–676 ms | 4.100 | 4.105 | tie |

**Projection wins clearly at short and mid budgets and converges to a tie at
long ones.** Both are compiled CUDA, both on the same device, same instances,
same clock — this is the fairest comparison in the repository, and it favours
projection in the anytime regime.

What this changes about the confound warning:

- **Still valid as a methodological caveat.** The CPU benchmarks did run
  vectorized NumPy against Python-loop baselines, and matched wall-clock does
  not correct for that. A compiled CPU annealing baseline is still worth
  building.
- **No longer supported by evidence.** The claim that a fair compiled
  comparison *reverses* the verdict was based on this misconfigured run. With
  both compiled and both fairly configured, projection wins at short and mid
  budgets. The CPU results are therefore not shown to be wrong — only
  unconfirmed.

The lesson is the same one this repository keeps re-learning, now applied to
myself twice in one session: a benchmark result is a statement about the
configuration as much as about the algorithm, and the restart count is a
configuration. The anytime curve should have been measured before any verdict
was drawn from a single budget point.

## Body geometries: arrangement decides tractability, not the winner

Experiment 38 builds bodies at real 3D coordinates and derives contacts from
distance rather than drawing them at random: a **helix**, a **double helix**
with rung couplings, a **cone** of stacked rings, and the existing
chain-plus-random-contacts family as control. Mean degree, q, clash probability
and the table recipe are held fixed, so only the arrangement differs.

**The structural result is striking:**

| geometry | edges | mean degree | separator | treewidth |
|---|---:|---:|---:|---:|
| helix | 208 | 5.8 | **5** | **5** |
| double helix | 209 | 5.8 | **4** | **4** |
| cone | 226 | 6.3 | 7 | 13 |
| random (control) | 216 | 6.0 | **29** | **26** |

At the same density, a helical arrangement has a separator of 4–5 while the
random one has 29. By experiment 37's accounting that is the difference between
`q⁵ ≈ 3×10⁴` and `q²⁹ ≈ 10²⁶` — between an instance that is exactly solvable
and one that is not. **Arrangement moves the problem between complexity
classes.**

**The comparative result is the opposite: geometry is neutral.** Projection wins
against every baseline on every geometry, with confidence intervals excluding
zero throughout:

| geometry | projection | SA | icm | bp-tuned | vs SA |
|---|---:|---:|---:|---:|:--|
| helix | **6.41** | 9.27 | 10.85 | 14.76 | −2.86 [−3.71, −2.00] |
| double helix | **7.69** | 10.67 | 12.07 | 18.20 | −2.98 [−4.51, −1.46] |
| cone | **16.93** | 19.09 | 19.70 | 24.95 | −2.16 [−3.52, −0.80] |
| random | **8.86** | 12.96 | 13.14 | 15.22 | −4.10 [−5.63, −2.56] |

So the honest answer to the question the experiment was written for:
**arrangement does not decide who wins the heuristic race, but it decides
whether a heuristic is needed at all.** The cone is the intermediate case —
degree varies along its axis, and its treewidth (13) sits between the helices
and the random control, as its shape predicts.

**And a failed follow-up worth recording.** The obvious next step was to prove
optima on the helices, where treewidth 4–5 says exact inference costs about
`q⁶ ≈ 2.6×10⁵`. It did not work: dead-end elimination removed nothing (random
clash tables rarely make one state dominated in *every* neighbour
configuration) and the branch-and-bound timed out on all four instances,
leaving the full `10⁶⁵` space. The reason is not that the prediction is wrong
but that **the implemented exact solver does not exploit treewidth at all** —
DEE plus branch-and-bound is a pruning search, not a tree decomposition.
Realizing the prediction needs bucket elimination or a junction tree, which is
now the concrete route to the first proven optima on a real geometry family.

---

## Experiment 39 — the compiled fair harness, and the retraction it forces

Research-queue item 1 was the most important open question in this repository:
every CPU comparison here ran the projection solver as vectorized NumPy against
simulated annealing and ICM written as Python loops, so none of the CPU verdicts
were confirmed. `cpp/nspc_fair_bench.cpp` closes that item. All four methods are
implemented in one language, sharing one model generator, one CSR adjacency, one
PRNG, one energy function and one timer, and none is hand-vectorized.

The answer is that **the CPU verdicts do not survive.** Two separate confounds
were removed, and each moved the result on its own.

### First confound: the language

Compiled, at matched wall-clock, on the same geometry families as experiment 38:

| geometry | projection | annealing | icm | bp | at ~2.0 ms |
|---|---:|---:|---:|---:|:--|
| random | 8.27 | **7.00** | 11.55 | 43.27 | annealing ahead |
| helix | 9.72 | **8.14** | 12.88 | 37.93 | annealing ahead |
| dna | 8.27 | **7.00** | 11.55 | 43.27 | annealing ahead |
| cone | 26.57 | 26.74 | 29.05 | 80.70 | tie |
| cylinder | 27.67 | **27.15** | 30.10 | 80.53 | tie |
| cylinder-interior | 16.51 | **15.50** | 19.75 | 68.62 | annealing ahead |
| ellipsoid | 20.99 | **20.95** | 24.60 | 65.46 | tie |

Experiment 38 reported projection ahead of annealing by 2.2–4.1 energy on these
same families. Compiled, that margin is gone: annealing is level or ahead
everywhere. The margin was the interpreter, exactly as queue item 1 suspected.

Only the ranking against ICM and BP survives — projection beats both on every
geometry, and BP remains far behind on all of them.

### Second confound: the question being asked

The table above is still a fixed-work comparison, and a fixed-work comparison
cannot report failure. Re-run as time-to-solution — target set at a stated gap
above the best value *any* method reaches at large budget, every method starting
from a measured-equal base budget and doubling on failure, wasted attempts
charged — the picture changes again and much harder. Twelve instances per
geometry, 200 ms deadline, 5% gap:

| geometry | projection solved | annealing solved | icm solved | bp solved |
|---|---:|---:|---:|---:|
| random | 5/12 | **12/12** | 1/12 | 0/12 |
| helix | 7/12 | **12/12** | 0/12 | 0/12 |
| dna | 5/12 | **12/12** | 1/12 | 0/12 |
| cone | 10/12 | **12/12** | 3/12 | 0/12 |
| cylinder | 8/12 | **12/12** | 3/12 | 0/12 |
| cylinder-interior | 10/12 | **12/12** | 1/12 | 0/12 |
| ellipsoid | 9/12 | **12/12** | 4/12 | 1/12 |

PAR10 — unsolved instances charged ten deadlines, so no method can look fast by
failing — separates them by two to three orders of magnitude: annealing 2.7–9.3
ms against projection 340–1173 ms. And the third axis goes the same way:

| method | working-set bytes at n=72, q=8 | relative |
|---|---:|---:|
| annealing | 576 | 1× |
| icm | 640 | 1.1× |
| projection | 9,856 | **17×** |
| bp | 32,608–42,848 | 57–74× |

This is the axis the project was counting on. The hoped-for shape was "slightly
slower, far cheaper in memory"; the measured shape is the reverse — projection
is slower to solution, solves fewer instances, and costs 17× the memory, because
it carries dense beliefs and per-variable accumulators where annealing carries
one integer per variable.

At a 2% gap the ordering is unchanged.

### What is retracted and what is not

**Retracted:** every CPU claim of projection beating simulated annealing on
synthetic families — experiments 22, 23, 26, 30, 38. Those margins are
attributable to comparing compiled NumPy against interpreted loops, and they do
not reproduce when both are compiled.

**Not retracted, but now unconfirmed:** the real-data result (experiment 32,
protein design) and the real-data tie (experiment 31, PDB packing). Those
families are not in the C++ harness yet, and it would be as wrong to retract
them on untested grounds as it was to publish the synthetic ones on untested
ones. Porting the protein-design generator is now the highest-value open item,
because it is the only place a win might survive.

**Unaffected:** projection over ICM and BP, which holds under both protocols and
in compiled form; the structural results of experiments 27, 37 and 38 (treewidth,
separators, geometry moving instances between complexity classes), which measure
properties of the problems and not of any implementation; and the GPU results,
which were compiled on both sides — though those used the fixed-work protocol
and should be re-run against time-to-solution.

The methodology that was supposed to catch this is now written down as
`docs/MEASUREMENT_STANDARD.md`, together with the three occasions on which it
was violated.

---

## Experiment 40 — B1, the fused projection-and-quantize kernel

The register's core operation reads `N` bodies along a query direction and keeps
only a ternary symbol. The float score is consumed by a threshold and by nothing
else, so the bridge under test is whether it needs to exist at all: a GEMM writes
four bytes per pair and a second pass reads them back, while a fused kernel
writes two bits and never touches memory in between.

Baseline is cuBLAS plus a quantize pass — better code than anything written
here, so the comparison is handicapped against the fused kernel. Both paths
produce identical bitmasks, checked against a CPU reference in double precision.
RTX 5060 Ti, 262,144 bodies, 1024 queries, median of 7.

| D | simple ms | blocked ms | cuBLAS+quantize ms | speedup | disagreements |
|---:|---:|---:|---:|---:|---:|
| 3 | 1.37 | **1.14** | 11.57 | **10.17×** | 0 |
| 16 | 2.08 | **2.19** | 12.71 | **5.79×** | 0 |
| 32 | 3.88 | **4.86** | 13.99 | **2.88×** | 0 |
| 64 | 20.37 | **8.65** | 16.48 | **1.91×** | 0 |
| 128 | 40.56 | **15.80** | 21.65 | **1.37×** | 0 |
| 256 | 80.85 | **30.34** | 34.44 | **1.14×** | 0 |
| 384 | 121.11 | 45.28 | 48.07 | 1.06× | 0 |
| 512 | 161.38 | 59.65 | 62.20 | 1.04× | 0 |
| 768 | 241.86 | 89.38 | 92.92 | 1.04× | 29 |

**B1 is confirmed, with a boundary.** The saving is the score matrix — a fixed
`2·Q·N·4` bytes — while the arithmetic grows with `D`, so the advantage decays
as `1/D`: decisive below 32 dimensions, useful to 128, and neutral past 384.
Reporting the neutral region is the result as much as the 10× is.

**Two columns, because the first version measured the wrong thing.** The simple
kernel carries 8 queries per block and therefore re-reads the entire axis matrix
128 times; at `D ≥ 64` that is 17 GB of traffic and it lost to cuBLAS. That was
blocking, not fusion. The blocked kernel — 128 bodies × 128 queries per block,
64 accumulators per thread, ballot as the packing step — fixes it, and both are
kept so the two effects stay separable: simple → blocked is blocking, blocked →
cuBLAS is fusion. The traffic accounting was corrected at the same time; it had
counted the axes once and understated the kernel's own traffic more than
hundredfold, which was precisely the quantity that explained the result.

At `D = 768` the blocked kernel matches cuBLAS's GEMM time to within 0.5%
(89.38 against 89.82 ms), so the residual 1.04× is the removed quantize pass
alone. The 29 disagreements there are scores landing within float rounding of
the band; they are reported rather than tolerated.

Sustained 73 GB/s against roughly 448 GB/s of peak says the kernel is bound by
the ballot chain and by register pressure rather than by memory, so headroom
remains — but it is not needed for the claim, which is already made against the
strongest available baseline.

### Experiment 40b — how it scales

Same kernel, `D = 3`, 1024 queries, RTX 5060 Ti, median of 5:

| bodies | blocked ms | readings/s | baseline traffic it avoids | baseline runnable? |
|---:|---:|---:|---:|:--|
| 1,048,576 | 5.08 | 2.11×10¹¹ | 8.9 GB | yes, 9.2× slower |
| 4,194,304 | 20.33 | 2.11×10¹¹ | 35.5 GB | **no — 17 GB score matrix** |
| 16,777,216 | 93.72 | 1.83×10¹¹ | 141.9 GB | **no — 69 GB score matrix** |
| 67,108,864 | — | — | — | output masks exceed 16 GB |

Time is linear in the number of bodies to 4× within 0.2%, and 183–211 billion
readings per second throughout. For scale, the same GPU does 2.3 billion affine
point additions per second in UltrafastSecp256k1 — a projection reading is about
two orders cheaper than an elliptic-curve point addition, which is what one
should expect from a three-element dot product.

**Past four million bodies the baseline cannot be run at all.** cuBLAS needs the
full score matrix — 17 GB at 4M bodies, 69 GB at 16M — on a 16 GB card. The
fused kernel never materializes it. This is the memory argument in its sharpest
form: not "cheaper", but the difference between a workload that runs and one
that does not.

The 16M row is where the fused kernel itself starts to be limited, and by its
output rather than its state: the ternary masks are 4 GB while the bodies are
only 201 MB. At 64M bodies the masks alone exceed the card. Output size is a
function of the query batch, so it shards by batching queries — unlike the score
matrix, which is not optional for the two-pass route.

---

## Experiment 41 — weight, and what gravity actually adds

The question: take the register's coins and give them mass — two coins identical
in size and shape but different in weight, with both a geometric and a
gravitational relation between them. What does the system gain?

`cpp/nspc_weighted_dynamics.cpp`. Every derivation below was independently
refereed by five adversarial verification agents instructed to refute; four
verdicts CONFIRMED, one CORRECTED, and the correction is recorded at the end
because it matters more than the confirmations.

### Three structural results, one of them a null

**1. Uniform mass buys nothing — and the null is load-bearing.** A coin pivoted
at its center of mass feels zero torque in a uniform field regardless of its
mass (verified over an explicit mass grid: residual 2e-17), and torque-free
dynamics depend only on inertia *ratios*, which are density-independent. So two
coins identical in shape but different in uniform mass read identically AND
move identically: the equivalence principle makes uniform mass invisible to
this machine, statically and dynamically.

**2. Displaced weight is a programmable Born rule.** A weight at offset delta
along the face axis makes face probabilities Boltzmann-weighted solid angles:
P(face) ~ area x e^(-E/kT). Langevin simulation against closed-form quadrature
(referee-confirmed reduction to a 1-D integral):

| beta*eps | P(up) | P(rim) | P(down) |
|---:|---:|---:|---:|
| 0 | 0.322 | 0.357 | 0.322 |
| 1 | 0.141 | 0.310 | 0.549 |
| 4 | 0.004 | 0.072 | 0.924 |

Measured matches quadrature within 4 sigma at all temperatures. Geometry sets
the support, weight sets the odds — two independent dials where the static
register had one. (The sampler check initially failed; the bug was in the
*reference* — a missing g*delta factor gave the quadrature a 4x stronger bias
than the simulation. The self-check caught it before anything was recorded.)

**3. Displaced weight is what makes orientational coupling exist at all.** Two
uniform coins attract center-to-center: a monopole force at the pivots, zero
torque — their orientations do not interact. Expanding the interaction between
the offset weights (referee-verified): the O(delta/s) term is separable (a
local field), and the first term coupling both orientations is dipole-dipole at
O(delta^2/s^3): E ~ -(lambda m^2 delta^2/s^3)[n1.n2 - 3(n1.x)(n2.x)]. **The
weights are not decoration on the coupled pair — they are the reason it is
coupled.**

### The coupling is a correlation dial, and it saturates

Cramer's V between the two coins' ternary readings (fixed reading direction, so
marginals are pinned and any association is the coupling's):

| lambda | V | note |
|---:|---:|---|
| 0 | 0.012 | independent (finite-sample floor) |
| 1 | 0.049 | |
| 4 | 0.158 | 9.8 sigma above floor |
| 8 | 0.078 +- 0.030 | **frozen** — pair locks, variance dies |

The dial runs independent -> correlated -> frozen, which is the expected phase
behavior; at lambda=8 the mixing time exceeds the run and the association
statistic collapses for lack of variance, reported as observed.

At T = 0 the pair's relaxation finds its ground state exactly (64 random starts
vs a 160,000-point grid: both -6.020870, energy monotone) — the physical
annealing this system does natively.

### Mass is readable through time

Shape-identical coins, identical static threshold (0.357), Earth-bias pendulum:

| m_add | omega measured | omega predicted |
|---:|---:|---:|
| 1 g | 11.2798 | 11.2798 |
| 2 g | 15.4580 | 15.4580 |
| 4 g | 20.6386 | 20.6386 |

Projection cannot see mass; the spectrum separates it cleanly. Observation
gains a time axis.

### The hardware audit (all referee-confirmed)

| term | energy | vs kT | period |
|---|---:|---:|---:|
| Earth-field bias | 9.8e-5 J | 2e16 | 0.41 s |
| coin-coin gravity | 4.3e-16 J | **1e5** | **54 hours** |
| magnet pair (same 1/s^3 form) | 2.6e-6 J | 6e14 | 2.5 s |

Real gravitational orientational coupling between desk-scale weighted coins is
NOT drowned by thermal noise — it beats kT by five orders — but it oscillates
on a two-day period (Cavendish territory). Magnets deliver the same
dipole-dipole orientational algebra ten orders of magnitude stronger. So:
**Earth gravity is the field term, usable at Hz; body-body gravity is the
model; magnets are the implementation.**

### The correction, which matters most

The novelty referee returned CORRECTED, on two counts.

**Prior art.** The physical device — pivoted weighted bodies, dipolar 1/s^3
coupling, damped thermal relaxation, non-destructive readout — is essentially
Ewing's model of ferromagnetism (1890), continued today as artificial spin ice
(Wang 2006, Farhan 2013, used for computing by Gartside 2022) and p-bits
(Camsari 2017, Borders 2019). The offset weight is the standard Ising local
field h_i; the projection readout has torsion-balance and optical-lever
heritage (1826); ternary dead zones go back to Setun (1958). What is left is
the engineering conjunction — a gravity-analog annealer whose ternary dead zone
is a geometric parameter of the storage body itself — not a new paradigm.

**The capacity law needs a sharper statement.** The (N^2)^k law counts distinct
*outputs* of the query map, and the measurement (477 ~ 22^2 at N=2) stands. But
those words are generated by 2N parameters, so they are not independent
information: one body read along D directions has its axis localized only to
one of O(D^2) cells of the sphere — about 2 log2(D) bits per body, never 3^D.
The referee's analogy is exact: D comparators on one voltage give D+1 levels,
not 2^D. So the law must be stated as: **exponentially many distinct readings,
polynomially much extractable information.** The exponential is real for uses
that consume readings (hashing, sampling, sketching — many distinct functions
from few parameters); it is not storage, and the earlier comparison to quantum
state ("N^{2N} words") overstated it. Corrected in QUANTUM_CORRESPONDENCE.md.

---

## Experiment 42 — does the relational representation compute?

The question the project owner posed, in its sharpest form: take ONE
optimization task, run it through a binary representation and through a
geometric relational one (bodies with phases, couplings, mass), and measure —
transitions, operations, memory, time, scaling with N. Not "does it resemble
quantum", but "is there a computational resource in the relations". And the
sequence: physical intuition -> minimal mathematical model -> CPU experiment ->
measurement -> hardware hypothesis.

`cpp/nspc_relational_bench.cpp`. Task: Ising ground state, J in {-1,+1}, two
families (random 3-regular; geometric 3-NN in the unit square), N in
{64, 256, 1024}. Three solvers in one file sharing generator, PRNG, energy,
timer: BINARY (single-flip Metropolis, experiment 39's champion), RELATIONAL
(Kuramoto gradient flow with SHIL binarization and per-node mobility — the
oscillator-Ising-machine scheme), PACKED (identical dynamics, 16-bit phases,
4096-entry integer sine table).

**The design was adversarially refereed BEFORE the scored run** — three agents
hunting fairness holes, dynamics errors, and metric gaps. All three returned
FLAWED, and four load-bearing fixes were applied before scoring: an equal
frozen 9-configuration tuning budget per solver family on held-out instances
(the binary schedule was a tuned incumbent, the oscillator's a guess); a
target floor of one energy quantum (below it, "within 1%" silently meant
"exactly optimal" at N=64); double-buffered state counted at its true size;
the ablation renamed from inertia to mobility (first-order dynamics carry no
momentum). The dynamics referee also confirmed independently: the gradient
flow is sign-correct as fixed, dt=0.1 is stable on 3-regular, the schedule is
standard OIM practice and not a strawman, and sign(cos th) is the standard
readout.

Two bugs the self-check caught before any result was recorded: the gradient
sign was inverted (phases converged to +-pi/2, where the readout carries no
state — 0/64 binarized), and the packed variant inherited it.

### The verdict, tuned and refereed

Time-to-target, target = best-any-solver + max(1%, one quantum), equal
measured base budgets, doubling escalation, deadline scaled with N:

| family | N | binary ms | relational ms | packed ms | binary advantage |
|---|---:|---:|---:|---:|---:|
| random3 | 64 | 0.12 | 6.0 | 4.0 | 48x |
| random3 | 256 | 1.9 | 99.5 (7/8) | 63.3 | 53x |
| random3 | 1024 | 14.9 | 1530 | 251.8 | 102x |
| geometric | 64 | 0.05 | 3.3 | 2.3 | 65x |
| geometric | 256 | 4.8 | 114.4 | 82.9 | 24x |
| geometric | 1024 | 10.7 | 447.2 | 99.0 | 42x |

And the deeper number: binary needs FEWER passes too (224 vs 1016 at N=64;
992 vs 4088 at geometric-256). The narrowing curve agrees — binary is ahead at
every checkpoint until both plateau. So the relational pass does not process
more per pass; it processes less, and costs more.

**The hypothesis "one relational transformation carries the equivalent of
thousands of classical candidates" is refuted on this task, on CPU.** The
relational representation lost on every axis measured: wall-clock (24-102x),
passes, memory (16 bytes/node vs 1), and reliability (one N=256 timeout).

### What survives

- **The 16-bit packed variant preserves the dynamics** (self-checked within
  noise of float) and runs 2-6x faster than float — a real precision-
  robustness result: the phase dynamics need no more than 16 bits and an
  8 KB sine table. That is a statement about hardware cost, not about
  algorithmic advantage.
- **Mobility ablation** (geometric, N=256): uniform -312, degree-scaled -308,
  random ladder -298. Heterogeneous mobility HURT here. The "heavy body =
  stable attractor" intuition found no support in first-order dynamics; an
  inertial (second-order) test remains open.
- **The three-level program stands, with level 1 now answered.** Software
  geometry (level 1) shows no representational advantage on CPU: simulating
  the physics costs more than searching directly. The case for levels 2-3
  (oscillator arrays, magnetic/spintronic substrates) must therefore rest
  entirely on physics doing the update in parallel physical time — which is
  exactly where the Ising-machine field operates, and exactly what a CPU
  simulation cannot show. A hardware hypothesis is not refuted; a software
  shortcut to it is.

### Scope limits (referee items not implemented, recorded so the claim stays
inside its evidence)

8 instances per cell and a single seed per instance (thin statistics, no CIs);
three N points (no scaling-exponent fit claimed); no adversarial families
(triangle-dense frustration that breaks XY rounding; tall-barrier instances
that break single-flip); passes are dt-dependent and reported only as a
diagnostic, wall-clock is the metric; best-known defined by the solvers under
test, no exact reference at N=64. The conclusion is therefore scoped to:
sparse local Ising families, CPU execution, these three solvers.

---

## Experiment 42b — the adversarial families, and the verdict that flipped

Experiment 42's referees demanded instance families chosen AGAINST each side,
more statistics (25 instances per cell, up from 8), a 4-point scaling read, and
a true second-order inertia test. All four are now measured.

**Triangle-dense frustration** — n random triangles, every edge
antiferromagnetic; odd cycles force 120-degree XY compromises whose rounding is
the continuous side's known weakness. Prediction: hurts relational. Confirmed:
binary solves every instance in 32 passes and 0.03-0.5 ms at every size —
20-300x ahead. The relational side still solves 25/25 but pays its predicted
penalty.

**Planted barriers** — clusters of 8 as complete ferromagnetic graphs in a
cycle, adjacent clusters joined by two antiferromagnetic edges. A cluster
locked with the wrong sign must move eight spins through a ~14-unit barrier
each; single-flip acceptance at the tuned temperatures is ~e^-9 or worse.
A continuous phase cluster rotates COHERENTLY: internal edges cost nothing
during a rigid rotation, only the two weak external edges vary. Prediction:
breaks binary. Confirmed — completely:

| N | binary | relational | packed | inertial |
|---:|---:|---:|---:|---:|
| 64 | **0/25** | 25/25, 1.0 ms | 25/25, 2.4 ms | 25/25, 1.1 ms |
| 256 | **0/25** | 25/25, 68.9 ms | 25/25, 5.3 ms | 25/25, 62.6 ms |
| 1024 | **0/25** | 25/25, 137.5 ms | 25/25, 25.9 ms | 25/25, 252.3 ms |

**Binary solved zero of seventy-five instances** at a deadline 10-20x its
usual solve time (PAR10 10,000-20,480 ms against packed's 2.6-22.8 ms). This
is experiment 40's argument in a new domain: not "faster", but the difference
between a method that works and one that does not.

So the full map, all cells 25 instances, tuned, refereed:

| family | landscape character | winner | margin |
|---|---|---|---:|
| random 3-regular | sparse local | binary | 24-102x |
| geometric 3-NN | sparse local | binary | 24-65x |
| triangle-frustrated | odd-cycle compromises | binary | 20-300x |
| **planted barriers** | **collective moves required** | **relational** | **infinite (0/75 vs 75/75)** |

**The corrected conclusion.** Experiment 42's null stands where it was scoped —
on landscapes navigable by local moves, simulating relations is pure overhead.
But the relational representation carries a CAPABILITY the binary one lacks:
a coherent collective move, for free, because rotating a locked cluster
together costs nothing in the continuous space while costing an exponential
barrier in the binary one. On landscapes that require that move, the
relational representation is not faster — it is the only one of the two that
works. That is a computational resource, located and measured.

**Inertia: refuted twice more.** The second-order solver (momentum, tuned
gamma, equal 9-config tuning budget) never beat first-order relational — equal
on barrier-64, 2x worse at barrier-1024, 6x worse on random3-64 — and the
mobility ablation extended to true inertia agrees (inertial uniform -306 vs
first-order uniform -312). The coherent cluster rotation comes from the
continuous phase itself, not from momentum. The "heavy body as stable
attractor" hypothesis is now negative under both first- and second-order
dynamics.

**Scaling (random3, 25 instances, time-to-target):** binary grows x3.8-4.4 per
doubling of N (~N^2 for this target schedule); relational grows faster and is
censoring-contaminated (one timeout at 256 and 512 each), so no clean exponent
is claimed for it.

**The missing baseline, named so this result is not oversold:** binary
annealing WITH cluster moves (Swendsen-Wang, Houdayer, ICM) would likely solve
the barrier family — collective moves can be bolted onto the binary
representation algorithmically. The honest statement is: the relational
representation gets them natively from its geometry, the binary one needs them
designed in by hand per problem structure. Measuring against a cluster-move
binary baseline is the next referee item.

---

## Experiment 43 — the barrier itself, measured

Experiment 42b showed a ranking flip; this one measures the mechanism. The
claim under test, fixed before the run: the binary representation sees a
VOLUME barrier (flipping a cluster of k means passing through states where it
is partly broken, cost ~ W_int*k^2/2 for dense clusters), while the relational
representation sees only a BOUNDARY barrier (a rigid rotation keeps every
internal difference theta_i - theta_j constant, so only the boundary coupling
varies — and at the planted trap the boundary term is at its maximum, so the
continuous landscape is a ridge there, not a well: predicted barrier ~ 0).

`cpp/nspc_barrier_mechanism.cpp`. Two clusters, planted in the trap, and the
measured quantity is B = max_t E(S_t) - E(trap) along successful escape
trajectories — on the Ising energy for binary, and on the coupling energy
(which equals the Ising energy at binarized phases, so the scales are
commensurate) for relational. Binary gets a temperature grid and reports its
best temperature. 25 seeds per cell.

One methodological event first: the initial run used a flat dt = 0.1, which at
k = 32 (weighted degree 31) is dt*lambda ~ 3.7 — the unstable Euler regime —
and the "barriers" measured there were integrator explosions. This is
precisely the hole the dynamics referee of experiment 42 named in advance
("make dt instance-aware"). Fixed with dt = min(0.1, 1.5/(2Ks + max weighted
degree)), step budget rescaled to equal simulated time; the contaminated
cells changed completely.

### The barrier table (stable integrator)

| axis | config | binary escapes | B_binary | predicted | relational escapes | B_relational |
|---|---|---:|---:|---:|---:|---:|
| size | k=4 | 25/25 | 4.0 | 8 | 25/25 | **0.25** |
| size | k=8 | 25/25 (T=2.4) | 30.0 | 32 | 25/25 | **1.05** |
| size | k=16 | **0/25** | — | 128 | 8/25 | **2.98** |
| size | k=32 | **0/25** | — | 512 | 0/25 | — |
| W_int | 2 | **0/25** | — | 64 | 25/25 | **1.63** |
| W_int | 4 | **0/25** | — | 128 | 25/25 | **2.30** |
| W_b | 2 | 25/25 | 28.0 | 32 | 25/25 | 0.84 |
| W_b | 4 | 25/25 | 16.0 | 32 | 25/25 | 0.58 |
| topology | ring k=8 | 25/25 | **2.0** | 4 | 25/25 | 0.49 |
| topology | ring k=32 | 25/25 | **2.0** | 4 | **0/25** | — |

**The volume law, confirmed.** Binary's measured barrier tracks the
prediction (30 vs 32 at k=8, requiring T=2.4 to cross), and beyond k=8 the
volume barrier is a wall: zero escapes at k=16 and k=32, and zero at every
increased W_int. The internal coupling is the barrier for binary.

**The boundary law, confirmed.** The relational barrier is 0.25-3 across the
entire table — independent of k from 4 to 16 and, decisively, independent of
W_int from 1 to 4 while binary went from barely-crossing to dead. The
internal coupling does not appear in the relational barrier at all, because
rigid rotation never breaks an internal relation. Sharper than predicted: the
trap is a ridge of the continuous landscape, so escape is downhill from the
first step.

**And the honest boundaries of the mechanism, both directions:**

- Binary is FINE on ring clusters at any k (B = 2.0, flat: a flipped arc is
  two domain walls). The volume barrier is a property of cluster
  CONNECTIVITY, not of clusters per se.
- Relational fails ring k=32 (0/25, numerically stable): a sparse ring is
  FLOPPY — it twists as spin waves instead of rotating rigidly. The collective
  coordinate exists only when internal connectivity makes the cluster stiff.
- Relational also fails complete k=32 under this fixed schedule: the boundary
  torque (2 edges) has to turn inertia-of-k phases, so rotation time grows
  with k and the Ks ramp pins before rotation completes. A slower ramp would
  presumably recover it; not measured, not claimed.

So the mechanism statement, now with measured limits: **the relational
representation replaces a volume barrier with a boundary barrier exactly when
the cluster is stiff (dense internal coupling) and the schedule leaves time
for the rotation; the binary representation is immune to cluster size exactly
when the interface is low-dimensional (rings).** Neither is universal; the
two failure modes are complementary and both were measured.

### Discovery: nobody told it what a cluster is

Irregular instances: cluster sizes drawn from [4,16], ragged internal
connectivity (p = 0.7), 30% hierarchical clusters made of two dense halves
bound by exactly two weak edges, ring-of-clusters boundary. The relational
dynamics runs from random phases; at mid-run checkpoints the circular
concentration R = |mean e^{i theta}| is computed over each PLANTED cluster
against matched random node sets:

| checkpoint | R over planted clusters | R over random sets |
|---:|---:|---:|
| step 512 | 0.87-0.91 | 0.33-0.37 |
| step 1024 | 0.89-0.93 | 0.29-0.33 |
| step 2048 | 0.94-0.96 | 0.26-0.31 |

Across all six instances the dynamics rigidified exactly the planted
clusters — three times above the null — having been told nothing but the
couplings. The collective coordinates are discovered, not designed. And on
these irregular instances the relational side also wins the solve: final
energy better on 5 of 6, tied on 1, at equal pass counts (a pass costs more
for the relational side; the time-matched comparison on regular barriers is
experiment 42b's).

### What this adds up to

Computation was gained by changing the geometry of the search space, not by
searching faster: the discrete transition that costs W_int*k^2/2 in the
binary representation is a downhill continuous path in the relational one.
The inertia results (42b) already showed the gain is not momentum; this
experiment shows it is not luck either — it is the barrier, measured, with
the law it obeys and the two regimes where it stops obeying it.

---

## Experiment 44 — two invariants, one phase diagram

Experiment 43 left two conjectured invariants: the binary barrier should be
governed by the cluster's CUTWIDTH (the internal edges that must be broken
under the best flip ordering), and the relational side by SPECTRAL STIFFNESS
W_int*lambda2 (the rigid rotation is the Laplacian's exact zero mode; lambda2
prices the cheapest way to bend). This experiment varies them independently —
five internal topologies (complete, ring, random 4-regular, dumbbell, grid),
three sizes, coupling ratios and schedule time — and tests whether success
collapses onto two dimensionless axes:

    X = W_int * lambda2 / W_b        (rigidity against boundary shear)
    Y = T_sim * b * W_b / k          (rotation time actually available)

The dumbbell is the deliberate stress test: cutwidth high (two dense halves),
whole-cluster lambda2 low (soft hinge). lambda2 and the cutwidth estimate are
self-checked against closed forms (K_k, C_k exact).

### The binary invariant: cutwidth, confirmed as the variable

| topology | k | cutwidth est | measured B |
|---|---:|---:|---:|
| ring | 8 | 2 | 2.0 |
| ring | 32 | 2 | 2.0 |
| complete | 4 | 4 | 4.0 |
| dumbbell | 8 | 4 | 4.0 |
| grid | 9 | 4 | 6.0 |
| grid | 16 | 5 | 14.0 |
| regular4 | 8 | 6 | 8.0 |
| regular4 | 16 | 10 | 24.0 |
| complete | 8 | 16 | 30.0 |
| dumbbell | 16 | 16 | 44.0 |

Sorted by cutwidth, the measured barrier is monotone with it across all five
topologies — rings stay flat at 2 while size quadruples, dense clusters grow,
and the dumbbell (highest B at its cutwidth) is exactly the high-cutwidth
construction it was designed to be. The constant is NOT universal:
B/(2*W*cw) ranges from 0.5 to 1.4, because finite-temperature Metropolis does
not follow the optimal ordering. The honest statement: cutwidth is the right
complexity variable for the binary barrier; the prefactor is schedule-
dependent.

### The relational phase diagram: the collapse holds, and it is smooth

70 configurations, 25 seeds each. Three findings.

**1. At fixed (k, Y), success is monotone in X across every topology —
including the dumbbell.** At k=16, Y=102.4: ring (X=0.15) 12/25, dumbbell
(X=0.20) 20/25, grid (X=0.59) 22/25, regular4 (X=1.20) 25/25, complete (X=16)
25/25. At k=32, Y=204.8: ring (X=0.04) 4/25, dumbbell (X=0.11) 18/25, grid
(X=0.27) 18/25, regular4 (X=0.57) 25/25, complete (X=32) 24/25. One mild
inversion (grid 22 vs a ring variant 25 at higher X) sits within binomial
noise. The dumbbell did NOT break the law: its success sits exactly where its
whole-cluster lambda2 puts it. The stress test was survived.

**2. Softness is not a wall — it is a time multiplier.** Floppy rings still
escape given enough schedule: ring k=16 goes 0 -> 12 -> 25 out of 25 as Y
grows 25.6 -> 102 -> 410; even ring k=32 at X=0.038 reaches 4/25 at Y=205.
The success boundary in the (X, Y) plane is a smooth trade — required Y grows
as X falls — not a rigidity cliff. Spin waves anneal out; they just cost time.

**3. At stiff X, the Y threshold is shared across k within grid resolution.**
Complete clusters solve at Y >= 51 (k=8), fail at 25.6 and solve at 102
(k=16), fail at 51 and solve at 205 (k=32): a single threshold band
Y* ~ 50-200 covers all sizes once the rotation-time normalization b*W_b/k is
applied — the normalization is doing real work. Resolution is the 4x step of
the Y grid; a mild residual k-dependence inside that band cannot be excluded.

Coupling-ratio checks land consistently: doubling W_int (X: 0.15 -> 0.30)
lifts ring-16 from 12/25 to 25/25; halving X by doubling W_b hurts grid-16
(22 -> 17) even though Y doubles — where rigidity binds tighter than time,
the diagram says so.

### The law, as measured

Within a 4x grid resolution and 25-seed statistics: **relational escape is
governed by the two dimensionless numbers (X, Y), largely independent of
topology identity; the boundary is smooth, with required time rising as
rigidity falls. Binary escape is governed by cutwidth.** A designer choosing
a coupling graph now has the two numbers to compute in advance — which is
what turns the benchmark results of 42b into a predictive statement: given a
transition's cluster graph, compute W_int*lambda2/W_b and the available
T*b*W_b/k, and the diagram says which representation can make the move.

Caveats kept in view: the Y threshold band spans a factor ~4 (grid
resolution); the collapse is tested on two-cluster escapes, not on full
multi-cluster landscapes; the cutwidth estimate is a greedy upper bound
(exact on K_k and C_k, heuristic elsewhere); 25 seeds per cell.

---

## Experiment 45 — the full landscape: the law survives, blurred; the sequence self-organizes

The phase diagram of experiment 44 was established on single two-cluster
escapes. This experiment asks the two questions that decide whether it is a
mechanism theory or a toy: does the per-cluster law keep predicting when many
heterogeneous clusters interact, and can the dynamics self-organize a
SEQUENCE of collective moves, where each move creates the coordinate for the
next? `cpp/nspc_multicluster.cpp`, self-checked (ground energies analytic,
the cascade trap strict for single flips, field handling identical across
representations).

### Prediction on a heterogeneous ring (out of sample)

Ten clusters — complete-8, regular4-16, ring-16, grid-16, dumbbell-16, twice
each — antiferromagnetically coupled in a ring. Per-cluster resolution rates
(gauge-fixed against the alternating ground), 25 seeds:

Three findings, in decreasing strength:

**1. Binary's per-cluster failures are FROZEN; relational's dissolve with
time.** From 2048 to 32768 passes, binary's worst clusters do not move:
dumbbell #9 goes 0.48 -> 0.44 -> 0.44, complete #5 goes 0.48 -> 0.52 -> 0.52
— locked wrong, schedule-independent, exactly what a volume barrier predicts
at the landscape level. Every relational cluster rises toward 0.88-0.96. At
32768 passes the relational side resolves 0.84-0.96 everywhere while binary
spans 0.44-0.96 with permanent defects.

**2. The time-response signature of the law holds: schedule lifts the low-X
clusters most.** Ring clusters (X = 0.15): 0.52/0.80 -> 0.76/0.84 ->
0.84/0.96 across the three schedules; dumbbells (X = 0.20): 0.60-0.72 ->
0.80-0.88 -> 0.88-0.92; stiff completes start high and plateau. Softness
behaving as a time multiplier — the diagram's central claim — survives the
multi-cluster setting.

**3. The strict X-ordering at fixed schedule blurs.** The two ring clusters
(identical X) resolve at 0.52 and 0.80 at the shortest schedule: a cluster's
outcome depends on its neighbors' state, not only on its own invariants.
Honest statement: in interacting landscapes the per-cluster (X, Y) law holds
as a tendency and as a time-response signature, not as the crisp monotonicity
of the isolated case. Frustration migrates; the invariants do not see that.

### The cascade: a self-organized sequence of collective moves

A chain of eight complete-8 clusters, all planted wrong, ferromagnetically
chained, with only cluster 0 held by a local field. Every cluster is a
strict single-flip local minimum (verified by enumeration), so binary cannot
begin. Cluster j feels net torque only after cluster j-1 has flipped: the
solution IS a sequence, and no step of it is programmed.

    relational: 16/25 complete cascades      binary: 0/25

Median last-flip step per cluster along successful cascades:
0 -> 202 -> 368 -> 469 -> 428 -> 412 -> 618 -> 699. A temporally ordered
front from the anchored end — with a mid-chain plateau (clusters 3-5 flip
nearly together in some runs: once two neighbors are down, the middle
nucleates concurrently rather than strictly serially). The order is
self-organized, not strictly serial, and both facts are the result.

So the stronger primitive the landscape question was probing exists,
measured: **graph -> discover coordinate -> collective move -> new landscape
-> next coordinate -> ...** — discovery, construction and execution of each
move being one dynamics. Binary, at equal pass counts, completes zero.

### Scope

25 seeds; one landscape instance per mode (seeded); cascade completion 16/25
means the sequence sometimes stalls — the failure mode (which cluster stalls,
and whether its local X/Y predicts it) is not yet broken down. The
cluster-move binary baseline (Q-A) remains the open comparison, now with the
cost decomposition named in the queue: discovery + construction + execution,
because in the relational dynamics these three are one process.

---

## Experiment 45b — why cascades stall: the first dynamic-invariant test fails

Conjecture 5.4 (MATHEMATICS.md) proposed that the static (X, Y) law's blur
in interacting landscapes is repaired by dynamic invariants: the effective
budget Y_eff = (1/k) int |tau_C(t)| dt and the rigidity history R_C(t),
predicting which cluster stalls a cascade.

Measured, 25 cascade runs with full per-cluster instrumentation:

| group | count | median Y_eff | median R_min |
|---|---:|---:|---:|
| flipped clusters | 132 | 35.5 | 0.874 |
| stalled clusters | 43 | 34.8 | 0.869 |

**Indistinguishable.** The unsigned-torque integral is dominated by thermal
fluctuation — a stalled cluster receives as much |torque| as a flipping one;
what it lacks is coherent, directional, low-frequency drive, which this
statistic cannot see. The conjecture's first operationalization is
falsified and recorded as such in MATHEMATICS.md; the sharper statistic
(signed torque projected on the rotation coordinate) is the named next
attempt. Per the documentation standard: the negative test IS the current
state of the conjecture.

---

## Experiment 46 — precision collapse: the mechanism survives 4-bit phases

Phase state quantized to B bits after every update (arithmetic in double;
table precision separately established at 16 bits by exp 42's packed
solver). Three observables at once:

| bits | cascade completed /25 | landscape resolution | cluster coherence R |
|---:|---:|---:|---:|
| 16 | 16 | 0.86 | 0.951 |
| 12 | 16 | 0.84 | 0.956 |
| 10 | 16 | 0.83 | 0.954 |
| 8 | 15 | 0.86 | 0.952 |
| 6 | 15 | 0.80 | 0.956 |
| 4 | 18 | 0.84 | 0.944 |

**Flat to 4 bits — sixteen phase levels.** Collective escape, sequential
cascades, coordinate discovery: none of it is a precision phenomenon. The
zero-mode path is a topological feature of the continuous representation,
not a numerical one, and it survives a phase register with sixteen states.

The hardware primitive of RELATIONAL_COMPUTATION.md is updated accordingly:
the earlier "16 bits suffice" upper bound falls to "4 bits suffice, in the
measured regime, for state" — with the honest scope that a full 4-bit
datapath (quantized arithmetic and noise, not only state) is the remaining
step between this number and a hardware cost model.

---

## Experiment 47 — coherent drive: the second stall test also fails, and says why

The user's diagnosis of 45b was exact: the quantity of force is not the
point, its organization is. Two sharper statistics were built accordingly —
directed work W_C = int tau_C dphi_C (torque projected on the cluster's
actual rotation) and the torque-velocity correlation <tau*omega>.

Measured (25 cascade runs, 132 flipped vs 43 stalled cluster-records):

| statistic | flipped | stalled |
|---|---:|---:|
| directed work W_C | 6.34 | 5.86 |
| torque-velocity correlation | 0.221 | 0.202 |

Direction is right, separation is negligible. The reason is now clear and
is itself the finding: **the flip is a temporally localized event** —
roughly 10^2 steps out of 10^4 — and ANY whole-run integral dilutes it into
equilibrium noise; a stalled cluster downstream of a dead front contributes
pure equilibrium statistics indistinguishable from a flipped cluster's
post-flip equilibrium. Conjecture 5.4's next (and properly targeted)
operationalization is event-aligned: the same statistics windowed around
front arrival. Two falsified attempts are the conjecture's recorded state.

---

## Experiment 48 — the minimal alphabet: q* = 6-8, and the threshold is the
volume-boundary crossover

The question named as one of the most valuable in the project: how many
local states does a node need for the collective move topology to exist?
Measured with TWO dynamics on the cascade landscape — the snapped-Langevin
q-state register, and the pure q-state clock Metropolis (single-node +-1
steps: the transistor-native primitive, no continuous dynamics anywhere) —
plus the clock escape barrier against a prediction fixed in advance
(Proposition 6.5: one clock step between neighbors costs W(1-cos 2pi/q),
so B_vol(q) ~ B(2)(1-cos 2pi/q)/2).

| q | Langevin cascade /25 | clock cascade /25 | clock barrier | prediction |
|---:|---:|---:|---:|---:|
| 2 | 0 | 1 | 28.0 | 30.0 |
| 3 | 2 | 1 | (censored) | 22.5 |
| 4 | 1 | 1 | 25.0 | 15.0 |
| 5 | 3 | 1 | (censored) | 10.4 |
| 6 | 9 | 12 | 8.5 | 7.5 |
| 8 | 16 | 19 | 5.7 | 4.4 |
| 12 | 15 | 16 | 5.4 | 2.0 |
| 16 | 18 | 21 | 5.7 | 1.1 |

Three results in one table.

**1. The minimal alphabet is q* = 6-8, in both dynamics.** Two states are
Ising and dead; four states are still dead; six states carry half the
cascades; eight states reach the continuum plateau. The user's "2-bit node"
(q=4) is NOT enough; the "3-bit node" (q=8) is fully sufficient, with the
knee at q=6.

**2. The threshold has a mechanism, and it was predicted before it was
measured.** The clock barrier follows the volume law B(2)(1-cos 2pi/q)/2
down to q=8, then FLOORS at ~5.5 — the boundary barrier, which q cannot
touch. The functional threshold sits exactly where the falling volume
barrier crosses the flat boundary barrier: q* = 2pi/arccos(1-2*B_bnd/B(2))
~ 7.5 predicted, 6-8 observed. **q is a rheostat carrying one
representation continuously from volume-barrier (Ising) to
boundary-barrier (XY) physics; the minimal alphabet is the crossover
point.**

**3. The digital primitive is real.** The pure clock Metropolis — a 3-bit
integer per node, +-1 proposals, one cosine table of eight entries —
completes MORE cascades than the snapped continuous dynamics (19-21 vs
16-18 of 25). No phases, no floats, no Kuramoto: a q-state digital element
with relational couplings already owns the collective move topology. This
is the strongest hardware statement in the repository: the effect never
needed analog precision OR continuous dynamics — it needs state-space
connectivity, and eight states of it suffice.

Scope, recorded: odd-q escape rows are censored because the Ising ground
energy is unreachable on an odd-q grid with antiferromagnetic boundary
edges (pi is not a grid angle) — a target-definition artifact; q=4's
barrier (25.0) exceeds the ideal-ordering prediction (15.0), consistent
with finite-temperature Metropolis not following optimal orderings; one
landscape instance per mode, 25 seeds.

---

## Experiment 49 — event-window coherence: separation found, inverted, and
it names the stall mechanism

The third stall statistic, C_tau(D) = |sum tau| / sum |tau| over sliding
64-sample windows (peak per cluster), finally separates the groups — in the
opposite direction from the naive expectation:

| group | median peak window coherence |
|---|---:|
| flipped | 0.937 |
| stalled | **0.975** |

Stalled clusters receive MORE sustained coherent torque, not less. The
reading is mechanistic and consistent with Proposition 4.7: a cluster at
the face of a dead front is pulled coherently by its flipped neighbor for
the rest of the run — but the pull arrived after the Ks ramp restored the
volume term, so it presses against a pinned cluster forever. **The stall
mechanism is not missing drive; it is late drive.** The refined (fourth)
operationalization of Conjecture 5.4 is therefore timing: the arrival of
the first high-coherence window relative to Ks(t). Untested; recorded.

---

## Experiment 50 — the fully-integer cell: mechanism present, and an honest
anomaly

The complete datapath quantized as an ASIC cell would hold it: q = 8 state
(3 bits), cosine table at cbits, integer Delta-E accumulator, acceptance as
a 16-bit-threshold ROM indexed by (Delta-E, 32 temperature levels). Cascade
completion, 25 seeds, float clock reference 19/25:

| cbits | completed /25 | accumulator bits |
|---:|---:|---:|
| 12 | 10 | 17 |
| 8 | 8-11 | 13 |
| 5 | 8-12 | 10 |
| 4 | 7-11 | 9 |
| 3 | 4-7 | 8 |
| 2 | 2-4 | 6 |

(Ranges over the acceptance-bit and schedule-resolution diagnostics below.)

Two findings and one open defect:

**The mechanism does not vanish under full quantization.** At cbits >= 4
the integer cell completes 7-12 of 25 — far above the q=4 floor (1/25) and
the binary floor (0/25). A cell of 3-bit state + 4-bit cosine table +
9-bit accumulator + small ROM carries collective cascade computation.

**But it runs at roughly half the float clock's rate, and the cause is NOT
identified.** The gap (10 vs 19 of 25) persists when the cosine table is
made effectively exact (cbits = 12), when the temperature schedule is made
per-sweep (8192 levels), and when the acceptance RNG is switched from low
to high bits. Cosine precision, schedule quantization and RNG bit quality
are each eliminated; what remains untested one-at-a-time is the acceptance
ROM itself (truncation semantics, 16-bit resolution) against float
acceptance in an otherwise-identical cell. Per the measurement standard
this is recorded as an OPEN ANOMALY with a named bisection plan, and no
hardware claim beyond "present but unexplained-weakened" is made.

Scope: one landscape, 25 seeds, q = 8 only.

---

## Experiment 51 — the timing predictor: fourth operationalization fails at
the base rate, and says why

Delta-t = t_lock - t_coh with t_coh = first sliding window at C_tau > 0.9
and t_lock = steps/6 (the Ks ramp crossing the rigid-mode locking threshold
Ks* = f*W_b/k = 0.25, from Proposition 4.7):

| group | median t_coh | t_lock |
|---|---:|---:|
| flipped | 135 | 1365 |
| stalled | 109 | 1365 |

Accuracy 0.743 with tp=130, fn=2, fp=43, tn=0 — the predictor says "flip"
for everyone, which is exactly the base rate (132/175 = 0.754). The reason:
**early-transient coherence is universal.** During initial settling every
cluster shows high-coherence windows, so a threshold crossing anywhere in
the run carries no information. The timing hypothesis stands unrefuted but
undetected; the fifth operationalization must condition the window on
direction (drive toward the ground orientation) and on the front's arrival,
not merely on coherence magnitude. Four operationalizations, four recorded
failures, one mechanistic inversion — that is Conjecture 5.4's honest
ledger.

---

## Experiment 52 — the bisection closes most of the integer-cell anomaly

The user's protocol exactly: both acceptance rules evaluated on identical
states, proposals and random draws (r16 and r53 are the top bits of the
same 64-bit value), conditional bias logged by Delta-E/T bin along the
float trajectory.

**Source one, measured: the acceptance ROM ran systematically hot.** The
bias E[P_float - P_ROM] is negative in every bin and peaks exactly in the
transition-critical band Delta-E/T in [0.5, 2): -0.029 to -0.036, mismatch
rate ~3%, nearly identical at cbits=12 and cbits=4 — so it was never the
cosine table: the ROM's 32 temperature plateaus used plateau-START
temperatures, hence T_ROM >= T_true throughout each plateau. Fixed by
building the ROM at plateau midpoints (centers the bias at zero).

**Source two, found by inspection the bisection provoked: a readout tie
convention.** At q=8 the perpendicular state 6 has cos = -6e-17 in the
float table (reads DOWN) but round(...) = 0 in the integer table (reads
UP). Clusters freeze at perpendicular states often enough to matter: under
a unified strict convention (down iff the angle is strictly inside
(pi/2, 3pi/2), ties up, index-based, identical in both cells) the float
reference itself drops from 19/25 to **13/25** — six of its completions
were the lenient tie convention, not the dynamics.

**The corrected comparison** (unified readout, centered ROM):

| cell | cascade completed /25 |
|---|---:|
| float clock | 13 |
| integer, cbits 12/8/5/4/3 | 8 / 4 / 7 / 9 / 8 |
| integer, cbits 2 | 3 |

The 19-vs-7 anomaly decomposes as: ~6 completions of readout artifact
(flattering FLOAT — the comparison was biased against the integer cell),
~2-3 of ROM plateau bias, and a residual float-vs-integer gap of ~4-5/25
(~2 sigma against any single cell, consistent in sign across cbits) that
stays OPEN pending more seeds. Both cells remain far above the q=4 floor
(1/25) and binary (0/25); the q*-transition of experiment 48 is unaffected
in location (all q shared one convention within that scan), though its
absolute clock rates shift down under the strict convention.

The lesson the standard exists for, again: the bug was not in the thing
under suspicion (precision) but in the reference (readout convention) and
in the harness (ROM temperature indexing) — and it was found by the exact
coupled-comparison protocol the project owner specified.

---

## Experiment 53 — 200 seeds: the integer-cell gap was noise. Q-F closed.

The exp 52 residual (~13/25 float vs ~8/25 integer at 25 seeds) re-measured
at 200 seeds per cell, same paired seed sets:

| cell | completed /200 |
|---|---:|
| float clock | 63 |
| integer, cbits=12 | 74 |
| integer, cbits=8 | 66 |
| integer, cbits=5 | 87 |
| integer, cbits=4 | 75 |
| integer, cbits=3 | 60 |
| integer, cbits=2 | 41 |

**The gap is gone.** At every cbits >= 3 the integer cell matches or exceeds
the float clock (60-87 vs 63); only cbits=2 clearly degrades (41). The
25-seed "residual" was sampling noise, as suspected. No claim is made that
coarse tables help (cbits=5's 87 is within the family's spread); the claim
that stands is the null: **there is no architecture-level penalty for the
fully-integer datapath at cbits >= 3.**

The level-2 cell specification is therefore clean and closed at this
regime's scope:

    3-bit state + 3-4-bit interaction table + 8-9-bit accumulator
    + midpoint-built 16-bit acceptance ROM

carries the collective-transition mechanism at float parity.

---

## Experiment 54 — the causal predictor: first operationalization above the
base rate

The fifth operationalization of Conjecture 5.4, exactly as specified: a
window counts as USEFUL only when (a) the upstream cluster has flipped —
the front has genuinely arrived, (b) the window is coherent (C_tau > 0.9),
and (c) the coherent torque points toward the target basin. Predictor:
flip iff the first useful window precedes the locking step t_lock.
50 seeds, 350 cluster-records:

| group | count | had a useful window | median t_useful |
|---|---:|---:|---:|
| flipped | 282 | 281 | 174 |
| stalled | 68 | 48 | 194 |

Accuracy **0.857 against a base rate of 0.806** (tp 279, fn 3, fp 47,
tn 21). For the first time in five attempts the predictor beats the base
rate, and its structure is informative:

- **No useful window => stall, perfectly**: 20 of 68 stalled clusters never
  receive one (the downstream clusters of a dead front) and all are
  correctly predicted — the necessary condition is real.
- **An early useful window is necessary but not yet sufficient**: 47
  front-face clusters received a coherent, correctly-directed, pre-lock
  window and still stalled. The remaining failure mode is therefore not
  arrival but PERSISTENCE — the rotation takes ~k/(b*W_b) time units and
  the drive must survive that long against the closing Ks ramp. The sixth
  operationalization (untested, named): the useful window's duration or
  integrated directed drive, not its first arrival.

Conjecture 5.4's ledger: five operationalizations, four failures, one
partial success that localizes what is still missing.

---

## Experiment 55 — the time machine, two ways: the correction wants to live
inside the dynamics

The owner's idea, made computational: physics does not rewind time, but a
computation can rewind STATE — and the first timeline's failure teaches
exactly where, which cluster, and how late. Two realizations of the same
causal-correction primitive, measured on identical seeds (baseline: 34/50
cascades complete):

**Arm A — online local rewind.** The exp-54 detector runs inside the
dynamics: when a cluster's upstream has flipped but the cluster has not
moved within the expected rotation time, ITS schedule alone is rewound —
Ks locally reopened for a window, then rejoined to the global ramp. Bounded
at 3 rescues per cluster.

**Arm B — checkpoint rollback with future-derived correction.** Timeline 1
runs normally, saving (state, PRNG-state) checkpoints every 512 steps. On
failure it has learned t_front and the locked cluster; timeline 2 restores
the checkpoint just before the front's arrival — the identical past, byte
for byte, PRNG included — and replays it holding that one cluster's Ks open
until the front has arrived and acted. Up to two rollbacks.

| arm | completed /50 | stalls converted | cost |
|---|---:|---:|---|
| baseline | 34 | — | — |
| A: online rewind | **46** | 13 (1 success broken) | ~0 extra compute, 3.3 rescues/run |
| B: causal rollback | 37 | 3 | +61% compute, 0.88 rollbacks/run |

**Both arms convert stalls, which is the causal confirmation the mechanism
lacked**: an intervention built on the late-drive reading (exps 49/54)
works, so the reading is right — stalls ARE late drive against a closed
pinning, demonstrated by intervention, not correlation.

**And the comparison teaches the architecture lesson.** Arm B fixes one
cluster per timeline, at the price of replaying the tail of the run; but in
a cascade, lateness COMPOUNDS — rescue cluster 4 and the front reaches
cluster 5 even later, against an even more closed lock, and the stall
migrates downstream faster than two rollbacks can chase it. Arm A supplies
the same causal correction wherever and whenever the detector fires,
inside the run, at essentially no extra cost. The time machine works best
not as "rewind the tape" but as **"carry the corrector with you"**: the
detector-correction pair belongs inside the cell, always on — which is
also precisely what a per-cell controller in the level-2 hardware would
be. Rollback remains the right tool when the correction cannot be local
(a genuinely global mistake), and its determinism (state + PRNG snapshot)
is what makes the replay exact.

Scope: one landscape, 50 seeds, detector thresholds (300-step detection,
400-step reopening, 3 rescues) not tuned — first values tried.

---

## Experiment 56 — Z, the third number: the variable works, the normalization
did not

The sixth operationalization of Conjecture 5.4, in the form the owner
proposed: persistence rather than arrival — the delivered directed impulse
accumulated ONLY while the causal condition holds (upstream flipped ∧
coherent window ∧ drive toward the target basin),

    Z = ∫ τ_∥ dt / π      (π = the angle one rigid transition needs)

| group | median Z |
|---|---:|
| flipped | **0.401** |
| stalled | **0.150** |

**The cleanest separation any stall statistic has produced** — 2.7×, against
1.08× for directed work and 1.09× for whole-run coherence. But the predicted
threshold `Z ≥ 1` fails outright (accuracy 0.263: only 40 of 282 flipped
clusters reach it). The reason is mechanical and worth recording: the
transition completes once the readout crosses π/2 and the cluster's own
internal relaxation finishes the turn, so the boundary never has to deliver
the full π. The variable is right; the normalizing constant was a guess and
it is wrong.

With the threshold calibrated on one half of the seeds and scored on the
other — never on the set it is scored on — the predictor reaches
**heldout accuracy 0.891 against a base rate of 0.806** (fit threshold 0.01,
fit accuracy 0.851; tp 140, fn 1, fp 18, tn 16), improving on the
arrival-only predictor's 0.857 and, more importantly, keeping its
true-negative power (16 of 34 stalls caught).

Conjecture 5.4's ledger, complete: six operationalizations — four failures,
one partial success (arrival, 0.857), one working variable whose constant
had to be calibrated rather than derived (Z, 0.891 held out). The causal
chain is now measured end to end:

    front arrives → correct coherent drive appears → drive persists
    long enough → collective rotation completes

with the third link, persistence, quantified by Z.

**What Z is for.** It is not a design-time number like X and Y — it is what
a running cell measures about itself, which makes it the natural trigger for
the always-on corrector of experiment 55. That is how it enters
`docs/CELL_SPEC.md`.

---

## Experiment 57 — the primitive in RTL: bit-for-bit equivalence on silicon's terms

Level-2, version A: the Collective-State cell of `docs/CELL_SPEC.md` written
as Verilog for Cyclone IV (`hw/cyclone4/`), and asked one question — is the
hardware the same computation as the C++ reference?

    mid checkpoint (after 1024 sweeps): 0 mismatches of 64
    final (after 8192 sweeps):          0 mismatches of 64
    EQUIVALENCE PASSED: RTL == C++ reference, bit for bit

64 nodes, 484 CSR entries, 8192 sweeps, ~525,000 stochastic decisions on one
shared xorshift64* stream, every state matching at both checkpoints. The
engine implements the frozen spec exactly: 3-bit state, 8-entry cosine table
(no multiplier block needed at q = 8, cbits = 4), integer ΔE accumulator,
midpoint-built 16-bit acceptance ROM, ±1 proposals.

**The bug the equivalence test caught, and why it matters.** The first
version registered the RNG advance, so back-to-back consumers each read
their predecessor's draw. It did not crash, did not warn, and produced
perfectly plausible dynamics — 43 of 64 nodes wrong at the midpoint. Only
bit-for-bit comparison against the reference exposed it. This is the
measurement standard's rule 7 in hardware: a check that cannot fail is not
a check.

**What this establishes.** The collective-transition mechanism is not an
artifact of floating point, of a language, or of any software stack: it
survives translation to registers, LUTs and a ROM. The `z_crit` port exists
and is deliberately unused in version A — the threshold is empirical (Q-H),
so it stays firmware-settable and the RTL will not change when a derived
constant arrives.

**Board status, honestly.** A CH340 USB-serial bridge is present on COM3 —
a UART, not a JTAG programmer. No USB-Blaster and no Quartus installation
were found, and the exact Cyclone IV part number is not yet known. Version A
needs only a few hundred LEs and ~11 KB of M9K, so any Cyclone IV E will
hold it; the part number decides version B's parallelism. Until the
programmer and Quartus are in place, the simulation result stands as the
evidence — and it is the one that matters at this stage, because it is about
the computation rather than about any particular chip.

---

## Experiment 58 — version B in simulation: the schedule is free, the graph sets the ceiling

Version B (queue item Q-J) wants many node engines in parallel — and
parallel update is not the same algorithm as the sequential sweep. A node
updated simultaneously with its neighbor sees the neighbor's OLD state; the
naive lane-count speedup silently swaps the Markov chain underneath the
measurement. Before any parallel RTL exists, the questions answerable in
simulation were asked there, on the same integer cell the RTL implements
(`cpp/nspc_parallel_fabric.cpp`, anchored bit-for-bit to `clockRunInt` in
its self-check — the exp-57 discipline, kept).

Four schedules, identical frozen cell (q = 8, cbits = 4, midpoint ROM),
identical work per sweep (n node updates), on the exp-45 cascade instance,
400 seeds per point, schedule lengths 32…65536 sweeps:

- **seq-shared** — the reference: one RNG stream, index order (= version A);
- **seq-pernode** — index order, one stream per node: isolates the RNG
  partitioning every parallel lane needs;
- **chromatic** — color classes updated simultaneously; by Proposition 6.9
  this is the same Metropolis family reordered, so it PRESERVES the
  dynamics by construction;
- **synchronous** — all 64 nodes at once, double-buffered: a genuinely
  different dynamics whose solving power is the open question.

**Result 1 — the mechanism is schedule-robust.** Across a 2048× range of
schedule lengths, no schedule's `P_solve(t)` separates from the sequential
reference: max |z| = 2.0 over 36 rung-wise binomial comparisons, signs
flipping across the ladder (synchronous sits nominally below the reference
at short schedules and nominally above at 32768/65536 — 210/400 and 219/400
against 186/400 and 191/400 — a trend this seed count does not resolve).
The collective-transition mechanism does not care in what order, or how
simultaneously, the nodes are asked.

**Result 2 — TTS is restart-dominated, and all four schedules pay the same.**
`TTS(0.99)` (Definition 6.10), minima all interior to the ladder:

| schedule | optimum t | solved there | TTS(0.99), sweeps | 95% band |
|---|---:|---:|---:|---|
| seq-shared | 256 | 21/400 | 21,861 | [14,340, 33,488] |
| seq-pernode | 512 | 42/400 | 21,255 | [15,768, 28,794] |
| chromatic | 256 | 21/400 | 21,861 | [14,340, 33,488] |
| synchronous | 512 | 32/400 | 28,278 | [20,087, 40,005] |

Many short anneals beat one long one — the optimum sits at 256–512 sweeps
with per-run solve probability 5–10%. Version B's on-chip harness should
therefore be a restart engine first and a long-run engine second.
Per-node RNG partitioning is measurement-invisible (seq-pernode within
noise of seq-shared): per-lane xorshift64* streams seeded by the splitmix64
sequencer are licensed for the RTL.

**Result 3 — the graph, not the silicon, caps the chain-preserving
fabric.** The chromatic ceiling is `n/χ(G)` lane slots, and for the cascade
family χ = 8 exactly (complete-8 clusters force χ ≥ 8; the harness's exact
coloring achieves 8, in eight balanced classes of 8). So a chromatic
version B saturates at **8.00× [3.4, 18.7]** for every P ≥ 8 — dense
cluster interiors are parallelism-poor, and adding lanes past the chromatic
number buys nothing. The mixed-topology predict family colors to 8 with
unbalanced classes (43, 44, 20, 11, 8, 6, 6, 6): its chromatic fabric
reaches 18× at 64 lanes.

**Result 4 — the synchronous fabric is the design point.** The only
schedule that can pass `n/χ` loses only a factor 1.29 [point estimate] in
sweeps, and buys the full lane count back:

| lanes | chromatic A_hw | synchronous A_hw |
|---:|---:|---:|
| 8 | 8.00 [3.4, 18.7] | 6.2 [2.9, 13.3] |
| 16 | 8.00 | 12.4 [5.7, 26.7] |
| 32 | 8.00 | 24.7 [11.5, 53.4] |
| 64 | 8.00 | **49.5 [22.9, 106.7]** |

(`A_hw` per Definition 6.10: architectural slot units, both engines assumed
to share version A's per-update datapath cost; memory ports, fanout and
clock closure are silicon questions this number does not answer.) At 8 or
fewer lanes the chromatic schedule is the better fabric — same speedup, no
double buffer, provably unchanged dynamics. Past 8 lanes the synchronous
fabric wins, and its extra state cost is 3 bits per node of double buffer.

**What failed on the way, recorded.** (i) The first self-check asserted
that a 4-sweep schedule cannot solve — and FAILED, correctly: a cold quench
from a random start solves the cascade with p ≈ 0.05. Unlikely is not
unreachable; the check now uses a 0-sweep schedule (solve probability
~1.4e-7). (ii) Adversarial review caught the greedy coloring leaving an
artifact ninth class on the cascade (χ = 8), which would have understated
the chromatic ceiling by 12.5% and misattributed a heuristic's limit to the
landscape; the coloring is now exact at the clique bound (DSatur
backtracking, deterministic, greedy fallback). (iii) The same review caught
TTS minima landing on the ladder's edge unflagged; the ladder now reaches
down to 32 sweeps (one sweep per ROM plateau), minima are location-flagged,
and in the recorded run all four are interior.

Scope: one cascade instance (seed 13), 400 dynamics seeds per point,
p = 0.99, architectural slot units; the synchronous schedule's ×1.29 sweep
penalty is a point estimate inside overlapping bands; ceiling tables for
the predict and escape families are graph properties only — their dynamics
under parallel schedules were not run.

---

## Experiment 59 — the engine on silicon, byte-exact

Level-2, version A, completed: the Collective-State cell of
`docs/CELL_SPEC.md` running on an EP4CE6E22C8N and reporting over the board's
own serial link.

    BOARD: NSPC 1fff D 4444444444444444555555555555555555555555666666665555555544444444
    GOLD:  NSPC 1fff D 4444444444444444555555555555555555555555666666665555555544444444
    EXACT MATCH: hardware == C++ reference

Sweep `1fff` = 8191 (the last), `D` = done, then all 64 node states. Byte for
byte identical to the C++ reference, reproduced three times with 37 identical
frames in a single capture window. Resources: 1,339 logic elements (21%),
93,304 memory bits (34%), 9.0 ns of setup slack at 12.5 MHz (a 50 MHz
oscillator divided by four).

**What hardware proved that simulation could not.** Two genuine
simulation-versus-silicon divergences were found only by running on the chip,
and either would have made the design silently wrong:

1. **M9K memories read synchronously.** A Verilog `reg` array reads
   combinationally in simulation and becomes a synchronous block on the FPGA,
   whose data arrives a cycle late. The FSM consumed memory data in the cycle
   it issued the address. Fixed by forcing `state_q` and `csr_row` into logic
   and reading `csr_ent`/`rom` through registers with wait states — and
   bit-for-bit equivalence in simulation survived the rewrite (0 of 64).
2. **The PRNG multiply misses timing at the oscillator rate.** The 64x64
   xorshift multiply needs ~20 ns; at the full 50 MHz the design misses setup
   by 10.7 ns. Timing analysis, not simulation, is what shows this. The engine
   now runs on a divide-by-4.

So the claim that closes level 2 is stronger than the simulation claim it
rests on: the collective-transition mechanism is not an artifact of floating
point, of a language, of a simulator's memory semantics, or of ideal timing.
It survives registers, LUTs, M9K blocks, a real oscillator and a configuration
flash, and produces the identical answer.

**A methodological lesson worth more than the result.** Three measurements of
this board were confidently wrong before they were right: the UART pin
(`PIN_33`, actually `PIN_11`), the oscillator (25 MHz, actually 50), and once
"every clock pin is dead". All three came from a transmitter sending UART
frames back to back with no idle time. A gapless bit stream lets the receiver
lock onto any bit boundary and onto aliased baud rates, so it returns a
stable, repeatable, plausible byte that is a *rotation* of the truth —
repeatability without correctness. The cure was to give the frame its own
delimiters (`P<hh>\r\n`), after which the answer is either readable or
obviously garbage. Recorded as a trap in `hw/cyclone4/BOARD_NOTES.md`
alongside the two others this board taught us.

**Scope.** One instance (64 nodes, 484 CSR entries, 8192 sweeps), one seed,
one board. No performance claim is made: version A is a correctness vehicle.
Throughput, power, and parallel scaling belong to version B.

---

## Experiment 60 — version B on silicon: exact, 20× faster than version A, and still slower than one core

The parallel fabric of `VERSION_B_PROTOCOL.md`, built and measured on the
EP4CE6E22C8N. Eight lanes, chromatic schedule, `hw/cyclone4/cs_fabric.v`.

**Stage 1 — equivalence, which the protocol makes a precondition.** The
colouring, the lane assignment and the padded per-class edge tables are
emitted by `nspc_parallel_fabric --vectors`, so the RTL derives nothing and
what silicon runs is provably the schedule the C++ measured. Against
`runScheduled(..., Chromatic, ...)`, at two checkpoint depths of one run:

| seeds | schedule | checkpoints | mismatches |
|---|---:|---|---:|
| 700, 713, 899 | 8192 sweeps | sweep 1024 and 8192 | 0/64 each |
| 700 | 2048 sweeps | sweep 256 and 2048 | 0/64 |
| 4242 | 1024 sweeps | sweep 128 and 1024 | 0/64 |

Ten checkpoints, all exact. The mid-schedule checkpoint matters and the
first version of it was wrong: it compared against a *separate* short run,
whose annealing ladder is compressed into fewer sweeps, and reported 55/64
mismatches at a fabric that was already correct. `romRow` depends on the
total schedule length, so the first `M` sweeps of an 8192-sweep anneal are
not the `M` sweeps of an `M`-sweep anneal. The checkpoint now lives inside
the same run.

**Silicon.** 4,985 logic elements (79%), 1,650 registers, 99,584 memory
bits (36%), 20 of 30 embedded multiplier elements (67%). It closes at the
**full 50 MHz oscillator** — setup slack +3.349 ns at the 85 °C corner,
hold +0.452 — where version A needed a divide-by-4. Three independent
captures, 98 of 100 whole frames identical:

    FAB 1fff D 001ff7e2  4444444433333333444444445555555555555555666666666666666666666666

Sweep 8191, done, 2,095,074 cycles, then the 64 node states — byte for byte
the reference's, and the **cycle count matches simulation exactly** as well.

**Stage 2 — the clock ratio, and a statistical simplification worth
stating.** Because the fabric is the chromatic reference bit for bit, its
`P_solve(t)` is not merely close to the C++ schedule's, it is the same
function. The protocol's equal-success-probability condition is therefore
met *by identity rather than by estimation*, `TTS(p)` in sweeps is shared,
and the solve-statistics band — the ±  that dominates every other
comparison in this repository — cancels exactly in the ratio. What is left
is a cost per sweep on each side.

At exp 58's chromatic optimum (256-sweep trajectories, 21/400 per run,
85.39 expected restarts, `TTS(0.99)` = 21,861 sweeps):

| | per sweep | per node-update | `TTS(0.99)` wall clock |
|---|---:|---:|---:|
| CPU, one i5-14400F core, chromatic | 1,589.8 ns | 24.84 ns | **34.75 ms** |
| FPGA fabric at 50 MHz | 5,197.5 ns | 81.2 ns | **113.6 ms** |
| FPGA version A at 12.5 MHz | 102,784 ns | 1,606 ns | 2,247 ms |

    A_hw = TTS_CPU,chromatic / TTS_FPGA,chromatic = 0.306

**The fabric is 3.27× slower than a single desktop core.** Against
CPU-best-available rather than CPU-chromatic (seq-shared, 31.05 ms) it is
3.66× slower. The CPU figure is the fastest of five pinned repetitions
(spread 2.8%), which is the conservative choice: the host carried its
owner's background load, and contention can only have made the CPU look
worse.

What version B did buy is real and large. Against version A **on the same
part, at equal success probability** — both are exact chains and exp 58
gives seq-shared and chromatic the identical `TTS` of 21,861 sweeps — the
fabric is **19.8× faster**: 5.03× fewer cycles per node-update (3.99
against 20.07) and 4× the clock. The distance to a desktop core fell from
72.4× to 3.27×, a factor of 22, and the remaining factor is not hidden.

**Where the cycles go, measured rather than reasoned about.** Per class
step of 8 node updates, averaged over 65,536 steps:

| phase | cycles | what it is |
|---|---:|---|
| CLS | 1.00 | latch the class's nodes and their states |
| RUN | 14.00 | 8 RNG requests, one per cycle, plus pipeline drain |
| SEL | 1.00 | choose the drawn proposal and its Delta-E |
| ACC | 13.96 | up to 8 acceptance draws, one per cycle, plus drain |
| COM | 1.00 | commit 8 nodes |
| NXT | 1.00 | advance the class |
| total | 31.96 | = 3.99 cycles per node-update |

**27.96 of 31.96 cycles — 87.5% — is the two phases that serialize through
the one shared multiplier.** This corrects the plan this queue item was
carrying. Version B's stated first optimization was a fused `(J, Δs)` LUT
"to remove the multiply" — but the multiply that costs is not the edge
multiply, which the three-stage edge pipeline already hides behind the RNG
chain entirely; it is the **PRNG** multiply, shared because an EP4CE6 has
30 nine-bit multiplier elements and one 64×64 pipelined unit needs 20 of
them. Per-lane generators would need eight such units. That is the whole
deficit, and it is a part-size fact rather than an architectural one.

Note also what *cannot* help here: the cascade's chromatic number is 8 and
the fabric already has 8 lanes, so under the chain-preserving schedule more
lanes buy exactly nothing on this graph (exp 58, result 3). The next
factor must come from independent generators, a wider edge fetch, or clock
rate — not from width.

**Two structural decisions the part forced, recorded because they are the
design.** (i) Each lane accumulates Delta-E for *both* the +1 and the −1
proposal and selects at the end, so the edge phase does not wait on a draw
four cycles deep in the multiplier; without it the multiplier's latency
would be paid once per node instead of once per class. (ii) The edge path
is three registered stages — memory, neighbour-state lookup and cosine
difference, then multiply-accumulate. As one combinational chain it
measured 21.02 ns against a 20 ns period and missed setup by 1.05 ns at the
hot corner; split, it costs two cycles per class and nothing in class-step
time, and the cycle count is unchanged at 255.6 per sweep.

A third, smaller, cost an hour: `(* multstyle = "logic" *)` on the fabric
propagates down the hierarchy into the multiplier submodule, which put the
ten 16×16 products into LEs and grew the design to **121% of the part**.
The attribute has to be stated at both ends.

**Power: estimated on one side, not established on the other.** Quartus
PowerPlay, vectorless, estimates 95.36 mW total (35.74 core dynamic,
43.62 core static, 16.00 I/O) — a vendor estimate under default toggle
assumptions, not a measurement. The CPU side failed: RAPL package energy
on this host gave a marginal power of 1.57 W and 12.56 W on two identical
repetitions, because the machine was carrying its owner's work (4.4
runnable). **No energy ratio is claimed**; an eight-fold spread between
identical repetitions is not a measurement, and the honest record is that
the comparison needs a quiet host and a board meter (queue item Q-M).

Scope: one cascade instance, one colouring, `P = 8`, the chromatic schedule
only. The synchronous fabric — the one exp 58 identified as the design
point past 8 lanes, and the only route to `A_hw ≈ 49×` — is not built. No
claim is made here about it, or about any part other than this one.

---

## Experiment 61 — the harness on the chip: the board solves, and the same runs solve

Experiment 60 measured a fabric that replayed one fixed schedule and took its
success statistics from the CPU's table. That is not a solver. The TTS optimum
for this schedule is 256-sweep trajectories (exp 58), so a solver is a **restart
engine**, and `VERSION_B_PROTOCOL.md` §3 requires the loop to live on the chip —
a host that mediated each run would put its own latency inside the number.

**What was added.** A restart controller inside `cs_fabric.v`: at the end of a
schedule it scores the run with an on-chip success detector, re-seeds the 64
splitmix64 streams from `seed + r`, re-initialises the 64 states and goes again,
freezing its counters at a configured run limit. The detector is the exp-45
criterion in gates — strict index readout, then every cluster's readout majority
down — generated as contiguous equal blocks, a property of this landscape family
that the vector generator **checks and refuses to emit without** rather than
assumes.

**The check is which runs solve, not how many.** Run `r` uses seed `700 + r`,
the same sequence `nspc_parallel_fabric --solvecount` walks, so the board and
the reference can be compared run by run. `solve_vec` carries the first 32
outcomes as bits. A solve count can agree by luck; a 32-bit pattern cannot, and
an off-by-one in the majority threshold or a re-seeding path that drifted by one
run would show here and in nothing else.

    HRN 00000190 00000015 80480001 000001961925
        runs=400  solves=21  vec=0x80480001  cycles=26,614,053

    reference: runs,400,solves,21,vec32,80480001
    simulation of the same top: runs 400 solves 21 vec 80480001 cycles 26614053

400 runs, **21 solves**, and the same 21 runs. Three independent captures, 129
of 131 whole frames identical. The reference's per-run string for the first 32
runs is `10000000000000000001001000000001`; the board's `solve_vec` is the same
bits. The 21/400 also reproduces exp 58's chromatic row exactly, which is the
expected consequence of stage-1 bit-exactness and would have been alarming
otherwise.

**Stage 2, now measured end to end rather than composed.** Both sides ran the
same 400 trajectories from the same seeds and got the same 21 solutions:

| | 400 runs × 256 sweeps | per run | `TTS(0.99)` |
|---|---:|---:|---:|
| CPU, one i5-14400F core | **164.74 ms** | 411.8 µs | 35.17 ms |
| FPGA harness at 50 MHz | **532.28 ms** | 1,330.7 µs | 113.63 ms |

    A_hw = 0.310    the board is 3.23x slower

The board's 26,614,053 cycles are **exactly** the simulation's, for the whole
400-run measurement — 26.6 million cycles of restart controller, re-seeding and
detector with no drift at all. That equality was in doubt for an hour by my own
arithmetic: `0x1961925` was read as 26,613,029, a 1,024-cycle "divergence" that
sent two 9-minute simulations chasing a difference that did not exist. Recorded
because it is the second time in this hardware campaign that a hand-converted
hex value manufactured a phantom discrepancy (exp 59 had the same shape), and
the fix is mechanical: convert with a tool, never by eye.

The CPU figure is the fastest of five pinned repetitions (spread 2.2%), which
is the conservative choice on a host carrying its owner's background work. The
directly measured 3.23× agrees with exp 60's composed estimate of 3.27× to
1.2%, which is the point of measuring it twice: the composition assumed the
restart cost was 1,089 seeding cycles and nothing else, and it was right.

**Cost on the part.** 5,402 logic elements (86%), 99,584 memory bits (36%), 20
of 30 embedded multiplier elements, +3.416 ns setup slack at 50 MHz. The whole
design grew by 417 logic elements over exp 60's — 6.7% of the device buys the
restart controller, the splitmix64 re-seeder, the detector and the counters,
which is the difference between a replayer and a solver.

**Scope and what it does not show.** One instance, one colouring, `P = 8`,
chromatic schedule, 256-sweep trajectories, one board, one CPU core. The board
is a solver now, but a solver for a problem baked into its bitstream: the
colouring, the edge tables and the acceptance ROM are configuration, not input.
Nothing here says anything about the synchronous fabric, about other landscape
families, or about energy (queue item Q-M, unchanged).

---

## Experiment 62 — the randomness ablation: the multiplier is unnecessary, the randomness is not

The fabric spends 87.5% of every class step serialized through one 64x64
multiplier, and that multiply exists **only** to scramble the xorshift output.
So the owner's question — why a generator at all, why not a constant — splits
into three separable axes, and each was measured rather than argued
(`nspc_parallel_fabric --ablate`, cascade instance, chromatic schedule, 400
seeds, ladder 32…8192 sweeps, `TTS(0.99)` per Definition 6.10, failures as
rows):

| variant | TTS(0.99) | 95% band | draws/update |
|---|---:|---|---:|
| **star + Metropolis + random** (reference) | 21,861 | [14,340, 33,488] | 1.974 |
| **lfsr32** + Metropolis + random | **19,908** | [13,304, 29,935] | 1.974 |
| plain (no output multiply) | 19,575\* | [6,681, 57,629] | 1.974 |
| threshold r = 0.75 | **never solves** | — | 1.000 |
| threshold r = 0.5 | 58,799 | [16,185, 214,631] | 1.000 |
| threshold r = 0.125 | 29,229 | [20,650, 41,577] | 1.000 |
| threshold r = 0.031 | 23,621 | [17,257, 32,492] | 1.000 |
| **threshold r = 0.0078** | **22,379** | [16,480, 30,540] | 1.000 |
| deterministic step only | 30,103 | [23,348, 39,007] | 0.973 |
| **plain + deterministic step** | **21,255** | [15,768, 28,794] | 0.973 |
| lfsr32 + deterministic step | 24,225 | [15,555, 37,913] | 0.973 |
| deterministic but for init | 14,663\* | [5,722, 37,756] | 0.000 |
| cheapest possible | 29,399\* | [8,093, 107,316] | 0.000 |

\* minimum on the ladder's low edge — an upper bound, not a located optimum.

**1. The generator's quality is not load-bearing; the multiplier is waste.**
A 32-bit LFSR reaches `TTS = 19,908` [13,304, 29,935] against the reference's
21,861 [14,340, 33,488] — both minima interior, bands almost coincident. The
64x64 multiply consumes 20 of this part's 30 multiplier elements and 87.5% of
every class step to scramble bits the dynamics cannot tell apart from a few
XORs and shifts. That is the single largest piece of dead weight found in the
hardware campaign.

**2. The acceptance randomness IS load-bearing — but a constant can replace it
if the constant is permissive enough.** This is where the intuition that
"randomness might be overhead" fails and then partly recovers. The threshold
rule accepts iff `exp(-dE/T) > r`, i.e. iff `dE < -T ln r`, so **larger r is
greedier**. At r = 0.75 and r = 0.5 the solver never crosses the barrier at
any schedule length on the ladder — 0 of 400, at every rung. Only as r falls
does it recover, and at r = 0.0078 (`dE < 4.85 T`) it reaches 22,379
[16,480, 30,540], indistinguishable from the reference. So the draw can go;
the *tolerance for uphill moves* cannot.

Prior art, and it is not ours: a constant acceptance threshold is Dueck and
Scheuer's **Threshold Accepting** (1990), a known and frequently
SA-competitive family. If this variant is used, it is used as theirs.

**3. The proposal direction can be deterministic.** Plain generator with the
parity rule `(sweep + v) & 1` gives 21,255 [15,768, 28,794] — the reference's
band. Curiously the same deterministic rule on the *star* generator is worse
(30,103), which is either an interaction or noise at this seed count and is
not claimed either way.

**4. What is NOT established.** Removing all three at once is unresolved, not
refuted: the fully deterministic variants place their TTS minimum on the
ladder's bottom rung with 2–4 solves of 400, so their numbers are upper bounds
from a regime the ladder does not resolve. Deciding them needs rungs below 32
sweeps, which the 32-plateau ROM cannot currently express.

**Consequence for hardware.** A multiply-free per-lane generator is licensed
by measurement. It is *not* being built on the Cyclone: the floor arithmetic
says an EP4CE6 cannot pass parity regardless (queue item Q-J), so this result
is banked for the part that arrives, where it removes both the multiplier
bottleneck and — with a threshold acceptance — the 5,408-word acceptance ROM.

Scope: one instance family, chromatic schedule, `q = 8`, 400 seeds, one
target probability.

---

## Experiment 63 — auditing our own funding: the cascade comparison was mis-paid, and survives being paid properly

An adversarial audit of the record asked where a claim is funded in the wrong
currency. It found one, in this project's most-cited separation.

**The defect, in the code's own words.** `nspc_multicluster.cpp --cascade`
compares the relational and binary solvers and reports "how often binary's
tuned anneal ends all-down **at equal passes**". Equal passes is not equal
budget — that is Rule 3 of `MEASUREMENT_STANDARD.md`, written after this
project made the same error three times. This is the fourth. Measured
(`--passcost`, same machine, same instance, same run):

    relational   7,557 - 8,290 ns per pass
    binary         666 -   692 ns per pass
    ratio                     11.87x  (11.49 - 12.16 over 16 instances)

So at "equal passes" the relational solver was handed **11.9x the wall clock**
of the solver it was being compared against, in the direction that flatters
this project's own claim. A second defect compounded it: `makeCascadeLandscape`
was called with a hard-coded `13ull`, so the "200 seeds" varied only the
solver's dynamics seed — one instance, never an ensemble.

**The correction.** `--cascade-fair`: per-instance calibration of both
per-pass costs on the machine that will run them, binary given the pass count
that buys it the same measured wall clock (~97,000 passes against the
relational side's 8,192), and 16 independently generated instances.

| | solved | rate | 95% band |
|---|---:|---:|---|
| relational, 8,192 passes | **513 / 800** | 64.1% | [60.7, 67.4] |
| binary, ~97,000 passes (equal wall clock) | **14 / 800** | 1.75% | [1.05, 2.92] |

Per instance the direction never reverses; binary's best instance is 3/50.

**The verdict survives, and is now stronger than the claim it replaces.** The
original headline was 16/25 versus 0/25 — 64.0% [44.5, 79.8] on one instance
at equal passes. It is now 64.1% [60.7, 67.4] versus 1.75% [1.05, 2.92] across
sixteen instances at equal measured wall clock. The point estimate did not
move; the interval narrowed by a factor of four and the funding objection is
gone.

**What this does NOT fix.** The binary side is still single-spin-flip
annealing on one hard-coded schedule (1.6 → 0.005) with no tuning grid, and no
cluster-move, parallel-tempering or replica-exchange baseline exists anywhere
in the record. Equal *funding* is now correct; equal *strength of opponent* is
not established, and it is the largest remaining threat to the central claim
(queue item **Q-A**). Giving a weak solver a fair budget is not the same as
running a fair fight.

**Method note.** This defect was found by an adversarial audit of the
repository's own record, not by the work failing. The audit also produced one
claim that verification refuted — that the measurement host is an i7-11700; it
is an i5-14400F, read directly from `/proc/cpuinfo`. Both outcomes are the
reason findings get checked before they get recorded.

---

## Experiment 64 — the lean fabric: no multiplier, no ROM, 1.80x on silicon

Experiment 62 measured which parts of the fabric's randomness are load-bearing.
This is that result built (`hw/cyclone4/cs_fabric_lean.v`), on the owner's
instruction to implement it on the Cyclone rather than wait for the next part.

Three changes, each licensed by a number rather than by taste:

- **Per-lane 32-bit LFSRs** replace the one shared xorshift64*. Eight lanes now
  draw in the *same cycle* instead of queueing through a single pipelined
  multiplier.
- **Threshold acceptance** replaces the drawn Metropolis test. The ROM row is
  monotone in Delta-E — verified, all 32 plateaus, zero violations — so
  `ROM[dE] > r` is exactly `dE <= cut(t)`, and 5,408 sixteen-bit words collapse
  into **32 nine-bit numbers**. (Dueck and Scheuer 1990; not ours.)
- **Multiply-free seeding.** splitmix64 needs two 64x64 multiplies per lane, so
  a fabric that drops the multiplier cannot keep it for seeding. One 64-bit
  xorshift walk instead, class-major so each wide lane word is filled once.

**Stage 1 first try.** Bit-exact against its C++ reference at both checkpoint
depths, three seeds, two schedule lengths — 8 checkpoints, 0/64 each.

**On the board.** Same instance, same 400 restarts of 256 sweeps, same seeds:

    LRN 00000190 0000000e 00000040 000000e18b10
        runs=400  solves=14  vec=0x00000040  cycles=14,781,200

    reference: runs,400,solves,14,vec32,00000040

Same runs solve, and the counter is the simulation's. Three captures, 195 of
197 whole frames identical.

| | reference fabric (exp 61) | lean fabric | change |
|---|---:|---:|---:|
| cycles per node-update | 3.99 | **2.25** | 1.77x |
| cycles per sweep | 255.74 | **144.00** | 1.78x |
| seeding per restart | 1,089 | **105** | 10.4x |
| 400x256-sweep run, silicon | 532.28 ms | **295.62 ms** | **1.80x** |
| logic elements | 5,402 (86%) | 6,049 (96%) | +647 |
| memory bits | 99,584 (36%) | **8,960 (3%)** | 11.1x less |
| multiplier elements | 20 of 30 | 16 of 30 | — |
| setup slack at 50 MHz | +3.416 ns | +1.271 ns | — |

    A_hw:  0.310  ->  0.526        still 1.90x slower than one core

**The floor held as a prediction, which is the point.** Before any of this was
built, the arithmetic said tying one desktop core needs <= 10.05 cycles per
class step, that the edge fetch alone floors it at 10, and that the realistic
gain from removing the RNG serialization was about 1.7x. Measured: 18.0 cycles
per class step, 1.80x, `A_hw = 0.526`. The prediction was made before the
measurement and survived it; the part still cannot reach parity, and this is
now demonstrated rather than argued.

**What it bought that is not speed.** The design gives back **eleven M9K
blocks and the 64x64 multiplier** — 33% of the device's memory and the resource
that was the bottleneck — for whatever comes next: the per-cluster causal
corrector, a wider edge fetch, or more lanes on a landscape whose chromatic
number exceeds 8. Memory usage fell from 36% to 3%. And restarts became 10x
cheaper, which matters precisely because TTS here is restart-dominated.

**Cost, stated plainly.** Logic rose to 96% of the part: the lane states
(8 classes x 8 lanes x 32 bits) are too shallow for M9K, so Quartus keeps them
in registers — 4,219 registers against 1,650. On this part that is a fair
trade because memory was freed and multipliers were not the binding constraint;
on a part with distributed RAM it would not arise at all.

Scope: one instance, `P = 8`, chromatic schedule, 256-sweep trajectories, one
board, one CPU core. The lean variant's `P_solve` at 256 sweeps is 14/400
against the reference variant's 21/400 — this is a different chain, and exp 62
places its TTS optimum at 512 sweeps rather than 256. At each variant's own
optimum the wall-clock ratio is 1.71x and `A_hw = 0.527`, the same conclusion
by a second route.

---

## Experiment 65 - the parity floor was wrong, and why

Experiments 60, 61 and 64 all quote a floor I derived and published: *tying one
desktop core needs <= 10.05 cycles per class step, the edge fetch alone floors
a class step at 10 cycles, therefore an EP4CE6 cannot beat one core at any
architecture.* **The second clause is false**, and the error is instructive
enough to record as its own entry.

It assumed two things that the lean fabric (exp 64) had already stopped being
true:

**(a) that every node must fetch all SLOTS entries.** Threshold acceptance
tests `dE <= cut(t)` against a cutoff of at most 49, so a partial sum can
decide the outcome before the last slot arrives. The exact condition, with
signed contributions, needs a bound on what remains:

    R_k = sum over remaining slots of |J| * max|ctab(a) - ctab(b)|
    REJECT decided if  S_k - R_k >  cut
    ACCEPT decided if  S_k + R_k <= cut

Measured over a real trajectory (40 seeds, 5,120 node updates): the decision is
certain at slot 7 for 53.1%, slot 8 for 41.3%, slot 9 for 5.6% - **mean 7.52 of
10**.

**(b) that the fetch must be one slot per cycle.** It was, but only because
eleven M9K blocks were spent on the acceptance ROM. Exp 64 freed them; memory
use is now 3% of the part.

**The honest correction, including one against my own first reading.** Early
exit is worth much less than the per-node mean suggests, because all P lanes
share one fetch and the class step ends when the *last* lane is decided - at
53% per lane the maximum over eight is almost always 8 or 9, so it saves about
one cycle, not 2.5. The real levers are width and overlap:

| design | class step | A_hw |
|---|---:|---:|
| lean fabric, measured (exp 64) | 18.0 | 0.526 |
| + exact early exit | ~16.5 | ~0.57 |
| + 2 slots/cycle | 13.0 | 0.73 |
| + 5 slots/cycle | 10.0 | 0.95 |
| + 5 slots/cycle and overlapped class steps | **~7.5** | **~1.26** |

    parity needs a class step of <= 9.47 cycles

**Parity is reachable on this part.** Not by the route the floor considered.

**The enabler, which is a third cascade.** A wide fetch multiplies the
per-cycle arithmetic by the group size: five slots for eight lanes is 40
contributions per cycle, and 40 multipliers do not fit in a part already at 96%
logic. But at `q = 8` the cosine difference `ctab(cur +- 1 - sj) - ctab(cur -
sj)` takes **exactly four values, {-5, -2, +2, +5}** - two bits. So the
contribution is `eJ*2` or `eJ*5` with a sign, which is a shift and one add. The
multiply disappears, and the wide fetch becomes affordable.

That is the pattern the owner named: one correct architectural change makes the
next one free. The LFSR freed the multipliers, which made the dual-accumulate
trick pointless; threshold acceptance freed eleven memory blocks, which made a
wide fetch possible; the eight-state cosine table makes the wide fetch's
arithmetic a shift-add; and only once the fetch is short does the fixed
five-cycle overhead become worth pipelining away.

**Status, stated plainly.** The vector generator emits the grouped edge table
(`--vec-wgrp`), the early-exit depth is measured, and the four-valued cosine
difference is verified. The wide-fetch RTL is **specified but not built**, so
no silicon number is claimed for it: the `A_hw ~ 1.26` row above is arithmetic,
not a measurement, and is marked as such until a board run says otherwise.

---

## Experiment 66 - the fabric passes one desktop core

    LRN 00000190 0000000e 00000040 000000710b10
        runs=400  solves=14  vec=0x00000040  cycles=7,408,400

    reference: runs,400,solves,14,vec32,00000040

Same 400 restarts, the same 14 solves on the same runs, and 7,408,400 cycles
against the lean fabric's 14,781,200 - **1.995x**, which is the 144 -> 72
cycles per sweep measured in simulation, reproduced exactly on silicon.

| | 400 x 256-sweep runs | A_hw |
|---|---:|---:|
| CPU, one i5-14400F core | 155.47 ms | - |
| **FPGA, fast fabric at 50 MHz** | **148.17 ms** | **1.049** |

**The EP4CE6E22C8N is now faster than one core of the desktop CPU it lost to
by 3.23x six experiments ago.** `A_hw`: 0.310 -> 0.526 -> **1.049**.

Fit: 5,129 logic elements (82%), 11,008 memory bits (4%), 16 of 30 multiplier
elements, +2.883 ns setup slack at the hot corner.

**Three changes, and two of them were found by auditing rather than by
building.**

1. **Two dead cycles in the drain.** `run_done` waited to `SLOTS + 3`; the last
   accumulate lands at `SLOTS + 1`. Two cycles of every class step, in every
   boarded build since exp 60, doing nothing. Free, bit-exact, and invisible to
   a correctness bench - which is exactly why it survived three builds.
2. **The lane-state file into M9K.** `lst` is 8 rows of 256 bits, shallow
   enough that the fitter preferred registers; with
   `ramstyle = "M9K, no_rw_check"` it moves into blocks that were idle at 3%
   memory use. **110% -> 82%.** `no_rw_check` is load-bearing: the fabric reads
   and writes the same row at the class boundary and provably discards the
   read, and without the attribute the fitter spends hundreds of cells on a
   bypass that is never used.
3. **Two edge slots per cycle, one accumulator.** The dual accumulator existed
   only because the old shared multiplier delivered the direction draw four
   cycles late; per-lane LFSRs made it dead weight, and removing it paid for
   the second slot.

**The cascade, complete.** The LFSR freed the multipliers, which made the dual
accumulator pointless; dropping it freed the arithmetic for a wider fetch;
threshold acceptance freed eleven memory blocks, which is what the wide fetch's
table and the relocated lane-state file are spending; and only once the fetch
was short did two dead drain cycles matter enough to find. Not one of these was
reachable from the design that started this campaign.

**What did not work, recorded.** WGRP = 5 remains unfittable at 208% even with
the lane states relocated: a wide fetch multiplies the neighbour-state muxes,
not just the arithmetic, and forty 64-to-1 muxes do not fit. The route past
parity - a shift-add contribution and hardwired neighbour taps - is identified
and unbuilt.

Scope: one instance, `P = 8`, chromatic schedule, 256-sweep trajectories, one
board, one CPU core, `A_hw = 1.049` - parity by 5%, which is inside the range a
different host or a recompiled reference could move. This is a threshold
crossed, not a rout.
