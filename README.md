# Natural Superposition Computing

Experimental models for **projection-native physical computing**: use one body's complete internal state to expose many simultaneous, correlated physical projections, then let networks of such bodies compute through local field coupling, synchronous relaxation, state retention, and reset.

> This repository is a research prototype, not a claim of quantum speedup or a fabricated device. Its purpose is to turn a spatial intuition into falsifiable mathematics, reproducible simulations, and hardware-facing questions.

## Current state (August 2026)

The project has moved through several measured chapters; the canonical
current-state index is [`docs/FINDINGS.md`](docs/FINDINGS.md), and the
chronological log with every retraction kept in place is
[`docs/RESULTS.md`](docs/RESULTS.md). The headline results:

- **The projection register** ([`cpp/nspc_projection_register.cpp`](cpp/nspc_projection_register.cpp)):
  the primitive implemented as stated — a body whose value is produced by the
  direction it is read from. One body reproduces a single qubit exactly (Born
  rule to 3×10⁻¹⁶, real interference in `HH|0⟩=|0⟩`); the entanglement
  analogue is measured to its ceiling (CHSH → 2, never past); capacity is
  exponentially many distinct readings at constant storage, carrying
  polynomially much information. Full dictionary with exact/partial/absent
  labels: [`docs/QUANTUM_CORRESPONDENCE.md`](docs/QUANTUM_CORRESPONDENCE.md).
- **The fused projection kernel** ([`cpp/nspc_projection_kernel.cu`](cpp/nspc_projection_kernel.cu)):
  10.2× over cuBLAS at D=3 decaying to parity by D≈384, 2×10¹¹ readings/s,
  and beyond 4M bodies the two-pass baseline cannot run at all.
- **The relational computation law**
  ([`docs/RELATIONAL_COMPUTATION.md`](docs/RELATIONAL_COMPUTATION.md),
  experiments 42–52): a binary representation pays a *volume* barrier for
  collective transitions (∝ cutwidth, measured); a continuous relational
  representation pays only a *boundary* barrier (rigid rotation is the
  Laplacian zero mode, measured flat in cluster size and internal coupling).
  On barrier landscapes this flips solve rates from 0/75 to 75/75; on
  locally-navigable landscapes binary wins 24–102× and the null is recorded.
  Success collapses onto two computable dimensionless numbers — a phase
  diagram, not a benchmark. Collective coordinates are *discovered* by the
  dynamics (R≈0.95 vs 0.30 null); on full landscapes the dynamics
  self-organizes *sequences* of collective moves (a cascade binary cannot
  begin: 16/25 vs 0/25). The mechanism needs neither precision nor
  continuity: 4-bit phase state preserves everything, and the minimal
  alphabet is q* = 6–8 local states — the measured volume→boundary barrier
  crossover — so a 3-bit digital clock element with an eight-entry cosine
  table already carries collective computation (experiments 45–48).
- **The frozen level-2 cell specification**
  ([`docs/CELL_SPEC.md`](docs/CELL_SPEC.md)): 3-bit node state, 3–4-bit
  interaction table, 8–9-bit accumulator, midpoint acceptance ROM, ±1 local
  update and an always-on local corrector — at float parity, with an
  experiment behind every width. The mechanism needs no analog physics and
  no continuous dynamics, only state-graph connectivity.
- **The measurement discipline**
  ([`docs/MEASUREMENT_STANDARD.md`](docs/MEASUREMENT_STANDARD.md)): eight
  binding rules; every compiled experiment ships a `--self-check`; designs
  are adversarially refereed before scoring. Every result also carries a
  formal statement (proposition / measured fact / conjecture) in
  [`docs/MATHEMATICS.md`](docs/MATHEMATICS.md) under the four-layer rule of
  [`docs/DOCUMENTATION_STANDARD.md`](docs/DOCUMENTATION_STANDARD.md).
  The retracted claims and the bugs the checks caught are part of the
  record, deliberately.

What this repository does **not** claim: entangled-quantum computation
(ceiling measured at CHSH 2), exponential state (polynomial information,
stated with the correction), victory over per-problem engineered
cluster-move solvers (the named open baseline), or a new computing
paradigm — the device family is Ewing / artificial spin ice / p-bits, and
the narrow novelty candidate (the dual representation-dependent barrier
law) is scoped by the adversarial sweep in
[`docs/PRIOR_ART.md`](docs/PRIOR_ART.md): "we have not found prior work
stating this synthesis", never "this is new".

## Core idea

A conventional logical element is usually presented through one selected value. A physical body can expose a family of relational responses at the same time:

\[
\mathbf p_i = P(q_i)
\]

where `q_i` is the body's complete state and `P(q_i)` is a vector of projections available to different neighbors or sensors. Network dynamics are then driven by local coupling:

\[
\mathbf h_i = \mathbf b_i + \sum_j W_{ij} P(q_j)
\]

The proposed computational resource is not hidden copies of independent variables. It is:

- correlated multi-port fan-out from one physical state;
- internal consistency enforced by body geometry;
- massively concurrent local interaction;
- continuous or multistable relaxation;
- error correction from redundant projections;
- compute and memory in the same physical state.

## What has been demonstrated

### 1. Three-state latch and reset

A continuous orientation with a three-well potential converges from random initial conditions, remains latched after coupling is removed, and resets to a neutral reference state.

### 2. Spatial parallel depth

For a rooted `b`-ary projection tree with `N` bodies:

\[
D = \left\lceil \log_b((b-1)N+1) \right\rceil - 1
\]

synchronous settling rounds are sufficient, versus `N-1` dependent rounds for a chain with the same `N-1` couplers. This is an architectural dependency-depth result, not a measured hardware speedup.

### 3. Fully synchronous recurrent relaxation

A soft three-channel recurrent model solved cyclic planted 3-coloring instances while updating every node each round. A hard fully synchronous ternary baseline entered oscillatory failure; partial/asynchronous hard updates recovered reliability but sacrificed full occupancy.

### 4. Rich projection body

A body with three internal ternary degrees of freedom was given every unique projective linear observation over `GF(3)`. It yields the ternary simplex code:

\[
[13,3,9]_3
\]

- 3 internal trits;
- 27 complete body configurations;
- 13 simultaneous projections;
- every pair of configurations differs in 9 projections;
- nearest-state decoding guarantees correction of 4 corrupted projection channels.

### 5. Cyclic affine recurrent network

A 128-body cyclic network used one anchored body and fully synchronous damped consensus. At 60% independent symbol error, the 13-projection channel reached 95% correct bodies in a median **11.5 rounds**, versus **28 rounds** for direct transmission of the same three internal trits in the recorded experiment.


### 6. Binary cube body

A cube with three complementary face pairs encodes three independent bits.
Treating faces, edges and corners as binary interaction features yields a
nonlinear `(26, 8, 8)` code:

- 3 internal bits and 8 complete corner states;
- 6 face literals, 12 edge minterms and 8 corner minterms;
- 26 simultaneous geometric ports;
- minimum distance 8 and guaranteed correction of 3 arbitrary port flips;
- all 256 three-input Boolean functions available by selecting corner minterms;
- only 3 binary face sensors required for complete state readout.

In the recorded 128-body sparse recurrent experiment at 45% independent port
error, the full cube feature model reached 100% steady-state accuracy in all 10
trials, while the raw three-bit model did not reach 95% accuracy in any trial.
The optimized 26-channel repetition baseline remains stronger for pure storage
in some regimes; the cube ports additionally provide embodied pair logic, full
minterms, routing and coupling.


### 7. Six-face die body

A labelled die is modeled as six simultaneous face outputs, not as only the
value on top. Proper cube rotations generate 24 valid six-direction readout
permutations. The resulting categorical orientation code has length 6, size 24
and minimum Hamming distance 4: one arbitrary bad face readout is guaranteed
correctable. Two adjacent face sensors determine the complete orientation, and
one anchored die reconstructs an entire connected network when relative
rotations are known and cycle-consistent.

See [`docs/RESULTS.md`](docs/RESULTS.md) for the exact scope and limitations of every result.

## Repository layout

```text
src/nspc/        reusable GF(3), projection, channel and network primitives
cpp/             compiled experiments (C++/CUDA); every binary has --self-check
experiments/     reproducible Python simulations
sdk/             IR spec, development rules, domain lowerings, conformance
results/data/    recorded CSV outputs
results/figures/ generated plots
results/reports/ per-experiment technical notes
docs/            findings, results log, standards, theory, hardware path
tests/           mathematical invariants and regression tests
```

The compiled experiments build with plain `g++ -O3 -march=native -std=c++17`
(CUDA ones with `nvcc`); run `--self-check` before trusting any of them:

```bash
g++ -O3 -march=native -std=c++17 -o nspc_register cpp/nspc_projection_register.cpp
./nspc_register --self-check && ./nspc_register --amplitude-check
```

## Run

```bash
python -m venv .venv
source .venv/bin/activate
pip install -e .[dev]
pytest

python experiments/04_simplex_body.py
python experiments/05_affine_recurrent.py --trials 24
python experiments/08_binary_cube.py --trials 10
python experiments/09_six_face_die.py
```

The larger experiments are stochastic and may take longer. Every script exposes command-line controls for reducing trials and samples.

## Research position

The present results support a narrower and testable statement:

> A sufficiently rich physical body can embody a correlated projection code and expose many locally usable relations without materializing each port as an independent stored variable.

They do **not** yet prove:

- quantum coherence or entanglement;
- exponential computational advantage;
- room-temperature hardware feasibility;
- wall-clock or energy superiority over optimized digital solvers;
- independence of all exposed projections.

The next decisive step is a material-specific model with bounded field strength, cross-talk, fan-out loading, thermal noise, readout cost, reset cost, and measured settling time.

## Project status

Early research prototype. Contributions are welcome in nonlinear dynamics, coding theory, spintronics, ferroelectrics, oscillator networks, analog computing, control theory, and hardware simulation.

## Reproducibility note

The tests can run directly from a source checkout:

```bash
python -m pytest -q
```

Editable installation may be performed without build isolation in restricted/offline environments:

```bash
python -m pip install --no-build-isolation -e .
```


### 8. Phase-coupled nonseparability and Bell boundary

A single joint `pi` phase applied to one path of an initially separable
two-body phase state changes its Schmidt rank from 1 to 2, with one bit of
entanglement entropy and concurrence 1. The resulting joint-mode amplitude
state reaches the CHSH value `2 sqrt(2)` and a three-body GHZ tensor reaches
the Mermin value 4.

The same audit also shows the boundary: a strictly local shared-phase model
remains at `CHSH <= 2`, and a generic explicit classical joint-mode tensor
requires `2^N` binary or `6^N` six-state amplitudes. The current result is
therefore mathematical nonseparability / classical mode entanglement, not yet
a loophole-free demonstration of quantum nonlocality or generic quantum
scaling.



### 9. Distributed tensorial phase state without explicit global modes

A nearest-neighbor q-state phase chain was added:

`psi(s_1,...,s_N) = q^(-N/2) exp(2 pi i/q sum_i s_i s_(i+1))`.

It has `q^N` nonzero global amplitudes, exact Schmidt rank `q` across every
internal cut, and an exact matrix-product representation with constant bond
dimension `q`. For six-state bodies this means six coherent virtual channels
per local link and only linear local resources.

Local Fourier measurements on all intermediate bodies localize a maximally
nonseparable q-state pair at the endpoints.

This is a concrete polynomial-resource construction of structured distributed
entanglement. It does not compress a generic arbitrary state, whose required
bond dimension can still grow exponentially.


### 10. Two-dimensional cluster geometry and measurement-based transport

The local phase construction was extended from a one-dimensional chain to a
two-dimensional q-state cluster grid.

A vertical cut crossing H local edges has exact Schmidt rank `q^H` and
entropy `H log2(q)`. For six-state bodies, 2D geometry therefore carries H
parallel six-state virtual channels across the boundary while each local bond
still has dimension 6.

A five-body generalized cluster wire was also validated. Four local Fourier
measurements transport an arbitrary q-state input to the endpoint; the
measurement record determines only modular local X/Z corrections. All
`6^4 = 1296` six-state records were verified.


### 11. Classical software execution benchmark

The local tensor/phase representation was benchmarked against explicit
six-state state-vector expansion.

Structured selected-amplitude queries scale linearly in body count, and
synchronous grid dynamics scale with the number of local edges. Exact full
state expansion still grows as `6^N`.

The software model is therefore a practical fast simulator and may itself be
useful on GPU hardware, but it does not receive the physical circuit's
instruction-free all-edge concurrency.


### 12. Measurement-based universality candidate

The local phase network now contains an explicit universal logical qubit
sector.

A phase-basis measurement on a cluster link implements
`X^m H Rz(alpha)`. Choosing `alpha=pi/4` supplies a non-Clifford `H*T`
operation, while `alpha=0` supplies H.

Two logical wires coupled by one local CZ edge implement an exact entangling
gate after local measurement-dependent Pauli corrections. The resulting
logical gate set is `{H, T, CZ}`.

The full six-state controlled-phase table also creates a maximally
nonseparable rank-6 pair. Physical polynomial-overhead realization remains
the open hardware question.

### 13. Multi-domain specialized solver suite

The project does not require one universal machine. The reusable part is the
projection/factor algebra and compiler/runtime; each task receives its own
compact variables, local constraints and schedule.

The current suite maps the same method to six distinct tasks:

- planted 3-coloring;
- weighted MaxCut;
- linear assignment;
- clue-constrained Latin squares;
- molecular valence / candidate-bond selection;
- associative pattern completion.

The Python research harness solved every recorded trial in the current suite.
This demonstrates representational breadth, not superiority to the best known
specialized algorithm in every domain.

### 14. Native C++ backend

The compiled pairwise kernel uses contiguous `N×q` buffers, an allocation-free
edge loop and C++17 `-O3 -march=native` compilation. On the current CPU/container
it measured roughly 88×–222× faster than the vectorized Python research kernel
on the same projection-relaxation algebra.

The native backend currently covers equality/collision pairwise factors used by
coloring, MaxCut and assignment. Higher-order molecule/chemistry factors remain
in Python until a compiled factor kernel is added. Planned backends include
SIMD-specialized `q=2/3/6`, thread-local OpenMP accumulation and CUDA.


### 13. Native cross-domain effectiveness benchmark

The software and hardware research tracks are now explicitly separated.

A single-threaded native C++ benchmark compares the eight-state projection
solver with discrete local search, loopy belief propagation, DSATUR and the
exact Hungarian algorithm under equal wall-clock budgets.

The current result is selective rather than universal: projection relaxation
wins on associative pattern completion, while dedicated algorithms remain
better for coloring, Max-8-Cut, denoising and assignment. This identifies soft
distributed recovery as the strongest current software use case.


### 14. Quality–cost–noise diagnostic

The initial cross-domain benchmark is now treated as a feasibility baseline,
not a final win/loss verdict.

A native diagnostic separates quality, measured cycles, estimated memory
traffic, input noise, algorithmic noise, optimization ablations and runtime
jitter. It found an unused Gaussian-RNG hot path that cost up to roughly 2×,
and also found that manual q=8 loop unrolling was slower than the compiler's
generic loop.

On the tested synthetic eight-state pattern-completion family, the optimized
projection method has a strong early quality–time advantage over native
multi-start ICM and loopy BP. Weighted Max-8-Cut remains statistically
unresolved.
