# Mathematics of the projection register and relational computation

The formal layer required by `DOCUMENTATION_STANDARD.md`. Statements carry one
of three statuses: **Proposition** (proved here), **Measured fact** (empirical,
with experiment number and scope), **Conjecture** (falsifiable, partially
tested). Experiments live in `cpp/`; the chronological record is `RESULTS.md`.

## 0. Notation

| symbol | meaning |
|---|---|
| `S²` | unit sphere of directions in `R³` |
| `R ∈ SO(3)` | orientation of a body |
| `v ∈ S²` | observation direction |
| `n̂` | face/axis unit vector of a body |
| `G_C = (C, E_C)` | internal graph of a cluster, `k = |C|` |
| `L` | unweighted graph Laplacian of `G_C` |
| `λ₂` | second-smallest eigenvalue of `L` (algebraic connectivity) |
| `cw(G)` | cutwidth: `min_π max_m |{(i,j) ∈ E : π(i) ≤ m < π(j)}|` |
| `W_int, W_b` | internal / boundary coupling magnitudes (integers here) |
| `b` | number of boundary edges of a cluster |
| `H(s)` | Ising energy `Σ_{(i,j)∈E} J_ij s_i s_j + Σ_i h_i s_i`, `s_i ∈ {±1}` |
| `E_cpl(θ)` | coupling energy `Σ_{(i,j)∈E} J_ij cos(θ_i − θ_j) + Σ_i h_i cos θ_i` |
| `K_s` | SHIL pinning coefficient (term `−(K_s/2) Σ cos 2θ_i`) |
| `T_sim` | simulated time, `steps × dt` at reference `dt = 0.1` |
| `B` | escape barrier, Definition 4.2 |
| `χ(G)` | chromatic number of graph `G` |
| `P` | parallel lane count of a fabric |
| `TTS(p)` | time to solution at target probability `p`, Definition 6.10 |
| `A_hw(P)` | architectural speedup at `P` lanes, Definition 6.10 |

---

## 1. The register

**Definition 1.1 (body, reading).** A body is a finite set of faces
`{(n̂_f, a_f, ℓ_f)}` — outward unit normal, area, label — with orientation
`R ∈ SO(3)`. The reading along `v ∈ S²` is

    read(R, v) = argmax_ℓ Σ_{f: ℓ_f = ℓ} a_f · max(0, ⟨R n̂_f, v⟩).

**Proposition 1.2 (relational invariance).** For any `Q ∈ SO(3)`,
`read(QR, Qv) = read(R, v)`. *Proof.* `⟨QRn̂, Qv⟩ = ⟨Rn̂, v⟩` since `Q` is
orthogonal; the argmax is unchanged. ∎ (Verified numerically, register
self-check.)

**Proposition 1.3 (coin threshold).** For a cylinder of radius `r`,
half-thickness `h`, with the rim carrying one label: the face label is read
iff the tilt `ϑ` of the axis against `v` satisfies `tan ϑ < πr/4h`;
equivalently the neutral (rim) region of the sphere has measure
`1/√(1+(πr/4h)²)` in `|cos ϑ|`. *Proof.* Projected areas: face
`πr² cos ϑ`, rim `4rh sin ϑ`; equate. ∎ (Measured to 0.01 at four aspect
ratios.)

**Measured fact 1.4 (single-qubit layer).** With amplitudes
`α = cos(ϑ/2)`, `β = e^{iφ} sin(ϑ/2)` assigned to (axis, reading direction):
Born rule `P(+) = (1+⟨n̂,v⟩)/2` exact to 3×10⁻¹⁶; `HH|0⟩ = |0⟩` at
`P = 1.000000`; CHSH over product states converges to 2 from below
(1.7308 → 1.9875 over settings grids 20→160) and never exceeds it.
(Register, `--amplitude-check`.)

## 2. Capacity

**Proposition 2.1 (cell counting).** `N` bodies with `d` labels each induce
a partition of `S²` by `O(Nd)` closed reading-boundary curves; a curve
arrangement with pairwise-bounded intersections yields `O((Nd)²)` cells, so
the single-direction word map `v ↦ (read_1(v),…,read_N(v))` has image size
`O((Nd)²)`. With `κ` independent directions the joint image size is the
product, `capacity(κ) = capacity(1)^κ`. (Measured: `N^1.97` growth; stereo
477 vs mono² = 484 at `N = 2`.)

**Proposition 2.2 (information bound).** A single body read along `D`
directions has its axis localized to one cell of an arrangement of `2D`
small circles on `S²`, hence at most `4D² − 4D + 2` cells: extractable
information per body is `O(log D)` bits, never `3^D`. *Corollary.* The
exponential in Proposition 2.1 is image size (useful when readings are
consumed as functions), not storage. ∎

## 3. The two energies

**Definition 3.1.** `H(s)` on `s ∈ {±1}^n`; `E_cpl(θ)` on `θ ∈ [0,2π)^n`
(notation table). Binarization: `s_i = sign(cos θ_i)` with the tie broken to
`+1`.

**Proposition 3.2 (commensurability).** If every `θ_i ∈ {0, π}` then
`E_cpl(θ) = H(s(θ))`. *Proof.* `cos(θ_i − θ_j) = s_i s_j`,
`cos θ_i = s_i`. ∎ Barriers measured on `E_cpl` and on `H` are therefore on
one scale.

## 4. Barriers

**Definition 4.1 (escape instance).** Two clusters with internal graph
`G_C`, internal couplings `−W_int`, joined by `b` edges of `+W_b`. Trap:
both clusters aligned. Ground: opposite.

**Definition 4.2 (barrier).** Along a trajectory `(S_t)` that first reaches
the ground energy at time `t*`: `B = max_{t ≤ t*} E(S_t) − E(S_0)`, with
`E = H` for discrete states and `E = E_cpl` for phases.

**Proposition 4.3 (discrete volume barrier, complete cluster).** Any
single-flip path flipping `C` with `G_C = K_k` passes a state with
`m = ⌊k/2⌋` flipped spins, at internal energy `2W_int·m(k−m)` above the
trap; hence `B ≥ W_int·k²/2 − O(bW_b + k)`. *Proof.* Internal broken pairs
after `m` flips number exactly `m(k−m)`; each broken edge costs `2W_int`;
the boundary can offset at most `2bW_b` and ordering cannot avoid the
midpoint. ∎ (Measured: 30 vs predicted 32 at `k=8, W=1`; no escapes at
`k ≥ 16` — exp 43.)

**Measured fact 4.4 (discrete barrier tracks cutwidth).** Across five
topologies, measured `B` is monotone in the greedy cutwidth estimate, with
`B/(2W·cw) ∈ [0.5, 1.4]`; rings sit at `B = 2W·cw(C_k)/2 = 2W` flat in `k`.
The prefactor is schedule-dependent; cutwidth is the complexity variable,
not an exact law. (Exp 44, `--cutwidth`.)

**Proposition 4.5 (zero mode).** Let `θ_i = φ` for all `i ∈ C` (rigid
rotation). Internal energy is invariant: for the linearization
`ΔE_int ≈ (W_int/2)·δᵀLδ` about a synchronized cluster, the rigid mode
`δ = c·1` satisfies `L·1 = 0`. The cheapest deformation costs `W_int·λ₂`
per unit norm. *Proof.* Standard Laplacian facts; the quadratic form of
`Σ (1−cos(δ_i−δ_j))` about 0 is `δᵀLδ/2`. ∎

**Proposition 4.6 (the trap is a ridge).** Along the rigid mode `φ` of the
wrong cluster, `E_cpl(φ) = const + bW_b cos φ` (boundary edges only), which
is *maximal* at the trap `φ = 0` and decreases monotonically to the ground
at `φ = π`. Hence the continuous barrier along this path is `0` at
`K_s = 0`. *Proof.* Internal terms constant by Prop 4.5; each boundary
antiferro edge contributes `W_b cos φ` up to the (bounded) offsets of the
attachment nodes. ∎ (Measured: `B_rel = 0.25–3` across all `k ≤ 16` and
`W_int ≤ 4` — exp 43.)

**Proposition 4.7 (SHIL restores a volume term).** With pinning on, the
rigid rotation costs `E_pin(φ) = (K_s k/2)(1 − cos 2φ)`, linear in `k`.
Hence the barrier-free path exists only while `K_s` is small — the reason
the `K_s` ramp must start at zero. ∎

## 5. The two invariants and the phase diagram

**Definition 5.1.**

    X = W_int · λ₂(G_C) / W_b        (static rigidity ratio)
    Y = T_sim · b · W_b / k          (static rotation-time budget)

Motivation: the boundary shear deforming the cluster is `O(W_b)` per
attachment node against restoring stiffness `W_int λ₂` (Prop 4.5); the
rigid-mode angular velocity under boundary torque is `O(bW_b/k)`, so the
rotation time is `O(k/(bW_b))`.

**Measured fact 5.2 (collapse, isolated escapes).** Over five topologies
(complete, ring, random 4-regular, dumbbell, grid), `k ∈ {8..36}`,
`W_int ∈ {1,2,4}`, `W_b ∈ {1,2}`, `b ∈ {2,4}`, `T` over 16×: at fixed
`(k, Y)` escape probability is monotone in `X` across all topologies
(including the dumbbell, whose whole-cluster `λ₂` is low); at large `X` a
single threshold band `Y* ∈ [51, 205]` covers all `k`; at small `X`,
required `Y` grows smoothly — softness is a time multiplier, not a wall.
Resolution: 4× grid in `Y`, 25 seeds per cell. (Exp 44, `--phase`.)

**Measured fact 5.3 (interacting landscapes blur the static law).** On a
ten-cluster heterogeneous ring: the time-response signature survives
(schedule lifts low-`X` clusters most: rings 0.52 → 0.96), binary's
per-cluster failures are schedule-independent (frozen at 0.44–0.52), but
identical-`X` clusters resolve at rates differing by up to 0.28 depending
on neighbor state. (Exp 45, `--predict`.)

**Conjecture 5.4 (dynamic invariants).** Define the instantaneous boundary
torque and effective budget of cluster `C`:

    τ_C(t) = Σ_{i∈C, j∉C} J_ij sin(θ_j − θ_i),
    Y_eff(C) = (1/k) ∫ |τ_C(t)| dt,
    X_eff(t) = W_int λ₂ / |boundary forcing(t)|.

Claim: in interacting landscapes, per-cluster outcomes (including cascade
stalls) are predicted by `(X_eff, Y_eff)` where the static `(X, Y)` blur.
Falsified if stalled and non-stalled clusters have indistinguishable
`Y_eff` and rigidity histories.

*Status (exp 45b, first test): the operationalization via `∫|τ_C|dt` and
`min R_C` FAILED to separate stalled from flipped clusters (medians 34.8
vs 35.5 and 0.869 vs 0.874 over 43/132 cluster-runs).* The unsigned-torque
integral is dominated by thermal fluctuation, not coherent drive.

*Status (exp 47, second test): the coherent-drive statistics also fail as
whole-run integrals — directed work `W_C = ∫ τ_C dφ_C` gives medians 6.34
(flipped) vs 5.86 (stalled), and the torque–velocity correlation
`⟨τ_C φ̇_C⟩/√(⟨τ²⟩⟨φ̇²⟩)` gives 0.221 vs 0.202.* The flip is a temporally
localized event (~10² steps of ~10⁴); any whole-run integral dilutes it
into equilibrium noise, and stalled clusters downstream of a dead front
contribute pure equilibrium statistics indistinguishable from a flipped
cluster's post-flip equilibrium. The conjecture remains open under an
**event-aligned** statistic: the same quantities windowed around front
arrival at each cluster.

*Status (exp 49, third test): the sliding-window coherence
`C_τ(Δ) = |Σ_window τ| / Σ_window |τ|` (Δ = 64 samples) separates the
groups — but INVERTED: stalled clusters peak at 0.975 against flipped
clusters' 0.937.* A stalled cluster at the dead front's face receives
*sustained* coherent torque from its flipped neighbor for the rest of the
run — coherent drive that arrives after the `K_s` ramp has pinned the
cluster (Prop 4.7's volume term). The stall mechanism is therefore not
missing drive but **late drive**: the refined conjecture is that the
predictor is the *arrival time* of the first high-`C_τ` window relative to
the pinning schedule `K_s(t)`, and this is the fourth (untested)
operationalization. *Status (exp 51, fourth test): the timing predictor `t_coh < t_lock`
fails at the base rate (accuracy 0.743 vs base 0.754, zero true
negatives): early-transient coherence is universal, so an unconditioned
`C_τ` threshold crossing carries no information.*

*Status (exp 54, fifth test): the CAUSAL window — upstream flipped ∧
coherent ∧ directed toward the target basin, first arrival before
`t_lock` — is the first operationalization above the base rate: accuracy
0.857 vs 0.806 over 350 cluster-records (tp 279, fn 3, fp 47, tn 21).*
Its structure localizes the remainder: absence of a useful window predicts
stall perfectly (the necessary condition is real), but 47 front-face
clusters stalled despite an early, correctly-directed window — arrival is
necessary, **persistence** is what is still unmeasured, since the rotation
needs ~`k/(bW_b)` time units of sustained drive against the closing `K_s`
ramp. Sixth operationalization (named, untested): the useful window's
duration or integrated directed drive. Ledger: five tests, four failures,
one partial success.

*Status (exp 55, intervention): the late-drive mechanism is confirmed
CAUSALLY.* Two interventions built on it both convert stalls: an online
local schedule rewind (detector fires → that cluster's `K_s` reopened)
lifts completion 34/50 → 46/50 converting 13 stalls at ~zero extra
compute; a checkpoint rollback with future-derived correction (identical
past restored, PRNG included, one cluster's `K_s` held open until the
observed `t_front`) lifts 34/50 → 37/50 at +61% compute — in a cascade,
lateness compounds downstream faster than single-target rollbacks can
chase. The conjecture's mechanism component is settled by intervention;
only its *prediction* component (who will stall, before it happens)
remains open at the sixth operationalization.

*Status (exp 56, sixth test — the persistence variable).* Define the
delivered directed impulse over causally valid windows,

    Z = (1/π) ∫_{upstream flipped ∧ C_τ > 0.9 ∧ τ_∥ > 0} τ_∥ dt,

the fraction of a rigid transition's required angle that the boundary
actually delivered. **Measured: median 0.401 for flipped groups against
0.150 for stalled — the cleanest separation of any stall statistic (2.7×
against 1.08× for directed work).** The predicted threshold `Z ≥ 1` fails
(accuracy 0.263): a transition completes once the readout crosses `π/2`
and the cluster's own relaxation finishes the turn, so the boundary need
not deliver the full `π`; the normalizing constant was a guess. With the
threshold calibrated on half the seeds and scored on the other half,
accuracy is **0.891 against a base rate of 0.806** (tp 140, fn 1, fp 18,
tn 16). Ledger: six operationalizations — four failures, one partial
success (arrival, 0.857), one working variable with a calibrated rather
than derived constant. The causal chain is measured end to end: front
arrives → correct coherent drive appears → drive persists → rotation
completes. **Open:** deriving the constant rather than fitting it — and the
right formulation is separatrix crossing, not full rotation. On the reduced
rigid-cluster angle `φ` with `U_eff(φ,t) = U_lock(φ,K_s(t)) +
U_boundary(φ,t)`, the question is the directed work needed to push `φ`
past the unstable separator, after which internal relaxation completes the
turn; this is why `Z ≈ 0.4` rather than `1` is the expected scale.

## 6. Sequential collective computation

**Definition 6.1 (cascade instance).** A chain of `m` clusters, internal
`−W_int`, consecutive clusters joined by `f` ferromagnetic edges, a local
field `h` on cluster 0 only, all clusters planted against the field.

**Measured fact 6.2.** For `m = 8`, `K_8` clusters, `f = 2`, `h = 3`: every
single flip strictly raises `H` (enumerated), and binary completes 0/25;
the phase dynamics completes 16/25 with cluster last-flip times forming a
temporally ordered front from the anchored end (medians
0, 202, 368, 469, 428, 412, 618, 699), with concurrent mid-chain
nucleation. Discovery, construction and execution of each collective move
occur within one dynamics. (Exp 45, `--cascade`.)

**Measured fact 6.4 (precision floor below 4 bits).** Quantizing the phase
state to `B` bits after every update leaves the mechanism intact down to
`B = 4` (sixteen phase levels): cascade completion 16, 16, 16, 15, 15, 18
of 25 for `B = 16, 12, 10, 8, 6, 4`; landscape resolution 0.80–0.86 flat;
cluster coherence `R ≈ 0.944–0.956` flat. Scope: state quantization only —
arithmetic in double; table precision separately measured at 16 bits
(exp 42 packed). The zero-mode escape is not a precision phenomenon.
(Exp 46, `--bits`.)

**Measured fact 6.3 (emergent coordinates).** On irregular instances
(cluster sizes 4–16, ragged connectivity, hierarchical weakly-bound
subclusters), the circular concentration over planted clusters reaches
`R = 0.87–0.96` against a matched-random null of `0.26–0.37` at every
checkpoint, with nothing but the couplings supplied. (Exp 43,
`--discover`.)

**Proposition 6.5 (clock step cost).** In the `q`-state clock model
(`θ ∈ {2πj/q}`), two neighbors one step apart cost `W(1 − cos 2π/q)` per
edge above alignment, against `2W` for an Ising-broken edge. Hence a
flip-once rotation path of a cluster has volume barrier

    B_vol(q) ≈ B(2) · (1 − cos 2π/q) / 2,

falling monotonically in `q`, while the boundary contribution `B_∂` (of
order `2bW_b`, plus thermal overshoot) does not depend on `q`. *Corollary
(crossover).* The measured barrier should follow
`B(q) ≈ max(B_vol(q), B_∂)`, flooring at `B_∂` beyond
`q* = 2π / arccos(1 − 2B_∂/B(2))`. For `B(2) = 30`, `B_∂ ≈ 5`:
`q* ≈ 7.5`. ∎

**Measured fact 6.6 (minimal q, and the mechanism of the threshold).**
Exp 48, cascade landscape, 25 seeds, two dynamics — snapped-Langevin
(`q`-state register, continuous update) and pure clock Metropolis
(single-node ±1 steps, the digital primitive):

| q | Langevin cascade | clock cascade | clock barrier B | B_vol prediction |
|---:|---:|---:|---:|---:|
| 2 | 0/25 | 1/25 | 28.0 | 30.0 |
| 4 | 1/25 | 1/25 | 25.0 | 15.0 |
| 6 | 9/25 | 12/25 | 8.5 | 7.5 |
| 8 | 16/25 | 19/25 | 5.7 | 4.4 |
| 12 | 15/25 | 16/25 | **5.4 (floor)** | 2.0 |
| 16 | 18/25 | 21/25 | **5.7 (floor)** | 1.1 |

Both dynamics transition between `q = 5` and `q = 8`, and the measured
barrier follows `B_vol(q)` until it floors at `B_∂ ≈ 5.5` — the functional
threshold coincides with the volume→boundary crossover of Prop 6.5
(`q* ≈ 7.5` predicted, 6–8 observed). **`q` is a rheostat that carries the
representation continuously from Ising (volume-barrier) to XY
(boundary-barrier) physics, and the minimal alphabet for collective
computation is the crossover point.** Scope: `q = 4` at 25.0 exceeds the
ideal-ordering prediction 15.0 (finite-`T` Metropolis does not follow the
optimal ordering, consistently with Measured fact 4.4); odd `q` escape
rows are censored because the Ising ground energy is not representable on
an odd-`q` grid for antiferromagnetic boundary edges (`π ∉ {2πj/q}`), an
artifact of the target definition, recorded, not hidden.

**Measured fact 6.7 (the fully-integer cell, and its bisection; exps 50,
52).** A clock cell with 3-bit state, cosine table at `cbits`, integer
`ΔE` accumulator and acceptance as a 16-bit-threshold ROM over 32
temperature plateaus carries the cascade mechanism for `cbits ≥ 4`
(7–12 of 25). Two harness biases were found by coupled comparison
(identical states, proposals and random draws): (i) plateau-START ROM
temperatures over-accept systematically, with bias `E[P_float − P_ROM]`
peaking at −0.029…−0.036 exactly in the critical band `ΔE/T ∈ [0.5, 2)`,
independent of `cbits` — corrected by midpoint ROMs; (ii) the float and
integer cosine tables disagree on the sign of zero at perpendicular
states, giving the two cells different readout tie conventions — under the
unified strict convention (down iff the angle is strictly inside
`(π/2, 3π/2)`) the float reference itself drops from 19/25 to 13/25.
Corrected comparison at 25 seeds: float 13/25 vs integer ≈ 8/25.
*Resolved at 200 seeds (exp 53): the gap was sampling noise — integer
60–87/200 against float 63/200 for `cbits ≥ 3`, with clear degradation only
at `cbits = 2`. There is no architecture-level integer penalty at
`cbits ≥ 3`.* Scope: one landscape, `q = 8`. *Correction note for
Measured fact 6.6:* its absolute clock completion rates were measured
under the lenient tie convention and shift down under the strict one; the
`q*` location is unaffected because all `q` shared one convention within
that scan.

**Definition 6.8 (update schedules).** One sweep updates every node exactly
once with the level-2 cell's datapath (Measured fact 6.7). The *sequential*
schedule updates nodes in index order, each update reading the current
state. The *chromatic* schedule fixes a proper coloring `V = V_1 ∪ … ∪ V_K`
and updates the classes in order, all nodes of one class simultaneously,
each reading the pre-class state. The *synchronous* schedule updates all
`n` nodes simultaneously from a double-buffered pre-sweep state. Each node
draws from its own PRNG stream in the non-sequential schedules.

**Proposition 6.9 (class serialization).** If `V_k` is independent in `G`,
the simultaneous update of `V_k` (each node's proposal and acceptance
computed from the pre-class state, with per-node independent randomness)
produces the same state as updating `V_k`'s nodes one at a time in any
order. *Proof.* The local energy of `v` depends only on `v` and `N(v)`;
independence gives `u ∉ N(v)` for `u, v ∈ V_k`, so no update in the class
changes any other class member's local energy, and the per-node draws are
independent of order. ∎ *Corollary.* The chromatic schedule is the
sequential single-site Metropolis dynamics in color-major node order — the
same chain family as the sequential sweep, at `Σ_k ⌈|V_k|/P⌉` lane slots
per sweep on `P` lanes instead of `n`. (Verified bit-for-bit by the exp-58
self-check: forward and reversed in-class serialization agree exactly.)
*Remark.* No such reduction exists for the synchronous schedule: adjacent
nodes read each other's old state (the antiferromagnetic pair that swaps
sides forever at low temperature is the standard counterexample), so its
dynamics is a different algorithm and its solving power is an empirical
question, not a corollary.

**Definition 6.10 (TTS and architectural speedup).** For a schedule run at
annealing length `t` sweeps with per-run solve probability `P_solve(t)`,

    TTS(p; t) = t · max(1, ln(1−p) / ln(1−P_solve(t))),

the expected total sweeps of independent fixed-length restarts until
cumulative success probability `p`; `TTS(p) = min_t TTS(p; t)` over the
measured ladder of lengths. A minimum on the ladder's lower edge is an
upper bound on the true `TTS(p)`, not an estimate of it. The architectural
speedup of a scheduled fabric at `P` lanes is

    A_hw(P) = U_seq / S_sched(P),

where `U_seq` is the sequential engine's `TTS(p)` in node-update slots
(`t · n`) and `S_sched(P)` the scheduled fabric's `TTS(p)` in lane slots
(`t · Σ_k ⌈|V_k|/P⌉` chromatic, `t · ⌈n/P⌉` synchronous). `A_hw` assumes
both engines share the per-update datapath cost; silicon-level discounts
(memory ports, fanout, clock) are outside it.

**Measured fact 6.11 (schedule robustness and the parallel ceiling;
exp 58).** On the cascade instance of Definition 6.1 (`m = 8`, `K_8`,
`f = 2`, `h = 3`), with the level-2 cell of Measured fact 6.7 held fixed,
at 400 seeds per point over schedule lengths `t ∈ {32, …, 65536}` sweeps:
the sequential, per-node-RNG sequential, chromatic and synchronous
schedules' `P_solve(t)` agree within binomial noise — max `|z| = 2.0` over
36 rung-wise comparisons against the sequential reference, with sign flips
across the ladder. `TTS(0.99)` in sweeps (all ladder minima interior):
sequential 21,861 `[14,340, 33,488]` at `t = 256`; per-node-RNG 21,255
`[15,768, 28,794]`; chromatic 21,861 `[14,340, 33,488]`; synchronous
28,278 `[20,087, 40,005]` at `t = 512`. With `χ = 8` exact for the cascade
graph (complete-8 clusters force `χ ≥ 8`; an exact coloring achieves it),
`A_hw` saturates at `n/χ = 8.00` `[3.4, 18.7]` for the chromatic schedule
at every `P ≥ 8`, while the synchronous schedule at `P = 64` predicts
`A_hw = 49.5` `[22.9, 106.7]` — its ×1.29 sweep penalty (point estimate,
bands overlapping) is far below its 8× lane advantage over the chromatic
ceiling. RNG partitioning into per-node streams has no measurable effect.
Scope: one instance family, `p = 0.99`, architectural slot units (equal
per-update datapath cost assumed); silicon-level discounts excluded.

**Definition 6.12 (channel null, cost ledger, value).** An interaction
channel occupying `b` extra state bits per node is compared against the
*equal-bit null*: the pure phase cell at `q' = q · 2^b`, same instances,
seeds, budget ladder and `TTS(p)` estimator. Its cost is the five-entry
ledger

    C_c = (C_state, C_LUT, C_routing, C_connectivity, C_parallelism),

reported componentwise: state bits (plus schedule buffers), added
interaction-table address bits (additive for separable kernels
`K = Σ_c K_c(Δ_c)`, multiplicative for joint tables), added ports per
node, activated/deactivated working-graph edges, and the induced change in
`χ` and class balance (hence lane slots per sweep). The scalar
`V_c = ΔTTS / C_c` under a stated unit basket is a *ranking device only*;
the ledger is the record. (Governing procedure: `INTERACTION_ISA_GATE.md`;
these are procedural definitions, not claims about any landscape.)

## 7. Task-level measured facts (experiments 39–42b)

**Measured fact 7.1 (compiled solver verdicts; exp 39).** On sparse local
Ising/MRF families, compiled and budget-matched under the standard's
protocol: simulated annealing solves 84/84 instances, projection
relaxation 54/84, at two-to-three orders worse PAR10 and 17× the working
set for the latter. This forced the retraction of the CPU
projection-beats-annealing claims of experiments 22–38 (recorded in the
log). Projection > ICM and BP survives on every family.

**Measured fact 7.2 (the fused kernel law; exps 40, 40b).** The fused
projection-and-quantize kernel beats cuBLAS-plus-quantize by 10.2× at
`D = 3`, decaying approximately as `1/D` to parity past `D ≈ 384`, at
183–211 × 10⁹ readings/s, linear in body count; past 4 × 10⁶ bodies the
two-pass baseline cannot allocate its score matrix at all while the fused
kernel never materializes it.

**Proposition 7.3 (equivalence null; exp 41).** A rigid body pivoted at
its center of mass in a uniform field feels zero gravitational torque for
any total mass, and torque-free orientation dynamics depend only on
inertia ratios, which are density-independent; hence uniform mass is
invisible to reading and to gravity-driven motion. ∎ (Verified to
2 × 10⁻¹⁷.) *Companion measured facts:* the displaced-weight Born rule
`P(face) ∝ ∫_band e^{−βεu} du` (Langevin matches quadrature at all
temperatures), and the first non-separable orientational coupling of two
offset weights, `E ≈ −(λ m² δ²/s³)[n̂₁·n̂₂ − 3(n̂₁·x̂)(n̂₂·x̂)]` —
dipole-dipole at `O(δ²/s³)`, referee-verified.

**Measured fact 7.4 (representation comparison at task level; exps 42,
42b).** Tuned, refereed and time-matched on the same Ising instances:
binary annealing wins every locally-navigable cell by 24–102×; on
planted-barrier families binary solves 0/75 while all three relational
variants solve 75/75. The two statements together are the task-level form
of the barrier laws of §4.

**Measured fact 7.5 (silicon realization; exp 59).** The integer clock cell
of `CELL_SPEC.md`, synthesized for an EP4CE6E22C8N (1,339 logic elements,
93,304 memory bits, 9.0 ns setup slack at 12.5 MHz), reports node states
identical to the C++ reference for the cascade instance: all 64 states, sweep
8191, byte for byte, reproduced across three runs and 37 frames. Two
divergences invisible to simulation were required to reach it: synchronous M9K
read latency where the simulation read combinationally, and a 10.7 ns setup
violation on the 64x64 PRNG multiply at the full oscillator rate. Scope: one
instance, one seed, one board; no timing or throughput claim.

**Proposition 7.6 (bit-exactness collapses the equal-probability
condition; exp 60).** Let a hardware schedule `H` and a reference schedule
`R` produce identical state trajectories for every seed. Then
`P_solve^H(t) = P_solve^R(t)` identically, so for any target `p` the
time-to-solution of Definition 6.10 satisfies
`TTS_H(p) / TTS_R(p) = τ_H / τ_R`, where `τ` is the wall-clock cost of one
sweep including its share of restart overhead. ∎ The sampling uncertainty
in `P_solve` — which dominates the width of every other comparison in this
repository — cancels exactly, and the acceleration ratio carries only the
uncertainty of two timing measurements. This is the formal reason
`VERSION_B_PROTOCOL.md` makes equivalence a precondition rather than a
courtesy: proving it does not merely justify the comparison, it removes
the comparison's dominant error term.

**Measured fact 7.7 (the parallel fabric on silicon; exp 60).** The
chromatic 8-lane fabric on an EP4CE6E22C8N (4,985 logic elements, 99,584
memory bits, 20 of 30 embedded multiplier elements, 50 MHz, +3.349 ns
setup slack) reproduces `runScheduled(·, Chromatic, ·)` bit for bit at ten
checkpoints across three seeds and three schedule lengths, and on the board
reports states and cycle count identical to simulation. Cost: 3.99 cycles
per node-update against version A's 20.07, at 4× the clock, hence 19.8×
version A's wall clock at equal `P_solve`. By Prop 7.6,
`A_hw = 0.306` against one i5-14400F core running the same schedule — the
fabric is 3.27× slower. Measured cycle budget per class step: 27.96 of
31.96 cycles are the phases serialized through the single shared 64×64
multiplier, which 30 nine-bit multiplier elements cannot replicate per
lane. Scope: one instance, one colouring, `P = 8`, chromatic schedule,
this part; no energy claim (the CPU-side meter was invalid under host
contention).

**Measured fact 7.8 (the restart harness on silicon; exp 61).** The fabric
with an on-chip restart controller and success detector (5,402 logic
elements, 86% of an EP4CE6E22C8N, +3.416 ns setup slack at 50 MHz) executed
400 independent 256-sweep trajectories from seeds 700..1099 and reported 21
solves with per-run outcome word `0x80480001` — identical to the reference
in *which* runs solved, not merely how many, and identical to exp 58's
chromatic row. Its cycle counter read 26,614,053, exactly the simulated
value over the whole 400-run measurement. Directly measured wall clock for
the identical 400 runs: 164.74 ms on one i5-14400F core against 532.28 ms
on the board, so
`A_hw = 0.310` by direct measurement, against 0.306 by the Prop 7.6
composition — agreement to 1.2%. Scope: one instance, `P = 8`, chromatic
schedule, 256-sweep trajectories, one board, one core; no energy claim.

**Measured fact 7.9 (randomness ablation; exp 62).** On the cascade under
the chromatic schedule at 400 seeds, `TTS(0.99)` is statistically
indistinguishable between the reference generator (xorshift64*, 21,861
[14,340, 33,488]) and a 32-bit LFSR (19,908 [13,304, 29,935]): the 64x64
output multiply is not load-bearing. The acceptance draw may be replaced by
a constant threshold `r` only in the permissive regime — `r >= 0.5` solves 0
of 400 at every rung of the ladder, while `r = 0.0078` gives 22,379
[16,480, 30,540]. The deterministic-threshold family is Dueck and Scheuer
(1990). Fully deterministic variants are unresolved: their minima lie on the
ladder's bottom rung.

**Measured fact 7.10 (the cascade separation, correctly funded; exp 63).**
A relational pass costs 11.87x a binary pass (11.49–12.16 across 16
instances), so the equal-pass comparison of exp 45 gave the relational
solver 11.9x the wall clock. Funded at equal measured wall clock (binary
~97,000 passes against 8,192) over 16 independently generated instances:
relational 513/800 = 64.1% [60.7, 67.4], binary 14/800 = 1.75%
[1.05, 2.92]. The separation survives with a four-fold narrower interval.
Scope: the binary side remains single-spin-flip on one schedule; no
cluster-move or replica-exchange baseline is included (Q-A).

**Measured fact 7.11 (the lean fabric on silicon; exp 64).** Replacing the
shared xorshift64* with per-lane 32-bit LFSRs, the drawn Metropolis test with
a threshold cutoff, and splitmix64 seeding with a multiply-free xorshift walk
yields a fabric that is bit-exact against its C++ reference at 8 checkpoints
and, on an EP4CE6E22C8N at 50 MHz, executes the identical 400-restart
measurement in 14,781,200 cycles against 26,614,053 — **1.80x fewer** — with
the same 14 solves on the same runs (`0x00000040`). Cost per node-update
falls 3.99 -> 2.25 cycles, restart cost 1,089 -> 105 cycles, memory 99,584 ->
8,960 bits; logic rises 5,402 -> 6,049 elements. `A_hw = 0.526`: still 1.90x
slower than one i5-14400F core, as the pre-registered floor arithmetic
predicted (<= 10.05 cycles per class step needed, 10 floored by the edge
fetch, ~1.7x expected gain).

## 8. Open formal problems

1. Prove the collapse of Measured fact 5.2 for a model family (e.g. exact
   escape-time asymptotics for the rigid mode with Langevin noise:
   Kramers-type analysis on the `φ` coordinate with potential
   `bW_b cos φ + (K_s(t) k/2)(1−cos 2φ)`).
2. Sharpen Prop 4.3 to arbitrary `G_C`: is
   `B = 2W_int·cw(G_C) − Θ(bW_b)` tight for optimal orderings, and which
   schedules realize it?
3. Characterize the spin-wave failure of floppy clusters: predicted
   threshold from the dispersion of `C_k` (`λ₂ ≈ 4π²/k²`) against the
   `K_s` ramp rate.
4. The precision floor is answered for state (flat to 4 bits, MF 6.4) and
   bounded for the full datapath (MF 6.7); open residuals: the sub-4-bit
   regime, and the ~2σ integer-vs-float completion gap of exp 52.
