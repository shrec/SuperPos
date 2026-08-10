# Relational computation — the law, consolidated

This document consolidates experiments 42–48 into one statement, bounded
further by 45b–52. The chronological detail, including everything that
failed, is in `RESULTS.md`; the code is `cpp/nspc_relational_bench.cpp`,
`cpp/nspc_barrier_mechanism.cpp` and `cpp/nspc_multicluster.cpp`, each with
a `--self-check`.

## The principle

> **Computation can be gained by changing the geometry of the search space,
> not merely by searching it faster.**

A binary representation walks the vertices of the Hamming cube: one step is
one flip. A relational representation gives every variable a continuous phase
and lets couplings act on phase differences. These are not two speeds of the
same walk — they are two different topologies of what is reachable:

- flipping a coherent cluster of `k` spins in the binary space forces passage
  through states where the cluster is partly broken — a **volume barrier**;
- in the phase space, the same transition is a rigid rotation: every internal
  difference `θᵢ − θⱼ` is constant along it, so the internal energy never
  moves and only the boundary coupling varies — a **boundary barrier**, and at
  the planted trap the boundary term is at its maximum, so the path is
  downhill from the first step.

The discrete barrier is not jumped. It does not exist in the other space.

## The evidence

**Where relations lose (42).** On locally-navigable landscapes — random
3-regular, geometric, triangle-frustrated Ising — simulating the relations is
pure overhead: tuned, refereed, time-matched, binary annealing wins every
cell by 24–102×, with fewer passes and 16× less state. The null is real and
scoped.

**Where relations are the only thing that works (42b).** Planted-barrier
instances: clusters of 8, dense inside, weakly antiferromagnetically coupled.
Binary annealing: **0 of 75** across all sizes at a 10–20× deadline. All
three relational variants: **75 of 75**, the 16-bit packed one fastest
(2.6–26 ms).

**The mechanism, measured (43).** `B = max_t E(S_t) − E(trap)` along
successful escapes:

| | binary | relational |
|---|---|---|
| complete cluster, k=8 | 30.0 (predicted 32) | 1.05 |
| complete, k=16 | no escape (pred. 128) | 2.98 |
| W_int = 4, k=8 | no escape (pred. 128) | 2.30 |
| ring cluster, any k | 2.0, flat | 0.49 (k=8) |

The relational barrier is independent of cluster size and of internal
coupling strength, because a rigid rotation breaks no internal relation. The
binary barrier tracks the volume prediction until it becomes a wall.

**The two invariants and the phase diagram (44).** Five topologies (complete,
ring, random 4-regular, dumbbell, grid), sizes, coupling ratios and schedule
time varied independently:

- binary's barrier is monotone in the cluster's **cutwidth** (rings flat at 2
  while size quadruples; the dumbbell — high cutwidth, by construction — the
  hardest); the prefactor is schedule-dependent (0.5–1.4 × 2W·cw);
- relational success collapses onto two dimensionless numbers,

      X = W_int · λ₂(cluster) / W_b        rigidity against boundary shear
      Y = T · b · W_b / k                  rotation time actually available

  monotone in X at fixed (k, Y) across every topology **including the
  dumbbell stress test** (whole-cluster λ₂ low, halves stiff — it landed
  exactly where its λ₂ puts it);
- softness is a **time multiplier, not a wall**: floppy rings escape given
  enough Y (ring k=16: 0 → 12 → 25 of 25 as Y grows 4×, 16×), so the success
  boundary is a smooth trade — required time rises as rigidity falls;
- the rigid rotation is the Laplacian zero mode (`L·1 = 0`); λ₂ prices the
  cheapest bend. Complete: λ₂ = k (stiff). Ring: λ₂ ≈ 4π²/k² (floppy —
  spin waves, not rotation). Both regimes were measured, including the
  relational failures they predict.

**Discovery (43).** On irregular instances — cluster sizes 4–16, ragged
connectivity, 30% hierarchical clusters of two dense halves bound by two weak
edges — the dynamics, told nothing but the couplings, rigidifies exactly the
planted clusters: R = 0.87–0.96 against a matched-random null of 0.26–0.37,
on every instance, and wins the solve on 5 of 6. **The collective coordinates
are discovered, not designed.** Cluster discovery and cluster transition are
one dynamics, not a pipeline.

**What the mechanism is not.** Not momentum: a tuned second-order (inertial)
solver never beat the first-order one, anywhere (42b, 43). Not precision:
16-bit tables (42) and 4-bit phase state (46) preserve the dynamics, the
ranking flip, and the discovery. Not even continuity: a pure q-state clock
Metropolis at q ≥ 6–8 — a 3-bit integer node, ±1 proposals, an eight-entry
cosine table — completes cascades, and q is a rheostat from volume-barrier
(Ising) to boundary-barrier (XY) physics with the crossover at
q* = 2π/arccos(1 − 2B_∂/B(2)) ≈ 7.5 predicted, 6–8 observed (48). What the
mechanism needs is a path in the state graph, and eight states of it
suffice.

## Honest limits

- The triangle-frustrated family is the relational side's measured weakness
  (odd-cycle 120° compromises round badly): binary 20–300× ahead there.
- Floppy clusters (low λ₂) and short schedules (low Y) are measured failure
  regimes, on the diagram.
- On multi-cluster landscapes (45) the law survives as a tendency and as a
  time-response signature — schedule lifts low-X clusters most, binary's
  defects are frozen — but strict per-cluster X-ordering blurs with
  neighbor state; the per-cluster stall predictor is open (Conjecture 5.4:
  four operationalizations failed, one inversion — stalls are late drive,
  not missing drive).
- The integer cell's residual ~2σ completion gap against float (52) is
  open pending seeds.
- The missing baseline, named: **binary + cluster moves** (Swendsen–Wang,
  Houdayer) would likely solve the barrier family too. The claim is not that
  binary can never make collective moves — it is that the relational
  representation gets them, and the discovery of what to move, natively from
  one dynamics, while the binary side needs them designed in per problem.
  Pricing that difference against a generic-cluster-discovery binary solver
  is the top open item.
- Prior art, acknowledged and positioned precisely (an adversarial literature
  sweep is recorded in `PRIOR_ART.md`):
  - the physical device family is Ewing (1890), artificial spin ice, p-bits;
    the algorithmic frame is the oscillator Ising machine;
  - **"continuous/higher-dimensional spin spaces soften Ising barriers" is
    KNOWN** and cannot be claimed: dimensional annealing in the
    Multidimensional Hyperspin Machine (arXiv:2203.16190), the Vector Ising
    Spin Annealer (arXiv:2403.16608), CoVeGA (arXiv:2411.02010), and
    XY→Ising transition annealing in coherent Ising machines (Sci. Rep.,
    2026) all rest on exactly that observation;
  - **"single-flip barrier ↔ cutwidth" is KNOWN** on the discrete side
    (energy-barrier minimization formulated as a minimal-cutwidth problem,
    ~2005 line of work);
  - **"λ₂ governs cluster cohesiveness" is KNOWN** in Kuramoto
    synchronization, closest in Partial Phase Cohesiveness in networks of
    Kuramoto oscillator networks (arXiv:1906.01065).

  The novelty candidate is therefore narrow, and it is this and only this:
  **the dual, representation-dependent barrier law for the same transition —
  cutwidth on the discrete side, the (X, Y) spectral-rigidity/time collapse
  on the continuous side — stated together as a predictive regime map.**
  Difficulty is a property of graph + state-space geometry + move set, with
  a computable invariant per representation. No paper stating this synthesis
  has been found as of the recorded sweep; that is a statement about the
  search, not a proof of absence, and it is scoped in `PRIOR_ART.md`.

## The hardware primitive this licenses

Level-2 hardware does not need to imitate anything quantum. It needs to
implement, cheaply:

    state           4 bits suffice (46); the minimal alphabet is q* = 6-8,
                    so a 3-bit clock node is enough (48)
    local coupling  the graph, chosen with λ₂ in view
    spontaneous synchronization   this is the cluster discovery
    collective zero-mode motion   this is the computation

with an eight-entry cosine table for the clock node (or ~8 KB for the
16-bit packed variant), and a schedule that keeps the pinning term (Ks) at
zero long enough for Y to clear the diagram's boundary. The fully-integer
datapath — 3-bit state, ≥4-bit table, 9-bit accumulator, midpoint-built
acceptance ROM — carries the mechanism with a ~2σ residual against float
still open (50/52); full-datapath parity is not yet claimed.

Design rules, computable in advance for a candidate transition with cluster
graph `G_C`:

1. binary difficulty ≈ `W_int · cutwidth(G_C)` — if small, use binary, it is
   simpler and faster;
2. relational feasibility: `X = W_int·λ₂(G_C)/W_b` and `Y = T·b·W_b/k`
   against the measured boundary — stiff clusters need less time, soft ones
   more, and the trade is smooth;
3. if the transition structure is unknown, the relational dynamics will look
   for it itself — that is the discovery result, and it is the property no
   per-problem engineered move set has.
