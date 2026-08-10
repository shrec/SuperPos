# Prior art — the adversarial sweep and where novelty actually stands

An adversarial literature sweep (five independent search angles plus a
completeness critic, 177 retrievals, August 2026) attempted to REFUTE the
novelty of the synthesis in `RELATIONAL_COMPUTATION.md` /
`MATHEMATICS.md` §4–5. Verdict on every angle: **NOT_FOUND** — no work
located that states the dual representation-dependent barrier law or the
(X, Y) collapse. That is a statement about the search, not a proof of
absence; the residual risks are listed at the end, deliberately.

## What is definitely known (and can never be claimed)

**The discrete half — barrier = cutwidth — is established literature:**

- J.-C. Anglès d'Auriac, M. Preissmann, A. Sebő, *Optimal cuts in graphs
  and statistical mechanics*, Math. Comput. Modelling 26, 1–11 (1997) —
  the earliest explicit formalization found: minimizing the peak energy of
  a flip-once ordering **is** the cutwidth problem; solves regular trees.
- A. Montanari, G. Semerjian, *On the dynamics of the glass transition on
  Bethe lattices*, J. Stat. Phys. 124, 103 (2006), arXiv:cond-mat/0509366 —
  §VI.B is literally titled "The minimal cutwidth problem"; prefix-cut
  picture, Yannakakis's tree algorithm as message passing, Arrhenius law
  verified by MC. (This is the "~2005 paper".) Full-text check: no
  continuous spins anywhere in it.
- Physics precursor: C. L. Henley, Phys. Rev. B 33, 7675 (1986); dynamics
  side: Berger–Kenyon–Mossel–Peres (2005), cutwidth orders bounding Glauber
  mixing.

Our Measured fact 4.4 (B tracks cutwidth across five topologies) is
therefore a *confirmation with a schedule-dependent prefactor*, not a
discovery, and is cited as such.

**"Continuous/higher-dimensional spins soften Ising barriers" is
established practice:** Multidimensional Hyperspin Machine (Nat. Commun.
13, 7248 (2022), arXiv:2203.16190), Vector Ising Spin Annealer (Commun.
Phys. 8 (2025), arXiv:2403.16608), CoVeGA (arXiv:2411.02010), XY→Ising
transition CIM (Sci. Rep., 2026). None gives a predictive graph-invariant
regime map; all demonstrate benchmark improvement.

**Both continuous-side ingredients exist separately as theorems** (the
critic's sharpest finding — the continuous-side margin is thinner than it
first appears):

- λ₂-based cluster cohesiveness: Qin, Kawano, Portoles, Cao, *Partial
  Phase Cohesiveness in Networks of Kuramoto Oscillator Networks*
  (arXiv:1906.01065); Menara–Baggio–Bassett–Pasqualetti, IEEE TCNS 7, 302
  (2020) — intra/inter coupling ratio conditions: the ancestor of X.
- Collective phase reduction: Kawamura–Nakao line (arXiv:1007.5161 et
  seq.) — a coherent group's phase velocity is the size-normalized sum of
  boundary forcings: the ancestor of Y.

**The structurally closest antecedents of the whole synthesis:**

- Braun (PRL 71, 3557 (1993); PRB 50, 16501 (1994)) and Hinzke–Nowak
  (PRB 58, 265 (1998); PRB 61, 6734 (2000)): the SAME magnetization
  reversal proceeds by coherent rotation (volume-scaling barrier) or
  domain-wall nucleation (cross-section-scaling barrier), with a
  quantitative crossover — but both mechanisms live in ONE continuous
  representation with an anisotropy knob; no graph invariants, no
  discrete/continuous representation dual, no time-budget axis.
- Muthukrishnan–Albash–Lidar, PRX 6, 031010 (2016), arXiv:1511.03910 —
  missed by all five angles, caught by the critic: explicitly states that
  the same transition presents a different barrier in the discrete cost
  function than in the continuous semiclassical potential, and that
  spin-vector dynamics exploits the continuous path. Same-transition,
  two-representation barrier comparison — for permutation-symmetric
  (mean-field) clusters only; no cluster-graph variation, no cutwidth, no
  λ₂, no collapse.
- Denchev et al., PRX 6, 031015 (2016): weak-strong clusters — collective
  quantum traversal of a barrier that single-flip classical dynamics pays
  in full; the quantum-side analog of the dichotomy.
- Elastic-chain Kramers literature (Büttiker–Landauer 1981; Hänggi–
  Marchesoni–Sodano 1988): rigid escape vs kink nucleation with rigidity
  crossovers — 1D continuum, no graph generality.

## The novelty candidate, as scoped by the sweep

What no located work states:

1. **The dual law on one graph transition**: discrete single-flip barrier
   governed by `cutwidth(G_C)`; continuous collective escape governed by
   `(W_int·λ₂(G_C)/W_b, T·b·W_b/k)` — two computable invariants of the
   same object, one per representation.
2. **The (X, Y) collapse across topologies** — including that softness is
   a time multiplier (a smooth boundary), verified on a deliberate
   stress-test topology (dumbbell) whose whole-cluster λ₂ already prices
   its hinge.
3. The framing: **difficulty is a property of graph + state-space geometry
   + move set**, with a per-representation invariant — plus the measured
   emergent-coordinate results (discovery, cascade) that no engineered
   move set has.

The assembly is the candidate; every ingredient separately is known and
cited above.

## Residual risks (named so this file cannot oversell)

1. **Forward-citation enumeration not done**: any paper stating the dual
   law would almost certainly cite Anglès d'Auriac 1997 or
   Montanari–Semerjian 2006; enumerating their citing sets (filtered for
   XY/Kuramoto/analog terms) is the single highest-yield unexamined
   channel. A one-query spot-check surfaced nothing superseding.
2. **Cummins, Cambridge PhD thesis** (*Gain-Based Computing for Solving
   Optimisation Problems*, repository item 45ee4b47) — located, PDF too
   large to fetch, never read.
3. Non-English literature (Japanese CIM community, Russian nonlinear
   dynamics school, Chinese physics journals), patents (NTT/Toshiba/
   Hitachi annealing schedules), APS/ISCAS gray literature — unqueried.
4. Toshiba simulated-bifurcation theory line (Goto et al.) — absent from
   all five reports.
5. Books characterized from secondary sources only: Wales, *Energy
   Landscapes*; Bovier–den Hollander, *Metastability*; micromagnetics
   reviews.
6. 1980s–90s continuous-relaxation theory (mean-field annealing,
   Hopfield–Tank, graduated non-convexity) — the original "when does
   continuous relaxation help" literature, unqueried.

Until 1–2 are done, the correct public phrasing is: "we have not found
prior work stating this synthesis", never "this is new".
