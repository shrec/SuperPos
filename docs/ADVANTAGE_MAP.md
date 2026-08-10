# The advantage map

This is not a quantum computer and does not try to be one. The point of the
quantum correspondence was to fix the boundary — exact for one body, ceiling at
CHSH 2, polynomial not exponential — so that the case for this architecture can
rest on what it actually has instead of on a borrowed reputation.

What follows is every structural advantage the projection register has, the
bridges where two of them combine into something neither gives alone, and the
accelerator those bridges assemble into. Each carries a status, because a list
where everything is equally certain is a brochure.

- **measured** — a number exists in this repository
- **derived** — follows exactly from the construction, no measurement needed
- **untested** — believed, not shown; each states what would falsify it

---

## The advantages

### A1 — One draw serves every body · *measured*

A single direction produces `N` correlated symbols. Sampling `N` correlated
variables classically costs `N` random numbers plus a model of the correlation;
here it costs two numbers, and the correlation is carried by the geometry rather
than computed. Capacity measured at `Θ(N²d²)`, growing as `N^1.97`.

### A2 — A reading is one dot product · *derived*

For a coin, `read(body, v) = sign(⟨n, v⟩)` with a neutral band — one dot
product. For a `d`-faced body it is `d` dot products and an argmax. So reading
the whole register against a batch of directions is exactly

    ternary( Q · Aᵀ )     Q = queries (directions),  A = body axes

a single dense matrix product with a thresholded output. No branches, no
gathers, no data-dependent control flow. This is the shape hardware is best at
and the shape the UltrafastSecp256k1 kernels are already written for.

### A3 — Storage is linear, capacity is quadratic · *measured*

`N` bodies cost `N` quaternions. The map they realize costs `Θ(N²d²)` words to
tabulate. The ratio therefore grows with `N`: measured 408× (coin), 579× (die),
1141× (dodecahedron) at `N = 64`. This is compression, and it is honest to call
it that and not exponential.

### A4 — The output is symbols, not floats · *derived*

Readings live in a small alphabet — three for a coin. Everything downstream is
integer or bitwise. The float work stops at the projection.

### A5 — Gates are rotations, so state never degrades · *measured*

Updates compose rotations. Rotations are orthogonal: exactly invertible,
norm-preserving, closed under composition. There is no drift to correct, no
renormalization step, no explosion or vanishing. Verified orthonormal to 1e-9
over random compositions.

### A6 — Commitment has a physical knob · *measured*

The neutral band is the thickness: a body reads neutral when
`tan θ > πr/(4h)`. Measured against `1/√(1 + (πr/4h)²)` at `h/r` of 0.02, 0.10,
0.30 and 1.00. One continuous parameter moves the system from nearly binary to
almost entirely undecided, and it is a comparison threshold — free to implement.

### A7 — Finite rotation groups discretize the state · *measured, experiment 27*

Restrict orientations to a body's own rotation group — 24 for a cube, 60 for a
dodecahedron — and the state becomes a small integer, closed under gates. In the
factor-graph setting this gave a 59× memory reduction at `q = 60` by replacing
dense `q × q` tables with `q` integers.

### A8 — No collapse · *derived*

Reading does not disturb the configuration. The same register answers along
unlimited directions. Build once, query forever — the economics of an index, not
of a computation.

---

## The bridges

Bridges are where the advantages multiply. This is the part that decides whether
there is an architecture here or only a list.

### B1 — A2 × A4: the kernel is a fused projection-and-quantize · *untested*

The output of `Q · Aᵀ` is consumed only by a threshold. So the float result
never needs to exist: project and quantize in one pass, writing two bits where a
GEMM would write four bytes. The arithmetic is a GEMM's, but the output
bandwidth is 1/16 of it — and on modern hardware output bandwidth is what these
kernels are bound by.

**Falsified if** a fused kernel fails to beat GEMM-then-threshold by a margin
that survives the measurement standard. This is the first thing to build.

### B2 — A1 × A8: the register is an index, the direction is the query · *untested*

Non-destructive reading plus one-draw-serves-all makes this a query structure,
not a solver: `N` bodies are `N` hash functions evaluated from one shared query
in one pass. The workload it lands on is vector search, and there it meets real
incumbents with real numbers.

**Falsified if** recall-at-cost fails to match binary LSH baselines on standard
vector-search benchmarks.

### B3 — A3 × A5: learning without gradients · *untested*

A rotation is updated by composing another rotation. Because the group is
closed, an update can never leave the manifold — no normalization, no clipping,
no gradient path. "Rotate this body until it reads what it should" is a
well-posed local update on `SO(3)` with a closed form.

This is the bridge to BitNN: bit-native state, no float weights, no
backpropagation. The projection register would supply the same thing from
geometry.

**Falsified if** rotation-composition updates fail to learn a task that a
gradient method learns at comparable cost.

### B4 — A6 × A4: thickness is a compute dial · *untested, cheap to test*

A neutral reading is a body declining to commit. If downstream work only touches
non-neutral readings, then widening the band directly removes work — and the
band is one threshold. This gives an accuracy-versus-cost dial with no
architectural cost, tunable per query rather than per model.

**Falsified if** the accuracy lost to a wider band exceeds the work saved, at
every setting.

### B5 — A7 × A2: arithmetic becomes lookup · *partially established*

If orientations are restricted to a finite rotation group, then `⟨R n_f, v⟩`
over `R ∈ G` is a permutation of a precomputed set. The projection stops being
arithmetic and becomes a gather.

This is the one genuinely unusual bet on the list. Random-projection methods use
continuous directions precisely because they want independence; group-restricted
directions are structured, which normally costs quality. The question is whether
the lookup speed buys more than the structure costs.

**Falsified if** group-restricted orientations lose more accuracy than the
gather saves in time — which is a single measurable trade and should be run
early.

---

## What the bridges assemble into

    storage      N orientations. 4 floats each, or one integer under A7.
    core op      ternary(Q · Aᵀ) -- fused projection and quantize, B1.
    dial         band width; per query, not per model. B4.
    update       compose a rotation. No gradients, no normalization. B3.
    reuse        non-destructive; the register is an index. B2.

One kernel, one dial, one update rule. And the same core op serves four
workloads that today use four different pieces of software:

| workload | what it becomes here |
|---|---|
| vector search / LSH | `ternary(Q · Aᵀ)`, bodies are hash functions |
| correlated sampling | one direction, `N` correlated symbols |
| product-state quantum simulation | exact, non-collapsing, room temperature |
| ternary neural inference | the same projection, the same output alphabet |

That convergence is the actual argument for the architecture. Not that any one
of these is faster than its incumbent — that has to be measured, workload by
workload, and three of the five bridges are untested — but that a single
primitive covers all four, so the hardware built for one accelerates the rest.

## What this is not

- Not exponential. `Θ(N²d²)`, and no observer parameterization changes that.
- Not a route to entangled quantum computation. The ceiling is CHSH 2, measured.
- Not a general combinatorial solver. That direction was measured and lost:
  see experiment 39.

## Order of work

1. **B1, the fused kernel.** Everything else runs on it, and it is measurable
   against a GEMM baseline this week.
2. **B5, group-restricted orientations.** The most distinctive bet, and a single
   accuracy-versus-time trade decides it.
3. **B2, vector search.** The first workload with real incumbents and public
   benchmarks — the standard's three verdicts apply unchanged: does it solve the
   query, in what time, at what memory.
4. **B4, the thickness dial**, measured on whatever B2 establishes.
5. **B3, gradient-free updates.** The largest claim and the one worth attempting
   last, when the primitive underneath it has numbers.

---

## Status update (August 2026) — after experiments 41-52

The map above predates the relational-computation chapter. What changed:

- **B1 (fused kernel): MEASURED, confirmed with a boundary.** 10.2x at D=3
  decaying as 1/D to parity past D~384; beyond 4M bodies the baseline cannot
  allocate. See exp 40.
- **B3 (learning without gradients): still untested as learning — but its
  mechanical premise is now measured.** Rotation composition never leaves the
  manifold, and exps 42b-44 showed the continuous dynamics discovers and
  moves collective coordinates natively. The learning experiment remains open.
- **A NEW advantage, the largest so far, not on the original list:**
  the relational representation changes the topology of the reachable state
  space — volume barriers become boundary barriers for stiff clusters,
  governed by a measured two-invariant phase diagram. Since extended: the
  law survives multi-cluster landscapes blurred (45), the mechanism has a
  4-bit state floor (46) and a minimal alphabet q* = 6-8 at the predicted
  volume-boundary crossover, realized by a purely digital 3-bit clock node
  (48), and a fully-integer datapath cell carries it with one open ~2-sigma
  residual (50/52). A4's "output is symbols" now has a measured companion:
  the entire dynamics, not just the output, can be integer. It lives in
  `RELATIONAL_COMPUTATION.md` and `MATHEMATICS.md`.
- **B2, B4, B5: unchanged, still untested**, now queued as Q-D/Q-E in the
  research queue.
- The "what this is not" list gains one entry: not a claim against
  per-problem engineered cluster-move solvers (the Q-A baseline is open).
