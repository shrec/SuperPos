# The projection register as an alternative to quantum computation

This document states the correspondence the project is built on, one line at a
time, and marks each line as exact, partial or absent. The absent ones are here
because a correspondence that only lists its successes is advertising.

The primitive is in `cpp/nspc_projection_register.cpp`. Every claim below marked
"measured" is checked by its `--self-check`.

---

## The premise

A qubit is said to be in superposition: neither 1 nor 0 but both, and which one
appears depends on the measurement. That dependence is a relation between the
sensor and the spin, and it happens in space, because nothing happens outside
space.

In space, nothing has zero thickness. Every physical body therefore has at least
three sides, and what you read from it depends on where you look from. So every
body is already in at least ternary superposition, at room temperature, with no
coherence to maintain — because the superposition is geometric, not quantum.

A coin has three readings, a die six, a dodecahedron twelve. The numbering is
arbitrary; `{-1, 0, +1}` and `{1, 2, 3}` are the same object.

## The dictionary

| quantum computer | projection register | status |
|---|---|---|
| qubit, 2 levels | body of `d` faces, `d ≥ 3` by thickness | **exact**, and a generalization |
| state `\|ψ⟩` | orientation `R ∈ SO(3)` | **exact** |
| measurement basis | observation direction `v ∈ S²` | **exact** |
| measurement outcome | `read(body, v)` — the label showing the largest projected area | **exact** |
| superposition | one orientation affords all `d` readings; the direction selects one | **exact** |
| Born rule | probability of a label = its region's solid angle / 4π | **exact**, and computable in closed form |
| unitary gate | rotation of the body, `R → QR` | **exact** |
| relative phase | rotation about the current viewing axis: invisible to this measurement, visible to another | **exact** analogue |
| entanglement | rigid relation `R_j = Q_ij R_i`, correlating readings along every direction | **partial** — correlation, not non-locality |
| CHSH violation | does not occur: both no-signalling and locality hold, so the bound is 2 | **absent**, and stated as the boundary of the analogy |
| interference | no complex amplitude, so no amplitude cancellation; signed labels `{-1,0,+1}` do cancel when summed across bodies | **partial** |
| collapse | reading does not disturb the body; the same configuration can be read along unlimited axes | **absent — and this is an advantage** |
| `2^N` amplitudes | `Θ(N²d²)` distinct readings | **absent — polynomial, not exponential** |

## The two lines that decide what this is

**The state space is polynomial.** Measured: a register of `N` bodies produces
`Θ(N²d²)` distinct words, growing by a factor of 3.9 per doubling of `N`, which
is `N^1.97`. The reason is structural and not a limitation of the
implementation: the readings partition the sphere into the overlay of `N`
spherical Voronoi diagrams, and an arrangement of `O(Nd)` great-circle arcs has
`O((Nd)²)` cells. Giving the observer a position in `R³` rather than a direction
on `S²` raises this to `O((Nd)³)`. It never becomes exponential.

So this machine cannot be an alternative to a quantum computer by holding more
state. If it is an alternative at all, it is by what a reading costs.

**Reading is free and repeatable.** There is no collapse. One configuration
answers along as many axes as you care to ask, each in `O(N)` work, and the
configuration is unchanged. A quantum register answers once and is destroyed.

## Where the alternative actually stands

Strip the amplitudes from a quantum computer and what remains is a sampler from
a structured distribution. That is the thing this system has natively:

> one random direction produces `N` correlated symbols in `O(N)` work, from one
> draw.

Classically, sampling `N` correlated variables costs `N` random numbers plus a
model of the correlation. Here two numbers — a direction — serve every body at
once, and the correlation is built into the geometry rather than computed. That
is the computational content of the entanglement analogy, and unlike the Bell
claim it is one this system genuinely makes.

Measured capacity, 64 bodies, orientations drawn uniformly from `SO(3)`:

| body | distinct readings | register | equivalent table | ratio |
|---|---:|---:|---:|---:|
| coin (3) | 13,050 | 2 KB | 835 KB | 408× |
| die (6) | 18,517 | 2 KB | 1.19 MB | 579× |
| dodecahedron (12) | 36,507 | 2 KB | 2.34 MB | 1141× |

The register is `N` orientations. The table is what it would cost to store the
same direction-to-word map explicitly. The ratio grows with `N` because capacity
is quadratic while storage is linear — which is the compression, stated plainly,
without claiming it is exponential.

## A convergence worth recording

A thin coin read along a random direction returns `sign(⟨v, axis⟩)`. That is
random-projection locality-sensitive hashing, exactly. Thickness turns it into
ternary LSH with a neutral band, which is a known improvement in that field, and
`N` bodies are `N` hash functions evaluated from a single shared direction.

The primitive derived here from the physics of bodies was independently arrived
at in vector search, where it is a heuristic. Here the neutral band is not a
tuned parameter: it is `tan θ > πr/(4h)`, the thickness. That correspondence is
the strongest evidence so far that the projection register is a real
computational object and not only a metaphor, and it names the first domain in
which it should be measured against incumbents.

## What is checked, and what a failure would look like

`--self-check` verifies, and all pass:

- rotations are orthonormal;
- **the reading is relational** — turning body and observer together changes
  nothing, which is the claim that the value lives in the relation and not in
  the body;
- **thickness sets the neutral band** — the measured rim share matches
  `1/√(1 + (πr/4h)²)` at `h/r` of 0.02, 0.10, 0.30 and 1.00, to within 0.01;
- a single body produces exactly its own number of readings, never more;
- **no-signalling holds** — and passing this is precisely what says the
  correlation here is classical.

The first version of the reading rule failed the thickness check, because it
compared the rim's individual facets against a whole circular face and so
measured the tessellation instead of the body. Projected area is now summed per
label before the maximum is taken. The check caught it before any result was
written down, which is what `docs/MEASUREMENT_STANDARD.md` exists for.

---

## The amplitude layer: the qubit is exact, and here is where it ends

The phase was already in the register. Rotating a body about the axis it is
being read along changes no reading but shows up under a different direction —
one degree of freedom beyond the axis. Axis plus phase is the Bloch sphere, and
`SO(3)` is exactly its rotation group, so the amplitude layer is not an addition
to this model: it is the part of the orientation that the coarse ternary reading
discards.

    body axis n, read along v  ->  alpha = cos(theta/2),  beta = e^{i*phi} sin(theta/2)
    P(+1) = |alpha|^2 = (1 + n.v)/2

Measured by `--amplitude-check`, all passing:

| claim | result |
|---|---|
| Born rule `P(+) = (1 + n·v)/2` | worst error 3.3×10⁻¹⁶ over 2000 random axes and directions |
| amplitudes normalized | worst error 4.4×10⁻¹⁶ |
| `H\|0⟩ = \|+⟩` | `P(z) = 0.500000`, `P(x) = 1.000000` |
| **`HH\|0⟩ = \|0⟩`** | **`P(z) = 1.000000`** |
| Pauli `X`, `Z` | flip and phase both correct |

The fourth row is the one that matters. A model with no real cancellation lands
at `P = 0.5` there; reaching 1.0 means the two routes to `|1⟩` destructively
interfere. **The interference is real, and so is the reinforcement of the
surviving answer.** A single qubit, its gates, and interference are reproduced
exactly, not approximately and not by analogy.

That this works is a theorem rather than a discovery, and saying so protects the
claim rather than weakening it: a single qubit admits a local hidden variable
model, and this is one. Nothing here is in tension with quantum mechanics, which
is why it can be trusted.

### The ceiling, measured

The wall is at two entangled qubits. Two bodies coupled by a fixed rotation —
the entanglement analogue exactly as this project defines it — searched over
measurement settings at increasing resolution:

| settings grid | CHSH maximum |
|---:|---:|
| 20 | 1.7308 |
| 40 | 1.9492 |
| 80 | 1.9670 |
| 160 | 1.9875 |

It converges to 2 and never passes it. Quantum mechanics reaches 2√2 = 2.8284.
The convergence is what makes this evidence rather than a coarse grid, and the
ceiling is the result.

So the honest position, stated as a boundary rather than discovered later by
someone else:

- **one body = one qubit, exactly** — state, gates, Born rule, interference;
- **N bodies = N unentangled qubits, exactly**, in `O(N)` work and `O(N)`
  storage, which is a product state and therefore classically simulable by
  definition;
- **entangled qubits: not reachable.** The correlation between bodies is shared
  geometry. It is real, it is useful, and it is bounded by 2.

This places the machine precisely: it is an exact, room-temperature,
non-collapsing simulator of product-state quantum computation, with unlimited
repeated measurement — and no path to the exponential region. Product-state
quantum algorithms are exactly the ones it can run, and those are the ones with
no exponential speedup to lose.

Which means the case for this architecture cannot rest on doing what a quantum
computer does. It rests on the two lines in the dictionary marked "advantage":
readings are free and repeatable, and one direction yields `N` correlated
symbols. Everything worth building here should be chosen to use those two.

---

## The capacity law, and a correction to the boundary above

The section "the state space is polynomial" is true but incomplete, and the
missing half changes what the architecture is.

Capacity is governed by one quantity: how many parameters the observer has. The
readings cut the observation manifold into cells along codimension-one
boundaries, so `N` bodies give `O(N^m)` cells where `m` is that manifold's
dimension. An observer on `S²` has two parameters, predicting `N²` — and `N^1.97`
is what was measured.

Adding a second viewing direction doubles the observer's parameters. The two
directions are independent, so the cell structure is a product and the
prediction is exact rather than asymptotic:

    capacity(k directions) = capacity(1 direction)^k

Measured, dice, uniform orientations, random direction pairs:

| N | one direction | two directions | one-direction squared |
|---:|---:|---:|---:|
| 2 | 22 | 477 | **484** |
| 4 | 90 | ≥ 7,405 | **8,100** |
| 8 | 334 | ≥ 88,823 | **111,556** |

The `N = 2` row is converged and lands on the prediction. The other two are
lower bounds: raising the sample count from 3M to 12M still moved them (6,801 →
7,405 and 75,090 → 88,823), so they have not saturated, and they are reported as
bounds rather than as values.

### What this changes

    storage    N bodies              -- does not grow with k at all
    read cost  k*N dot products      -- linear in k
    capacity   (N^2)^k               -- exponential in k

So the correct statement is: **polynomial in the number of bodies, exponential
in the depth of observation, at constant storage.** The same unchanged
configuration yields `(N²)^k` distinct words if you look at it from `k`
directions. The exponential does not come from memory; it comes from observation,
and observation is cheap — another direction is two more numbers.

This is the lever the architecture actually has, and it was not visible while
capacity was being measured from a single direction.

It also states precisely what reaching quantum-scale state would require: `m`
growing with `N`. Reading along `N` directions gives `N^{2N}` words at a cost of
`N²` dot products. Nothing forbids it; it is simply paid for in read time rather
than in memory, which is the trade this machine offers in place of the one a
quantum computer offers.

### On complexifying the whole system

Three separable questions, and only one of them pays:

1. **The state, `SO(3) → SU(2)`.** Already present — the amplitude layer above is
   the spinor lift, and a quaternion is an `SU(2)` element. Same storage, cheaper
   composition. A constant factor, not a structure.
2. **The reading, phase quantized into `k` sectors.** This is the algebraic route
   from a coin to a die: a complex score has a modulus and an argument, so one
   body yields `k` readings instead of three, with the neutral band becoming an
   annulus. It costs four real multiplies per element instead of one, and there is
   no tensor-core path for it.
3. **The observer's parameter count.** This is the one that squares the capacity —
   and it does not require complex numbers. Two real probe directions read as one
   complex number, `z = ⟨q₁,a⟩ + i⟨q₂,a⟩`, give the same doubling for two real dot
   products rather than four, and `arg(z)` is then the body's actual azimuth about
   the `(q₁,q₂)` plane rather than an algebraic abstraction. The neutral band stays
   the thickness.

Complex numbers are therefore best taken here as a notation for multi-directional
observation rather than as a new space to move into: stereo vision already
delivers the exponent, at half the arithmetic, with the physical grounding intact.

---

## Correction to the capacity law (experiment 41's referee)

The law `capacity(k directions) = capacity(1)^k` counts distinct **outputs** of
the query map, and the measurement stands. But an adversarial review of
experiment 41 sharpened what it may and may not be called: those `(N^2)^k`
words are generated by `2N` continuous parameters, so they are not independent
information. One body read along `D` directions has its axis localized only to
one of `O(D^2)` spherical cells — about `2 log2(D)` bits per body, never `3^D`.
(D comparators on one analog voltage give D+1 levels, not 2^D.)

The corrected statement: **exponentially many distinct readings, polynomially
much extractable information, at constant storage.** The exponential is real
wherever readings are consumed as functions — hashing, correlated sampling,
sketching — and it is not storage. The earlier remark that reading along `N`
directions "gives `N^{2N}` words" is true as a count of outputs and misleading
as a comparison to quantum state, whose `2^N` amplitudes are independent
degrees of freedom; that comparison is withdrawn.
