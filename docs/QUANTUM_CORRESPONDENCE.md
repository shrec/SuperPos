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
