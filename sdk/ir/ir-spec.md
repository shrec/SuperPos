# nspc IR — Specification v0.1

The versioned contract between every front-end (domain compiler, BitNN
typed-graph slice, hand-built model) and every backend (reference solver,
CPU/CUDA kernels, future device backend). A backend that consumes a valid IR
document at a declared version, and matches the reference solver on the
conformance fixtures, is a conforming backend.

This v0.1 formalizes exactly what `src/nspc/factor_solver.FactorModel` already
accepts — no speculative features. Fields marked *reserved* are named but not
yet active; a v0.1 document must omit them.

## 1. Design rules

- **Backend-neutral.** Nothing platform-specific appears in the IR. A backend
  may ignore hints it does not implement, never semantics.
- **Integer-friendly.** Energies may be integers or floats. Integer energies
  are first-class so a Hebbian/integer-residual front-end (BitNN) lowers with
  no float appearing — consistent with the no-float doctrine.
- **Uniform arity.** All variables share one local state count `q` in v0.1.
  Variable-`q` is *reserved* (lowered by padding invalid states with a large
  energy until active).
- **Deterministic.** `(document, seed)` fully determines a backend's output.

## 2. Document structure

```
IRDocument
  ir_version      : "0.1"
  model:
    name          : string
    q             : int   >= 2          # uniform local state count
    n             : int   >= 1          # variable count
    unary         : int[n][q]  | float[n][q]   # local energies; lower = preferred
    factors       : Factor[]
  schedule        : Schedule
  readout         : Readout
  capabilities    : Capabilities        # optional negotiation block

Factor
  vars            : int[]   # variable indices, length = rank (>= 1)
  energy          : tensor of shape [q]*rank, int or float, row-major
                    # energy[a_0,...,a_{rank-1}] added when those states chosen

Schedule
  rounds          : int   >= 2
  restarts        : int   >= 1
  damping         : float in (0, 1]
  temperature     : { start: float > 0, end: float > 0 }
  noise           : float >= 0
  seed            : int

Readout
  policy          : "argmax"                 # v0.1: hard argmax over final beliefs
  anchors         : int[]                    # reserved: clamped variables
  outputs         : int[] | "all"            # requested output variables
  sentinels       : int[] (over factor idx)  # reserved: consistency monitors

Capabilities                                 # optional
  requires        : string[]   # e.g. ["higher_order_factors"]
  prefers         : string[]   # non-binding backend hints
```

## 3. Semantics (normative)

Total energy of an assignment `s in {0..q-1}^n`:

```
E(s) = sum_i unary[i][s_i]  +  sum_f energy_f(s_{f.vars})
```

A conforming backend searches for low `E(s)` and returns the best assignment it
found together with the achieved `E`. v0.1 reference dynamics are fully
synchronous soft projection relaxation (see `factor_solver.solve_factor_model`);
other backends may use any dynamics but MUST (a) accept the same document,
(b) return `E` computed by the shared `total_energy` definition above, and
(c) match the reference solver within the documented tolerance on the
conformance fixtures.

Factor kinds are not enumerated in the semantics — a factor is any energy
tensor over its `vars`. Named kinds (`equality`, `spin`/Ising, `collision`) are
front-end conveniences that lower to explicit tensors, so backends optimize on
tensor structure, not on names.

## 4. Versioning

`ir_version` is `MAJOR.MINOR`. A backend declares the max version it accepts.
Adding an optional field is a MINOR bump; changing semantics or making a field
required is a MAJOR bump. A backend MUST refuse a document whose MAJOR exceeds
its support rather than silently reinterpret it.

## 5. Conformance

`sdk/nspc-core` ships:

- a JSON Schema (`ir-0.1.schema.json`) validating document shape;
- a fixture set (small models with known reference `states`/`E`);
- a `verify_backend(fn)` helper: every optimized backend runs the fixtures and
  must match reference `E` within tolerance and reproduce `(document, seed)`.

## 6. Out of scope for v0.1 (named, deferred)

- variable-`q` (padding lowering) — reserved;
- soft/marginal readout (belief export) — reserved (`policy` gains `"beliefs"`);
- anchor clamping and sentinel monitoring — reserved readout fields;
- device timing/loading/reset annotations — added only when the hardware SDK
  backend exists (`sdk/hw`, gated).
