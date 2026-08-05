# Recurrent Projection Network: Cyclic Constraint Test

## Formal equivalence audit

The three projection vectors satisfy

`P P^T = 2.25 I - 0.75 11^T`.

Maximum numerical audit error: `0.000e+00`.

Therefore, for discrete states, a pairwise dot-product energy based only on
these three projection vectors is an affine re-encoding of the three-state
Potts model. The basic three-vector geometry alone does not create a stronger
discrete algorithm.

## What the recurrent test changes

The soft projection model keeps all three channels continuously active and
updates every node synchronously. Damping preserves partial state between
rounds. The hard baseline commits immediately to one ternary value.

This tests whether continuous projection/inertia stabilizes fully parallel
cyclic relaxation.

## 96-node result across 60 planted 3-colorable graphs

- Soft projection, 100% synchronous:
  - success rate: `0.633`
  - mean best conflicts: `1.633`
- Hard ternary, 100% synchronous:
  - success rate: `0.000`
  - mean best conflicts: `87.467`
- Hard ternary, 75% active:
  - success rate: `0.783`
  - mean best conflicts: `0.883`

## Interpretation

The experiment can demonstrate a useful role for continuous projections:
they can suppress synchronous two-cycle oscillations while preserving full
spatial occupancy. It does not yet establish superiority over a well-tuned
Potts solver, because partial/asynchronous discrete updates are another way
to stabilize the same constraint dynamics.

A genuinely distinct advantage requires richer body geometry or interaction
operators than the simple three-state simplex/Potts embedding.
