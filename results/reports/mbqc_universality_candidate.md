# Measurement-Based Universality Candidate

## Non-Clifford local operation

A phase-basis measurement on one cluster link implements

`X^m H Rz(alpha) |psi>`.

At `alpha = pi/4`, this is an H*T step.

- worst corrected fidelity:
  `0.999999999999999`;
- distance of `U X U†` to the nearest Pauli:
  `1.082392200292`.

The nonzero Pauli distance confirms that this local operation is outside the
single-qubit Clifford group.

At alpha=0 the same primitive implements H. H and H*T therefore supply T by
composition, with measurement byproducts handled adaptively.

## Entangling operation between two logical wires

Two input-output cluster links were coupled by one local CZ edge between the
two output bodies. Measuring both input bodies in the X basis produced local
byproducts

- output A: `X^mA Z^mB`;
- output B: `Z^mA X^mB`.

After correction the output is exactly

`CZ (H|psi_A> tensor H|psi_B>)`.

Across 250 random input pairs and all four branches:

- worst corrected fidelity:
  `0.999999999999999`.

For the product input |0>|0>, the corrected output is CZ|+>|+> and has

- entropy:
  `1.000000000000000` bit.

Thus the pattern is genuinely entangling.

## Full six-state bodies

The local six-state controlled-phase table `omega^(a*b)` maps
`|+_6>|+_6>` to a maximally nonseparable pair:

- Schmidt rank: `6`;
- entropy: `2.584962500721` bits;
- maximum: `log2(6) = 2.584962500721` bits.

A generic programmable local six-state diagonal phase also lies outside the
generalized Pauli-normalizing pattern used by the fixed cluster algebra.

## Result

The logical qubit sector contains the algebraic universal set
`{H, T, CZ}`.

The model now has:

1. local state transport;
2. adaptive phase measurements;
3. a non-Clifford local gate;
4. a two-wire entangling gate;
5. full six-state controlled-phase entanglement.

## Boundary

This proves universality of the complex-amplitude tensor/measurement model,
not yet of a fabricated transistor or oscillator implementation.

The remaining physical problem is to realize coherent local tensors,
measurement sampling and adaptive phase updates with acceptable noise and
polynomial device overhead.
