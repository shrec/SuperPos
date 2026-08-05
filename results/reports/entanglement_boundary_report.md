# Entanglement Boundary After Adding Phase

## Mechanism

The gates are the ordinary quantum-computing ones, written for ``q`` states:

- generalized Fourier gate on ``Z_q``, ``F[j,k] = omega^(jk)/sqrt(q)``; at
  ``q = 2`` this is exactly the Hadamard matrix;
- controlled phase ``|a,b> -> omega^(ab)|a,b>``; at ``q = 2`` this is ``CZ``.

Amplitudes add before they are squared, so two paths can cancel exactly. That
is the mechanism a real-valued belief vector does not have, and every result
below depends on it.

## 1. A joint phase interaction creates mathematical nonseparability

The initial two-body state is the product

`|+>|+> = (|00> + |01> + |10> + |11>)/2`.

A single joint phase changes only the `|11>` path:

`(|00> + |01> + |10> - |11>)/2`.

- before coupling: Schmidt rank 1,
  entropy -0.000000 bits,
  concurrence 0.000000;
- after joint phase: Schmidt rank 2,
  entropy 1.000000 bits,
  concurrence 1.000000.

For two six-state bodies the same controlled phase gives Schmidt rank
6 and entropy 2.584963
bits, which equals the maximum `log2(6)`.

## 2. CHSH test

| model                                     |   chsh_value | method                              |    bound | exceeds_local_bound   |
|:------------------------------------------|-------------:|:------------------------------------|---------:|:----------------------|
| independent product amplitudes            |     2.000000 | exact maximum over settings         | 2.000000 | False                 |
| explicit local shared-phase hidden state  |     2.000000 | sampled, n=400000                   | 2.000000 | False                 |
| local deterministic strategies            |     2.000000 | exhaustive over 16 strategies       | 2.000000 | False                 |
| nonseparable joint-mode amplitudes        |     2.828427 | exact maximum over settings         | 2.000000 | True                  |
| after Hadamard on body B, standard angles |     2.828427 | fixed settings 0, pi/2, pi/4, -pi/4 | 2.000000 | True                  |

The maxima are computed with the Horodecki criterion, i.e. exactly over all
measurement directions, so no choice of settings is being selected after the
fact. The nonseparable amplitude model reaches `2 sqrt(2) = 2.828427`,
while both the explicit local shared-phase model and the exhaustive local
deterministic bound stop at exactly 2.

## 3. Three-body witness

| state                          |   mermin_value |   local_bound |
|:-------------------------------|---------------:|--------------:|
| product three-body phase state |       1.000000 |      2.000000 |
| GHZ joint-mode tensor          |       4.000000 |      2.000000 |

## 4. What has and has not been proven

Proven in the amplitude model, reproducibly and from source:

1. one joint phase makes an initially separable pair nonseparable;
2. its amplitude algebra reproduces Bell-state CHSH correlations;
3. a three-body tensor reproduces the GHZ/Mermin witness;
4. the six-state version supports Schmidt rank 6.

Not proven:

1. Bell nonlocality between physically separated devices with independent,
   late-selected settings;
2. closure of detection, communication, postselection and
   measurement-dependence loopholes;
3. generic quantum scaling with only polynomial classical hardware.

A connected accelerator may communicate internally. A CHSH value above 2
inside one chip therefore demonstrates nonseparable joint-mode algebra, not
automatically quantum nonlocality.

## 5. Scaling boundary

Writing every generic joint amplitude explicitly costs `q^N`. At 128 six-state
bodies that is `10^99.603`
amplitudes, which is why the explicit representation is never the plan.
Structured states are the exception: a GHZ tensor needs 2 nonzero amplitudes,
and the nearest-neighbour phase chain needs only
4578 local coefficients at the same size.
Experiment 12 measures that construction directly.

## Reproduction

`python experiments/11_entanglement_boundary.py`

All values in this report are produced by that script from
`src/nspc/amplitudes.py`; none are transcribed by hand.
