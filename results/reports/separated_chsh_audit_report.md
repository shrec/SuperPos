# Separated CHSH Audit

Trials per setting: `4`. Seed: `19019`. Event rows represented: `16`.

Two spatially separated sensors receive independent setting bits `x` and `y` and return outcomes in {-1,+1}. Strictly local carrier rows never receive the remote setting. The CSV records the maximal CHSH value for each modeled carrier class, not a loophole-free hardware claim.

## Results table

| model | causal class | trits | separated settings | max CHSH | exceeds 2 | ingredient |
| --- | --- | ---: | --- | ---: | --- | --- |
| `strict_local_shared_phase` | strictly_local | 0 | True | 2 | no | shared hidden phase only |
| `shared_randomness_local` | strictly_local | 0 | True | 2 | no | convex shared randomness over local response tables |
| `bounded_communication_0_trits` | strictly_local | 0 | True | 2 | no | no post-setting communication |
| `bounded_communication_1_trit` | classical_communication | 1 | False | 4 | yes | one trit carries a setting bit |
| `bounded_communication_2_trits` | classical_communication | 2 | False | 4 | yes | extra classical setting communication |
| `mode_correlated_classical_fields` | strictly_local | 0 | True | 2 | no | correlated classical field modes only |
| `joint_mode_amplitude_state` | nonclassical_carrier | 0 | True | 2.82842712475 | yes | nonseparable amplitude carrier state |

## Boundary conclusion

Shared phase, shared randomness, zero-trit communication, and mode-correlated classical fields all remain at $S \le 2$ because they are local hidden-variable carriers under separation.

The joint-mode amplitude state reproduces $2\sqrt{2}$, consistent with experiment 11 and with ordinary two-qubit algebra.

One or two trits of post-setting classical communication can reach the algebraic value 4, but that opens a causal setting channel and therefore removes the separated-measurement premise.

Roadmap requirement: exceeding 2 under separated random settings requires a nonclassical carrier state shared across the separated bodies. More classical projection ports or classical phase correlation are insufficient.
