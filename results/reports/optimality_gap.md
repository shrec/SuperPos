# Optimality gaps on real design instances (DEE + exact search)

Dead-end elimination (Goldstein criterion) provably removes candidates that cannot appear in any global optimum; exact branch-and-bound then searches what survives. Where the search completed, the optimum is **proved** and every gap below is exact. Instances are the experiment-32 design family, restricted to <= 60 positions so proofs are feasible (q=16).

## Dead-end elimination

| structure | positions | candidates | eliminated | remaining space | exact |
| --- | ---: | ---: | ---: | ---: | :-- |
| `1BDD` | 59 | 944 | 617 (65%) | 10^34.7 | timeout |
| `1CRN` | 42 | 672 | 443 (66%) | 10^25.0 | timeout |
| `1CSP` | 58 | 928 | 484 (52%) | 10^45.3 | timeout |
| `1ENH` | 53 | 848 | 564 (67%) | 10^29.4 | timeout |
| `1IGD` | 57 | 912 | 521 (57%) | 10^41.1 | timeout |
| `1L2Y` | 17 | 272 | 240 (88%) | 10^3.4 | proved |
| `1MJC` | 59 | 944 | 525 (56%) | 10^43.7 | timeout |
| `1PGB` | 52 | 832 | 487 (59%) | 10^37.0 | timeout |
| `1SHG` | 55 | 880 | 517 (59%) | 10^36.9 | timeout |
| `1VII` | 34 | 544 | 454 (83%) | 10^10.8 | timeout |
| `2GB1` | 52 | 832 | 458 (55%) | 10^38.2 | timeout |
| `5PTI` | 52 | 832 | 486 (58%) | 10^34.6 | timeout |

## Optimality gap where the optimum is proved (% above optimum)

| structure | optimum | projection | SA | icm | bp-tuned |
| --- | ---: | ---: | ---: | ---: | ---: |
| `1L2Y` | 147.44 | +0.00% | +0.12% | +0.00% | +0.00% |

## Mean optimality gap and paired verdicts

- `projection-tuned`: mean gap +0.000%, reached the proved optimum on 1/1
- `simulated-annealing`: mean gap +0.119%, reached the proved optimum on 0/1
- `icm`: mean gap +0.000%, reached the proved optimum on 1/1
- `bp-tuned`: mean gap +0.000%, reached the proved optimum on 1/1

- gap difference vs `simulated-annealing`: -0.119 pp [+nan, +nan] -- **tie**
- gap difference vs `icm`: +0.000 pp [+nan, +nan] -- **tie**
- gap difference vs `bp-tuned`: +0.000 pp [+nan, +nan] -- **tie**

## Reading

This converts every earlier relative comparison into an absolute one on the instances where a proof was obtained. If all methods sit within a fraction of a percent of the proved optimum, experiment 32's win is real but small in consequence; if the baselines leave a real gap that projection closes, the win matters absolutely. DEE also reports how much of the search space these instances actually contain once provably-bad candidates are removed, which is itself a statement about how hard the family is.
