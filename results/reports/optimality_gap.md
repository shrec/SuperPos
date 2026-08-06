# Optimality gaps on real design instances (DEE + exact search)

Dead-end elimination (Goldstein criterion) provably removes candidates that cannot appear in any global optimum; exact branch-and-bound then searches what survives. Where the search completed, the optimum is **proved** and every gap below is exact. Instances are the experiment-32 design family, restricted to <= 60 positions so proofs are feasible (q=16).

## Dead-end elimination

| structure | positions | candidates | eliminated | remaining space | exact |
| --- | ---: | ---: | ---: | ---: | :-- |
| `1BDD` | 59 | 944 | 885 (94%) | 10^0.0 | proved |
| `1CRN` | 42 | 672 | 630 (94%) | 10^0.0 | proved |
| `1CSP` | 58 | 928 | 870 (94%) | 10^0.0 | proved |
| `1ENH` | 53 | 848 | 795 (94%) | 10^0.0 | proved |
| `1IGD` | 57 | 912 | 852 (93%) | 10^0.8 | proved |
| `1L2Y` | 17 | 272 | 255 (94%) | 10^0.0 | proved |
| `1MJC` | 59 | 944 | 885 (94%) | 10^0.0 | proved |
| `1PGB` | 52 | 832 | 780 (94%) | 10^0.0 | proved |
| `1SHG` | 55 | 880 | 825 (94%) | 10^0.0 | proved |
| `1VII` | 34 | 544 | 510 (94%) | 10^0.0 | proved |
| `2GB1` | 52 | 832 | 780 (94%) | 10^0.0 | proved |
| `5PTI` | 52 | 832 | 780 (94%) | 10^0.0 | proved |

## Optimality gap where the optimum is proved (% above optimum)

| structure | optimum | projection | SA | icm | bp-tuned |
| --- | ---: | ---: | ---: | ---: | ---: |
| `1BDD` | 603.78 | +0.61% | +2.56% | +1.84% | -0.00% |
| `1CRN` | 435.02 | +0.18% | +0.18% | -0.00% | -0.00% |
| `1CSP` | 640.57 | -0.00% | +7.13% | +1.44% | +13.57% |
| `1ENH` | 494.85 | +1.71% | +1.61% | -0.00% | +3.89% |
| `1IGD` | 543.88 | -0.00% | +3.07% | +0.57% | +4.53% |
| `1L2Y` | 147.44 | -0.00% | +0.12% | -0.00% | -0.00% |
| `1MJC` | 623.01 | +0.21% | +0.10% | -0.00% | +3.21% |
| `1PGB` | 492.02 | -0.00% | +0.48% | +0.67% | -0.00% |
| `1SHG` | 604.65 | -0.00% | +3.57% | +1.57% | +10.51% |
| `1VII` | 319.85 | +0.22% | +1.08% | +0.22% | -0.00% |
| `2GB1` | 528.69 | -0.00% | +2.79% | +1.32% | +4.54% |
| `5PTI` | 538.35 | -0.00% | +1.69% | +1.59% | -0.00% |

## Mean optimality gap and paired verdicts

- `projection-tuned`: mean gap +0.244%, reached the proved optimum on 7/12
- `simulated-annealing`: mean gap +2.032%, reached the proved optimum on 0/12
- `icm`: mean gap +0.768%, reached the proved optimum on 4/12
- `bp-tuned`: mean gap +3.354%, reached the proved optimum on 6/12

- gap difference vs `simulated-annealing`: -1.788 pp [-2.997, -0.580] -- **projection closer**
- gap difference vs `icm`: -0.524 pp [-1.085, +0.037] -- **tie**
- gap difference vs `bp-tuned`: -3.110 pp [-5.718, -0.501] -- **projection closer**

## Reading

This converts every earlier relative comparison into an absolute one on the instances where a proof was obtained. If all methods sit within a fraction of a percent of the proved optimum, experiment 32's win is real but small in consequence; if the baselines leave a real gap that projection closes, the win matters absolutely. DEE also reports how much of the search space these instances actually contain once provably-bad candidates are removed, which is itself a statement about how hard the family is.
