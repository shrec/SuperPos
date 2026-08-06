# An advantage law: fitted on synthetic, tested on real

The law predicts the projection solver's advantage -- paired energy difference against the best of simulated annealing and multi-start ICM, as a percentage of that baseline -- from descriptors computed from the instance *without solving it* (`src/nspc/descriptors.py`). It is fitted on a synthetic grid only and tested on real instance families it never saw.

## The fitted law

```
advantage(%) = -54.50
               +25.83 * heterogeneity
               +234.73 * frustration
               -135.39 * heterogeneity x frustration
```

Fit quality on the synthetic grid it was trained on: R^2 = 0.110 (45 instances).

## Held-out test on real instances (the part that matters)

- families: real Potts, real MaxCut, real PDB packing, real PDB design
- instances: 23
- **sign predicted correctly: 7/23**
- correlation predicted vs measured: **-0.273**
- mean absolute error: 10.87 percentage points
- held-out R^2: -2.614

| instance | heterogeneity | frustration | predicted | measured |
| --- | ---: | ---: | ---: | ---: |
| `potts-games120-q4` | 0.00 | 0.25 | +4.19% | -4.10% |
| `potts-games120-q8` | 0.00 | 0.12 | -25.15% | +37.75% |
| `potts-le450_15b-q4` | 0.00 | 0.25 | +4.19% | -1.87% |
| `potts-le450_15b-q8` | 0.00 | 0.12 | -25.15% | -0.22% |
| `potts-miles500-q4` | 0.00 | 0.25 | +4.19% | -1.74% |
| `potts-miles500-q8` | 0.00 | 0.12 | -25.15% | +6.15% |
| `potts-myciel5-q4` | 0.00 | 0.25 | +4.19% | -7.30% |
| `potts-myciel5-q8` | 0.00 | 0.12 | -25.15% | -0.89% |
| `potts-queen8_8-q4` | 0.00 | 0.25 | +4.19% | -3.93% |
| `potts-queen8_8-q8` | 0.00 | 0.12 | -25.15% | -21.20% |
| `maxcut-G11` | 1.00 | 0.50 | +21.00% | -5.21% |
| `packing-1AKI` | 0.99 | 0.25 | -3.61% | +0.07% |
| `packing-1BDD` | 0.99 | 0.21 | -7.40% | +0.06% |
| `packing-1CRN` | 1.00 | 0.23 | -5.98% | +0.00% |
| `packing-1CSP` | 0.99 | 0.29 | +0.57% | -0.20% |
| `packing-1ENH` | 0.99 | 0.21 | -8.14% | +0.00% |
| `packing-1FKB` | 1.00 | 0.28 | -1.22% | -0.18% |
| `design-1AKI` | 0.98 | 0.31 | +2.45% | +2.95% |
| `design-1BDD` | 0.98 | 0.29 | +0.35% | -0.88% |
| `design-1CRN` | 0.98 | 0.31 | +2.17% | +0.00% |
| `design-1CSP` | 0.99 | 0.31 | +1.97% | +0.25% |
| `design-1ENH` | 0.97 | 0.30 | +1.35% | +0.31% |
| `design-1FKB` | 0.98 | 0.31 | +2.73% | -0.17% |

## Reading

A law is only worth the predictions it makes on data it has not seen. The held-out numbers above, not the fit quality, decide whether this one is real. If the sign is predicted reliably the descriptors capture the mechanism well enough to serve as an admission test for new domains; if the magnitude is also close, the law is quantitative. If neither holds, the descriptors are the wrong ones and the honest conclusion is that the advantage is not yet predictable from cheap instance properties.
