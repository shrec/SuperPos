# Body geometries: helix, double helix, cone

8 instances per geometry, 72 bodies, q=8, clash probability 0.5, contact cutoffs calibrated to a mean degree near 6.0. Bodies are placed in real 3D coordinates and contacts come from distance, not from random draws; the tables are the same heterogeneous frustrated recipe used by the packing family, so only the arrangement differs.

## Topology

| geometry | edges | mean degree | separator | treewidth | heterogeneity | frustration |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| helix | 208 | 5.8 | 5 | 5 | 1.00 | 0.50 |
| double-helix | 209 | 5.8 | 4 | 4 | 1.00 | 0.50 |
| cone | 226 | 6.3 | 7 | 13 | 1.00 | 0.50 |
| random (control) | 216 | 6.0 | 29 | 26 | 1.00 | 0.50 |

## Reached energy (lower better) and wall-clock

| geometry | projection | SA | icm | bp-tuned | proj ms | SA ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| helix | 6.41 | 9.27 | 10.85 | 14.76 | 56.2 | 30.0 |
| double-helix | 7.69 | 10.67 | 12.07 | 18.20 | 51.4 | 27.9 |
| cone | 16.93 | 19.09 | 19.70 | 24.95 | 54.3 | 30.4 |
| random (control) | 8.86 | 12.96 | 13.14 | 15.22 | 78.3 | 52.4 |

## Paired verdicts (projection minus baseline)

| geometry | vs SA | vs icm | vs bp-tuned |
| --- | :-- | :-- | :-- |
| helix | -2.86 [-3.71,-2.00] win | -4.44 [-5.83,-3.06] win | -8.34 [-11.73,-4.95] win |
| double-helix | -2.98 [-4.51,-1.46] win | -4.38 [-5.33,-3.44] win | -10.51 [-14.87,-6.16] win |
| cone | -2.16 [-3.52,-0.80] win | -2.77 [-4.41,-1.14] win | -8.02 [-10.19,-5.85] win |
| random (control) | -4.10 [-5.63,-2.56] win | -4.28 [-6.11,-2.45] win | -6.36 [-11.05,-1.67] win |

## Reading

The separator column is the structural prediction to check first: a helix is bounded-width by construction, so exact methods should remain feasible there while the random control stays hopeless (experiment 37 measured separators of 30 on the random family). The verdict columns answer the question the item was written for -- whether arrangement alone moves the outcome at fixed q, fixed degree and fixed table statistics. If the verdicts differ across geometries, arrangement is a design variable and not merely a source of instances; if they agree, geometry is neutral and the discriminator remains heterogeneity plus frustration.
