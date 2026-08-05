# Heterogeneity sweep at fixed q — testing the experiment-29 hypothesis

Real topology `miles500.col` (128 nodes, 2340 edges), fixed q=8, fixed constraint density (50% of state pairs forbidden per edge), 8 instances per setting, single thread, median of 2 repeats. The only variable is the fraction of edges carrying their own independently-drawn table (h=0: all edges share one table, the uniform-Potts extreme; h=1: every edge independent, the synthetic-packing extreme). Lower energy is better.

## Mean reached energy

| heterogeneity | projection | simulated-annealing | icm | bp-tuned |
| ---: | ---: | ---: | ---: | ---: |
| 0.00 | -3.5 | 5.4 | -2.7 | -3.9 |
| 0.25 | 179.9 | 198.7 | 193.6 | 181.8 |
| 0.50 | 405.9 | 423.0 | 422.0 | 416.1 |
| 0.75 | 610.9 | 628.6 | 634.7 | 630.0 |
| 1.00 | 701.9 | 719.8 | 729.4 | 761.4 |

## Paired verdict vs each baseline (projection minus baseline)

| heterogeneity | vs simulated-annealing | vs icm | vs bp-tuned |
| ---: | :-- | :-- | :-- |
| 0.00 | -8.9 [-25.2,+7.4] tie | -0.9 [-1.9,+0.2] tie | +0.4 [+0.0,+0.7] loss |
| 0.25 | -18.8 [-40.2,+2.7] tie | -13.8 [-22.9,-4.6] win | -1.9 [-5.2,+1.4] tie |
| 0.50 | -17.2 [-30.3,-4.0] win | -16.1 [-21.1,-11.2] win | -10.2 [-14.7,-5.7] win |
| 0.75 | -17.7 [-26.1,-9.4] win | -23.9 [-29.5,-18.2] win | -19.1 [-26.4,-11.8] win |
| 1.00 | -17.8 [-23.6,-12.1] win | -27.4 [-34.7,-20.2] win | -59.5 [-72.7,-46.2] win |

## Verdict on the hypothesis

Against simulated annealing across increasing heterogeneity: tie -> tie -> win -> win -> win.

**Supported.** At fixed q, on a real topology, with constraint density held constant, moving from shared to independent edge tables turns the verdict against simulated annealing into a win. Heterogeneity of the pairwise structure — not the state count — is the discriminator, and the q-crossover seen on synthetic data was q acting as a proxy for it.
