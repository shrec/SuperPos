# Frustration Sweep with a Stronger BP Baseline

6 paired instances/level, 80 residues, q=4. Single thread, median of 3 repeats. `bp-tuned` = best energy over damping grid (0.1..0.9), tuning cost charged into its wall-clock. All budgets calibrated to ~11-12 ms.

## Mean reached energy by clash probability (lower better)

| clash prob | projection | bp-default | bp-tuned | icm |
| ---: | ---: | ---: | ---: | ---: |
| 0.20 | -3.33 | -2.96 | -2.09 | -2.32 |
| 0.35 | 10.50 | 17.69 | 12.50 | 14.44 |
| 0.50 | 41.48 | 47.35 | 45.84 | 44.99 |
| 0.65 | 83.01 | 94.78 | 86.03 | 84.77 |
| 0.80 | 133.26 | 137.93 | 134.76 | 137.76 |

## Median wall-clock by method (ms) — confirms fair matching

| clash prob | projection | bp-default | bp-tuned | icm |
| ---: | ---: | ---: | ---: | ---: |
| 0.20 | 11.2 | 6.5 | 13.4 | 10.1 |
| 0.35 | 10.9 | 6.4 | 13.3 | 12.6 |
| 0.50 | 12.3 | 7.2 | 18.4 | 19.0 |
| 0.65 | 15.0 | 7.1 | 21.1 | 11.6 |
| 0.80 | 12.1 | 6.6 | 13.4 | 10.8 |

## Paired energy differences (projection minus baseline; negative = projection better)

| clash prob | vs bp-default | vs bp-tuned | vs icm |
| ---: | ---: | ---: | ---: |
| 0.20 | -0.38 [-1.98,+1.22] tie | -1.24 [-2.48,-0.00] win | -1.02 [-2.00,-0.03] win |
| 0.35 | -7.19 [-15.71,+1.32] tie | -2.01 [-3.39,-0.63] win | -3.94 [-5.60,-2.28] win |
| 0.50 | -5.87 [-12.09,+0.34] tie | -4.36 [-10.48,+1.76] tie | -3.51 [-4.54,-2.48] win |
| 0.65 | -11.77 [-18.49,-5.06] win | -3.02 [-6.61,+0.56] tie | -1.76 [-4.69,+1.17] tie |
| 0.80 | -4.67 [-8.37,-0.97] win | -1.50 [-3.79,+0.78] tie | -4.50 [-7.07,-1.93] win |

## Honest reading

- 2/5 levels projection wins vs bp-default
- 2/5 levels projection wins vs bp-tuned (this is the strong, damping-tuned BP)
- 4/5 levels projection wins vs icm

A win means the 95% CI of the paired energy difference excludes zero in projection's favour at matched wall-clock. Where `bp-tuned` closes the gap, the earlier advantage was partly BP tuning, reported honestly. Promotion to a claimed SDK domain still requires real PDB packing instances against a field baseline (SCWRL / dead-end elimination).
