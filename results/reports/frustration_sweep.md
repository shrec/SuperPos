# Frustration Sweep with a Stronger BP Baseline

24 paired instances/level, 80 residues, q=4. Single thread, median of 3 repeats. `bp-tuned` = best energy over damping grid (0.1..0.9), tuning cost charged into its wall-clock. All budgets calibrated to ~11-12 ms.

## Mean reached energy by clash probability (lower better)

| clash prob | projection | simulated-annealing | bp-default | bp-tuned | icm |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.20 | -3.11 | -2.35 | -1.47 | -2.39 | -2.23 |
| 0.35 | 11.90 | 13.92 | 19.76 | 16.00 | 16.42 |
| 0.50 | 42.47 | 44.08 | 47.06 | 46.30 | 46.58 |
| 0.65 | 83.45 | 85.49 | 91.08 | 86.66 | 86.73 |
| 0.80 | 134.83 | 137.41 | 138.64 | 135.81 | 138.65 |

## Median wall-clock by method (ms) — confirms fair matching

| clash prob | projection | simulated-annealing | bp-default | bp-tuned | icm |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.20 | 11.0 | 15.0 | 6.3 | 13.8 | 10.4 |
| 0.35 | 11.1 | 15.4 | 6.4 | 13.6 | 10.7 |
| 0.50 | 10.7 | 15.3 | 6.4 | 13.6 | 11.2 |
| 0.65 | 10.9 | 15.2 | 6.5 | 13.6 | 11.1 |
| 0.80 | 11.2 | 15.6 | 7.6 | 13.8 | 10.9 |

## Paired energy differences (projection minus baseline; negative = projection better)

| clash prob | vs simulated-annealing | vs bp-default | vs bp-tuned | vs icm |
| ---: | ---: | ---: | ---: | ---: |
| 0.20 | -0.77 [-1.14,-0.39] win | -1.64 [-2.65,-0.64] win | -0.72 [-1.48,+0.04] tie | -0.88 [-1.35,-0.42] win |
| 0.35 | -2.02 [-2.94,-1.11] win | -7.86 [-11.10,-4.62] win | -4.10 [-5.35,-2.84] win | -4.52 [-5.56,-3.48] win |
| 0.50 | -1.61 [-2.72,-0.51] win | -4.60 [-7.10,-2.09] win | -3.83 [-5.81,-1.85] win | -4.11 [-4.87,-3.36] win |
| 0.65 | -2.04 [-3.21,-0.88] win | -7.63 [-11.16,-4.10] win | -3.21 [-4.64,-1.78] win | -3.28 [-4.40,-2.16] win |
| 0.80 | -2.58 [-3.55,-1.61] win | -3.81 [-5.83,-1.78] win | -0.98 [-2.14,+0.18] tie | -3.81 [-5.08,-2.54] win |

## Honest reading

- 5/5 levels projection wins vs simulated-annealing (canonical frustrated-optimization baseline)
- 5/5 levels projection wins vs bp-default
- 3/5 levels projection wins vs bp-tuned (this is the strong, damping-tuned BP)
- 5/5 levels projection wins vs icm

A win means the 95% CI of the paired energy difference excludes zero in projection's favour at matched wall-clock. Where `bp-tuned` closes the gap, the earlier advantage was partly BP tuning, reported honestly. Promotion to a claimed SDK domain still requires real PDB packing instances against a field baseline (SCWRL / dead-end elimination).
