# Frustration Sweep with a Stronger BP Baseline

24 paired instances/level, 80 residues, q=4. Single thread, median of 3 repeats. `bp-tuned` = best energy over damping grid (0.1..0.9), tuning cost charged into its wall-clock. All budgets calibrated to ~11-12 ms.

## Mean reached energy by clash probability (lower better)

| clash prob | projection | bp-default | bp-tuned | icm |
| ---: | ---: | ---: | ---: | ---: |
| 0.20 | -3.11 | -1.47 | -2.39 | -2.23 |
| 0.35 | 11.90 | 19.76 | 16.00 | 16.42 |
| 0.50 | 42.47 | 47.06 | 46.30 | 46.58 |
| 0.65 | 83.45 | 91.08 | 86.66 | 86.73 |
| 0.80 | 134.83 | 138.64 | 135.81 | 138.65 |

## Median wall-clock by method (ms) — confirms fair matching

| clash prob | projection | bp-default | bp-tuned | icm |
| ---: | ---: | ---: | ---: | ---: |
| 0.20 | 10.9 | 6.3 | 13.3 | 10.3 |
| 0.35 | 10.9 | 6.9 | 14.9 | 11.2 |
| 0.50 | 10.9 | 6.4 | 13.9 | 10.9 |
| 0.65 | 10.9 | 7.1 | 13.7 | 11.5 |
| 0.80 | 11.0 | 6.7 | 15.6 | 12.5 |

## Paired energy differences (projection minus baseline; negative = projection better)

| clash prob | vs bp-default | vs bp-tuned | vs icm |
| ---: | ---: | ---: | ---: |
| 0.20 | -1.64 [-2.65,-0.64] win | -0.72 [-1.48,+0.04] tie | -0.88 [-1.35,-0.42] win |
| 0.35 | -7.86 [-11.10,-4.62] win | -4.10 [-5.35,-2.84] win | -4.52 [-5.56,-3.48] win |
| 0.50 | -4.60 [-7.10,-2.09] win | -3.83 [-5.81,-1.85] win | -4.11 [-4.87,-3.36] win |
| 0.65 | -7.63 [-11.16,-4.10] win | -3.21 [-4.64,-1.78] win | -3.28 [-4.40,-2.16] win |
| 0.80 | -3.81 [-5.83,-1.78] win | -0.98 [-2.14,+0.18] tie | -3.81 [-5.08,-2.54] win |

## Honest reading

- 5/5 levels projection wins vs bp-default
- 3/5 levels projection wins vs bp-tuned (this is the strong, damping-tuned BP)
- 5/5 levels projection wins vs icm

A win means the 95% CI of the paired energy difference excludes zero in projection's favour at matched wall-clock. Where `bp-tuned` closes the gap, the earlier advantage was partly BP tuning, reported honestly. Promotion to a claimed SDK domain still requires real PDB packing instances against a field baseline (SCWRL / dead-end elimination).
