# Edwards-Anderson Spin Glass: ground-state search

8 instances per size, 2D periodic lattices with bimodal +-J couplings. Single thread, median of 2 repeats after warm-up, budgets calibrated to a common wall-clock band. Lower reached energy is better. `simulated-annealing` is the canonical spin-glass baseline.

## Mean reached energy (lower better)

| lattice | spins | projection | simulated-annealing | bp-tuned | icm |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8x8 | 64 | -86.00 | -86.50 | 4.50 | -81.50 |
| 12x12 | 144 | -193.75 | -198.75 | 9.25 | -179.75 |
| 16x16 | 256 | -340.25 | -351.75 | 15.75 | -311.75 |

## Median wall-clock (ms) and working set

| lattice | projection | simulated-annealing | bp-tuned | icm | proj mem | bp mem |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8x8 | 53.5 | 27.9 | 21.5 | 31.5 | 2.0 KiB | 9.0 KiB |
| 12x12 | 70.2 | 60.2 | 42.9 | 79.6 | 4.5 KiB | 20.2 KiB |
| 16x16 | 96.2 | 106.7 | 78.6 | 156.7 | 8.0 KiB | 36.0 KiB |

## Paired energy differences (projection minus baseline; negative = projection better)

| lattice | vs simulated-annealing | vs bp-tuned | vs icm |
| --- | ---: | ---: | ---: |
| 8x8 | +0.50 [-0.48,+1.48] tie | -90.50 [-97.44,-83.56] win | -4.50 [-7.62,-1.38] win |
| 12x12 | +5.00 [+1.45,+8.55] loss | -203.00 [-213.24,-192.76] win | -14.00 [-16.96,-11.04] win |
| 16x16 | +11.50 [+5.49,+17.51] loss | -356.00 [-373.21,-338.79] win | -28.50 [-32.26,-24.74] win |

## Honest reading

- vs `simulated-annealing`: 0 win / 2 loss / 1 tie across sizes
- vs `bp-tuned`: 3 win / 0 loss / 0 tie across sizes
- vs `icm`: 3 win / 0 loss / 0 tie across sizes

Simulated annealing is the method physics actually uses for this problem; a loss against it is reported as plainly as a win. Ground-state energies here are reached values, not proven optima (2D EA ground states are only exactly solvable by specialized planar/matching algorithms, which is a further baseline worth adding). This measures the anytime quality frontier on the native physics problem class.
