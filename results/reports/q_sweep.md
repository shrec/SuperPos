# Which q is best? Cost-normalized sweep on one problem class

Frustrated packing, 80 variables, dense contacts, clash 0.5. 6 instances per q, median of 2 repeats after warm-up, single thread. Memory is measured peak allocation. Energy across different q is not directly comparable, so read the per-variable energy and the within-q ranking, and weigh both against the measured cost.

## Projection solver across q

| q | mean energy | energy/variable | wall (ms) | CPU (ms) | peak memory | wins within q |
| ---: | ---: | ---: | ---: | ---: | ---: | :-- |
| 2 | 79.92 | 0.999 | 10.6 | 11.4 | 51.5 KiB | simulated-annealing wins |
| 3 | 55.66 | 0.696 | 11.1 | 11.4 | 63.3 KiB | simulated-annealing wins |
| 4 | 41.13 | 0.514 | 11.3 | 11.9 | 75.0 KiB | projection |
| 6 | 28.02 | 0.350 | 14.2 | 13.5 | 100.5 KiB | projection |
| 8 | 17.63 | 0.220 | 15.8 | 15.6 | 128.4 KiB | projection |
| 12 | 10.86 | 0.136 | 18.9 | 19.2 | 184.3 KiB | projection |
| 16 | 6.42 | 0.080 | 21.5 | 21.5 | 240.1 KiB | projection |

## All methods, per q (mean energy)

| q | projection | simulated-annealing | icm |
| ---: | ---: | ---: | ---: |
| 2 | 79.92 | 79.33 | 81.00 |
| 3 | 55.66 | 54.48 | 57.84 |
| 4 | 41.13 | 45.11 | 46.57 |
| 6 | 28.02 | 33.81 | 32.80 |
| 8 | 17.63 | 28.58 | 23.24 |
| 12 | 10.86 | 25.24 | 14.42 |
| 16 | 6.42 | 23.45 | 11.65 |

## Cost scaling with q (projection, relative to the smallest q)

| q | wall x | CPU x | memory x |
| ---: | ---: | ---: | ---: |
| 2 | 1.00 | 1.00 | 1.00 |
| 3 | 1.04 | 1.00 | 1.23 |
| 4 | 1.07 | 1.05 | 1.46 |
| 6 | 1.34 | 1.19 | 1.95 |
| 8 | 1.49 | 1.38 | 2.50 |
| 12 | 1.78 | 1.69 | 3.58 |
| 16 | 2.03 | 1.89 | 4.66 |

## Reading

There is no single 'optimal q' independent of the problem: q is set by how many alternatives the *task* has (rotamers, senses, colors, spin states). What this sweep measures is the price of a larger q and whether the projection solver keeps its within-q advantage as q grows. Cost grows with q on every axis, so a larger q is only justified when the task genuinely needs the extra alternatives.
