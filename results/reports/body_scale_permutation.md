# Body-scale sweep: dense vs permutation factors, up to the dodecahedron

5 instances per body, 40 bodies per network, 40 extra edges (frustrated), 40 rounds x 3 restarts, single thread, median of 2 repeats. State counts are the rotation-group orders measured in experiment 10.

## Cost: exploiting the permutation structure

| body | q | dense wall | perm wall | speedup | dense factors | perm factors | memory saved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `coin-2` | 2 | 10.5 ms | 6.5 ms | 1.61x | 2.5 KiB | 1.9 KiB | 1.3x |
| `trapezohedron-10` | 10 | 15.4 ms | 9.8 ms | 1.57x | 61.7 KiB | 6.8 KiB | 9.1x |
| `tetrahedron-4` | 12 | 18.4 ms | 11.4 ms | 1.62x | 88.9 KiB | 8.0 KiB | 11.1x |
| `cube-face-6` | 24 | 23.9 ms | 17.9 ms | 1.34x | 355.5 KiB | 15.4 KiB | 23.0x |
| `dodecahedron-face-12` | 60 | 52.8 ms | 36.8 ms | 1.43x | 2221.9 KiB | 37.6 KiB | 59.0x |

## Quality at each body scale (mean reached energy, lower better)

| body | q | projection (perm) | projection (dense) | simulated-annealing | paired proj-SA |
| --- | ---: | ---: | ---: | ---: | :-- |
| `coin-2` | 2 | 12.09 | 12.09 | 12.18 | -0.09 [-1.12,+0.94] tie |
| `trapezohedron-10` | 10 | 30.30 | 30.30 | 35.09 | -4.79 [-7.54,-2.05] projection |
| `tetrahedron-4` | 12 | 30.34 | 30.34 | 37.32 | -6.99 [-9.06,-4.91] projection |
| `cube-face-6` | 24 | 35.10 | 35.10 | 46.31 | -11.22 [-12.87,-9.57] projection |
| `dodecahedron-face-12` | 60 | 36.80 | 36.80 | 54.41 | -17.61 [-20.47,-14.75] projection |

## Reading

The dodecahedron body (12 ports, 60 states, the `states/port = 5.00` optimum of experiment 10) is solvable at 36.8 ms with permutation factors versus 52.8 ms dense (1.43x), storing 37.6 KiB of factors instead of 2221.9 KiB (59x less).

The two results compose: experiment 10 chose this body for its representation efficiency, the q sweep showed the solver's advantage grows with q, and the permutation fast path removes the q^2 penalty that would otherwise make a 60-state body expensive. Group structure is not only a coding property of the body — it is a solver optimization, and the same one in hardware, where a permutation is routing rather than arithmetic.
