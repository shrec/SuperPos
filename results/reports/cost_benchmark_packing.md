# Measured cost benchmark — packing

One problem class only: frustrated packing, 80 variables, q=4, dense contacts, clash 0.5. 12 identical instances per method, median of 3 repeats after warm-up, single thread. Peak memory measured with `tracemalloc` (not estimated); CPU time with `process_time`. Quality = reached energy, lower better.

## Measured results

| method | mean energy | wall (ms) | CPU (ms) | peak memory |
| --- | ---: | ---: | ---: | ---: |
| `projection` | 42.48 | 11.8 | 12.5 | 75.0 KiB |
| `simulated-annealing` | 44.22 | 16.5 | 17.8 | 124.9 KiB |
| `bp-tuned` | 42.57 | 16.3 | 16.7 | 376.9 KiB |
| `icm` | 46.12 | 13.2 | 13.9 | 131.7 KiB |

## Cost-normalized comparison (relative to projection = 1.00)

| method | energy gap vs projection | wall x | CPU x | memory x |
| --- | ---: | ---: | ---: | ---: |
| `projection` | +0.00 | 1.00 | 1.00 | 1.00 |
| `simulated-annealing` | +1.74 | 1.40 | 1.42 | 1.66 |
| `bp-tuned` | +0.09 | 1.38 | 1.33 | 5.02 |
| `icm` | +3.65 | 1.11 | 1.11 | 1.75 |

## Paired energy differences (projection minus baseline; negative = projection better)

- vs `simulated-annealing`: -1.74 [-2.66, -0.82] — projection better
- vs `bp-tuned`: -0.09 [-2.22, +2.04] — tie
- vs `icm`: -3.65 [-5.57, -1.73] — projection better

## Reading

All four methods solved the *same* instances of *one* class, and every cost axis is measured rather than derived. A method that is slightly worse on energy but materially cheaper on memory or CPU may still be the right choice — that trade-off is now visible instead of implied. Memory here is the peak Python/numpy allocation of the solve call, so it includes each method's real temporaries, not just its steady-state arrays.
