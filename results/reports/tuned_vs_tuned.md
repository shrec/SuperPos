# Tuned vs tuned — the fairness correction

Frustrated packing, 80 variables, q=8, clash 0.5. 12 identical instances per method, median of 2 repeats after warm-up, single thread, measured peak memory and CPU. Both `projection-tuned` and `bp-tuned` take the best energy over a damping grid with the tuning cost charged into their own wall-clock; SA and ICM get proportionally larger budgets so all methods sit in one band.

| method | mean energy | wall (ms) | CPU (ms) | peak memory |
| --- | ---: | ---: | ---: | ---: |
| `projection-tuned` | 17.68 | 55.0 | 56.2 | 134.7 KiB |
| `bp-tuned` | 23.84 | 62.9 | 62.5 | 846.8 KiB |
| `simulated-annealing` | 20.02 | 52.7 | 54.7 | 125.3 KiB |
| `icm` | 21.21 | 48.7 | 51.6 | 131.6 KiB |

## Paired differences (projection-tuned minus baseline; negative = projection better)

- vs `bp-tuned`: -6.16 [-9.91, -2.41] — projection better
- vs `simulated-annealing`: -2.34 [-4.08, -0.60] — projection better
- vs `icm`: -3.53 [-5.15, -1.92] — projection better

## Reading

This is the symmetric comparison: whatever tuning the baseline gets, our method gets, and both pay for it in wall-clock. Any verdict here is not an artifact of one side being hand-pinned to a convention.
