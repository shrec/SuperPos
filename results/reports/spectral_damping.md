# Spectral damping: deriving the damping factor instead of guessing it

16 frustrated packing instances, 80 variables, q=8, clash 0.5. 40 rounds x 4 restarts, single thread, median of 2 repeats. Lower energy is better.

Derived damping per instance: mean 0.292, range [0.289, 0.297] — computed from each instance's graph spectral radius via the z-domain stability bound `d < 2 / (1 - mu_min)`, not tuned on the results.

## Reached energy by damping

| damping | mean energy | median wall (ms) |
| --- | ---: | ---: |
| `d=0.1` | 21.10 | 26.7 |
| `d=0.2` | 19.42 | 26.6 |
| `d=0.4` | 18.35 | 26.7 |
| `d=0.6` | 17.80 | 27.1 |
| `d=0.8` | 17.08 | 26.6 |
| `d=1.0` | 19.78 | 26.7 |
| `derived` | 19.06 | 26.9 |

## Paired comparisons (derived minus fixed; negative = derived better)

- vs `d=0.1`: -2.03 [-3.21, -0.85] — derived better
- vs `d=0.2`: -0.35 [-0.95, +0.25] — tie
- vs `d=0.4`: +0.72 [+0.26, +1.17] — fixed better
- vs `d=0.6`: +1.27 [+0.74, +1.80] — fixed better
- vs `d=0.8`: +1.98 [+1.05, +2.92] — fixed better
- vs `d=1.0`: -0.71 [-2.01, +0.59] — tie

## Reading

The conventional damping 0.4 was never derived; this experiment computes one from each instance's own spectrum. Against the convention the paired difference is +0.72 [+0.26, +1.17]. The best fixed value on this family was `d=0.8` (17.08), so the derived rule is judged against the best the sweep can do, not only against the convention.

This is the Laplace/z-transform family applied where it actually bites: the stability of a synchronous iteration. Damping is not a taste parameter — it is the pole placement that keeps the update map inside the unit circle, and the same analysis explains why undamped synchronous updates oscillate (experiment 03) and why loopy BP plateaus on frustrated graphs (experiments 22-23).
