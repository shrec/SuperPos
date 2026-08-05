# Wave functions vs real-valued relaxation (frustrated packing)

24 paired instances/level, 80 residues, q=4. Both solvers share the optimized hot path; matched ~11-13 ms, single thread, median of 3 repeats. Lower energy is better.

## Mean reached energy by clash probability

| clash prob | projection | amplitude | bp-tuned |
| ---: | ---: | ---: | ---: |
| 0.20 | -2.86 | 41.74 | -2.29 |
| 0.35 | 13.78 | 82.34 | 16.68 |
| 0.50 | 43.11 | 121.57 | 45.60 |
| 0.65 | 82.57 | 164.13 | 84.76 |
| 0.80 | 134.04 | 207.42 | 134.55 |

## Median wall-clock (ms)

| clash prob | projection | amplitude | bp-tuned |
| ---: | ---: | ---: | ---: |
| 0.20 | 12.0 | 15.3 | 14.4 |
| 0.35 | 11.5 | 15.7 | 14.5 |
| 0.50 | 12.1 | 13.8 | 15.1 |
| 0.65 | 11.9 | 14.2 | 14.9 |
| 0.80 | 12.1 | 13.8 | 14.6 |

## Paired differences (amplitude minus projection; negative = amplitude better)

| clash prob | amplitude - projection | verdict |
| ---: | ---: | :-- |
| 0.20 | +44.60 [+43.24, +45.96] | projection better |
| 0.35 | +68.56 [+66.78, +70.34] | projection better |
| 0.50 | +78.47 [+76.43, +80.51] | projection better |
| 0.65 | +81.56 [+79.14, +83.98] | projection better |
| 0.80 | +73.38 [+71.57, +75.18] | projection better |

## Honest reading

Across 5 frustration levels at matched wall-clock: amplitude better 0, projection better 5, tie 0.

Interpretation: the product-state amplitude (QAOA) solver adds single-site interference — amplitudes of a variable's alternatives can cancel — but no entanglement between variables (product ansatz keeps it O(N q) and classically efficient). Whether that interference helps here is decided by the paired result above, not by the label 'quantum-inspired'. Going beyond a product state (a joint amplitude tensor) would add genuine entanglement but cost exponentially on a classical machine for unstructured problems (the experiment 10-11 wall), so it is out of scope for a classical solver.
