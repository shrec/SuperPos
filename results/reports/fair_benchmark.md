# Fair Benchmark: quality vs wall-clock (median, single-thread)

6 paired packing instances, 80 residues, q=4, 50% self-energy error. Timing: median of 5 repeats/instance after warm-up, threads pinned to 1. Working sets: projection 5.0 KiB, BP 37.1 KiB, ICM 0.6 KiB.

## Quality-vs-time curves (anytime; read fairness at equal wall-clock)

| method | budget | median time | native acc | energy gap | CV% |
| --- | ---: | ---: | ---: | ---: | ---: |
| `projection` | 5 | 2.75 ms | 1.0000 | 0.00 | 6.44 |
| `projection` | 10 | 5.35 ms | 1.0000 | 0.00 | 9.14 |
| `projection` | 20 | 10.83 ms | 1.0000 | 0.00 | 4.40 |
| `projection` | 40 | 21.91 ms | 1.0000 | 0.00 | 2.42 |
| `projection` | 80 | 45.32 ms | 1.0000 | 0.00 | 8.33 |
| `loopy-bp` | 2 | 0.76 ms | 1.0000 | 0.00 | 5.96 |
| `loopy-bp` | 5 | 1.19 ms | 1.0000 | 0.00 | 4.20 |
| `loopy-bp` | 10 | 1.93 ms | 1.0000 | 0.00 | 4.19 |
| `loopy-bp` | 20 | 3.40 ms | 1.0000 | 0.00 | 7.13 |
| `loopy-bp` | 40 | 6.31 ms | 1.0000 | 0.00 | 4.93 |
| `icm` | 1 | 1.90 ms | 1.0000 | 0.00 | 5.40 |
| `icm` | 2 | 3.63 ms | 1.0000 | 0.00 | 10.17 |
| `icm` | 4 | 7.09 ms | 1.0000 | 0.00 | 5.42 |
| `icm` | 8 | 14.45 ms | 1.0000 | 0.00 | 11.00 |
| `icm` | 16 | 28.10 ms | 1.0000 | 0.00 | 6.20 |
| `greedy` | - | 0.50 ms | 0.9875 | 5.58 | - |

## Time-to-solution (fair: smallest median time reaching >=99.9% native)

- projection (optimized): 2.75 ms
- loopy BP: 0.76 ms
- multi-start ICM: 1.90 ms

## Honest reading

On these satisfiable instances every soft method reaches the optimum, so the fair axis is time-to-solution, not a quality gap. Compare the curves at equal wall-clock, never at equal iteration count. Quality-at-equal-time differentiation requires frustrated instances with no clash-free native (next step). CV values confirm whether any time gap exceeds measurement jitter (~1-2%).
