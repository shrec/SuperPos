# Frustrated Packing: energy at equal wall-clock

8 paired instances, 80 residues, q=4, clash probability 0.5. No planted clash-free native (genuine frustration). Single thread, median of 3 repeats after warm-up. Lower reached energy is better.

## Energy vs wall-clock (budget sweep)

| method | budget | median time | mean energy |
| --- | ---: | ---: | ---: |
| `projection` | 10 | 5.63 ms | 43.28 |
| `projection` | 20 | 11.45 ms | 41.89 |
| `projection` | 40 | 22.81 ms | 40.88 |
| `projection` | 80 | 45.18 ms | 40.32 |
| `projection` | 160 | 91.86 ms | 40.17 |
| `loopy-bp` | 5 | 1.22 ms | 49.34 |
| `loopy-bp` | 10 | 2.02 ms | 50.62 |
| `loopy-bp` | 20 | 3.82 ms | 50.19 |
| `loopy-bp` | 40 | 7.27 ms | 49.02 |
| `loopy-bp` | 80 | 15.35 ms | 48.37 |
| `icm` | 1 | 3.40 ms | 49.62 |
| `icm` | 2 | 6.33 ms | 46.13 |
| `icm` | 4 | 11.79 ms | 45.46 |
| `icm` | 8 | 23.75 ms | 43.94 |
| `icm` | 16 | 47.16 ms | 43.17 |

## Matched wall-clock (target <= 15 ms) — the fair comparison

| method | budget | time | mean energy |
| --- | ---: | ---: | ---: |
| projection | 20 | 11.45 ms | 41.89 |
| loopy-bp | 40 | 7.27 ms | 49.02 |
| icm | 4 | 11.79 ms | 45.46 |

## Paired energy differences at matched budget (projection minus baseline; negative = projection lower/better)

- vs `loopy-bp` (at 7.3 ms): -7.13 (95% CI [-13.33, -0.93]) — projection better
- vs `icm` (at 11.8 ms): -3.57 (95% CI [-4.85, -2.28]) — projection better

## Scope

Energy is the domain-faithful quality metric under genuine frustration; there is no known global optimum, so methods are compared by reached energy at matched wall-clock, paired, with 95% CIs. A promotion of packing to a claimed SDK domain still requires real PDB instances and a field baseline (SCWRL / dead-end elimination); this measures the quality-vs-time frontier on frustrated synthetic instances only.
