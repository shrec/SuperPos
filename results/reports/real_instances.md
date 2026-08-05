# Real public benchmark instances

Downloaded instances, not generated: **Gset** MaxCut graphs (Ye, Stanford) and **DIMACS** colouring topologies (Trick, CMU). Same harness, matched budgets, single thread, median of 2 repeats. Lower energy is better. The q-crossover rule derived from synthetic data predicts a **loss** on the q=2 MaxCut family and a **win** on the q>=4 Potts family — this is a test of that prediction, not a demonstration.

## Per-instance reached energy

| family | instance | n | edges | q | projection | SA | bp-tuned | icm | best |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :-- |
| maxcut(q=2) | `G1` | 800 | 19176 | 2 | -3608.0 | -3890.0 | 19176.0 | -3760.0 | simulated-annealing |
| maxcut(q=2) | `G11` | 800 | 1600 | 2 | -1018.0 | -1074.0 | 34.0 | -930.0 | simulated-annealing |
| maxcut(q=2) | `G14` | 800 | 4694 | 2 | -1298.0 | -1364.0 | 4694.0 | -1232.0 | simulated-annealing |
| maxcut(q=2) | `G22` | 2000 | 19990 | 2 | -6084.0 | -6264.0 | 19990.0 | -5914.0 | simulated-annealing |
| potts(q=4) | `games120` | 120 | 1276 | 4 | 99.0 | 95.1 | 117.2 | 111.9 | simulated-annealing |
| potts(q=8) | `games120` | 120 | 1276 | 8 | -0.8 | 0.8 | -3.1 | -0.6 | bp-tuned |
| potts(q=16) | `games120` | 120 | 1276 | 16 | -9.2 | -7.3 | -9.9 | -9.6 | bp-tuned |
| potts(q=4) | `le450_15b` | 450 | 8169 | 4 | 1342.3 | 1317.6 | 1659.1 | 1344.4 | simulated-annealing |
| potts(q=8) | `le450_15b` | 450 | 8169 | 8 | 378.0 | 377.2 | 666.9 | 388.2 | simulated-annealing |
| potts(q=16) | `le450_15b` | 450 | 8169 | 16 | 5.9 | 17.4 | 164.5 | 14.6 | **projection** |
| potts(q=4) | `miles500` | 128 | 2340 | 4 | 321.2 | 315.7 | 371.8 | 340.2 | simulated-annealing |
| potts(q=8) | `miles500` | 128 | 2340 | 8 | 78.8 | 85.1 | 130.6 | 83.9 | **projection** |
| potts(q=16) | `miles500` | 128 | 2340 | 16 | 3.1 | 6.6 | 4.6 | 3.9 | **projection** |
| potts(q=4) | `myciel5` | 47 | 236 | 4 | 4.4 | 4.2 | 5.9 | 4.1 | icm |
| potts(q=8) | `myciel5` | 47 | 236 | 8 | -2.4 | -2.0 | -2.8 | -2.5 | bp-tuned |
| potts(q=16) | `myciel5` | 47 | 236 | 16 | -3.8 | -3.0 | -4.0 | -4.0 | bp-tuned |
| potts(q=4) | `queen8_8` | 64 | 1456 | 4 | 211.3 | 203.3 | 234.3 | 205.0 | simulated-annealing |
| potts(q=8) | `queen8_8` | 64 | 1456 | 8 | 26.2 | 21.6 | 18.3 | 24.4 | bp-tuned |
| potts(q=16) | `queen8_8` | 64 | 1456 | 16 | -4.4 | -3.1 | -5.0 | -4.4 | bp-tuned |

## Verdict by family (paired across instances)

- **maxcut(q=2)** (4 instances, projection best on 0): vs simulated-annealing: +146.0 [+41.4,+250.6] loss; vs bp-tuned: -13975.5 [-26040.7,-1910.3] win; vs icm: -43.0 [-177.7,+91.7] tie
- **potts(q=16)** (5 instances, projection best on 2): vs simulated-annealing: -3.8 [-7.7,+0.1] tie; vs bp-tuned: -31.7 [-93.9,+30.5] tie; vs icm: -1.8 [-5.2,+1.7] tie
- **potts(q=4)** (5 instances, projection best on 0): vs simulated-annealing: +8.4 [+0.1,+16.7] loss; vs bp-tuned: -82.0 [-198.1,+34.1] tie; vs icm: -5.5 [-14.5,+3.5] tie
- **potts(q=8)** (5 instances, projection best on 1): vs simulated-annealing: -0.6 [-4.1,+2.9] tie; vs bp-tuned: -66.0 [-177.3,+45.2] tie; vs icm: -2.8 [-7.1,+1.6] tie

## Reading

These are published instances with published topologies, so the structure is real even where the Potts objective is constructed on top of it. If the q=2 rows lose and the q>=4 rows win, the crossover rule survives contact with real data; if the pattern breaks, the rule was an artifact of the synthetic generator and must be narrowed. Either way the outcome is recorded before any domain is promoted from targeted to claimed.
