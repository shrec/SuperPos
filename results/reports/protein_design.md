# Protein design on a fixed backbone

Side-chain library harvested from the PDB files themselves (real conformations in each residue's own N/CA/CB frame); at every position a candidate is (harvested amino-acid type, rotation about the real CA-CB axis). Grafting non-native side chains onto a backbone creates genuine conflicts, which is the frustration experiment 31 lacked. Energies are steric overlaps, as in experiment 31 -- the two experiments differ only in the candidate set. Steric-only objective, not a Rosetta-grade design force field.

## Instances

| structure | positions | q | contacts | heterogeneity | clash fraction |
| --- | ---: | ---: | ---: | ---: | ---: |
| `1AKI` | 117 | 16 | 633 | 1.00 | 0.31 |
| `1BDD` | 59 | 16 | 265 | 1.00 | 0.29 |
| `1CRN` | 42 | 16 | 198 | 1.00 | 0.29 |
| `1CSP` | 58 | 16 | 243 | 1.00 | 0.31 |
| `1ENH` | 53 | 16 | 230 | 1.00 | 0.30 |
| `1FKB` | 94 | 16 | 412 | 1.00 | 0.30 |
| `1HHP` | 86 | 16 | 354 | 1.00 | 0.31 |
| `1IGD` | 57 | 16 | 222 | 1.00 | 0.31 |
| `1L2Y` | 17 | 16 | 46 | 1.00 | 0.28 |
| `1MJC` | 59 | 16 | 261 | 1.00 | 0.29 |
| `1PGB` | 52 | 16 | 221 | 1.00 | 0.29 |
| `1PIN` | 139 | 16 | 689 | 1.00 | 0.31 |
| `1SHG` | 55 | 16 | 258 | 1.00 | 0.29 |
| `1TEN` | 84 | 16 | 386 | 1.00 | 0.31 |
| `1UBQ` | 70 | 16 | 313 | 1.00 | 0.30 |
| `1VII` | 34 | 16 | 132 | 1.00 | 0.29 |
| `2CI2` | 62 | 16 | 260 | 1.00 | 0.30 |
| `2GB1` | 52 | 16 | 232 | 1.00 | 0.29 |
| `2PTL` | 73 | 16 | 293 | 1.00 | 0.30 |
| `5PTI` | 52 | 16 | 234 | 1.00 | 0.29 |

## Reached energy (lower better)

| structure | projection | SA | icm | bp-tuned | best |
| --- | ---: | ---: | ---: | ---: | :-- |
| `1AKI` | 1426.70 | 1492.47 | 1488.77 | 1639.80 | **projection** |
| `1BDD` | 621.64 | 634.48 | 624.84 | 683.94 | **projection** |
| `1CRN` | 454.86 | 454.78 | 462.10 | 454.69 | bp-tuned |
| `1CSP` | 652.25 | 713.68 | 661.25 | 695.51 | **projection** |
| `1ENH` | 492.82 | 513.39 | 497.33 | 529.42 | **projection** |
| `1FKB` | 980.82 | 1006.27 | 983.85 | 1084.11 | **projection** |
| `1HHP` | 925.98 | 933.12 | 951.14 | 1068.64 | **projection** |
| `1IGD` | 552.00 | 560.04 | 559.33 | 680.00 | **projection** |
| `1L2Y` | 154.43 | 151.55 | 151.55 | 151.55 | simulated-annealing |
| `1MJC` | 620.93 | 664.73 | 631.38 | 669.28 | **projection** |
| `1PGB` | 503.38 | 531.76 | 511.39 | 531.37 | **projection** |
| `1PIN` | 1691.15 | 1707.14 | 1689.18 | 1784.74 | icm |
| `1SHG` | 609.22 | 622.20 | 612.15 | 609.62 | **projection** |
| `1TEN` | 931.57 | 969.20 | 934.58 | 1052.24 | **projection** |
| `1UBQ` | 694.87 | 709.05 | 705.95 | 818.22 | **projection** |
| `1VII` | 312.54 | 312.55 | 312.90 | 312.54 | **projection** |
| `2CI2` | 627.11 | 645.07 | 630.34 | 619.43 | bp-tuned |
| `2GB1` | 523.24 | 541.02 | 523.30 | 523.24 | **projection** |
| `2PTL` | 751.52 | 754.45 | 758.55 | 792.69 | **projection** |
| `5PTI` | 539.24 | 551.51 | 541.29 | 544.18 | **projection** |

## Paired verdict across structures

- vs `simulated-annealing`: -20.11 [-28.48, -11.74] (-2.78% of its energy) -- **win**
- vs `icm`: -8.24 [-14.40, -2.09] (-1.16% of its energy) -- **win**
- vs `bp-tuned`: -58.95 [-86.27, -31.62] (-7.73% of its energy) -- **win**

Projection reached the lowest energy on 16/20 structures.

## Reading

This family has both properties the hypothesis requires: heterogeneous per-pair tables from real geometry, and real frustration from grafting non-native side chains (see the clash fraction column against experiment 31's sparse real tables). If the advantage appears here it is the first real-instance support for the domain claim; if it does not, the synthetic margins have failed to reproduce on every real family tested and the honest description remains competitiveness.
