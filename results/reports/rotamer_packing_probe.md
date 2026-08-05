# Rotamer Packing Probe (first scientific-domain probe)

Trials per error level: `12`. Residues: `80`, rotamers: `4`, mean contact degree: `6.9`. Base seed: `4041`.

Synthetic packing-shaped instances: denser-than-tree contact graph, planted clash-free native packing, decoy clash-free pairs for frustration, noisy rotamer self-energies. Not PDB data; the harness accepts a real contact graph + clash tables unchanged.

## Native recovery accuracy and energy gap

| method | acc @30% | acc @50% | gap @30% | gap @50% | median s | working set |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `projection` | 1.0000 | 1.0000 | 0.00 | 0.00 | 522.48 ms | 5.0 KiB |
| `loopy-bp` | 1.0000 | 1.0000 | 0.00 | 0.00 | 19.38 ms | 37.1 KiB |
| `icm` | 1.0000 | 1.0000 | 0.00 | 0.00 | 42.26 ms | 0.6 KiB |
| `greedy` | 0.9917 | 0.9667 | 2.75 | 9.79 | 0.54 ms | 0.6 KiB |

## Paired native-accuracy differences (projection minus baseline)

- error 30%, vs `loopy-bp`: +0.0000 (95% CI [+0.0000, +0.0000])
- error 30%, vs `icm`: +0.0000 (95% CI [+0.0000, +0.0000])
- error 30%, vs `greedy`: +0.0083 (95% CI [-0.0004, +0.0170])
- error 50%, vs `loopy-bp`: +0.0000 (95% CI [+0.0000, +0.0000])
- error 50%, vs `icm`: +0.0000 (95% CI [+0.0000, +0.0000])
- error 50%, vs `greedy`: +0.0333 (95% CI [+0.0070, +0.0597])

## Density verdict

At mean contact degree 6.9, the loopy-BP working set is 7.42x the projection working set (BP holds two directed messages per contact; projection holds one belief row per residue). The ratio grows with contact density, so denser packing graphs widen the projection density advantage.

## Scope

Quality is reported with wall time and analytic working set (three verdicts). Energy gap to the planted native is the domain-faithful quality metric; native accuracy is the interpretable proxy. Whether the projection method is *promoted* to a claimed SDK domain depends on a paired win on real PDB packing instances, not on this synthetic family.
