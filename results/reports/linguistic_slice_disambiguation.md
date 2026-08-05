# Linguistic-Slice Disambiguation (bridge experiment toward BitNN v2)

Trials per noise level: `12`. Nodes: `96`, senses: `4`, decoys per edge: `2`. Base seed: `2026`.

Planted synthetic slices shaped like typed-graph sense disambiguation: agreement factors admit decoy-compatible pairs, unary evidence is noisy. Not GeoAI data; the harness accepts a real slice unchanged.

## Mean per-node accuracy

| method | error 30% | error 50% | median seconds | working set |
| --- | ---: | ---: | ---: | ---: |
| `projection` | 0.9653 | 0.9644 | 402.36 ms | 6.0 KiB |
| `loopy-bp` | 0.9696 | 0.9592 | 12.88 ms | 18.4 KiB |
| `icm` | 0.9748 | 0.9644 | 45.47 ms | 0.8 KiB |
| `greedy-nav` | 0.8333 | 0.7109 | 0.43 ms | 0.8 KiB |

## Paired differences (projection minus baseline)

- error 30%, vs `loopy-bp`: -0.0043 (95% CI [-0.0121, +0.0034])
- error 30%, vs `icm`: -0.0095 (95% CI [-0.0215, +0.0024])
- error 30%, vs `greedy-nav`: +0.1319 (95% CI [+0.1079, +0.1560])
- error 50%, vs `loopy-bp`: +0.0052 (95% CI [-0.0012, +0.0116])
- error 50%, vs `icm`: +0.0000 (95% CI [-0.0062, +0.0062])
- error 50%, vs `greedy-nav`: +0.2535 (95% CI [+0.2266, +0.2803])

## Scope

Structural budgets were fixed per method and wall time is recorded per trial, so quality is never quoted without its cost. Working-set sizes are analytic solver-state bytes; BP carries two directed messages per edge, projection carries one belief row per node.
