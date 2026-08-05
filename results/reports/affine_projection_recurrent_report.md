# Recurrent Affine Projection Network

## Model

- `128` physical bodies
- 3 internal ternary degrees of freedom per body
- 27 complete states per body
- 13 simultaneous simplex projections per body
- random connected cyclic graph, average degree `2.2`
- one anchored reference body
- every body updates synchronously on every round

Each edge carries an invertible affine GF(3) transformation. Therefore one
body's complete state defines the neighbor's expected complete state, while
the 13 projections provide a distributed physical representation of that
state.

## High-noise result

At 60% independent symbol error probability:

- 13 natural projections:
  - mean final accuracy: `1.0000`
  - full-network success: `1.0000`
  - median rounds to 95%: `11.5`
- 3 raw trits:
  - mean final accuracy: `1.0000`
  - full-network success: `1.0000`
  - median rounds to 95%: `28.0`

The graph's cycles provide repeated independent paths. The projection code
makes each path more informative, while recurrent consensus combines paths
over time.

## Interpretation

This is a model-level demonstration of three mechanisms operating together:

1. all bodies update concurrently;
2. each body exposes many correlated projections from one internal state;
3. cyclic recurrent coupling performs distributed consensus and error
   correction.

The result is not a hardware speed measurement. It assumes that the 13
projections can be physically coupled in parallel and that one recurrent
round has a bounded settling time independent of total node count.
