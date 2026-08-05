# Correlated Noise and Topology Study

## Exact coherent-error limitation

Let the body's linear projection map be `C(z) = zG` over GF(3). For every
internal displacement `delta`,

`C(z) + C(delta) = C(z + delta)`.

Therefore an error equal to a valid projection word `C(delta)` has zero
internal syndrome: it is indistinguishable from a legitimate new body state.
The `[13,3,9]_3` body corrects independent port corruption, but it cannot
locally detect a coherent body-state shift. The new unit test verifies this
identity for all 27 x 27 state/displacement pairs.

## Experiment

- body counts: 64, 128 and 256
- average graph degrees: 2.2, 4 and 6
- 60% independent ternary-symbol error on every projection channel
- coherent body-error probability: 0 through 40% per round
- fully synchronous updates: every body active every round
- 8 random planted affine graphs per configuration

## Network-level correction

For 128 bodies at 40% coherent body error per round:

- 13 projections, degree 2.2: steady-state accuracy
  `0.7085`
- 13 projections, degree 6: steady-state accuracy
  `0.9893`
- 3 raw trits, degree 6: steady-state accuracy
  `0.7983`

The local body code cannot identify the coherent shift, but cycles and
independent neighbors provide external consistency. Higher-degree, better-
mixing graphs repair a larger fraction of these body-level errors.

## Clean-no-coherent convergence

At 128 bodies with 60% independent port noise:

- 13 projections, degree 2.2: median rounds to 95%
  `12.5`
- 13 projections, degree 6: median rounds to 95%
  `5.0`

Measured Pearson correlations for solved natural-projection runs:

| relationship                         |   pearson_correlation |   samples |
|:-------------------------------------|----------------------:|----------:|
| rounds_to_95 vs diameter             |              0.922447 |        72 |
| rounds_to_95 vs inverse spectral gap |              0.926327 |        72 |
| rounds_to_95 vs log2(nodes)          |              0.238528 |        72 |

These are empirical correlations, not a proof of an exact convergence law.
They support the expected result that graph diameter and mixing/spectral gap
matter more directly than total node count.

## Resource audit

For `N` bodies, the natural representation embodies:

- `3N` internal ternary degrees;
- `13N` exposed projection ports;
- `10N` independent internal consistency relations enforced by geometry.

An expanded scalar-port representation needs `13N` explicit state holders and
`10N` explicit consistency relations to describe the same valid port set.
Both still need the external ports and couplers. The ports are not free; the
claimed saving is internal state/constraint embodiment, not elimination of
sensor or interconnect cost.

## Conclusion

The new result is deliberately two-sided:

1. the projection body has a mathematically exact coherent-error blind spot;
2. recurrent graph redundancy can correct that blind spot without serializing
   the computation;
3. richer connectivity improves correction and convergence;
4. the advantage is architectural embodiment and distributed correction, not
   a claim that linear codes outperform an optimized digital decoder.
