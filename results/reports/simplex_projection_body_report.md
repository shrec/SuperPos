# Rich Projection Body Benchmark

## Body model

One body contains `3` independent ternary internal coordinates, so it has
`3^3 = 27` complete configurations.

It exposes every unique nonzero linear projection of that internal state over
GF(3). After identifying directions that differ only by nonzero scale, the
number of simultaneous projection ports is

`K = (3^d - 1) / 2 = 13`.

The resulting projection code has parameters:

- length: `13`
- internal dimension: `3`
- configurations: `27`
- minimum Hamming distance: `9`
- guaranteed correction: `4` corrupted projections
- independent implicit consistency relations: `10`

Every pair of distinct body states differed in exactly `9`
of the `13` projections in the audit.

## Noise result

At 20% independent channel error:

- natural 13-projection recovery: `0.9553`
- 13-channel 4/4/5 repetition: `0.8383`
- raw 3-trit readout: `0.5120`

At 30% independent channel error:

- natural 13-projection recovery: `0.8002`
- 13-channel 4/4/5 repetition: `0.6434`
- raw 3-trit readout: `0.3430`

## 64-body network representation

The natural-body representation exposes `832`
simultaneous port values from only `192` internal trits.

An expanded scalar-port representation needs
`832` explicit port variables plus
`640` independent internal consistency
constraints before the same `384` external relations are
applied.

The planted GF(3) system was consistent: `True`.
Equation rank: `192`.
Remaining solution-space dimension: `0` trits.

## What this proves

This does not prove quantum speedup. It proves that a richer body geometry can
embody a high-distance correlated projection code:

1. many ports are exposed simultaneously from fewer internal degrees of
   freedom;
2. internal consistency is enforced by the body rather than by explicit
   computational constraints;
3. the same projections provide distributed error correction;
4. a network can connect directly to different projections without
   materializing all port values as separate stored variables.

The remaining hardware question is whether a room-temperature material can
physically expose and couple enough of these ports with acceptable loss,
cross-talk, settling time and reset cost.
