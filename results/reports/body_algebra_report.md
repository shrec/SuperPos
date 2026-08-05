# One Projection Algebra From 2 to 20 Ports

## Scope

A projection body is a rotation group acting on labelled observation ports.
Every number below is computed from the induced codebook

`codebook[state, port] = label observed at that world direction`

so the identical pipeline runs on a coin, a d4, a d6, a d8, a d10, a d12 and a
d20. No result in this file is specific to the six-face die.

## Measured comparison

| body                 |   ports |   states |   states_per_port |   minimum_distance |   predicted_minimum_distance |   guaranteed_corrected_errors |   minimal_separating_sensors |
|:---------------------|--------:|---------:|------------------:|-------------------:|-----------------------------:|------------------------------:|-----------------------------:|
| coin-2               |       2 |        2 |              1.00 |                  2 |                            2 |                             0 |                            1 |
| tetrahedron-4        |       4 |       12 |              3.00 |                  3 |                            3 |                             1 |                            2 |
| cube-face-6          |       6 |       24 |              4.00 |                  4 |                            4 |                             1 |                            2 |
| octahedron-face-8    |       8 |       24 |              3.00 |                  6 |                            6 |                             2 |                            2 |
| trapezohedron-10     |      10 |       10 |              1.00 |                 10 |                           10 |                             4 |                            1 |
| cube-edge-12         |      12 |       24 |              2.00 |                 10 |                           10 |                             4 |                            2 |
| dodecahedron-face-12 |      12 |       60 |              5.00 |                 10 |                           10 |                             4 |                            2 |
| icosahedron-face-20  |      20 |       60 |              3.00 |                 18 |                           18 |                             8 |                            2 |

## 1. Face count does not determine spatial state count

The number of complete spatial positions is the order of the body's proper
rotation group, not its face count. The clearest counterexample is a real,
purchasable die:

- **d6 (cube): 6 faces, 24 states**;
- **d10 (pentagonal trapezohedron): 10 faces, 10 states**.

The ten-faced die has more faces and *fewer* complete positions than the
six-faced die, because its rotation group has order ten while the cube's has
order twenty-four.

Port count does not even determine state count at fixed port count: at twelve
ports, `cube-edge-12` has 24 states while
`dodecahedron-face-12` has 60.

## 2. What extra ports actually buy

Extra ports do not add states; they add distance. Across all
8 bodies the following group-theoretic law held exactly
(`law_holds` for every row: True):

    minimum distance = ports - max ports fixed by a non-identity rotation

The subtracted term is the number of ports lying on a rotation axis and is
always 0, 1 or 2 for a three-dimensional body. Robustness therefore grows
essentially linearly with port count, which is the part of the "more faces is
better" intuition that the measurement confirms.

## 3. The useful design ratio

Because states and ports are independent quantities, the meaningful figure of
merit is `states / port`:

- `dodecahedron-face-12`: 5.00;
- `cube-face-6`: 4.00;
- `trapezohedron-10`: 1.00.

A ratio of 1.0 means the conventional single-value readout loses nothing: the
d10 is a flat body with no hidden structure, and one sensor already identifies
it completely (1 separating sensor).
The cube carries `log2(24) = 4.58` bits while the "top
face" convention reports only `log2(6) = 2.58`
bits, so roughly two bits are discarded by convention rather than by physics.

Selecting a body by face count can therefore select the worst available body.
The correct criterion is a large rotation group relative to the port orbit.

## 4. Edge cost in a transistor datapath

A group relation between two bodies is a permutation of the state vector, not
a general matrix. For a q-state body one edge costs:

- dense pairwise factor: `q^2` multiply-accumulates;
- permutation factor: `q` accumulations and zero multipliers.

For the cube that is 576 versus
24 operations per edge per round, a
24x reduction. In hardware the permutation is
routing, so it consumes wires rather than gates or latency. The same
optimization is what a software kernel gains by replacing a dense contraction
with an indexed accumulate, which makes the software and hardware tracks the
same piece of work rather than two separate efforts.

## Limitations

- All noise is independent per port; correlated and coherent whole-body faults
  are not modelled here.
- Accuracies marked `monte-carlo` in the CSV files are sampled estimates, not
  exact enumeration; the method is recorded per row.
- Subset searches above 3000 combinations are sampled and
  flagged with `exhaustive_search = False`.
- Operation counts are algebraic operation counts, not synthesized gate counts
  or measured wall-clock times.
