# Six-Face Die Body Study

## Correct primitive

A standard die is not reduced to whichever value is on top. Its complete body
simultaneously exposes six labelled faces:

`(+X,-X,+Y,-Y,+Z,-Z)`.

The set of labels is always `{1,2,3,4,5,6}`; rolling the die changes their
spatial permutation. Therefore the body has:

- **6 concurrent primary face outputs**;
- **24 complete proper spatial orientations**;
- 12 adjacent face-pair/edge relations;
- 8 three-face/corner relations.

The six outputs are not six independent variables. Their joint configuration
belongs to the 24-element cube-rotation orbit.

## Orientation code

The 24 valid six-face readout vectors form a nonlinear categorical code of
length 6, size 24 and minimum Hamming distance 4.
All pairwise orientation distances were either 4 or
6; counts were 108 and
168 unordered pairs respectively.

Consequences:

- any one arbitrary bad face readout is guaranteed correctable;
- up to three bad face readouts are guaranteed detectable;
- five faces still give minimum distance 3 and correct one error;
- two adjacent face sensors identify the full orientation exactly but provide
  no guaranteed correction;
- one face identifies only the visible value and leaves four rotations around
  that face unresolved.

At 20% independent face-label error, recorded full-orientation recovery was:

- one face: 0.1998;
- two adjacent faces: 0.6543;
- three corner faces: 0.6904;
- five faces: 0.8773;
- all six faces: 0.9228.

## Sensor-light connected network

Known relative cube rotations form constraints `R_j = G_ij R_i`.
For a connected, cycle-consistent network, one complete anchor orientation
reconstructs all other orientations. A complete anchor needs only two adjacent
face sensors because `6 × 4 = 24`.

At 128 connected dice:

- physical face outputs: 768;
- external anchor sensors: 2;
- exact reconstruction accuracy: 100%;
- readout reduction versus digitizing every face: 384×.

Without an anchor the relative network has 24 globally rotated but internally
equivalent solutions. One face reduces this global ambiguity to four; two
adjacent faces remove it completely. A common rotation of the whole network is
not detectable by internal cycles and requires an external reference.

## Richer algebra

The 24 orientations form the proper cube-rotation group, isomorphic to `S4`.
It is non-commutative: for the recorded witness orientations 1 and
4, `A B != B A`. Thus a sequence of body rotations is an
order-sensitive routing operation, not merely a scalar six-state update.

## Interpretation

The most accurate computational description is:

- six simultaneous physical face ports;
- one global orientation selected from 24;
- direct pair and triple relations at edges and corners;
- non-commutative spatial routing;
- strong readout redundancy from the constrained six-face permutation.

This is different from treating the die as one sextary scalar. The top-face
question returns one of six values; the full body always carries all six and
its computational state is their 24-way spatial arrangement.
