# Sparse Observability and Sensor-Light Readout

## Exact reconstruction theorem used by the experiment

Let each edge of a connected body network carry a known bijection
`f_uv : S -> S`. If the edge maps are cycle-consistent, measuring one anchor
state `s_r` determines every other state by composition along any path:

`s_v = f_path(s_r)`.

Cycle consistency makes the result path-independent. A spanning tree performs
reconstruction; non-tree edges are redundant consistency checks.

For the 27-state body used here, one complete state contains only 3 trits.
The 13 projections are physical coupling ports and do not need to be converted
into 13 external digital sensor values.

## 128-body example

- bodies: 128
- simultaneous physical projection ports: 1664
- digitized channels if all ports are read: 1664
- channels if every body is read in an independent 3-trit basis: 384
- channels needed for one-anchor reconstruction: 3
- exact reduction versus full 13-port digitization: 554.7x
- reconstruction accuracy from one anchor: 1.000
- all states reached: True
- cycle-consistent: True

## Sparse checks for coherent body faults

A coherent body shift is another valid 13-projection codeword, so a local body
decoder cannot identify it as corrupted. Network relations can. At degree 4,
with 4 faulty bodies and 10% of physical edges monitored, the empirical
probability of detecting at least one violated relation was
0.817 across
300 trials.

## Architectural consequence

The preferred architecture is not `13 ADCs x N bodies`. It is:

1. projection ports couple bodies directly in the physical domain;
2. the input or one reference body is clamped/read;
3. only requested outputs are digitized;
4. sparse relation sentinels or selected cycle checks provide diagnostics;
5. the remaining states are reconstructed from the known geometry when a
   full digital snapshot is needed.

This result applies when relations are known, bijective and satisfied. For a
general optimization network with unknown or approximate constraints, one
anchor may not determine the full solution; selected output and diagnostic
readout remains necessary.
