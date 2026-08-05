# Binary Cube Projection Body

## Exact body structure

A cube with one complementary binary pair on each axis has three independent
bits and eight complete corner states. The geometric feature map used here
contains:

- 6 face literals;
- 12 pairwise edge minterms;
- 8 complete corner minterms;
- 26 simultaneous binary ports in total.

Every valid body state activates exactly 3 faces, 3 edges and 1 corner. The
complete feature code is a nonlinear binary `(26, 8, 8)` code: length 26,
eight codewords and minimum Hamming distance 8. It guarantees correction of
three arbitrary flipped ports.

The projection distance is 8, 12 or 14 when the underlying three-bit states
differ in one, two or three coordinates respectively.

## Logic capability

The eight corner ports are the eight minterms of three Boolean variables.
Selecting any subset of corners and OR-combining them realizes one of
`2^8 = 256` complete three-input Boolean functions. The audit
verified all 256 truth tables.

There are 24 proper cube rotations. With axis identity retained,
three-bit state plus routing orientation gives `8 × 24 = 192`
state-route configurations.

## Readout

Only three binary face measurements are needed to identify the body state.
Exactly 8 three-port subsets are minimal separating
sets, and every one selects one face from each opposite pair. The other ports
are therefore coupling/logic surfaces, not mandatory digital sensors.

An expanded scalar representation uses 26 port variables for only three
independent bits and must enforce 23 deterministic internal relations.

## Structured loss

Removing any complete face region—one face port, its four incident edge ports
and four incident corner ports—removes nine ports. The remaining 17 ports still
identify all eight states, with residual minimum distance 4.

## Independent port noise

At 20% error:

- raw three bits: 0.5155
- six complementary faces: 0.5092
- twelve edges: 0.7050
- full cube features: 0.8984
- 26-channel optimized repetition baseline: 0.9273

At 40% error:

- raw three bits: 0.2174
- full cube features: 0.3516
- 26-channel repetition baseline: 0.3763

The complementary faces alone provide detection but no net correction under
symmetric independent flips. Edges and corners are what raise the complete
cube code to distance 8. The purpose-built repetition code remains a stronger
pure storage code at equal channel count; the cube code's additional value is
that the same ports also expose pairwise logic, full minterms, routing and
physical coupling.

## Recurrent network

At 128 bodies, average degree 2.2 and 45% independent port error:

- raw steady accuracy: 0.4623
- full cube steady accuracy: 1.0000
- repetition steady accuracy: 0.9625
- full cube median rounds to 95%: 56.5
- raw median rounds to 95%: 81.0

All bodies update synchronously. The cube projection code improves the quality
of each path and therefore the settling latency and sparse-network tolerance.

## Scope

This experiment proves combinatorial, coding and model-level recurrent
properties. It does not prove that a physical cube automatically exposes edge
ANDs or corner minterms. A hardware implementation must provide interactions
whose response is equivalent to those joint face features without spending
more circuitry than the embodied relations replace.
