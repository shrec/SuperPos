# Two-Dimensional Local-Phase Cluster Network

## 1. Construction

For a rectangular grid with q-state bodies, define

`|G> = q^(-N/2) sum_x omega^(sum_(u,v in E) x_u x_v) |x>`.

Every one of the `q^N` global configurations has nonzero amplitude. The
global phase is generated only by nearest-neighbor controlled-phase factors.

This is a 2D tensor/cluster network with local virtual bond dimension `q`.

## 2. Boundary-law entanglement

A vertical cut through a grid crosses one edge per row. Those crossing phase
links form independent q-dimensional virtual channels. Therefore

- Schmidt rank = `q^H`;
- entropy = `H log2(q)` bits,

where `H` is the number of rows crossed by the cut.

Exact state-vector audits:

|   local_states_q |   rows |   columns |   bodies |   cut_after_column |   crossing_local_edges |   global_nonzero_amplitudes |   measured_schmidt_rank |   expected_schmidt_rank |   measured_entropy_bits |   expected_entropy_bits |   entropy_error |   normalization_error |   smallest_nonzero_schmidt_value |   largest_schmidt_value |
|-----------------:|-------:|----------:|---------:|-------------------:|-----------------------:|----------------------------:|------------------------:|------------------------:|------------------------:|------------------------:|----------------:|----------------------:|---------------------------------:|------------------------:|
|                2 |      3 |         4 |       12 |                  2 |                      3 |                        4096 |                       8 |                       8 |                 3       |                 3       |     4.44089e-16 |           0           |                         0.353553 |                0.353553 |
|                3 |      3 |         3 |        9 |                  1 |                      3 |                       19683 |                      27 |                      27 |                 4.75489 |                 4.75489 |     8.88178e-16 |           1.77636e-15 |                         0.19245  |                0.19245  |
|                6 |      2 |         3 |        6 |                  1 |                      2 |                       46656 |                      36 |                      36 |                 5.16993 |                 5.16993 |     8.88178e-16 |           6.21725e-15 |                         0.166667 |                0.166667 |

For the tested six-state 2x3 grid:

- measured Schmidt rank:
  `36`;
- entropy:
  `5.169925001442` bits;
- prediction:
  `2 log2(6) = 5.169925001442` bits.

The one-dimensional chain carried only one q-state virtual channel per cut.
The 2D grid carries H such channels in parallel.

## 3. Six-state scaling

For an LxL six-state grid:

- bodies: `L^2`;
- global nonzero amplitudes: `6^(L^2)`;
- local edges: `2L(L-1)`;
- local q×q phase entries: `72L(L-1)`;
- vertical-cut Schmidt rank: `6^L`;
- cut entropy: `L log2(6)` bits.

At L=128:

- bodies: `16384`;
- log10 global paths:
  `12749.230`;
- local phase-table entries:
  `1170432`;
- cut entropy:
  `330.875` bits;
- a one-dimensional MPS representing the same cut exactly would need bond
  dimension `6^128`.

Thus 2D locality stores a structured state whose one-dimensional exact
representation becomes exponential in grid width, while the 2D physical
network remains local and polynomial.

## 4. Measurement-based six-state wire

A five-body q-state cluster wire was prepared. The first four bodies were
measured in the local Fourier basis.

For outcomes `(m1,m2,m3,m4)`, the endpoint state is

`X^(m4-m2) Z^(m3-m1) |psi>`

up to global phase.

Applying the inverse local correction recovers the input exactly.

For q=6:

- measurement records tested algebraically:
  `1296`;
- worst corrected fidelity:
  `1.000000000000000`;
- worst operator identity error:
  `8.414e-15`;
- independent explicit cluster-state sampled worst fidelity:
  `1.000000000000000`.

This is a measurement-based information-transport primitive: the input state
is not read and re-encoded at each intermediate body. Local phase coupling,
local measurements and two modular feed-forward corrections transport it to
the endpoint.

## 5. What has been established

1. A 2D local phase geometry increases entanglement capacity with boundary
   width.
2. Exponentially many global phase paths coexist in a local polynomial
   network.
3. The same state can require exponential one-dimensional bond dimension
   while retaining constant local 2D bond dimension.
4. Six-state measurement records can drive exact endpoint state transport.
5. Every body/edge remains local; no explicit global amplitude register is
   used.

## 6. Remaining boundary

This is still a structured cluster/tensor state. It does not prove that an
arbitrary volume-law state or arbitrary quantum circuit can be represented
with constant local resources.

The next decisive test is an entangling measurement pattern between two
logical six-state wires and adaptive non-Clifford local measurements. That is
the point where measurement-based computational universality, rather than
state transport alone, can be tested.
