# Distributed Tensorial Phase State

## Construction

`psi(s_1..s_N) = q^(-N/2) exp(2 pi i / q * sum_i s_i s_(i+1))`

Every one of the `q^N` amplitudes is nonzero, and the coupling on each bond is
the same controlled phase whose `q = 2` case is `CZ`.

## 1. Constant bond dimension

|   local_states |   bodies |   explicit_amplitudes |   nonzero_amplitudes | bond_dimensions   | constant_bond_dimension   |   entropy_per_cut_bits |   log2_q |
|---------------:|---------:|----------------------:|---------------------:|:------------------|:--------------------------|-----------------------:|---------:|
|              2 |        4 |                    16 |                   16 | 2|2|2             | True                      |               1.000000 | 1.000000 |
|              2 |        6 |                    64 |                   64 | 2|2|2|2|2         | True                      |               1.000000 | 1.000000 |
|              2 |        8 |                   256 |                  256 | 2|2|2|2|2|2|2     | True                      |               1.000000 | 1.000000 |
|              3 |        4 |                    81 |                   81 | 3|3|3             | True                      |               1.584963 | 1.584963 |
|              3 |        5 |                   243 |                  243 | 3|3|3|3           | True                      |               1.584963 | 1.584963 |
|              6 |        3 |                   216 |                  216 | 6|6               | True                      |               2.584963 | 2.584963 |
|              6 |        4 |                  1296 |                 1296 | 6|6|6             | True                      |               2.584963 | 2.584963 |

The bond dimension is constant across every internal cut in every tested case
(true for all rows: True) and the entropy per cut equals `log2(q)`
exactly. The state needs only `q + (N-1)q^2` local coefficients no matter how
many bodies it has.

## 2. The boundary this does not cross

|   local_states |   bodies |   explicit_amplitudes |   structured_bond_dimension |   generic_bond_dimension |   maximum_possible_bond_dimension |
|---------------:|---------:|----------------------:|----------------------------:|-------------------------:|----------------------------------:|
|              2 |        4 |                    16 |                           2 |                        4 |                                 4 |
|              2 |        6 |                    64 |                           2 |                        8 |                                 8 |
|              2 |        8 |                   256 |                           2 |                       16 |                                16 |
|              2 |       10 |                  1024 |                           2 |                       32 |                                32 |
|              2 |       12 |                  4096 |                           2 |                       64 |                                64 |
|              3 |        4 |                    81 |                           3 |                        9 |                                 9 |
|              3 |        6 |                   729 |                           3 |                       27 |                                27 |
|              3 |        8 |                  6561 |                           3 |                       81 |                                81 |
|              6 |        3 |                   216 |                           6 |                        6 |                                 6 |
|              6 |        4 |                  1296 |                           6 |                       36 |                                36 |
|              6 |        5 |                  7776 |                           6 |                       36 |                                36 |

A generic random state of the same size reaches the largest bond dimension its
size allows in every tested case (True). At `q = 6`, `N = 5` the
structured chain needs 150 local
coefficients while a generic state of the same size needs
7776.

This is the decisive measurement. The construction is cheap only for states
whose correlation structure is already local and known. It is exactly as
expensive as explicit storage for everything else, and adding bodies does not
change that.

## 3. Entanglement localization

|   local_states |   bodies |   interior_bodies_measured |   endpoint_schmidt_rank |   endpoint_entropy_bits |   maximum_entropy_bits |
|---------------:|---------:|---------------------------:|------------------------:|------------------------:|-----------------------:|
|       2.000000 | 4.000000 |                   2.000000 |                2.000000 |                1.000000 |               1.000000 |
|       3.000000 | 4.000000 |                   2.000000 |                3.000000 |                1.584963 |               1.584963 |
|       6.000000 | 3.000000 |                   1.000000 |                6.000000 |                2.584963 |               2.584963 |
|       6.000000 | 4.000000 |                   2.000000 |                6.000000 |                2.584963 |               2.584963 |

Measuring the interior bodies in the Fourier basis leaves the two endpoints
with Schmidt rank 6 and
2.584963 bits, the maximum
`log2(q) = 2.584963` for six-state bodies.
Entanglement is transportable through the chain by local operations.

## 4. What this establishes

Established:

1. exponentially many nonzero global phase paths from linear local resources;
2. exactly `log2(q)` bits of entanglement across every internal cut;
3. endpoint entanglement localization by local Fourier measurements.

Not established:

1. compression of a generic state, measured here to require the full
   exponential bond dimension;
2. any speedup, since every number above was produced on an ordinary CPU;
3. that a transistor implementation would be a quantum computer rather than a
   classical simulator of this algebra.

## Reproduction

`python experiments/12_distributed_tensor_phase.py`
