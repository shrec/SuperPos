# Does creating entanglement help? Full-state QAOA at small N

12 small frustrated Ising instances, N=16, q=2, mean degree ~3.0, clash prob 0.5. Entangled QAOA: full 2^N state vector, 120 random angle sets/instance, best of 256 samples. Gap to the exact brute-force optimum (0 = optimal, lower better).

| method | mean gap to optimum | exact-optimum rate |
| --- | ---: | ---: |
| `projection` | 0.000 | 12/12 |
| `product-qaoa` | 2.131 | 0/12 |
| `entangled-qaoa-p1` | 0.014 | 11/12 |
| `entangled-qaoa-p2` | 0.000 | 12/12 |
| `entangled-qaoa-p3` | 0.016 | 9/12 |

## Paired gap differences vs projection (method minus projection; negative = better than projection)

- `product-qaoa`: +2.131 [+1.695, +2.568] — worse than projection
- `entangled-qaoa-p1`: +0.014 [-0.014, +0.042] — tie
- `entangled-qaoa-p2`: +0.000 [+0.000, +0.000] — tie
- `entangled-qaoa-p3`: +0.016 [-0.012, +0.043] — tie

## The exponential wall, measured (why this stays small)

Full-state memory is 2^N x 16 bytes. On this 80 GiB machine, measured state-vector memory and one QAOA-layer wall time as N grows:

| N | state-vector memory | one-layer time |
| ---: | ---: | ---: |
| 8 | 0.0 MiB | 0.3 ms |
| 10 | 0.0 MiB | 0.4 ms |
| 12 | 0.1 MiB | 0.9 ms |
| 14 | 0.2 MiB | 2.1 ms |
| 16 | 1.0 MiB | 10.4 ms |
| 18 | 4.0 MiB | 87.0 ms |
| 20 | 16.0 MiB | 379.4 ms |
| 22 | 64.0 MiB | 1687.1 ms |
| 24 | 256.0 MiB | 7086.6 ms |

Extrapolated: N=32 needs 64 GiB (the state vector alone fills this 80 GiB machine); N=50 needs ~16 PiB; N=80 (the packing size) needs 2^80 x 16 = ~1.9e7 YiB — more memory than there are atoms to build it from. Each +1 in N doubles it. That is the wall: genuine entanglement is created here, but only because N is tiny.

## Honest reading

This is genuine entanglement: the cost unitary's pairwise terms entangle the qubits, and the full 2^N amplitude tensor is stored exactly, so the only reason it does not scale is the exponential memory — the point of the experiment. If entangled QAOA (with tuned angles, best-of-samples) reaches the optimum where product-state QAOA and projection do not, entanglement is doing real work and the barrier is purely the classical exponential cost at scale. If it does not, entanglement does not even help this problem class. Either way the scaling verdict is unchanged: at N=80 the 2^N tensor is impossible classically (the experiment 10-13 wall), so this advantage, if any, lives only on quantum hardware — where a quantum *optimization* advantage remains unproven.
