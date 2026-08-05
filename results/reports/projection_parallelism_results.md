# Projection Parallelism Benchmark

## Formal result

For a rooted `b`-ary projection tree containing `N` physical elements,

`D = ceil(log_b((b - 1)N + 1)) - 1`

synchronous settling rounds are sufficient. A dependency chain requires
`N - 1` rounds.

Both tree and chain contain exactly `N - 1` couplers. The difference is that
tree edges on the same depth operate concurrently.

For `N = 8191`:

- Chain latency: 8190 rounds
- Binary tree latency: 12 rounds
- Ideal architectural latency ratio: 682.5x
- Couplers in either topology: 8190

## Numerical result

The noiseless 511-element binary projection tree reached its complete planted
state in 8 synchronous rounds with
100.0% node accuracy.

## Redundancy result

A 512-element layered network used 8 layers of width 64. Therefore only
7 sequential physical rounds were required while all 64 nodes in each layer
were evaluated concurrently.

Each child summed 1, 3, 5 or 7 independently noisy transformed projections.
The results show how physical field addition can trade extra couplers for
higher noise tolerance.

## Interpretation limit

This proves model-level spatial parallelism and logarithmic dependency depth
for the tree topology. It does not yet prove wall-clock or energy superiority
in fabricated hardware. Those depend on settling time, fan-out loading,
coupler geometry, material noise, readout and reset cost.
