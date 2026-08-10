# Cyclone IV plan — the level-2 prototype

Status: **version A is written and PROVEN EQUIVALENT in simulation.** The RTL
engine reproduces the C++ integer reference bit for bit — 0/64 state
mismatches after 1,024 sweeps and after 8,192 sweeps of shared randomness
(Icarus Verilog 12, `tb_cs_engine.v`, vectors in `vectors/`). Whatever runs
on the FPGA is now, by construction, the same computation the repository has
been measuring since experiment 48.

## Files

| file | role |
|---|---|
| `cs_rng64.v` | xorshift64* — bit-exact twin of the C++ `Rng` |
| `cs_engine.v` | version-A sequential engine: 3-bit state, 8-entry cosine table, 12-bit accumulator, midpoint acceptance ROM, exact RNG call order |
| `tb_cs_engine.v` | equivalence testbench: mid (1,024 sweeps) + final (8,192) bit-for-bit comparison |
| `vectors/` | golden vectors from `nspc_multi --vectors`: CSR (field terms folded as virtual state-0 neighbors), acceptance ROM, mid/final gol