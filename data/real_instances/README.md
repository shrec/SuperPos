# Vendored real benchmark instances

Small published benchmark instances, vendored so `experiments/29_real_instances.py`
is reproducible without network access. 144 KiB total.

| file | source | format |
|---|---|---|
| `G11.txt` | Gset MaxCut family, Y. Ye (Stanford): `https://web.stanford.edu/~yyye/yyye/Gset/` | first line `n m`, then `i j w` (1-based) |
| `*.col` | DIMACS graph-colouring instances, M. Trick (CMU): `https://mat.tepper.cmu.edu/COLOR/instances/` | `p edge n m` then `e i j` (1-based) |

The larger Gset graphs used in the recorded run (`G1`, `G14`, `G22`) are not
vendored to keep the repository small; re-download them from the URL above and
pass `--data-dir` to reproduce the full table. The recorded results are in
`results/data/real_instances.csv` and `results/reports/real_instances.md`.

These instances are third-party benchmark data, redistributed here only for
reproducibility of the recorded measurements; the sources above are canonical.

## PDB structures (experiment 31)

| file | source |
|---|---|
| `1CRN.pdb`, `1PGB.pdb` | RCSB PDB: `https://files.rcsb.org/download/<ID>.pdb` |

Two small structures are vendored so `experiments/31_pdb_rotamer_packing.py`
runs without network access. The recorded run also used `1L2Y`, `1UBQ` and
`2GB1`; download them from the same URL to reproduce the full table.
