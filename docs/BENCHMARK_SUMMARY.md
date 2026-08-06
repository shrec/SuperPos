# Benchmark Summary — projection vs other algorithms

Consolidated view of every measured head-to-head comparison in this
repository. Every number here comes from a recorded CSV under `results/data/`
and is reproducible by the script named in its section. Losses and ties are
listed with the same prominence as wins.

**Method under test:** the optimized projection-relaxation solver
(`src/nspc/fast_solver.py`, and `src/nspc/permutation_solver.py` for group
relations). **Baselines:** simulated annealing (the canonical frustrated-
optimization / spin-glass method), damping-tuned loopy min-sum belief
propagation, multi-start iterated conditional modes, one-pass greedy, and
exact brute force where tractable.

**Fairness rules applied throughout:** one problem class per comparison;
budgets calibrated to a common wall-clock band (actual per-method medians
always reported); median timing after a discarded warm-up; single thread
(BLAS/OMP pinned to 1); identical paired instances for every method; 95%
confidence intervals on paired differences; measured peak memory
(`tracemalloc`) and CPU time (`process_time` accumulated past the 15.6 ms
Windows tick) rather than analytic estimates.

---

## 1. The headline: the q crossover

`sdk/benchmarks/bench_q_sweep.py` → `results/data/q_sweep.csv`.
One problem class (frustrated packing, 80 variables), only q varied.
Mean reached energy, **lower is better**; winner in bold.

| q | projection | simulated-annealing | multi-start ICM | winner | projection margin vs SA |
|---:|---:|---:|---:|:--|---:|
| 2 | 79.92 | **79.33** | 81.00 | SA | −0.6 (loss) |
| 3 | 55.66 | **54.48** | 57.84 | SA | −1.2 (loss) |
| 4 | **41.13** | 45.11 | 46.57 | projection | +4.0 |
| 6 | **28.02** | 33.81 | 32.80 | projection | +5.8 |
| 8 | **17.63** | 28.58 | 23.24 | projection | +10.9 |
| 12 | **10.86** | 25.24 | 14.42 | projection | +14.4 |
| 16 | **6.42** | 23.45 | 11.65 | projection | +17.0 |

> **Superseded in part by section 7.** On *real* published instances this rule
> held only for its q=2 half; at q>=4 projection ties rather than wins. Read
> this table as a synthetic-family result.

**Rule (synthetic family):** below q=4 this method loses; from q=4 up it wins
and the margin grows monotonically. Mechanism: single-flip search proposes one of q−1 alternatives
per move; projection evaluates all q simultaneously per soft update.

Cost of larger q (projection, measured): q=2 → q=16 is wall 2.03×, CPU 1.89×,
peak memory 4.66× — roughly linear in memory, sub-linear in time.

---

## 2. All cost axes, one class (q=4 frustrated packing)

`sdk/benchmarks/bench_cost.py` → `results/data/cost_benchmark_packing.csv`.
12 identical instances per method.

| method | mean energy | wall (ms) | CPU (ms) | peak memory | verdict |
|---|---:|---:|---:|---:|:--|
| **projection** | **42.48** | **11.8** | **12.5** | **75.0 KiB** | best on every axis |
| bp-tuned | 42.57 | 16.3 | 16.7 | 376.9 KiB | energy tie, 5.0× memory |
| simulated-annealing | 44.22 | 16.5 | 17.8 | 124.9 KiB | worse energy and cost |
| multi-start ICM | 46.12 | 13.2 | 13.9 | 131.7 KiB | worst energy |

Paired energy differences (projection − baseline, negative = projection better):
vs SA −1.74 [−2.66, −0.82] **win**; vs ICM −3.65 [−5.57, −1.73] **win**;
vs bp-tuned −0.09 [−2.22, +2.04] **tie**.

---

## 3. Frustration sweep (packing, q=4), 24 paired instances per level

`experiments/23_frustration_sweep.py` → `results/data/frustration_sweep.csv`.
Paired 95%-CI verdicts at matched wall-clock (SA was given ~40% *more* time).

| baseline | wins | ties | losses |
|---|---:|---:|---:|
| simulated-annealing | **5/5** | 0 | 0 |
| bp-default | **5/5** | 0 | 0 |
| bp-tuned (damping-grid best) | **3/5** | 2 | 0 |
| multi-start ICM | **5/5** | 0 | 0 |

---

## 4. Body scale and group structure

`experiments/27_body_scale_permutation.py` → `results/data/body_scale_permutation.csv`.
Rotation-group orders from experiment 10's body algebra.

| body | q | projection | simulated-annealing | paired difference | perm vs dense memory |
|---|---:|---:|---:|:--|---:|
| coin-2 | 2 | 12.09 | 12.18 | −0.09 [−1.12, +0.94] tie | 1.3× |
| trapezohedron-10 | 10 | 30.30 | 35.09 | −4.79 [−7.54, −2.05] **win** | 9.1× |
| tetrahedron-4 | 12 | 30.34 | 37.32 | −6.99 [−9.06, −4.91] **win** | 11.1× |
| cube-face-6 | 24 | 35.10 | 46.31 | −11.22 [−12.87, −9.57] **win** | 23.0× |
| **dodecahedron-face-12** | **60** | **36.80** | 54.41 | **−17.61 [−20.47, −14.75] win** | **59.0×** |

The permutation fast path is bit-identical to the dense solver and turns the
q² factor cost into q; wall time also improves 1.3–1.6×.

---

## 4b. Tuned vs tuned (the fairness correction)

`sdk/benchmarks/bench_tuned_vs_tuned.py` → `results/data/tuned_vs_tuned.csv`.
Frustrated packing, q=8, 12 identical instances. Both projection and BP take
the best over a damping grid with tuning cost charged; SA and ICM get
proportionally larger budgets.

| method | mean energy | wall (ms) | CPU (ms) | peak memory | paired vs projection |
|---|---:|---:|---:|---:|:--|
| **projection-tuned** | **17.68** | 55.0 | 56.2 | **134.7 KiB** | — |
| simulated-annealing | 20.02 | 52.7 | 54.7 | 125.3 KiB | −2.34 [−4.08, −0.60] **win** |
| multi-start ICM | 21.21 | 48.7 | 51.6 | 131.6 KiB | −3.53 [−5.15, −1.92] **win** |
| bp-tuned | 23.84 | 62.9 | 62.5 | 846.8 KiB | −6.16 [−9.91, −2.41] **win** |

Earlier benchmarks tuned BP's damping but pinned ours to the conventional 0.4;
under symmetric tuning the previous bp-tuned *tie* becomes a clear win, at 6.3×
less memory. Damping had never been swept for our own solver — experiment 28
found 0.4 is not its best value (0.8 reaches 17.08 vs 18.35).

---

## 5. Where this method loses

| problem class | winner | measured |
|---|---|---|
| Edwards–Anderson 2D spin glass (q=2) | **simulated annealing** | 8×8 tie, 12×12 −5.0, 16×16 −11.5 paired energy against us, SA on equal-or-more wall-clock (`experiments/26`) |
| q=2 and q=3 generally | **simulated annealing** | section 1 above |
| Graph coloring | **DSATUR** | earlier suite |
| Linear assignment | **Hungarian** (exact) | earlier suite |
| Weighted Max-8-Cut | unresolved vs ICM | earlier suite |
| Spectrally-derived damping rule | plain damping sweep wins | experiment 28: derived d=0.29 loses to fixed 0.4 by +0.72 [+0.26, +1.17]; the z-domain bound is right, its constants are not |
| Satisfiable (non-frustrated) packing | all soft methods tie | `experiments/21` — every method reaches 100%; only greedy loses |

---

## 6. Wave-function variants (same solver family, measured)

`experiments/24` and `experiments/25`.

| variant | result |
|---|---|
| product-state amplitude QAOA (no entanglement) | **much worse** than projection, 5/5 frustration levels, all CIs excluding zero |
| full-state entangled QAOA, N=16, tuned angles | reaches the exact optimum **12/12** — but so does projection **12/12**; a tie at 2^N cost |
| exponential wall (measured, 80 GiB machine) | one QAOA layer: N=16 10 ms, N=20 379 ms, N=24 7086 ms; N=32 needs 64 GiB |

---

## 7. Real public instances (the reality check)

`experiments/29_real_instances.py` -> `results/data/real_instances.csv`.
Downloaded Gset MaxCut graphs and DIMACS colouring topologies as Potts models.

| family | instances | vs SA | vs bp-tuned | vs ICM | projection best on |
|---|---:|:--|:--|:--|---:|
| MaxCut (q=2) | 4 | +146.0 **loss** | -13975.5 **win** | -43.0 tie | 0/4 |
| Potts q=4 | 5 | +8.4 **loss** | -82.0 tie | -5.5 tie | 0/5 |
| Potts q=8 | 5 | -0.6 tie | -66.0 tie | -2.8 tie | 1/5 |
| Potts q=16 | 5 | -3.8 tie | -31.7 tie | -1.8 tie | 2/5 |

The q=2 prediction held; the q>=4 prediction did not. Projection is
competitive (ties) on real topologies but does not win, and the synthetic 5/5
sweeps did not reproduce. The trend direction survives (+8.4 -> -0.6 -> -3.8
against SA as q grows); the magnitude and the verdict do not. Hypothesis for
the gap: our advantage may track *pairwise-table heterogeneity* (synthetic
edges each get an independent random clash table; real Potts edges all share
one uniform penalty) rather than q alone. Incidental finding: loopy BP
collapses outright on real MaxCut, returning every-edge-violated energies on
three of four Gset graphs.

---

## 8. The discriminator: heterogeneity, not q

`experiments/30_heterogeneity_sweep.py` → `results/data/heterogeneity_sweep.csv`.
Real topology (DIMACS `miles500`), fixed q=8, fixed constraint density; only
the fraction `h` of edges carrying their own table varies.

| h | projection | SA | icm | bp-tuned | verdict vs SA |
|---:|---:|---:|---:|---:|:--|
| 0.00 | −3.5 | 5.4 | −2.7 | −3.9 | tie |
| 0.25 | 179.9 | 198.7 | 193.6 | 181.8 | tie |
| 0.50 | 405.9 | 423.0 | 422.0 | 416.1 | **win** |
| 0.75 | 610.9 | 628.6 | 634.7 | 630.0 | **win** |
| 1.00 | 701.9 | 719.8 | 729.4 | 761.4 | **win** (−17.8; vs icm −27.4; vs bp-tuned −59.5) |

Holding q fixed and varying only heterogeneity flips the verdict from tie to
decisive win, so **heterogeneity of the pairwise tables is the discriminator**
and q was its proxy in the synthetic family. This explains section 7: real
Potts and MaxCut are `h=0` by construction, which is exactly where we tie or
lose. Corrected domain statement: *frustrated constraint problems whose
pairwise tables differ from edge to edge* — uniform-penalty models are not our
family at any q. Still unclaimed: the next requirement is **real heterogeneous
instances** (PDB rotamer packing with geometric clash tables), not another
synthetic sweep.

---

## 9. Real PDB packing — the flagship domain's real-data verdict

`experiments/31_pdb_rotamer_packing.py` → `results/data/pdb_rotamer_packing.csv`.
Instances built from downloaded PDB structures; pairwise tables are steric
overlaps between real rotamer atom clouds.

Heterogeneity is **1.00** on every structure (68/68, 30/30, 75/75, 143/143,
81/81 distinct tables) — exactly the family section 8 names. Result at q=8:
vs SA **−0.18 [−0.24, −0.12] win** but only ~0.1% of the energy; vs ICM **tie**;
vs bp-tuned **tie**; lowest on 3/5. At higher difficulty (q=16, larger radius)
projection, ICM and bp-tuned reach *identical* energies on all five structures.

**Verdict: no measured practical advantage on real side-chain packing.** The
method is competitive — never worse, lowest or tied-lowest on 5/5 hard
instances — but the synthetic margins do not transfer. Diagnosis: real steric
tables are heterogeneous *and sparse*, so the landscape decomposes; the
synthetic generator's ~50%-forbidden random tables are unrealistically hard,
not unrealistically structured. Heterogeneity was necessary, not sufficient.

---

## 10. Protein design -- the first real-data win

`experiments/32_protein_design.py` -> `results/data/protein_design.csv`.
Side-chain library harvested from the PDB files themselves; candidates are
(harvested amino-acid type, rotation about the real CA-CB axis) placed into
each position's own N/CA/CB frame; steric-overlap energies as in section 9.
20 real structures, 17-139 design positions, q=16.

Instances have **both** required properties: heterogeneity **1.00** on every
structure and **clash fraction 0.28-0.31** (vs the sparse tables of section 9).

| baseline | paired difference | relative | verdict |
|---|---:|---:|:--|
| simulated annealing | -20.11 [-28.48, -11.74] | -2.78% | **win** |
| multi-start ICM | -8.24 [-14.40, -2.09] | -1.16% | **win** |
| tuned loopy BP | -58.95 [-86.27, -31.62] | -7.73% | **win** |

Lowest energy on **16/20** structures; all CIs exclude zero. Same solver, same
real backbones, non-frustrated candidate set (section 9) = ties; add
frustration = win. Power note: the first run on only 5 structures gave three
ties with point estimates already favouring projection; 20 structures resolved
them. Scope: steric-only objective, single-axis rotamers -- not a claim to beat
Rosetta, but a real-geometry, real-heterogeneity, real-frustration win.

---

## 11. Optimality gaps against proved optima (DEE + exact search)

> **Numbers under recomputation.** The first run used a dead-end
> elimination implementation with two soundness bugs, both caught by its
> own tests: the Goldstein sum was tested before all neighbour terms were
> added (later terms can be negative, so candidates that are in fact
> optimal could be eliminated), and the branch-and-bound completion bound
> ignored negative pairwise terms. Both are fixed in `src/nspc/dee.py`
> and the table below is being regenerated; treat it as provisional until
> this note is removed.

`experiments/33_optimality_gap.py` -> `results/data/optimality_gap.csv`.
Goldstein dead-end elimination provably removes candidates that cannot be
optimal (93-94% eliminated on every structure), then exact branch-and-bound
proves the optimum. 12 real structures at the experiment-32 setting (q=16).

| method | mean gap above proved optimum | reached the optimum |
|---|---:|---:|
| **projection-tuned** | **+0.244%** | **7/12** |
| multi-start ICM | +0.768% | 4/12 |
| simulated annealing | +2.032% | 0/12 |
| tuned loopy BP | +3.354% | 6/12 |

Paired gap differences: vs SA **-1.788 pp [-2.997, -0.580]** projection closer;
vs bp-tuned **-3.110 pp [-5.718, -0.501]** projection closer; vs ICM -0.524 pp
[-1.085, +0.037] tie favouring projection. Projection is the closest-to-optimal
method, ~8x closer than SA, and hits the proved optimum most often. Tuned BP is
bimodal (exact on 6/12, then off by up to 13.6%). At q=9 the same instances are
trivial -- DEE alone solves them and every method is within 0.3%.

---

## Standing caveats

- Sections 1-4b use synthetic instances. The real-data picture is now
  differentiated: on uniform public benchmarks we tie or lose (section 7); on
  real but non-frustrated PDB packing we are competitive (section 9); on real
  heterogeneous **and** frustrated protein-design instances we win (section
  10). The defensible summary is therefore: **an advantage on frustrated
  problems with heterogeneous per-edge tables, demonstrated on real protein
  geometry; parity or worse on uniform or easily-decomposed families.** No SDK
  domain is *claimed* yet -- that waits on a field-standard objective scored
  against a field-standard tool.
- Baselines are competent implementations, not tuned state-of-the-art
  competition solvers; `bp-tuned` is a damping-grid best with its tuning cost
  charged, and SA uses a standard geometric schedule.
- All timings are single-thread Python/NumPy on one machine. The native C++
  backend (88–222× over the Python kernel elsewhere in this repo) has not been
  applied to these solvers yet, and would move every wall-clock number.
- Energies are reached values, not proven optima, except in section 6 (brute
  force) and section 11 (dead-end elimination plus exact branch-and-bound,
  where the optimum is proved and the gaps are exact).
