# SDK Target Domains

Crystallized from measured repository evidence only. A domain is listed as a
target **because a recorded result supports it**, and excluded when a recorded
result contradicts it or leaves it unresolved. This file is the scope contract
for the SDK: `sdk/benchmarks/` may only *promote* a domain to "claimed" after a
sustained paired win under the three-verdict discipline
(`sdk/benchmarks/README.md`). Nothing here is a speedup or quantum claim.

## Targets (build for these)

> **Real-data status (experiments 29, 31, 32).** The picture is now
> differentiated by instance family, not by target name: uniform public
> benchmarks (Gset, DIMACS) are ties or losses; real but non-frustrated PDB
> side-chain packing is competitive; **real heterogeneous *and* frustrated
> protein-design instances are a win** (vs SA -20.11, vs ICM -8.24, vs tuned BP
> -58.95, lowest on 16/20 structures, all CIs excluding zero). The admission
> test that matters is therefore *heterogeneous per-edge tables **plus**
> genuine frustration*; targets satisfying only one of the two have measured
> parity, not advantage.

### 1. Noisy associative / distributed recovery — FLAGSHIP

The only sustained paired win recorded. Pattern completion vs strong baselines
at 15% input noise, near-equal cost:

| solver | quality | time | working memory |
|---|---:|---:|---:|
| projection, 8 rounds | 65.42% | 2.02 ms | 0.705 MB |
| loopy BP, 2 iters | 50.40% | 2.89 ms | 3.70 MB |
| multi-start ICM, 1 restart | 41.81% | 2.61 ms | 0.328 MB |

Paired quality advantage over BP: +20.0 pp @0% noise, +15.0 pp @15%, +9.4 pp
@30% (95% CIs exclude zero). Density advantage 5.25× less memory than BP with
higher quality and lower latency. Evidence:
`results/reports/quality_cost_noise_diagnostic.md`.

Use cases: content-addressable recall, denoising, sensor-fusion recovery,
error-tolerant lookup front-ends.

### 2. Soft structured decoding / constraint projection

Soft global relaxation over noisy local evidence, on constraint-shaped graphs.
Experiment 20 (linguistic-slice disambiguation): soft inference beats one-pass
deterministic greedy navigation by **+13.2 pp @30%** evidence error and
**+25.4 pp @50%** (95% CIs exclude zero). Evidence:
`results/reports/linguistic_slice_disambiguation.md`, `docs/RESULTS.md`.

Use cases: neuro-symbolic decoding heads (bridge to BitNN v2 — see
`docs/BITNN_V2_ASSESSMENT_AND_BRIDGE.md`), schema-constrained generation,
route/label disambiguation.

**Status caveat:** decisive vs greedy navigation; **statistically unresolved**
vs loopy BP and ICM at fixed budgets. Real-dataset validation (open question 9)
is the gate before this domain is *claimed*, not just *targeted*.

### 3. Memory-ceiling-bound / edge inference

Not a separate algorithm — a deployment regime where SuperPos's structural
advantage (belief-per-node ~N·q vs BP's two directed messages per edge
~2·|E|·q) wins the **feasibility** and **density** verdicts even when latency is
a wash. Sub-MB working sets qualify for embedded/edge and win under contended
multi-tenant DRAM bandwidth. The advantage grows with graph density. Evidence:
working-set measurements across experiments 18 and 20; verdict framework in
`sdk/benchmarks/README.md`.

Use cases: on-device recovery/inference, multi-tenant server concurrency,
anytime/early-response inference under a fixed RAM ceiling.

### 4. The q crossover — the sharpest domain rule we have

Measured (`sdk/benchmarks/bench_q_sweep.py`, one class, only q varied, all
costs measured): the projection solver **loses to simulated annealing at q=2
and q=3, and wins from q=4 upward with a margin that grows monotonically**
(at q=16 its reached energy is 3.7x lower than SA's). Mechanism: single-flip
local search proposes one of q-1 alternatives per move, while projection
evaluates all q simultaneously in one soft update.

> **Superseded by experiment 30.** The real-data check (experiment 29) showed
> the q>=4 half of this rule does not hold on published instances, and the
> controlled sweep that followed identified the actual discriminator:
> **heterogeneity of the pairwise tables**, with q merely its proxy in the
> synthetic family. At fixed q=8 on a real topology, moving from shared to
> per-edge tables flips the verdict from tie to decisive win (vs SA -17.8, vs
> ICM -27.4, vs bp-tuned -59.5). The admission rule is therefore:
>
> - **heterogeneous pairwise tables (each edge different) -> our family**
>   (rotamer packing with geometric clash tables, learned-weight constraint
>   graphs, per-pair compatibility scheduling);
> - **uniform-penalty models (Potts, Ising, MaxCut) -> not our family, at any
>   q.**
>
> Still not promoted to a claim: that requires *real* heterogeneous instances.

This was intended as the admission rule for new domains:

- **q >= 4 frustrated constraint problems → our territory** (rotamer packing,
  sense/label disambiguation, multi-way assignment under noise, q-state
  lattice configuration).
- **q = 2 binary/Ising problems → not our territory.** Simulated annealing and
  its descendants win; see the Edwards-Anderson result in `docs/RESULTS.md`.

Cost of larger q (measured, projection, q=2 to q=16): wall 2.03x, CPU 1.89x,
peak memory 4.66x — roughly linear in memory, sub-linear in time, while the
quality advantage grows. There is no q-independent optimal q: q is set by how
many alternatives the task has.

## Non-targets (do not claim)

| Domain | Reason (measured) |
|---|---|
| Graph coloring | DSATUR dominates; projection loses |
| Linear assignment | Hungarian is exact and faster |
| Weighted Max-8-Cut | statistically unresolved vs multi-start ICM |
| Binary (q=2) Ising / spin-glass ground states | simulated annealing wins at every lattice size tested (experiment 26); below the q crossover |
| Exact modular / EC arithmetic (secp256k1) | no soft energy landscape; different accelerator kind entirely |

These remain in the research suite (`experiments/`, `src/nspc/specialized_tasks.py`)
as representational-breadth demonstrations, **not** as SDK performance claims.

## Build order (wave 1, domain-independent foundation)

1. `sdk/ir` — versioned IR spec grounded in `FactorModel` (the contract every
   backend consumes).
2. `sdk/nspc-core` — package `src/nspc` reference solver against the IR;
   conformance fixtures every optimized backend must match.
3. `sdk/benchmarks` — three-verdict harness wired to real baselines.

Then domain 1 (associative recovery) module + a real-dataset benchmark, which
is also the gate that decides whether domain 2 is promoted from targeted to
claimed.
