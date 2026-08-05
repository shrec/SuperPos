# SDK Target Domains

Crystallized from measured repository evidence only. A domain is listed as a
target **because a recorded result supports it**, and excluded when a recorded
result contradicts it or leaves it unresolved. This file is the scope contract
for the SDK: `sdk/benchmarks/` may only *promote* a domain to "claimed" after a
sustained paired win under the three-verdict discipline
(`sdk/benchmarks/README.md`). Nothing here is a speedup or quantum claim.

## Targets (build for these)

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

## Non-targets (do not claim)

| Domain | Reason (measured) |
|---|---|
| Graph coloring | DSATUR dominates; projection loses |
| Linear assignment | Hungarian is exact and faster |
| Weighted Max-8-Cut | statistically unresolved vs multi-start ICM |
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
