<!-- external-assessment: BitNN v2 (GeoAI); source: SuperPos manager session 2026-08-05; portable copy for the GeoAI repository -->
# BitNN v2 — External Assessment and SuperPos Bridge Map

**Date:** 2026-08-05.
**Assessor:** SuperPos repository manager session (Claude Fable 5), after a
full read of GeoAI `README.md` / `ARCHITECTURE.md` and a first bridge
experiment executed in the SuperPos repository
(`github.com/shrec/SuperPos`, experiment 20).
**Intended use:** drop this file into the GeoAI repository (suggested
location: `docs/EXTERNAL_ASSESSMENT_SUPERPOS_2026-08-05.md`) as a dated
external snapshot. Numbers below are evidence from the SuperPos repo, not
live BitNN metrics, so this document does not go stale with BitNN state.

---

## 1. Architecture assessment

### Strengths

1. **Two-layer split with the direct-injection thesis.** Keeping known
   grammar/morphology/facts as a stable, exactly-stored KV substrate
   (Layer 1) and spending learning only on genuinely unknown usage,
   association and routing (Layer 2) is the neuro-symbolic thesis executed
   seriously. It is radically more sample-efficient than relearning known
   structure statistically, and it makes knowledge *editable* — a property
   float LLMs do not have.
2. **Verifier as architecture, not policy.** The decoder backing gate with
   hard `unsupported_hallucination = 0` / `verified_claim_precision = 1`
   gates is ahead of mainstream LLM practice, where hallucination control
   is a soft policy layer.
3. **Governance quality.** Capability registry with explicit statuses
   (active_default / behind_flag / candidate / measurement_only), generated
   `STATE.md`, "no inline metrics" doctrine, bit-exact Python→C promotion.
   This is rare discipline and it makes every claim auditable.
4. **Bit-native doctrine, consistently applied.** XOR/AND/popcount/majority
   with no float multiply-add, correctly distinguished from Microsoft
   BitNet (no GEMM/softmax/gradient). The declared lineage —
   SDM / Willshaw / Hopfield / HDC over parse-built, non-random Hamming
   geometry — is accurate and important: it means BitNN and SuperPos are
   two halves of the same mathematical family (substrate/learning vs
   dynamics/codes).
5. **The Georgian structural bet.** For a morphology-rich language,
   parse-and-place injection is strongest exactly where BPE-statistical
   transformers are weakest. Rich morphology is an asset here, not an
   obstacle.

### Risks (grounded in BitNN's own status table)

1. **The open half is Layer 2 cognition.** Signal Atlas is
   candidate/unwired, Representation rebase 0/6 consumers ready,
   Generalization/abstain 2/5 features joined. The knowledge half is
   built; the cognition half is still in measurement mode. The bridge
   experiment below quantifies the cost of leaving routing greedy:
   up to −25 percentage points at high ambiguity.
2. **Brittleness on corrupted input.** Exact KV lookup fails on typos, OCR
   noise, dialect and code-switching. An error-correcting key-recovery
   front-end (bridge 3) addresses this.
3. **External baseline gap.** Internal governance is rigorous, but no
   cross-system benchmark exists yet. At some point BitNN must face a
   small fine-tuned multilingual transformer on Georgian tasks; that
   comparison will be the moment of truth for the structural bet.
4. **Operational concentration.** A 36.9B-token corpus pipeline and a
   production system on effectively one machine and one owner: bus factor
   and reproducibility deserve explicit treatment.

---

## 2. Bridge map: where SuperPos can serve BitNN

Ranked by directness of evidence. SuperPos = projection/relaxation solver
family with embodied error-correcting codes
(`github.com/shrec/SuperPos`, `src/nspc`, `sdk/`).

| # | Bridge | BitNN target | Evidence |
|---|--------|--------------|----------|
| 1 | **Soft inference layer for ambiguity/route resolution** — ambiguous roots as q-state variables, valency/agreement constraints as pairwise factors, relaxation finds the globally consistent assignment | Generalization (measurement_only) / L2 routing | Experiment 20 below: soft inference beats greedy navigation by +13.2 pp / +25.4 pp |
| 2 | **Signal Atlas keys as embodied codewords** — GeoMask keys built from structured codes (cube `(26,8,8)`, simplex `[13,3,9]_3`) get *guaranteed* minimum distance and correction radius instead of statistical separation | Signal Atlas (candidate, unwired) | SuperPos coding results: guaranteed 3-flip / 4-symbol correction |
| 3 | **Error-correcting key recovery front-end** — recover the nearest valid key from corrupted input before exact KV lookup | Lexicon/KV robustness | Measured 100% steady-state recovery at 45% independent port error (cube feature model, 128-body recurrent network) |
| 4 | **Oscillation know-how for majority-vote loops** — fully synchronous hard majority oscillates (measured 0% success on cyclic graphs); damped/partially-asynchronous schedules restore reliability | Any future recurrent multi-hop routing | SuperPos experiment 03 (recurrent coloring) |
| 5 | **Abstain features from relaxation physics** — energy margin, settling time, violation counts as cheap confidence signals | Abstain controller (2/5 features joined) | Standard byproducts of the solver; no extra cost |
| 6 | **Hebbian integer residuals as factor weights** — BitNN learns static integer counters; the relaxation engine runs dynamics over them; no float appears anywhere | Whole-system integration | Shared no-float doctrine; SuperPos SDK IR (`sdk/ir`) accepts a typed-edge front-end |

---

## 3. Bridge experiment evidence (SuperPos experiment 20)

Synthetic planted slices *shaped like* typed-graph sense disambiguation
(96 nodes, q=4, sparse cyclic graph, agreement factors with 2 decoy
compatible pairs per edge, noisy unary evidence; 12 paired instances per
noise level). Not GeoAI data — the harness accepts a real BitNN slice
unchanged.

| method | accuracy @30% evidence error | @50% | median time | working set |
|---|---:|---:|---:|---:|
| projection relaxation | 96.5% | 96.4% | 402 ms | 6.0 KiB |
| loopy min-sum BP | 97.0% | 95.9% | 12.9 ms | 18.4 KiB |
| multi-start ICM | 97.5% | 96.4% | 45.5 ms | 0.8 KiB |
| greedy navigation (strongest local signal, one pass) | 83.3% | 71.1% | 0.43 ms | 0.8 KiB |

**Decisive:** any soft global inference beats one-pass deterministic
navigation — projection vs greedy is **+13.2 pp** at 30% error and
**+25.4 pp** at 50% (95% CIs exclude zero). Wiring *a* relaxation layer
over strongest-local-signal routing is unambiguously justified on this
family.

**Unresolved (reported honestly):** between soft methods the differences
are statistically unresolved (CIs cross zero), and at these structural
budgets BP and ICM reached equal quality in less wall time. The
pattern-completion advantage measured elsewhere in SuperPos did **not**
transfer automatically to this sparse decoy-agreement family. Which solver
wins on a *real* BitNN slice is an open, directly testable question.

**Reproduce** (SuperPos repo):

```bash
PYTHONPATH=src python experiments/20_linguistic_slice_disambiguation.py --trials 12
python -m pytest tests/test_linguistic_slice.py -q
```

**Drop-in contract for a real BitNN slice:** provide (a) node list with
per-node candidate senses (the current harness is uniform-q; pad variable
sense counts to max q with a large energy on invalid states), (b) edge
list with q×q integer agreement-energy tables (Hebbian residual counters
negated into energies work directly), (c) unary evidence energies. The
four methods and the three-verdict reporting then run unchanged.

---

## 4. Integration recommendations (under BitNN's own governance)

1. Any SuperPos-derived component enters as **candidate behind a flag**;
   the deterministic verifier's answer authority is untouched.
2. Follow the existing promotion path: Python prototype → measured
   evidence → C port with bit-exact parity.
3. Benchmark with the three-verdict discipline (feasibility > density >
   latency; contended throughput; surplus conversion) defined in SuperPos
   `sdk/benchmarks/README.md` — never a single quality number.
4. First concrete target: route/sense disambiguation on one real typed
   graph slice, four methods, equal budgets. Success criterion for
   promotion: a soft method beats current deterministic navigation on
   accuracy at acceptable latency, and the winning method is selected by
   the paired result, not by preference.

---

*References: SuperPos repository (`github.com/shrec/SuperPos`) —
`docs/RESULTS.md` (Linguistic-slice disambiguation section),
`results/reports/linguistic_slice_disambiguation.md`,
`sdk/README.md`, `sdk/DEVELOPMENT_RULES.md`, `sdk/ir/README.md`.*
