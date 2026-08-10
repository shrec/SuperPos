# Measurement standard

This document exists because the same class of mistake was made three times in
this repository: a comparison was set up that could not answer the question it
claimed to answer. Every one of them was caught after results had been written
down, and two of them required retracting a published verdict. The rules below
are the ones that would have caught each mistake before the run, not after.

They are binding on every benchmark added to this repository.

---

## Rule 0 — convert with a tool, never by eye

Hardware reports in hex. Twice in the FPGA campaign a hand-converted hex value
manufactured a discrepancy that did not exist: exp 59's `0x1FF7E2` and exp 61's
`0x1961925` were each mis-read by a mental conversion, the first producing a
"256-cycle divergence" and the second a "1,024-cycle divergence" between
simulation and silicon. Both cost real time — the second cost two nine-minute
simulations — chasing nothing.

A number that crosses a radix boundary is converted by a tool and the
conversion is shown, in the same way a measurement is reported with its
instrument. This is Rule 0 because it precedes every other rule: a comparison
cannot be honest if the numbers entering it were transcribed wrong.

## Rule 1 — The measurement is time-to-solution, not quality-at-fixed-work

**State the problem, state the quality that counts as solving it, then measure
what each method spends to get there.**

The three quantities recorded are always the same:

| quantity | why it is there |
|---|---|
| **solved / total** | a method that never reaches the target has not solved the problem, however fast it was |
| **time** | median over solved instances |
| **resources** | working-set bytes, stated exactly, not sampled |

Fixed-work comparisons — "give everyone 40 rounds and see who scores best" —
are a derived view, not the primary one. They are legitimate for showing the
shape of convergence, but they **cannot report failure**, because every method
returns something at every budget. The first fair C++ run in this repository
showed annealing and projection within a few percent of each other on the
anytime curves; the time-to-target run on the same instances showed projection
solving 5–10 of 12 while annealing solved 12 of 12. The curves were not wrong.
They were answering a different question, and the difference was the whole
verdict.

If a run cannot produce a "did not solve" row, it is not a solve measurement.

## Rule 2 — The target is set by all methods together, never by one

The quality threshold is best-known-value plus a stated gap. Best-known is
computed by running **every** method at a large budget and taking the best
result. No method sets the bar it is measured against, and none is excluded
from setting it.

State the gap in the output. A 2% target and a 5% target can rank methods
differently, and reporting only the flattering one is the same error as
reporting only the flattering seed.

## Rule 3 — Equal budget means equal wall-clock, not equal iteration count

The unit of work differs per method by orders of magnitude. One projection
round costs roughly `q²` per edge; one annealing sweep costs roughly `q` per
edge. Giving both "160" is a 64× handicap dressed up as fairness.

Before any comparison, **measure the base unit of each method and confirm the
starting points cost within a small factor of each other.** In the current
harness, base budgets of 10 projection rounds / 100 annealing sweeps / 10 ICM
restarts / 12 BP iterations were measured at 0.17–0.27 ms — that measurement is
what licenses the ladders, and it must be redone whenever `n`, `q` or density
changes materially.

This rule exists because it was broken twice. Once on the GPU, where projection
was given four restarts and the baselines one — a 4× handicap that produced a
published "annealing wins" verdict that had to be retracted. Once in C++, where
all four methods were given the same iteration counts and projection silently
received ten times the wall-clock.

**Check before every run: multiply out the per-unit cost of each method and
confirm the totals match.** If they cannot be made to match, the escalation
policy of Rule 4 removes the need for them to.

## Rule 4 — One escalation policy, applied identically

No method gets to be handed the right budget in advance, because in real use
nobody knows it. Every method starts at its base budget and doubles on failure,
and **the reported time includes the wasted attempts**. This is up to 2×
pessimistic against an oracle, equally, for everyone — and it removes budget
selection from the experimenter's hands, which is where most of the unfairness
in this repository came from.

## Rule 5 — Same language, same shared structures

A vectorized NumPy method against a Python-loop baseline is not a measurement of
the methods; it is a measurement of the implementations. Matched wall-clock does
not correct for it.

All methods in a comparison share one model generator, one adjacency structure,
one PRNG, one energy function and one timer. And do **not** hand-vectorize one
method while leaving the others idiomatic — that recreates the confound in the
other direction. Write each plainly and let the optimizer treat them alike.

Every CPU verdict in experiments 22, 23, 26, 30, 31 and 32 was produced under
the confound this rule forbids, and all of them are marked unconfirmed until
re-run in the compiled harness.

## Rule 6 — Memory is a result, not a footnote

A method that is 2% slower and uses a tenth of the memory wins on any workload
large enough to matter, and a method that needs 200 GB where the machine has
100 GB has not solved the problem at all. Bytes go in the same table as
milliseconds, computed from the allocations in the source so the number can be
audited rather than sampled from an allocator.

## Rule 7 — Self-check before results

Every harness ships a `--self-check` that verifies, at minimum:

- each method's reported energy equals the energy recomputed from its returned
  assignment (this caught two soundness bugs in dead-end elimination and one in
  the batch solver);
- every returned state is in range;
- the stopping policy terminates on a reachable target **and reports failure on
  an unreachable one** — a policy that always returns success is the most
  dangerous possible bug in a solve-rate measurement.

Results produced by a harness whose self-check has not run are not results.

## Rule 8 — A retraction is a normal outcome, and it is written down

`docs/RESULTS.md` keeps retractions in place rather than deleting the claims
they retract. The value of this repository is that its negative results are
trustworthy, and that only holds if the reversals stay visible.

---

## Pre-run checklist

Answer all nine in writing before starting a comparison:

0. Did every number that crossed a radix boundary get converted by a tool,
   with the conversion shown?
1. What is the problem, and what energy counts as solving it?
2. Who set the target, and did every method contribute to it?
3. What does one unit of work cost for each method, in wall-clock, measured?
4. Is the escalation policy identical for all methods, including wasted work?
5. Same language, same generator, same PRNG, same timer, none hand-tuned?
6. Are bytes in the results table?
7. Does the self-check cover energy consistency, state range, and failure
   reporting?
8. If this run reverses a published claim, where is the retraction going?
