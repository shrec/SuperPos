# Documentation standard

A strict rule, set by the project owner: **everything gets proper
documentation, at a level a mathematician can read.** This file defines what
that means and what is not allowed to happen without it.

## The four layers

Every result exists in four places, updated in the same commit:

1. **Code** — the experiment, with a `--self-check` whose passing is a
   precondition for the other three layers existing at all.
2. **`RESULTS.md`** — the chronological entry: what was run, the numbers,
   what failed on the way, what was retracted.
3. **`MATHEMATICS.md`** — the formal statement: numbered definition,
   proposition, or conjecture, in notation from the shared notation table.
4. **`FINDINGS.md`** — the index entry with its status.

A result present in fewer than four layers is unfinished work, not a result.

## Statement classes

Every mathematical claim carries exactly one status label:

- **Proposition (proved)** — an exact statement with a proof in
  `MATHEMATICS.md`. Example: the rigid rotation is the Laplacian zero mode.
- **Measured fact** — an empirical statement with the experiment number, the
  numbers, and the resolution at which it holds. Example: the (X, Y)
  collapse across five topologies at 4× grid resolution.
- **Conjecture** — a statement believed, with what would falsify it and what
  has been measured so far. Example: the dynamic-invariant refinement
  X_eff(t), Y_eff.

Promoting a statement (conjecture → measured fact → proposition) is a
recorded event; silently upgrading language ("should" becoming "is") is the
failure mode this rule exists to prevent.

## Rules

1. **No formula in prose that is absent from `MATHEMATICS.md`.** Prose may
   restate; it may not introduce.
2. **Claims bind to invariants, not to names.** "Rings fail" is not a claim;
   "escape probability falls with W·λ₂ at fixed Y" is. Topology names are
   examples, never variables.
3. **Every constant is either derived or measured, and says which.** A
   prefactor whose origin is unknown is written as unknown.
4. **Scope travels with the statement.** A measured fact carries its regime
   (sizes, resolutions, seed counts) in the same sentence, not in a footnote.
5. **Retraction is a first-class operation** — the statement stays, struck
   through or marked, with a pointer to what replaced it (consistent with
   `MEASUREMENT_STANDARD.md` rule 8).
6. **Notation is owned by the notation table** in `MATHEMATICS.md`. A symbol
   used with two meanings is a bug, filed and fixed like one.

## Why this exists

The project's results outran their formalization. Prose claims drift: they
get compressed in conversation, quoted without scope, and inflated by
repetition. The mathematician-grade layer is the fixed point that quoting
cannot distort — and the discipline of writing it is itself a check: two of
this repository's bugs (a gradient sign, a wrong reference scale) would have
been visible on paper before they were visible in output.
