# nspc-core

Portable core of the NSPC SDK: IR loader/validator, reference solver, and the
conformance harness every optimized backend must pass. This is the correctness
anchor — speed lives in `nspc-cpu` / `nspc-cuda`; correctness is defined here.

- consumes: the IR contract (`sdk/ir/ir-spec.md`, v0.1);
- productizes: the `src/nspc` research runtime as the reference solver;
- packaging target: `pip install nspc-core` (depends on the research package).

## What it provides

- `IRDocument` — load/validate/serialize a v0.1 IR document; lower to the
  kernel `FactorModel`.
- `reference_solve(document)` — the behavior every backend matches.
- `verify_backend(fn)` — run a backend against the conformance fixtures; it
  passes when its energy is consistent, no worse than the reference, and
  deterministic for a fixed document+seed.

## Run the tests

```bash
# from repo root; both the research package and nspc-core must be importable
PYTHONPATH="src;sdk/nspc-core" python -m pytest sdk/nspc-core/tests -q   # Windows
PYTHONPATH="src:sdk/nspc-core" python -m pytest sdk/nspc-core/tests -q   # POSIX
```

## Backend author contract

An optimized backend is any `fn(IRDocument) -> (states, energy)`. Before it may
claim a domain in `sdk/benchmarks/`, it must pass `verify_backend(fn)` with zero
failures. Correctness first, then the three-verdict performance comparison.
