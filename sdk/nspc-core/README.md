# nspc-core

Portable core: IR loader/validator, projection/factor algebra, reference
solver (correct-first, not fast-first), Python bindings.

- consumes: `sdk/ir` spec;
- productizes: `src/nspc` research primitives;
- packaging target: pip-installable wheel (`pip install nspc`);
- every optimized backend must match reference solver outputs on the
  conformance fixtures.
