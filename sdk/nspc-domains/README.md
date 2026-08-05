# nspc-domains

Domain compilers and user-facing APIs. Each domain lowers to the shared IR:

- graph coloring, weighted MaxCut, linear assignment, Latin squares,
  molecular valence / candidate-bond selection, associative pattern
  completion (lead niche: noisy distributed recovery, sub-millisecond /
  sub-megabyte regime);
- custom factor builder for user-defined problems.

API rule: a domain call never exposes solver internals; schedule/backend
selection is a tuning surface, not a requirement.
