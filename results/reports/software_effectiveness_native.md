# Native Software Effectiveness Study

## Scope

This study deliberately separates software algorithms from physical hardware.

The tested question is:

> Can one projection/factor algebra support useful eight-state solvers across
> several domains, and does it outperform canonical native algorithms under
> the same wall-clock budget?

All timed solvers are single-threaded C++17 compiled with `-O3 -march=native`
on the same AMD EPYC environment.

## Problems

1. 512-node planted 8-coloring;
2. 1,024-node weighted Max-8-Cut;
3. 96×96 image denoising with eight labels;
4. 4,096-node eight-state associative pattern completion;
5. exact 8×8 assignment.

Budgets were 2, 10 and 50 milliseconds, with three instances per task.

## Algorithms

- `projection+polish`: soft multi-state projection/mean-field annealing,
  followed by short exact one-node polishing;
- `native-multistart-1opt` / `native-ICM`: discrete asynchronous local search;
- `loopy-BP+polish`: native sum-product belief propagation followed by polish;
- `Hungarian-exact`: dedicated exact assignment algorithm;
- `DSATUR-reference`: dedicated coloring construction.

These are strong canonical native references, but this is not yet a
state-of-the-art competition against the best published solver in every
domain.

## 50 ms result map

| task                       | best_solver_at_50ms    |   best_normalized_score |   projection_normalized_score |   projection_gap_to_best_percent |
|:---------------------------|:-----------------------|------------------------:|------------------------------:|---------------------------------:|
| 8-coloring                 | native-multistart-1opt |                0.972005 |                      0.950521 |                        -2.21031  |
| 8-label-denoising          | native-ICM             |                0.997613 |                      0.992477 |                        -0.514829 |
| 8-state-pattern-completion | projection+polish      |                0.784668 |                      0.784668 |                         0        |
| 8x8-assignment             | native-multistart-1opt |                1        |                      0.962365 |                        -3.7635   |
| weighted-Max-8-Cut         | native-multistart-1opt |                1        |                      0.999645 |                        -0.035492 |

## Key result

The projection method currently wins clearly on eight-state associative
pattern completion:

- projection: `0.784668`;
- loopy BP: `0.780273`;
- ICM: `0.560791`.

At 10 ms it also leads:

- projection: `0.675944`;
- loopy BP: `0.623698`;
- ICM: `0.563883`.

This suggests that preserving all eight alternatives softly is useful for
distributed associative recovery, where early hard commitments trap ICM.

## Where it does not win

- 8-coloring: discrete multi-start 1-opt has fewer conflicts.
- Weighted Max-8-Cut: discrete local search reaches the strongest cut.
- Eight-label denoising: ICM is slightly more accurate.
- 8×8 assignment: Hungarian solves the problem exactly in microseconds.

The assignment loss is especially important: a general projection method
should not replace a mature exact polynomial algorithm.

## Interpretation

The method is flexible: the same compact q-state energy model executed all
five domains without changing the runtime architecture.

The method is not uniformly superior. Its current practical advantage appears
in soft, distributed inference and pattern completion rather than exact
combinatorial tasks with highly specialized algorithms.

That is a useful research result, not a failure: it narrows the target market
for later optimized implementations.

## Next software experiments

1. Arity sweep `q = 2, 3, 6, 8, 16` on pattern completion.
2. Dynamic pattern updates, measuring warm-start reconvergence latency.
3. Batch throughput and memory traffic on AVX2/AVX-512.
4. CUDA edge-parallel backend.
5. Stronger domain references:
   TabuCol/modern coloring, advanced MaxCut heuristics, graph-cut or
   alpha-expansion denoising, and modern belief-propagation variants.
6. Molecular candidate filtering with realistic valence and fragment factors.
