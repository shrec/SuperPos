# Multi-domain Specialized Solver Suite

## Design principle

The method is reusable; the machine does not have to be universal. Every task
uses its own compact variables, local constraints and annealing schedule while
sharing the same synchronous projection/factor algebra.

The implemented task-specific solvers are:

1. planted 3-coloring;
2. weighted MaxCut;
3. linear assignment;
4. clue-constrained Latin square;
5. molecular valence / bond selection;
6. associative pattern completion.

## Results

| task               |   success_rate |   mean_quality |   mean_baseline_quality |   mean_normalized_improvement |   median_seconds |   median_best_round |   variables |   local_states |   factors |
|:-------------------|---------------:|---------------:|------------------------:|------------------------------:|-----------------:|--------------------:|------------:|---------------:|----------:|
| 3-coloring         |              1 |        0       |                6        |                     1         |         0.59042  |                96   |          36 |              3 |       104 |
| Latin-square       |              1 |        0       |               17.5      |                     1         |         0.624837 |                30   |          25 |              5 |       100 |
| MaxCut             |              1 |      199.087   |              196.623    |                     0.0121966 |         0.581161 |                72.5 |          72 |              2 |       265 |
| assignment         |              1 |        1.47243 |                1.47243  |                     0         |         0.242261 |                38   |           8 |              8 |        28 |
| molecular-valence  |              1 |        0       |                8.7498   |                     1         |         1.86674  |                45   |          21 |              2 |         9 |
| pattern-completion |              1 |        1       |                0.773438 |                     0.303704  |         0.602823 |                 8.5 |          64 |              2 |       295 |

## Interpretation

The experiment demonstrates breadth of representation, not dominance over the
best specialized algorithm in every domain.

- Assignment is checked against SciPy's exact Hungarian implementation.
- MaxCut is compared with a multi-start greedy local search.
- Coloring is compared with a one-pass greedy construction.
- Molecular valence is compared with random candidate bond graphs.
- Pattern completion is compared with leaving unknown bits at a fixed default.

The current Python runtime deliberately prioritizes clarity. Its high-order
factor marginalization uses Python loops and NumPy scatter operations. The hot
pairwise kernel is therefore a strong candidate for native C/C++, SIMD,
OpenMP and CUDA implementations.
