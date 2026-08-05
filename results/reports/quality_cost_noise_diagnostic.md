# Quality–Cost–Noise Diagnostic, Round 1

## Status

This is a diagnostic engineering study, not a final verdict about which
domains the projection method can or cannot win.

The study separates:

1. algorithmic quality at measured work;
2. implementation cost;
3. input and algorithmic noise;
4. optimization ablations;
5. system timing jitter.

Hardware design is outside this report.

## Native test environment

- C++17;
- `-O3 -march=native -DNDEBUG`;
- one CPU thread;
- process pinned to one available CPU;
- eight states per variable;
- paired synthetic instances;
- exact wall time and invariant TSC-cycle measurements;
- estimated lower-bound memory traffic;
- six paired trials per quality point.

The benchmark contains two different problem classes:

- associative 8-state pattern completion;
- weighted Max-8-Cut.

Native comparison methods are multi-start ICM and loopy belief propagation.
They are meaningful canonical baselines, but they are not claimed to be the
best published solver for either domain.

## 1. A concrete hot-path error was found

The reference projection loop generated a Gaussian random number for every
state even when its algorithmic-noise multiplier was zero.

Removing only that unused work changed the 128-round runtime from:

- pattern completion:
  `51.327` ms to
  `25.573` ms,
  a `2.01x` speedup;
- Max-8-Cut:
  `25.335` ms to
  `19.800` ms,
  a `1.28x` speedup.

Quality did not degrade. This confirms that the previous benchmark mixed
algorithmic behavior with avoidable implementation overhead.

## 2. Invariant precomputation was not the main gain

Precomputing the temperature/noise schedule produced no stable large
improvement beyond the zero-noise branch:

- pattern:
  `25.573` ms versus
  `26.942` ms;
- Max-8-Cut:
  `19.800` ms versus
  `19.480` ms.

The schedule is too small to matter materially. The important invariant work
will instead be topology, repeated factor forms, edge blocks, degree terms and
domain-specific transition tables.

## 3. Manual q=8 unrolling regressed performance

The hand-written eight-state edge update was slower than the generic loop:

- pattern regression:
  `1.17x`;
- Max-8-Cut regression:
  `1.52x`.

The generic loop is apparently optimized better by the compiler on this CPU.
Future q=8 specialization must be verified with compiler vectorization reports
and assembly, not assumed to be faster.

## 4. The bottleneck depends on the domain

For the optimized generic 128-round kernel:

- pattern completion:
  softmax/projection = `64.8%`,
  edge accumulation = `29.5%`;
- Max-8-Cut:
  softmax/projection = `21.8%`,
  edge accumulation = `75.7%`.

Therefore one universal micro-optimization is not enough.

Pattern completion should next test cheaper simplex projections, approximate
exponentials, float/fixed-point state storage and early stopping.

Max-8-Cut should next focus on edge layout, SIMD-friendly accumulation,
topology partitioning and incremental/residual updates.

## 5. Pattern completion has a real early Pareto advantage in this test

At 15% input noise:

- projection, 8 rounds:
  quality `0.654215`,
  time `2.017` ms,
  memory `0.705` MB;
- loopy BP, 2 iterations:
  quality `0.503988`,
  time `2.889` ms,
  memory `3.703` MB;
- multi-start ICM, 1 restart:
  quality `0.418132`,
  time `2.608` ms.

Projection was both faster and more accurate than those near-cost points.

Across all six paired instances, projection beat BP and ICM. The paired
quality advantages against BP were:

- zero noise: `+0.2000`, 95% CI `[0.1730, 0.2270]`;
- 15% noise: `+0.1502`, 95% CI `[0.1354, 0.1650]`;
- 30% noise: `+0.0937`, 95% CI `[0.0840, 0.1033]`.

This is evidence of a useful early-response regime, not yet evidence of broad
state-of-the-art superiority.

At larger budgets, BP can recover more under noisy inputs. At 15% noise,
32 BP iterations reached `0.702718` in
`41.496` ms, above the current projection saturation. This
shows that the present projection schedule converges quickly but also plateaus
early.

## 6. Max-8-Cut remains unresolved

At roughly 30–35 ms, projection had a small mean quality lead over 32-restart
ICM, but every paired 95% confidence interval included zero:

| task      |   input_noise | solver_A                 | solver_B          |   A_wall_ms |   B_wall_ms |   mean_quality_difference_A_minus_B |   paired_95_ci_low |   paired_95_ci_high |   A_wins |   paired_trials |
|:----------|--------------:|:-------------------------|:------------------|------------:|------------:|------------------------------------:|-------------------:|--------------------:|---------:|----------------:|
| max-8-cut |          0    | projection-optimized:256 | ICM-multistart:32 |     33.9228 |     30.2602 |                         0.00119461  |       -0.000240215 |          0.00262943 |        5 |               6 |
| max-8-cut |          0.15 | projection-optimized:256 | ICM-multistart:32 |     34.9819 |     30.7286 |                         0.000855115 |       -0.00150854  |          0.00321877 |        4 |               6 |
| max-8-cut |          0.3  | projection-optimized:256 | ICM-multistart:32 |     34.5186 |     31.6305 |                         0.00218783  |       -0.000237926 |          0.00461358 |        4 |               6 |

The correct conclusion is `statistically unresolved`, not that either solver
wins.

At low compute budgets ICM currently leads. Projection approaches or slightly
exceeds it only after substantially more rounds. This makes Max-8-Cut a good
target for profiling and algorithmic redesign, not for a positive claim yet.

## 7. Noise and runtime jitter matter

Input noise materially changed both algorithms' quality. Algorithmic Gaussian
noise in the current projection schedule had only a small, statistically
unclear effect; generating it was much more expensive than its measured
benefit.

Repeated identical runs produced identical quality. Raw timing variation was
inflated by isolated system outliers. After robust outlier filtering, timing
CV was below one percent:

| task               |   repeats |   quality_std |   median_wall_ms |   MAD_ms |   raw_CV_percent |   robust_CV_percent |   detected_outliers |
|:-------------------|----------:|--------------:|-----------------:|---------:|-----------------:|--------------------:|--------------------:|
| max-8-cut          |        15 |   1.14919e-16 |          18.4943 | 0.123132 |          1.44715 |            0.775136 |                   1 |
| pattern-completion |        15 |   0           |          25.5956 | 0.114609 |         12.5315  |            0.646216 |                   3 |

Consequently, runtime differences below roughly 1–2% should not be treated as
meaningful in this environment without many repetitions.

## 8. Current conclusion

The previous broad win/loss map was premature.

What is now supported:

1. implementation maturity strongly changes the result;
2. a single unused RNG path cost up to about 2x;
3. manual q=8 unrolling was harmful on this CPU;
4. pattern completion shows a genuine early quality–cost advantage on the
   tested synthetic family, including against native BP;
5. Max-8-Cut is unresolved;
6. conclusions must be stated as Pareto frontiers with confidence intervals,
   not one final-quality number.

## Next software experiments

1. Replace `exp` softmax with several verified q=8 simplex transforms.
2. Compare `float`, fixed-point and double state representations.
3. Add convergence detection so 64/256 rounds do not repeat saturated work.
4. Add warm-start and dynamic-input reconvergence tests.
5. Use CSR/SOA edge blocks and compiler vectorization reports.
6. Run at least 30 paired instances for final statistical comparisons.
7. Add external task-specific native solvers and realistic datasets.
8. Measure real hardware counters and energy where available.
