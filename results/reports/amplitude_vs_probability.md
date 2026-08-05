# Did Complex Amplitudes Buy Anything?

## Question

Every earlier phase/amplitude result measured structure: Schmidt rank,
entanglement entropy, bond dimension, CHSH. None of them measured whether
amplitudes help solve a problem. This experiment measures only that.

## Protocol

- identical factor models, instances, rounds (300) and restarts
  (6) for both solvers;
- 12 paired trials per task, same seed for both sides;
- single comparable score: the factor-model energy reached, lower is better;
- wall time recorded for both, so quality is never read at unequal cost;
- differences reported as paired means with 95% confidence intervals.

The amplitude solver uses a product-state ansatz with a cost-phase layer
`exp(-i gamma E_local)` and a shift mixer `exp(-i beta (X + X^dagger)/2)`,
which is the transverse-field mixer at `q = 2`. It is a classical algorithm of
the same order of cost, not a simulation of quantum hardware.

## Result

| task               |   trials |   mean_probability_energy |   mean_amplitude_energy |   mean_energy_difference |   paired_95_ci_low |   paired_95_ci_high | verdict            |   amplitude_wins |   ties |   mean_time_ratio |
|:-------------------|---------:|--------------------------:|------------------------:|-------------------------:|-------------------:|--------------------:|:-------------------|-----------------:|-------:|------------------:|
| 3-coloring         |       12 |                  0.083333 |               12.666667 |                12.583333 |          10.869571 |           14.297096 | probability better |                0 |      0 |          1.157408 |
| MaxCut             |       12 |                 48.114427 |               82.552667 |                34.438240 |          31.905809 |           36.970672 | probability better |                0 |      0 |          1.079497 |
| assignment         |       12 |                  1.278930 |                4.270177 |                 2.991246 |           1.446505 |            4.535988 | probability better |                0 |      0 |          1.258915 |
| Latin-square       |       12 |                  0.000000 |              106.666667 |               106.666667 |          92.224654 |          121.108679 | probability better |                0 |      0 |          1.175177 |
| molecular-valence  |       12 |                  6.860492 |               13.575397 |                 6.714905 |           3.057427 |           10.372383 | probability better |                2 |      0 |          1.026660 |
| pattern-completion |       12 |                -15.859375 |               52.817708 |                68.677083 |          63.012749 |           74.341418 | probability better |                0 |      0 |          1.088736 |

- amplitude better: none;
- probability better: ['3-coloring', 'MaxCut', 'assignment', 'Latin-square', 'molecular-valence', 'pattern-completion'];
- statistically unresolved: none.

The amplitude solver costs on average 1.13x the wall time of the
real-valued solver at identical rounds and restarts, because every variable
carries two numbers instead of one and the mixer applies a `q x q` transform.

## Schedule sweep: the amplitude solver at its best

A negative result caused by one arbitrary schedule would be worthless, so every
task was also run against a grid of 20 cost/mixer schedules
and the best one recorded.

| task               |   schedules_tried |   sweep_trials |   best_cost_end_angle |   best_mix_start_angle |   best_mix_end_angle |   tuned_amplitude_energy |   untuned_probability_energy |   gap_after_tuning | tuned_amplitude_wins   |
|:-------------------|------------------:|---------------:|----------------------:|-----------------------:|---------------------:|-------------------------:|-----------------------------:|-------------------:|:-----------------------|
| 3-coloring         |                20 |              3 |              4.000000 |               1.000000 |             0.600000 |                11.666667 |                     0.000000 |          11.666667 | False                  |
| MaxCut             |                20 |              3 |              4.000000 |               1.000000 |             0.600000 |                77.466594 |                    46.383121 |          31.083473 | False                  |
| assignment         |                20 |              3 |             12.000000 |               1.000000 |             0.600000 |                 2.918390 |                     1.254343 |           1.664047 | False                  |
| Latin-square       |                20 |              3 |              1.200000 |               0.300000 |             0.150000 |                83.333333 |                     0.000000 |          83.333333 | False                  |
| molecular-valence  |                20 |              3 |              1.200000 |               0.300000 |             0.150000 |                 9.891096 |                     3.401989 |           6.489107 | False                  |
| pattern-completion |                20 |              3 |             12.000000 |               1.000000 |             0.600000 |                33.604167 |                   -15.479167 |          49.083333 | False                  |

Tuned amplitude wins: 0 of
6 tasks. The comparison is deliberately unfair in the amplitude
solver's favour: it is tuned across the grid while the probability solver keeps
its default schedule.

## Interpretation

A negative mean difference whose whole confidence interval is below zero is the
only outcome that counts as an amplitude win. Any interval containing zero is
recorded as unresolved rather than as a win for either side.

There is a structural reason for the outcome. On a product-state ansatz the
cost layer is a pure phase rotation, so it does not change any `|psi|` at all;
energy information becomes probability only through the mixer, which mixes the
`q` alternatives *within one variable*. Interference therefore never acts
between different global configurations, which is where quantum optimization
gets its leverage. Representing interference across configurations requires
bond dimension above one, and experiment 12 measures that a generic state needs
the full exponential bond dimension.

The two experiments agree from opposite directions: interference across
configurations needs entanglement, entanglement needs exponential classical
resources, and at polynomial classical cost amplitudes add nothing here.

## Limitations

- one amplitude family was tested: a product-state, two-layer cost/mixer
  ansatz. A different mixer, more layers, or bond dimension above one could
  behave differently and is not ruled out by this measurement;
- the schedule grid is coarse; a finer or per-task-adaptive search could
  improve the tuned column, though it would have to close gaps far larger than
  the grid spread to change any verdict;
- the product-state ansatz keeps one amplitude vector per variable, so no
  joint entanglement is represented;
- equal rounds and restarts is not equal wall time; the recorded time ratio is
  the correction factor to apply when reading the quality column.

## Reproduction

`python experiments/18_amplitude_vs_probability.py --trials 12`
