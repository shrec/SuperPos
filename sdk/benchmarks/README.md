# benchmarks

Paired equal-cost benchmarks against strong baselines (loopy BP, multi-start
ICM, DSATUR, Hungarian, SAT/CP where applicable).

Method contract (from the quality-cost-noise diagnostic):

- equal wall-clock / cycles / memory budgets, paired instances, 95% CIs;
- quality-time, quality-cycles, quality-memory and noise-sweep curves,
  Pareto frontiers — never a single final-quality number;
- statistically unresolved results are reported as unresolved.

## Victory criteria

Time alone is not the win condition. Every comparison issues three verdicts:

- **latency verdict** — quality at equal wall-clock;
- **density verdict** — cost-normalized throughput: instances solved to a
  target quality per (GB x second), per joule, and per currency unit at
  cloud prices; plus per-node concurrency (how many solver instances fit in
  a fixed RAM budget);
- **feasibility verdict** — the largest instance solvable under fixed memory
  ceilings (node RAM tiers, GPU VRAM tiers, embedded tiers), reported as an
  N_max(memory) curve. When the baseline exceeds a ceiling, its recorded
  result is its actual failure mode — swap/spill collapse or a
  distributed-rewrite requirement — never an extrapolated in-memory time.
  Crossing a ceiling is a discontinuity: a task moves from unreachable to
  reachable, which no percentage comparison can express.

Rule: a method within ~2% on quality/latency that uses k-times less memory
or energy WINS the density verdict — on the same hardware it runs k-times
more computation. Both verdicts are reported with equal prominence.

Working-set residency (L2/L3 fit) is recorded: memory savings and speed are
usually correlated through cache, and a sub-megabyte working set is itself a
market qualifier (embedded/edge deployment).

Two compounding effects are measured explicitly, not assumed:

- **contended throughput** — aggregate performance with k co-located
  instances per node, not only isolated single-instance runs. Shared DRAM
  bandwidth punishes memory-heavy methods under real multi-tenant load; an
  isolated "2% slower" can invert into "faster in aggregate".
- **surplus conversion** — saved capacity spent back on quality: multi-start
  restarts / ensembles on the freed memory. Report quality when the lean
  method uses the SAME total RAM as the baseline via restarts.

Reference example (recorded): pattern completion at 15% noise — projection
0.705 MB vs loopy BP 3.70 MB at higher quality and lower latency: a 5.25x
density advantage compounded with a latency win.

First milestone: real-dataset associative recovery (open question 9) — does
the measured early-response Pareto advantage survive outside synthetic
families?
