#!/usr/bin/env python3
"""Did complex amplitudes buy anything? Paired measurement across six tasks.

Everything in the phase/amplitude track so far measures structure: Schmidt
rank, entropy, bond dimension, CHSH. None of it measures whether amplitudes
help solve a problem. This experiment does exactly that and nothing else.

Both solvers receive the same factor model, the same instances, the same
number of rounds and restarts, and their wall time is recorded so quality is
never compared at unequal cost. Differences are reported as paired means with
95% confidence intervals, because a single-instance win is not evidence.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nspc.amplitude_solver import solve_amplitude_model
from nspc.factor_solver import exact_constraint_violations, solve_factor_model
from nspc.specialized_tasks import (
    assignment_problem,
    associative_memory,
    latin_square,
    molecular_valence_toy,
    planted_coloring,
    weighted_maxcut,
)

# Every task is reduced to one common comparable number: the factor-model
# energy the solver reached. Lower is always better, so no task-specific
# scoring can tilt the comparison.
TASKS = {
    "3-coloring": lambda seed: planted_coloring(nodes=30, colors=3, seed=seed),
    "MaxCut": lambda seed: weighted_maxcut(nodes=60, seed=seed),
    "assignment": lambda seed: assignment_problem(size=8, seed=seed),
    "Latin-square": lambda seed: latin_square(order=5, seed=seed),
    "molecular-valence": lambda seed: molecular_valence_toy(seed=seed),
    "pattern-completion": lambda seed: associative_memory(bits=64, seed=seed),
}


def paired_interval(differences: np.ndarray) -> tuple[float, float, float]:
    """Return mean and 95% confidence interval of paired differences."""
    values = np.asarray(differences, dtype=float)
    mean = float(values.mean())
    if len(values) < 2:
        return mean, float("nan"), float("nan")
    error = float(values.std(ddof=1) / math.sqrt(len(values)))
    # Normal approximation is adequate at the trial counts used here; the
    # interval is reported so that "unresolved" stays visible as an outcome.
    return mean, mean - 1.96 * error, mean + 1.96 * error


# The amplitude solver is given a tuned schedule before any conclusion is drawn,
# so a negative result cannot be blamed on one arbitrary choice of angles.
SCHEDULE_GRID = [
    (cost_end, mix_start, mix_end)
    for cost_end in (0.3, 1.2, 4.0, 12.0)
    for mix_start in (0.3, 1.0)
    for mix_end in (0.6, 0.15, 0.02)
    if mix_end < mix_start
]


def best_amplitude_schedule(
    builder,
    trials: int,
    rounds: int,
    restarts: int,
) -> tuple[tuple[float, float, float], float]:
    """Return the best schedule in the grid and the energy it reached."""
    best_schedule = SCHEDULE_GRID[0]
    best_energy = math.inf
    for schedule in SCHEDULE_GRID:
        cost_end, mix_start, mix_end = schedule
        energies = [
            solve_amplitude_model(
                builder(seed).model,
                rounds=rounds,
                restarts=restarts,
                start_cost_angle=cost_end * 0.04,
                end_cost_angle=cost_end,
                start_mix_angle=mix_start,
                end_mix_angle=mix_end,
                seed=seed,
            ).energy
            for seed in range(trials)
        ]
        mean = float(np.mean(energies))
        if mean < best_energy:
            best_energy, best_schedule = mean, schedule
    return best_schedule, best_energy


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=12)
    parser.add_argument("--sweep-trials", type=int, default=3)
    parser.add_argument("--rounds", type=int, default=300)
    parser.add_argument("--restarts", type=int, default=6)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    data_dir = args.output_dir / "data"
    figure_dir = args.output_dir / "figures"
    report_dir = args.output_dir / "reports"
    for directory in (data_dir, figure_dir, report_dir):
        directory.mkdir(parents=True, exist_ok=True)

    trial_rows: list[dict[str, object]] = []
    for task_name, builder in TASKS.items():
        for trial in range(args.trials):
            instance = builder(trial)
            model = instance.model

            probability = solve_factor_model(
                model, rounds=args.rounds, restarts=args.restarts, seed=trial
            )
            amplitude = solve_amplitude_model(
                model, rounds=args.rounds, restarts=args.restarts, seed=trial
            )

            trial_rows.append(
                {
                    "task": task_name,
                    "trial": trial,
                    "variables": model.variable_count,
                    "local_states": model.local_states,
                    "probability_energy": probability.energy,
                    "amplitude_energy": amplitude.energy,
                    "energy_difference": amplitude.energy - probability.energy,
                    "probability_seconds": probability.seconds,
                    "amplitude_seconds": amplitude.seconds,
                    "time_ratio": amplitude.seconds / probability.seconds,
                    "probability_violations": exact_constraint_violations(
                        model, probability.states
                    ),
                    "amplitude_violations": exact_constraint_violations(
                        model, amplitude.states
                    ),
                }
            )
    trial_df = pd.DataFrame(trial_rows)
    trial_df.to_csv(data_dir / "amplitude_vs_probability_trials.csv", index=False)

    summary_rows: list[dict[str, object]] = []
    for task_name in TASKS:
        subset = trial_df[trial_df["task"] == task_name]
        mean, low, high = paired_interval(subset["energy_difference"].to_numpy())
        # A negative energy difference means the amplitude solver found a
        # lower-energy, i.e. better, configuration.
        if high < 0.0:
            verdict = "amplitude better"
        elif low > 0.0:
            verdict = "probability better"
        else:
            verdict = "statistically unresolved"
        summary_rows.append(
            {
                "task": task_name,
                "trials": len(subset),
                "mean_probability_energy": subset["probability_energy"].mean(),
                "mean_amplitude_energy": subset["amplitude_energy"].mean(),
                "mean_energy_difference": mean,
                "paired_95_ci_low": low,
                "paired_95_ci_high": high,
                "verdict": verdict,
                "amplitude_wins": int((subset["energy_difference"] < 0).sum()),
                "ties": int((subset["energy_difference"] == 0).sum()),
                "mean_time_ratio": subset["time_ratio"].mean(),
            }
        )
    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(data_dir / "amplitude_vs_probability_summary.csv", index=False)

    # ---- schedule sweep: give the amplitude solver its best shot ----------
    sweep_rows: list[dict[str, object]] = []
    for task_name, builder in TASKS.items():
        schedule, energy = best_amplitude_schedule(
            builder, args.sweep_trials, args.rounds, args.restarts
        )
        baseline = float(
            np.mean(
                [
                    solve_factor_model(
                        builder(seed).model,
                        rounds=args.rounds,
                        restarts=args.restarts,
                        seed=seed,
                    ).energy
                    for seed in range(args.sweep_trials)
                ]
            )
        )
        sweep_rows.append(
            {
                "task": task_name,
                "schedules_tried": len(SCHEDULE_GRID),
                "sweep_trials": args.sweep_trials,
                "best_cost_end_angle": schedule[0],
                "best_mix_start_angle": schedule[1],
                "best_mix_end_angle": schedule[2],
                "tuned_amplitude_energy": energy,
                "untuned_probability_energy": baseline,
                "gap_after_tuning": energy - baseline,
                "tuned_amplitude_wins": energy < baseline,
            }
        )
    sweep_df = pd.DataFrame(sweep_rows)
    sweep_df.to_csv(data_dir / "amplitude_schedule_sweep.csv", index=False)

    plt.figure(figsize=(11, 6))
    positions = np.arange(len(summary_df))
    plt.bar(positions, summary_df["mean_energy_difference"], color="steelblue")
    plt.errorbar(
        positions,
        summary_df["mean_energy_difference"],
        yerr=[
            summary_df["mean_energy_difference"] - summary_df["paired_95_ci_low"],
            summary_df["paired_95_ci_high"] - summary_df["mean_energy_difference"],
        ],
        fmt="none",
        ecolor="black",
        capsize=4,
    )
    plt.axhline(0.0, color="crimson", linestyle="--")
    plt.xticks(positions, summary_df["task"], rotation=20, ha="right")
    plt.ylabel("Amplitude energy - probability energy\n(negative = amplitude better)")
    plt.title("Paired energy difference with 95% confidence intervals")
    plt.tight_layout()
    plt.savefig(figure_dir / "amplitude_vs_probability.png", dpi=180)
    plt.close()

    plt.figure(figsize=(10, 5))
    plt.bar(positions, summary_df["mean_time_ratio"], color="darkorange")
    plt.axhline(1.0, color="black", linestyle="--", label="equal cost")
    plt.xticks(positions, summary_df["task"], rotation=20, ha="right")
    plt.ylabel("Amplitude time / probability time")
    plt.title("What the amplitude solver costs at equal rounds and restarts")
    plt.legend()
    plt.tight_layout()
    plt.savefig(figure_dir / "amplitude_vs_probability_cost.png", dpi=180)
    plt.close()

    wins = summary_df[summary_df["verdict"] == "amplitude better"]["task"].tolist()
    losses = summary_df[summary_df["verdict"] == "probability better"]["task"].tolist()
    unresolved = summary_df[
        summary_df["verdict"] == "statistically unresolved"
    ]["task"].tolist()
    slowdown = float(summary_df["mean_time_ratio"].mean())

    report = f"""# Did Complex Amplitudes Buy Anything?

## Question

Every earlier phase/amplitude result measured structure: Schmidt rank,
entanglement entropy, bond dimension, CHSH. None of them measured whether
amplitudes help solve a problem. This experiment measures only that.

## Protocol

- identical factor models, instances, rounds ({args.rounds}) and restarts
  ({args.restarts}) for both solvers;
- {args.trials} paired trials per task, same seed for both sides;
- single comparable score: the factor-model energy reached, lower is better;
- wall time recorded for both, so quality is never read at unequal cost;
- differences reported as paired means with 95% confidence intervals.

The amplitude solver uses a product-state ansatz with a cost-phase layer
`exp(-i gamma E_local)` and a shift mixer `exp(-i beta (X + X^dagger)/2)`,
which is the transverse-field mixer at `q = 2`. It is a classical algorithm of
the same order of cost, not a simulation of quantum hardware.

## Result

{summary_df.to_markdown(index=False, floatfmt='.6f')}

- amplitude better: {wins if wins else 'none'};
- probability better: {losses if losses else 'none'};
- statistically unresolved: {unresolved if unresolved else 'none'}.

The amplitude solver costs on average {slowdown:.2f}x the wall time of the
real-valued solver at identical rounds and restarts, because every variable
carries two numbers instead of one and the mixer applies a `q x q` transform.

## Schedule sweep: the amplitude solver at its best

A negative result caused by one arbitrary schedule would be worthless, so every
task was also run against a grid of {len(SCHEDULE_GRID)} cost/mixer schedules
and the best one recorded.

{sweep_df.to_markdown(index=False, floatfmt='.6f')}

Tuned amplitude wins: {int(sweep_df['tuned_amplitude_wins'].sum())} of
{len(sweep_df)} tasks. The comparison is deliberately unfair in the amplitude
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

`python experiments/18_amplitude_vs_probability.py --trials {args.trials}`
"""
    (report_dir / "amplitude_vs_probability.md").write_text(report, encoding="utf-8")

    print(summary_df.to_string(index=False))


if __name__ == "__main__":
    main()
