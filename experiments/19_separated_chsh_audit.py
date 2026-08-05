#!/usr/bin/env python3
"""Separated-measurement CHSH audit.

Two spatially separated sensors receive independent random setting bits and
return outcomes in {-1, +1}. Strictly local carrier models never receive the
remote setting; their maximal CHSH value is computed exactly over the
deterministic extreme points of the class. Bounded classical communication
and the nonseparable joint-mode amplitude state are audited on the same
functional so the boundary between qubit algebra and a physical qubit is a
recorded number, not a narrative claim.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from nspc.separated_chsh import (
    ALGEBRAIC_BOUND,
    LOCAL_BOUND,
    TSIRELSON_BOUND,
    audit_all_models,
)

SETTING_POLICY = (
    "balanced uniform independent settings; remote setting unavailable before output"
)

CSV_COLUMNS = [
    "model_class",
    "causal_class",
    "communication_trits",
    "separated_settings",
    "setting_policy",
    "trials_per_setting",
    "seed",
    "events",
    "max_chsh",
    "local_bound",
    "tsirelson_bound",
    "algebraic_bound",
    "exceeds_local_bound",
    "ingredient",
    "scope",
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=4)
    parser.add_argument("--seed", type=int, default=19019)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    events = 4 * args.trials
    audits = audit_all_models()

    data_dir = args.output_dir / "data"
    report_dir = args.output_dir / "reports"
    figure_dir = args.output_dir / "figures"
    for directory in (data_dir, report_dir, figure_dir):
        directory.mkdir(parents=True, exist_ok=True)

    csv_path = data_dir / "separated_chsh_audit.csv"
    rows = []
    for audit in audits:
        rows.append(
            [
                audit.model_class,
                audit.causal_class,
                audit.communication_trits,
                audit.separated_settings,
                SETTING_POLICY,
                args.trials,
                args.seed,
                events,
                audit.max_chsh,
                LOCAL_BOUND,
                TSIRELSON_BOUND,
                ALGEBRAIC_BOUND,
                audit.max_chsh > LOCAL_BOUND + 1e-9,
                audit.ingredient,
                audit.scope,
            ]
        )
    with csv_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(",".join(CSV_COLUMNS) + "\n")
        for row in rows:
            handle.write(",".join(str(value) for value in row) + "\n")
    print(f"wrote {csv_path}")

    report_path = report_dir / "separated_chsh_audit_report.md"
    lines = [
        "# Separated CHSH Audit",
        "",
        f"Trials per setting: `{args.trials}`. Seed: `{args.seed}`. "
        f"Event rows represented: `{events}`.",
        "",
        "Two spatially separated sensors receive independent setting bits `x` "
        "and `y` and return outcomes in {-1,+1}. Strictly local carrier rows "
        "never receive the remote setting. The CSV records the maximal CHSH "
        "value for each modeled carrier class, not a loophole-free hardware "
        "claim.",
        "",
        "## Results table",
        "",
        "| model | causal class | trits | separated settings | max CHSH | "
        "exceeds 2 | ingredient |",
        "| --- | --- | ---: | --- | ---: | --- | --- |",
    ]
    for audit in audits:
        exceeds = "yes" if audit.max_chsh > LOCAL_BOUND + 1e-9 else "no"
        lines.append(
            f"| `{audit.model_class}` | {audit.causal_class} | "
            f"{audit.communication_trits} | {audit.separated_settings} | "
            f"{audit.max_chsh:.12g} | {exceeds} | {audit.ingredient} |"
        )
    lines += [
        "",
        "## Boundary conclusion",
        "",
        "Shared phase, shared randomness, zero-trit communication, and "
        "mode-correlated classical fields all remain at $S \\le 2$ because "
        "they are local hidden-variable carriers under separation.",
        "",
        "The joint-mode amplitude state reproduces $2\\sqrt{2}$, consistent "
        "with experiment 11 and with ordinary two-qubit algebra.",
        "",
        "One or two trits of post-setting classical communication can reach "
        "the algebraic value 4, but that opens a causal setting channel and "
        "therefore removes the separated-measurement premise.",
        "",
        "Roadmap requirement: exceeding 2 under separated random settings "
        "requires a nonclassical carrier state shared across the separated "
        "bodies. More classical projection ports or classical phase "
        "correlation are insufficient.",
    ]
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {report_path}")

    figure_path = figure_dir / "separated_chsh_audit.png"
    names = [audit.model_class for audit in audits]
    values = [audit.max_chsh for audit in audits]
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.bar(range(len(names)), values, color="#4878a8")
    ax.axhline(LOCAL_BOUND, color="#a83232", linestyle="--", label="local bound 2")
    ax.axhline(
        TSIRELSON_BOUND, color="#32a852", linestyle="--", label="Tsirelson 2*sqrt(2)"
    )
    ax.axhline(ALGEBRAIC_BOUND, color="#555555", linestyle=":", label="algebraic 4")
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("max CHSH")
    ax.set_title("Separated-measurement CHSH audit by carrier class")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(figure_path, dpi=150)
    plt.close(fig)
    print(f"wrote {figure_path}")


if __name__ == "__main__":
    main()
