#!/usr/bin/env python3
"""Does creating entanglement help? Full-state entangled QAOA at small N.

Experiment 24 showed the classically-cheap *product-state* wave-function solver
(no entanglement) loses to real-valued relaxation. The natural next question:
what if we create genuine entanglement? Classically that means the full joint
amplitude tensor — 2^N complex amplitudes — which is only tractable at small N.
This experiment does exactly that at N<=14, q=2, so the entanglement question
is answered by measurement, not asserted.

Methods on the same small frustrated Ising/QUBO instances:

- optimum: exact global minimum by brute force over all 2^N states;
- projection: the real-valued relaxation solver;
- product-QAOA: the O(N q) product-state amplitude solver (no entanglement);
- entangled-QAOA(p): true full-state-vector QAOA with p layers. The cost
  unitary exp(-i gamma H_C) applies an energy-dependent phase to every basis
  state (its pairwise terms genuinely entangle the qubits); the mixer
  exp(-i beta sum X_i) rotates each qubit. Angles are optimized by random
  search per instance, so entangled QAOA is given a fair shot; the reported
  answer is the best of K samples drawn from |psi|^2.

Quality is the energy gap to the exact optimum (0 = optimal, lower is better).
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import statistics
from pathlib import Path

import numpy as np

from nspc.baselines import paired_interval
from nspc.factor_solver import Factor, FactorModel, total_energy
from nspc.fast_amplitude_solver import solve_amplitude_model_fast
from nspc.fast_solver import solve_factor_model_fast


def small_frustrated(n: int, avg_degree: float, clash_prob: float, seed: int):
    rng = np.random.default_rng(seed)
    contacts: set[tuple[int, int]] = set()
    for i in range(n - 1):
        contacts.add((i, i + 1))  # a connected backbone
    target = int(avg_degree * n / 2)
    while len(contacts) < target:
        i, j = int(rng.integers(0, n)), int(rng.integers(0, n))
        if i != j:
            contacts.add((min(i, j), max(i, j)))
    factors = []
    for i, j in sorted(contacts):
        clash = (rng.random((2, 2)) < clash_prob).astype(np.float64)
        factors.append(Factor(variables=(i, j), energy=clash))
    unary = rng.standard_normal((n, 2)) * 0.1
    return FactorModel(n, 2, unary, factors, name="small-frustrated"), sorted(contacts)


def _energy_table(model: FactorModel) -> np.ndarray:
    """Vectorized energy of all 2^N states (index bit order matches the state
    vector's reshape([2]*N): variable 0 is the most significant bit)."""
    n = model.variable_count
    idx = np.arange(2 ** n, dtype=np.int64)
    bits = ((idx[:, None] >> (n - 1 - np.arange(n))) & 1).astype(np.int64)  # (2^N, N)
    table = model.unary_energy[np.arange(n), bits].sum(axis=1)
    pl, pr, pe = model.pairwise_left, model.pairwise_right, model.pairwise_energy
    for k in range(len(pl)):
        table += pe[k, bits[:, int(pl[k])], bits[:, int(pr[k])]]
    return table


def brute_force_optimum(model: FactorModel) -> float:
    return float(_energy_table(model).min())


def scale_probe(max_n: int, ram_bytes: int) -> list[tuple[int, float, float]]:
    """Measure state-vector memory and one QAOA-layer wall time as N grows,
    stopping before the state vector alone would exceed a safe RAM fraction."""
    import time

    rows: list[tuple[int, float, float]] = []
    for n in range(8, max_n + 1, 2):
        gib = (2 ** n) * 16 / (1024 ** 3)
        if (2 ** n) * 16 > 0.15 * ram_bytes:  # keep well under the RAM ceiling
            break
        table = np.zeros(2 ** n, dtype=np.float64)
        state = np.full(2 ** n, 1.0 / np.sqrt(2 ** n), dtype=complex)
        t = time.perf_counter()
        state = state * np.exp(-1.0j * 0.3 * table)
        state = _apply_mixer(state, n, 0.5)
        rows.append((n, gib, (time.perf_counter() - t) * 1000.0))
    return rows


def _apply_mixer(state: np.ndarray, n: int, beta: float) -> np.ndarray:
    c, s = np.cos(beta), -1j * np.sin(beta)
    state = state.reshape([2] * n)
    for axis in range(n):
        st = np.moveaxis(state, axis, 0)
        new0 = c * st[0] + s * st[1]
        new1 = s * st[0] + c * st[1]
        st = np.stack([new0, new1], axis=0)
        state = np.moveaxis(st, 0, axis)
    return state.reshape(-1)


def entangled_qaoa(model, energy_table, p, rng, restarts, samples):
    n = model.variable_count
    dim = 2 ** n
    uniform = np.full(dim, 1.0 / np.sqrt(dim), dtype=complex)
    best_energy = np.inf
    for _ in range(restarts):
        gammas = rng.uniform(0, np.pi, size=p)
        betas = rng.uniform(0, np.pi, size=p)
        state = uniform.copy()
        for l in range(p):
            state = state * np.exp(-1j * gammas[l] * energy_table)  # cost (entangles)
            state = _apply_mixer(state, n, betas[l])                # mixer
        probs = np.abs(state) ** 2
        probs /= probs.sum()
        # best of K samples drawn from |psi|^2 (how QAOA is actually used)
        idx = rng.choice(dim, size=samples, p=probs)
        e = float(energy_table[idx].min())
        if e < best_energy:
            best_energy = e
    return best_energy


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instances", type=int, default=20)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--scale-max", type=int, default=28)
    parser.add_argument("--ram-gib", type=float, default=80.0)
    parser.add_argument("--avg-degree", type=float, default=3.0)
    parser.add_argument("--clash-prob", type=float, default=0.5)
    parser.add_argument("--layers", type=int, nargs="+", default=[1, 2, 3])
    parser.add_argument("--angle-restarts", type=int, default=200)
    parser.add_argument("--samples", type=int, default=256)
    parser.add_argument("--seed", type=int, default=8080)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    methods = ["projection", "product-qaoa"] + [f"entangled-qaoa-p{p}" for p in args.layers]
    gap = {m: [] for m in methods}
    exact = {m: 0 for m in methods}

    for k in range(args.instances):
        rng = np.random.default_rng(args.seed + k)
        model, _ = small_frustrated(args.n, args.avg_degree, args.clash_prob, args.seed + k)
        opt = brute_force_optimum(model)
        table = _energy_table(model)

        reached = {}
        reached["projection"] = solve_factor_model_fast(model, rounds=60, restarts=6, seed=1).energy
        reached["product-qaoa"] = solve_amplitude_model_fast(model, rounds=60, restarts=6, seed=1).energy
        for p in args.layers:
            reached[f"entangled-qaoa-p{p}"] = entangled_qaoa(
                model, table, p, rng, args.angle_restarts, args.samples
            )
        for m in methods:
            g = reached[m] - opt
            gap[m].append(g)
            if g <= 1e-9:
                exact[m] += 1

    lines = [
        "# Does creating entanglement help? Full-state QAOA at small N",
        "",
        f"{args.instances} small frustrated Ising instances, N={args.n}, q=2, "
        f"mean degree ~{args.avg_degree}, clash prob {args.clash_prob}. "
        f"Entangled QAOA: full 2^N state vector, {args.angle_restarts} random "
        f"angle sets/instance, best of {args.samples} samples. Gap to the exact "
        "brute-force optimum (0 = optimal, lower better).",
        "",
        "| method | mean gap to optimum | exact-optimum rate |",
        "| --- | ---: | ---: |",
    ]
    for m in methods:
        lines.append(
            f"| `{m}` | {statistics.mean(gap[m]):.3f} | "
            f"{exact[m]}/{args.instances} |"
        )

    lines += [
        "",
        "## Paired gap differences vs projection (method minus projection; negative = better than projection)",
        "",
    ]
    proj = np.asarray(gap["projection"])
    for m in methods:
        if m == "projection":
            continue
        mean, low, high = paired_interval(np.asarray(gap[m]) - proj)
        v = "beats projection" if high < 0 else ("worse than projection" if low > 0 else "tie")
        lines.append(f"- `{m}`: {mean:+.3f} [{low:+.3f}, {high:+.3f}] — {v}")

    # Scaling probe: measure the exponential wall directly.
    probe = scale_probe(args.scale_max, int(args.ram_gib * 1024 ** 3))
    lines += [
        "",
        "## The exponential wall, measured (why this stays small)",
        "",
        f"Full-state memory is 2^N x 16 bytes. On this {args.ram_gib:.0f} GiB "
        "machine, measured state-vector memory and one QAOA-layer wall time as N "
        "grows:",
        "",
        "| N | state-vector memory | one-layer time |",
        "| ---: | ---: | ---: |",
    ]
    for n, gib, ms in probe:
        mem = f"{gib*1024:.1f} MiB" if gib < 1 else f"{gib:.2f} GiB"
        lines.append(f"| {n} | {mem} | {ms:.1f} ms |")
    n32 = 2 ** 32 * 16 / (1024 ** 3)
    lines += [
        "",
        f"Extrapolated: N=32 needs {n32:.0f} GiB (the state vector alone fills "
        f"this {args.ram_gib:.0f} GiB machine); N=50 needs ~16 PiB; N=80 (the "
        "packing size) needs 2^80 x 16 = ~1.9e7 YiB — more memory than there are "
        "atoms to build it from. Each +1 in N doubles it. That is the wall: "
        "genuine entanglement is created here, but only because N is tiny.",
        "",
        "## Honest reading",
        "",
        "This is genuine entanglement: the cost unitary's pairwise terms entangle "
        "the qubits, and the full 2^N amplitude tensor is stored exactly, so the "
        "only reason it does not scale is the exponential memory — the point of "
        "the experiment. If entangled QAOA (with tuned angles, best-of-samples) "
        "reaches the optimum where product-state QAOA and projection do not, "
        "entanglement is doing real work and the barrier is purely the classical "
        "exponential cost at scale. If it does not, entanglement does not even "
        "help this problem class. Either way the scaling verdict is unchanged: "
        "at N=80 the 2^N tensor is impossible classically (the experiment 10-13 "
        "wall), so this advantage, if any, lives only on quantum hardware — where "
        "a quantum *optimization* advantage remains unproven.",
    ]

    report_dir = args.output_dir / "reports"
    report_dir.mkdir(parents=True, exist_ok=True)
    (report_dir / "entangled_qaoa_small.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    data_dir = args.output_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    with (data_dir / "entangled_qaoa_small.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("method,mean_gap,exact_rate\n")
        for m in methods:
            h.write(f"{m},{statistics.mean(gap[m]):.4f},{exact[m]}/{args.instances}\n")

    print("\n".join(lines))


if __name__ == "__main__":
    main()
