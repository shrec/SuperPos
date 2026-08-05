#!/usr/bin/env python3
"""
Projection parallelism benchmark.

Core projection encoding:
    state 0 -> [ 1.0, -0.5, -0.5]
    state 1 -> [-0.5,  1.0, -0.5]
    state 2 -> [-0.5, -0.5,  1.0]

Relative rotations cyclically permute the channels. In a rooted tree, all
nodes at equal depth update simultaneously. In a layered redundant network,
multiple transformed projections add physically before argmax/readout.

Install:
    pip install numpy pandas matplotlib

Run:
    python projection_parallelism_benchmark.py
"""

from __future__ import annotations
import math
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results" / "data"
OUT.mkdir(parents=True, exist_ok=True)
P = np.array([
    [1.0, -0.5, -0.5],
    [-0.5, 1.0, -0.5],
    [-0.5, -0.5, 1.0],
])

def tree_depth(n: int, b: int) -> int:
    if n <= 1:
        return 0
    return math.ceil(math.log((b - 1) * n + 1, b)) - 1

def build_tree(n: int, b: int):
    parent = np.full(n, -1, dtype=int)
    parent[1:] = (np.arange(1, n) - 1) // b
    return parent

def tree_run(n=511, b=2, seed=42, noise=0.0):
    rng = np.random.default_rng(seed)
    parent = build_tree(n, b)
    target = np.empty(n, dtype=int)
    offsets = np.zeros(n, dtype=int)
    depth = np.zeros(n, dtype=int)
    target[0] = rng.integers(0, 3)
    for child in range(1, n):
        offsets[child] = rng.integers(0, 3)
        target[child] = (target[parent[child]] + offsets[child]) % 3
        depth[child] = depth[parent[child]] + 1
    state = rng.integers(0, 3, size=n)
    state[0] = target[0]
    settled = [np.sum(state == target)]
    for d in range(1, depth.max() + 1):
        old = state.copy()
        active = np.flatnonzero(depth == d)
        predicted = (old[parent[active]] + offsets[active]) % 3
        fields = P[predicted]
        if noise:
            fields += rng.normal(0.0, noise, fields.shape)
        state[active] = np.argmax(fields, axis=1)
        settled.append(np.sum(state == target))
    return np.asarray(settled), np.mean(state == target)

def layered_batch(width, layers, r, noise, trials, seed):
    rng = np.random.default_rng(seed)
    target = rng.integers(0, 3, (trials, layers, width))
    state = rng.integers(0, 3, (trials, layers, width))
    state[:, 0] = target[:, 0]
    ti = np.arange(trials)[:, None, None]
    for layer in range(1, layers):
        parents = rng.integers(0, width, (trials, width, r))
        pt = target[ti, layer - 1, parents]
        ps = state[ti, layer - 1, parents]
        ct = target[:, layer, :, None]
        predicted = (ps + (ct - pt) % 3) % 3
        messages = P[predicted]
        if noise:
            messages += rng.normal(0.0, noise, messages.shape)
        state[:, layer] = np.argmax(messages.sum(axis=2), axis=2)
    accuracy = np.mean(state == target, axis=(1, 2))
    success = np.all(state == target, axis=(1, 2))
    return accuracy, success

def main():
    sizes = [31, 127, 511, 2047, 8191, 32767]
    rows = []
    for n in sizes:
        for b in (2, 4, 8):
            d = tree_depth(n, b)
            rows.append({
                "elements": n,
                "topology": f"{b}-ary tree",
                "couplers": n - 1,
                "parallel_rounds": d,
                "chain_rounds": n - 1,
                "ideal_latency_speedup_vs_chain": (n - 1) / max(d, 1),
                "average_concurrent_couplers": (n - 1) / max(d, 1),
            })
    pd.DataFrame(rows).to_csv(
        OUT / "projection_parallel_scaling.csv", index=False
    )

    noise_rows = []
    for noise in (0.0, 0.25, 0.5, 0.75, 1.0):
        for r in (1, 3, 5, 7):
            acc, ok = layered_batch(64, 8, r, noise, 500, 1000+r)
            noise_rows.append({
                "channel_noise": noise,
                "parents_per_node": r,
                "mean_node_accuracy": acc.mean(),
                "full_network_success_rate": ok.mean(),
                "elements": 512,
                "parallel_rounds": 7,
                "trials": 500,
            })
    pd.DataFrame(noise_rows).to_csv(
        OUT / "projection_redundancy_noise.csv", index=False
    )

    settled, accuracy = tree_run()
    print("511-element tree rounds:", len(settled) - 1)
    print("Final accuracy:", accuracy)

if __name__ == "__main__":
    main()
