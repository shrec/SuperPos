#!/usr/bin/env python3
"""Compare the vectorized Python research kernel with a native C++ backend."""
from __future__ import annotations

import ctypes
import subprocess
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nspc.factor_solver import solve_factor_model  # noqa: E402
from nspc.specialized_tasks import (  # noqa: E402
    assignment_problem,
    planted_coloring,
    weighted_maxcut,
)

DATA_DIR = ROOT / "results" / "data"
FIG_DIR = ROOT / "results" / "figures"
REPORT_DIR = ROOT / "results" / "reports"
BUILD_DIR = ROOT / "build" / "native"
for directory in (DATA_DIR, FIG_DIR, REPORT_DIR, BUILD_DIR):
    directory.mkdir(parents=True, exist_ok=True)

RESULTS_CSV = DATA_DIR / "native_backend_benchmark.csv"
RESULTS_PNG = FIG_DIR / "native_backend_speedup.png"
REPORT_MD = REPORT_DIR / "native_backend_benchmark.md"


def compile_native() -> Path:
    library = BUILD_DIR / "libnspc_native.so"
    source = ROOT / "cpp" / "nspc_native.cpp"
    command = [
        "g++",
        "-std=c++17",
        "-O3",
        "-march=native",
        "-DNDEBUG",
        "-shared",
        "-fPIC",
        str(source),
        "-o",
        str(library),
    ]
    subprocess.run(command, check=True)
    return library


def load_native(path: Path):
    library = ctypes.CDLL(str(path))
    function = library.nspc_solve_equal
    function.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_uint64,
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        ctypes.POINTER(ctypes.c_int),
    ]
    function.restype = ctypes.c_double
    return function


def extract_equal_model(model):
    left = model.pairwise_left.astype(np.int32, copy=True)
    right = model.pairwise_right.astype(np.int32, copy=True)
    weights = model.pairwise_energy[:, 0, 0].astype(np.float64, copy=True)
    unary = np.ascontiguousarray(model.unary_energy, dtype=np.float64)
    return left, right, weights, unary


def native_solve(function, model, settings, seed):
    left, right, weights, unary = extract_equal_model(model)
    output = np.empty(model.variable_count, dtype=np.int32)
    best_round = ctypes.c_int(-1)
    start = time.perf_counter()
    energy = function(
        model.variable_count,
        model.local_states,
        len(left),
        left,
        right,
        weights,
        unary,
        settings["rounds"],
        settings["restarts"],
        settings["damping"],
        settings["start_temperature"],
        settings["end_temperature"],
        seed,
        output,
        ctypes.byref(best_round),
    )
    seconds = time.perf_counter() - start
    return output.astype(np.int64), float(energy), best_round.value, seconds


def quality(task, states, instance):
    if task == "coloring":
        return float(sum(states[u] == states[v] for u, v in instance.edges))
    if task == "MaxCut":
        return float(
            sum(
                weight
                for (u, v), weight in zip(instance.edges, instance.weights, strict=True)
                if states[u] != states[v]
            )
        )
    if task == "assignment":
        if len(set(states.tolist())) != len(states):
            return float("inf")
        return float(instance.costs[np.arange(len(states)), states].sum())
    raise ValueError(task)


def main() -> None:
    native = load_native(compile_native())

    cases = [
        (
            "coloring",
            planted_coloring(nodes=300, average_degree=5.5, seed=101),
            dict(rounds=260, restarts=8, damping=0.45, start_temperature=3.0, end_temperature=0.012),
        ),
        (
            "MaxCut",
            weighted_maxcut(nodes=800, average_degree=8.0, seed=202),
            dict(rounds=220, restarts=6, damping=0.45, start_temperature=2.5, end_temperature=0.015),
        ),
        (
            "assignment",
            assignment_problem(size=8, seed=303, collision_penalty=20.0),
            dict(rounds=320, restarts=10, damping=0.38, start_temperature=3.5, end_temperature=0.008),
        ),
    ]

    rows = []
    for task, instance, settings in cases:
        python_result = solve_factor_model(
            instance.model,
            noise=0.0,
            seed=404,
            **settings,
        )
        native_states, native_energy, native_round, native_seconds = native_solve(
            native, instance.model, settings, 404
        )

        rows.append(
            {
                "task": task,
                "variables": instance.model.variable_count,
                "local_states": instance.model.local_states,
                "pairwise_edges": len(instance.model.pairwise_left),
                "rounds": settings["rounds"],
                "restarts": settings["restarts"],
                "python_seconds": python_result.seconds,
                "native_seconds": native_seconds,
                "measured_speedup": python_result.seconds / native_seconds,
                "python_quality": quality(task, python_result.states, instance),
                "native_quality": quality(task, native_states, instance),
                "python_energy": python_result.energy,
                "native_energy": native_energy,
                "native_best_round": native_round,
            }
        )

    results = pd.DataFrame(rows)
    results.to_csv(RESULTS_CSV, index=False)

    plt.figure(figsize=(9, 5.5))
    plt.bar(results["task"], results["measured_speedup"])
    plt.ylabel("Measured C++ / Python speedup")
    plt.title("Native backend for the same pairwise projection kernel")
    plt.tight_layout()
    plt.savefig(RESULTS_PNG, dpi=180)
    plt.close()

    report = f"""# Native C++ Backend Benchmark

The pairwise projection kernel was moved from the Python research harness to a
C++17 shared library using contiguous arrays and an allocation-free hot loop.
Both backends execute the same mean-field equality-penalty algebra.

{results.to_markdown(index=False)}

The measured ratio is specific to this CPU/container and is not a general
hardware claim. Further native work can add thread-local OpenMP accumulation,
SIMD-specialized q=2/3/6 kernels and a CUDA edge kernel.
"""
    REPORT_MD.write_text(report, encoding="utf-8")
    print(results.to_string(index=False))
    print("\nOutputs:")
    for path in (RESULTS_CSV, RESULTS_PNG, REPORT_MD):
        print(path)


if __name__ == "__main__":
    main()
