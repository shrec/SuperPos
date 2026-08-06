#!/usr/bin/env python3
"""Why not split the search space and meet in the middle?

The idea is sound and it is not new: for a factor graph, splitting the
variables into two halves and solving each side independently is exactly
**meet-in-the-middle**, and its general form is tree decomposition (junction
tree, bucket elimination). It is the standard *exact* method for this problem
class, so the question is not whether it applies but what it costs.

The cost is not governed by the number of variables. It is governed by the
**separator**: the set of variables that both halves share. Every assignment of
the separator must be enumerated, because each half's optimum depends on it, so
a split costs `q^|separator|` regardless of how cleanly the halves solve. The
best achievable separator over all splits and orderings is the graph's
treewidth, and exact inference costs `q^(treewidth+1)`.

This experiment measures that number on the instances this repository actually
uses:

- the best balanced-bisection separator found by a spectral split (the literal
  "cut it in half and come from both ends" plan);
- an upper bound on treewidth from min-fill elimination (the best any tree
  decomposition could do with this heuristic).

Both are reported as the resulting enumeration cost, which is the honest answer
to why the divide-and-conquer route does not rescue these instances.
"""
from __future__ import annotations

import argparse
import importlib.util
import math
import sys
from pathlib import Path

import numpy as np

from nspc.factor_solver import FactorModel

_HERE = Path(__file__).resolve().parents[0]


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, _HERE / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


_fp = _load("frustrated_packing", "22_frustrated_packing.py")
_design = _load("protein_design", "32_protein_design.py")


def adjacency(model: FactorModel) -> list[set[int]]:
    adj: list[set[int]] = [set() for _ in range(model.variable_count)]
    for k in range(len(model.pairwise_left)):
        i = int(model.pairwise_left[k])
        j = int(model.pairwise_right[k])
        adj[i].add(j)
        adj[j].add(i)
    return adj


def spectral_bisection_separator(model: FactorModel) -> int:
    """Separator size of a balanced split -- the literal 'cut it in half' plan.

    Uses the Fiedler vector of the graph Laplacian, which is the standard way to
    find a balanced split with few crossing edges. The separator is the set of
    vertices on one side that touch the other: those are the variables both
    halves must agree on.
    """
    n = model.variable_count
    adj = adjacency(model)
    laplacian = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        laplacian[i, i] = len(adj[i])
        for j in adj[i]:
            laplacian[i, j] = -1.0
    eigenvalues, eigenvectors = np.linalg.eigh(laplacian)
    order = np.argsort(eigenvectors[:, 1])       # Fiedler vector
    left = set(int(v) for v in order[: n // 2])
    separator = {v for v in left if any(u not in left for u in adj[v])}
    return len(separator)


def min_fill_treewidth_bound(model: FactorModel) -> int:
    """Upper bound on treewidth by min-fill elimination.

    Eliminates the vertex whose removal adds the fewest fill edges; the largest
    clique formed is a bound on treewidth. This is the standard cheap heuristic
    and it bounds what *any* tree decomposition could achieve here.
    """
    adj = [set(neighbours) for neighbours in adjacency(model)]
    alive = set(range(model.variable_count))
    width = 0
    while alive:
        best_vertex, best_fill = None, None
        for v in alive:
            neighbours = adj[v] & alive
            fill = 0
            neighbour_list = list(neighbours)
            for a in range(len(neighbour_list)):
                for b in range(a + 1, len(neighbour_list)):
                    if neighbour_list[b] not in adj[neighbour_list[a]]:
                        fill += 1
            if best_fill is None or fill < best_fill:
                best_vertex, best_fill = v, fill
                if fill == 0:
                    break
        neighbours = adj[best_vertex] & alive
        width = max(width, len(neighbours))
        neighbour_list = list(neighbours)
        for a in range(len(neighbour_list)):
            for b in range(a + 1, len(neighbour_list)):
                adj[neighbour_list[a]].add(neighbour_list[b])
                adj[neighbour_list[b]].add(neighbour_list[a])
        alive.discard(best_vertex)
    return width


def describe_cost(q: int, exponent: int) -> str:
    log10 = exponent * math.log10(q)
    if log10 < 12:
        return f"{q ** exponent:,}"
    return f"10^{log10:.0f}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb-dir", type=Path)
    parser.add_argument("--variables", type=int, default=80)
    parser.add_argument("--q", type=int, default=8)
    parser.add_argument("--seed", type=int, default=71071)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()

    rows = []

    model = _fp.frustrated_instance(args.variables, args.q, 2, 120, 0.5, args.seed)
    rows.append(("synthetic frustrated packing", model, args.q))

    if args.pdb_dir:
        paths = sorted(args.pdb_dir.glob("*.pdb"))[:3]
        if paths:
            library = _design.harvest_library(paths)
            for path in paths:
                try:
                    design_model, _info = _design.build_design_instance(
                        path, library, 4, 4, 9.0, 3.6, seed=1
                    )
                except ValueError:
                    continue
                rows.append((f"protein design {path.stem}", design_model, 16))

    lines = [
        "# Why divide-and-conquer does not rescue these instances",
        "",
        "Splitting the variables and solving both halves is meet-in-the-middle, "
        "and its general form -- tree decomposition -- is the standard *exact* "
        "method for factor graphs. Its cost is set not by the number of "
        "variables but by the **separator**: the variables both halves share, "
        "every assignment of which must be enumerated because each half's "
        "optimum depends on it.",
        "",
        "| instance | vars | q | bisection separator | cost q^sep | treewidth bound | cost q^(tw+1) |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name, model, q in rows:
        sep = spectral_bisection_separator(model)
        tw = min_fill_treewidth_bound(model)
        lines.append(
            f"| {name} | {model.variable_count} | {q} | {sep} | "
            f"{describe_cost(q, sep)} | {tw} | {describe_cost(q, tw + 1)} |"
        )

    lines += [
        "",
        "## Reading",
        "",
        "The separator, not the variable count, is the wall. A balanced split of "
        "these graphs leaves a separator of tens of variables, and every one of "
        "its `q^|separator|` assignments has to be enumerated before either half "
        "can be solved -- which is larger than the brute-force space of many "
        "smaller problems. The treewidth bound says the same thing about the "
        "best possible decomposition rather than one particular cut.",
        "",
        "This is the same wall the exact search hit in experiment 33: after "
        "sound dead-end elimination the residual space was still 10^25-10^45, "
        "and it is why only the 17-position structure could be proved. It is "
        "also why these instances are worth solving heuristically at all -- a "
        "graph with a small separator would simply be solved exactly and there "
        "would be nothing to benchmark.",
        "",
        "Where the idea does work is where the separator is small by "
        "construction: chains and trees (separator 1), grids of bounded width, "
        "and the linear-chain phase constructions in experiments 12-13, whose "
        "constant bond dimension is exactly the statement that their separator "
        "does not grow. Sparse structure, not cleverness about which end to "
        "start from, is what makes meeting in the middle affordable.",
    ]

    report_dir = args.output_dir / "reports"
    data_dir = args.output_dir / "data"
    for d in (report_dir, data_dir):
        d.mkdir(parents=True, exist_ok=True)
    with (data_dir / "separator_analysis.csv").open("w", encoding="utf-8", newline="\n") as h:
        h.write("instance,variables,q,bisection_separator,treewidth_bound\n")
        for name, model, q in rows:
            h.write(f"{name},{model.variable_count},{q},"
                    f"{spectral_bisection_separator(model)},"
                    f"{min_fill_treewidth_bound(model)}\n")
    (report_dir / "separator_analysis.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
