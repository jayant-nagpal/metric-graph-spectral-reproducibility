"""Same exact FEM pencil: full rational elimination versus edge condensation.

A subroutine benchmark, not a comparison against Brio's search or a full solver.
"""
import argparse, json, sys, time, statistics, hashlib, platform
from pathlib import Path
from fractions import Fraction as F

HERE = Path(__file__).resolve().parent
R = HERE.parent / "solver"
sys.path.insert(0, str(R))
from verify_release import verify_release

verify_release()
import numpy as np
from metric_graph_solver.benchmarks import case
from metric_graph_solver.coverage import _mesh, _discrete_count, _condensed_count

p = argparse.ArgumentParser()
p.add_argument("--out", type=Path, required=True)
a = p.parse_args()
if a.out.exists():
    raise FileExistsError(a.out)
rows = []
E = F(float(3.25 * np.pi)) ** 2
for name, n in [("star", 16), ("pumpkin", 16), ("tadpole", 16), ("star", 64)]:
    graph, _ = case(name)
    counts = [n] * len(graph.edges)
    cells, order = _mesh(graph, counts)
    runs = []
    for rep in range(-1, 7):
        methods = ["full", "condensed"] if rep % 2 == 0 else ["condensed", "full"]
        for method in methods:
            t = time.perf_counter()
            result = (
                _discrete_count(cells, order, E)
                if method == "full"
                else _condensed_count(graph, counts, E)
            )
            elapsed = time.perf_counter() - t
            runs.append(
                dict(
                    repetition=rep,
                    method=method,
                    seconds=elapsed,
                    count_with_zeros=result,
                )
            )
    assert len({r["count_with_zeros"] for r in runs}) == 1
    times = {
        method: {"min": min(v), "median": statistics.median(v), "max": max(v)}
        for method in ["full", "condensed"]
        for v in [
            [
                r["seconds"]
                for r in runs
                if r["method"] == method and r["repetition"] >= 0
            ]
        ]
    }
    rows.append(
        dict(
            graph=name,
            cells=len(cells),
            full_pencil_dimension=len(order),
            vertex_schur_dimension=len(graph.endpoints),
            exact_integer_equality=True,
            counts_per_edge=counts,
            times=times,
            speedup=times["full"]["median"] / times["condensed"]["median"],
            runs=runs,
        )
    )
report = dict(
    scope="One fixed threshold per mesh, includes each counting routine but excludes common mesh construction; not complete coverage/certification or pipeline speed",
    warmup=1,
    repetitions=7,
    python=platform.python_version(),
    manifest_sha256=hashlib.sha256(
        (R / "MANIFEST_SHA256.json").read_bytes()
    ).hexdigest(),
    rows=rows,
)
a.out.write_text(json.dumps(report, indent=2) + "\n")
print(
    json.dumps(
        [
            {
                k: r[k]
                for k in [
                    "graph",
                    "cells",
                    "full_pencil_dimension",
                    "vertex_schur_dimension",
                    "speedup",
                ]
            }
            for r in rows
        ],
        indent=2,
    )
)
