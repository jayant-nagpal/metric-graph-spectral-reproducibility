"""Compute and check the ordinary wave on the square-root-length pumpkin."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
from time import perf_counter

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parent / "solver"
sys.path.insert(0, str(RELEASE))
from verify_release import verify_release
from metric_graph_solver import Edge, Graph
from metric_graph_solver.core import wave
from metric_graph_solver.validated import EdgeData, verify_wave
from solver_revision_v2.bounded_transfer import solve_spatial


def save(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def pumpkin_case():
    mp.mp.dps = 75
    graph = Graph(
        [Edge(f"e{i}", 0, 1, float(np.sqrt(n))) for i, n in enumerate((2, 3, 5))]
    )
    lengths = [mp.mpf(e.length) for e in graph.edges]
    branches = [(False, ("1.74", "1.76")), (True, ("1.54", "1.56"))]
    ks = []
    A = []
    B = []
    for even, bracket in branches:
        k = mp.findroot(
            lambda k: sum((mp.tan if even else mp.cot)(k * L / 2) for L in lengths),
            tuple(map(mp.mpf, bracket)),
        )
        assert mp.mpf(bracket[0]) < k < mp.mpf(bracket[1])
        ks.append(k)
        if even:
            A.append([mp.tan(k * L / 2) for L in lengths])
            B.append([mp.mpf(1)] * 3)
        else:
            A.append([mp.cot(k * L / 2) for L in lengths])
            B.append([-mp.mpf(1)] * 3)
    # The literal input uses binary64 values stored as exact rationals.
    f = {
        e.id: EdgeData(
            polynomial=(Q(1, 4),),
            sine=tuple(
                (Q(float(A[j][i] / (j + 1))), Q(float(ks[j]))) for j in range(2)
            ),
            cosine=tuple(
                (Q(float(B[j][i] / (j + 1))), Q(float(ks[j]))) for j in range(2)
            ),
        )
        for i, e in enumerate(graph.edges)
    }
    g = {e.id: EdgeData(polynomial=(Q(1, 10),)) for e in graph.edges}

    def reference(edge, x, t):
        i = int(edge.id[1:])
        return (
            0.25
            + 0.1 * t
            + sum(
                (
                    float(A[j][i]) * np.sin(float(k) * x)
                    + float(B[j][i]) * np.cos(float(k) * x)
                )
                * np.cos(float(k) * t)
                / (j + 1)
                for j, k in enumerate(ks)
            )
        )

    # Diagnostic for data rounding: apply the pointwise Lipschitz inequality per term.
    rounding = []
    for i, e in enumerate(graph.edges):
        bound = mp.mpf(0)
        for terms, exact in [(f[e.id].sine, A), (f[e.id].cosine, B)]:
            for j, (a, k) in enumerate(terms):
                ma = mp.mpf(a.numerator) / a.denominator
                mk = mp.mpf(k.numerator) / k.denominator
                bound += (
                    abs(ma - exact[j][i] / (j + 1))
                    + abs(ma) * abs(mk - ks[j]) * lengths[i]
                )
        rounding.append(bound)
    return (
        graph,
        f,
        g,
        reference,
        10.0,
        {
            "reference": "Analytical parity modes on stored sqrt(2), sqrt(3), sqrt(5) binary64 lengths; roots evaluated at 75 decimal digits",
            "parity_frequencies": [mp.nstr(k, 70) for k in ks],
            "data_rounding_L2_estimate": float(
                mp.sqrt(sum(L * d * d for L, d in zip(lengths, rounding)))
            ),
        },
    )


def run(work):
    name, cutoff, rtol = "pumpkin", 8.0, 1e-8
    graph, f, g, ref, T, descriptor = pumpkin_case()
    edges = [
        {"id": e.id, "start": e.start, "end": e.end, "length": e.length}
        for e in graph.edges
    ]
    times = np.unique(np.r_[np.linspace(0, T, 81), 0.37])
    save(
        work / "input.json",
        dict(
            model="kirchhoff_neumann_laplacian",
            method="phase_adaptive",
            edges=edges,
            cutoff=cutoff,
            wave=dict(
                displacement={
                    key: dict(
                        polynomial=list(map(str, v.polynomial)),
                        sine=[[str(a), str(k)] for a, k in v.sine],
                        cosine=[[str(a), str(k)] for a, k in v.cosine],
                    )
                    for key, v in f.items()
                },
                velocity={
                    key: dict(polynomial=list(map(str, v.polynomial)))
                    for key, v in g.items()
                },
                time_horizon=T,
                atol=1e-12,
                rtol=rtol,
                sample_times=times.tolist(),
                points_per_edge=241,
            ),
        ),
    )
    save(work / "protocol.json", descriptor)
    t0 = perf_counter()
    spatial = solve_spatial(graph, cutoff)
    summary = dict(
        name=name,
        cutoff=cutoff,
        rtol=rtol,
        horizon=T,
        edges=edges,
        spatial_status=spatial.status,
        spatial_reason=spatial.reason,
        discovery=spatial.discovery_diagnostics,
        spatial_wall_seconds=perf_counter() - t0,
        **descriptor,
    )
    save(work / "summary.json", summary)
    print(name, cutoff, spatial.status, flush=True)
    if spatial.status != "resolved":
        raise RuntimeError(f"Spatial check unresolved: {spatial.reason}")
    summary["positive_modes"] = len(spatial.spectrum.frequencies) - 1
    summary["max_space_bound"] = max(
        g["raw_subspace_distance_upper_display"] for g in spatial.spatial["groups"]
    )
    save(work / "spatial.json", spatial.spatial)
    t0 = perf_counter()
    u = wave(spatial.spectrum, f, g)
    summary["projection_seconds"] = perf_counter() - t0
    t0 = perf_counter()
    v = verify_wave(u, f, g, T, atol=1e-12, rtol=rtol)
    summary["wave_verify_seconds"] = perf_counter() - t0
    summary["wave_status"] = v.certificate["status"]
    summary["wave_bound"] = v.certificate["uniform_graph_L2_bound_display"]
    summary["wave_target"] = v.certificate["conservative_target_display"]
    save(work / "certificate.json", v.certificate)
    if summary["wave_status"] != "requested_accuracy_established":
        raise RuntimeError("The requested wave accuracy was not established.")
    save(work / "summary.json", summary)
    print(
        name,
        cutoff,
        summary["wave_status"],
        summary["wave_bound"],
        summary["wave_target"],
        flush=True,
    )
    arrays = dict(
        times=times,
        edge_ids=np.array([e.id for e in graph.edges]),
        edge_lengths=graph.lengths,
    )
    for order in (96, 192):
        z, w = leggauss(order)
        delta = np.zeros(len(times))
        norms = np.zeros(len(times))
        for e in graph.edges:
            x = (z + 1) * e.length / 2
            for i, t in enumerate(times):
                reference = ref(e, x, t)
                error = v.evaluate(e.id, x, t) - reference
                delta[i] += np.dot(w, error**2) * e.length / 2
                norms[i] += np.dot(w, reference**2) * e.length / 2
        arrays["measured_absolute_L2" + ("_order96" if order == 96 else "")] = np.sqrt(
            delta
        )
        arrays["reference_norm"] = np.sqrt(norms)
    for e in graph.edges:
        x = np.linspace(0, e.length, 241)
        arrays[e.id + "_x"] = x
        arrays[e.id + "_wave"] = np.array([v.evaluate(e.id, x, t) for t in times])
        arrays[e.id + "_analytical"] = np.array([ref(e, x, t) for t in times])
    summary["max_sampled_L2"] = float(max(arrays["measured_absolute_L2"]))
    summary["max_quadrature_change"] = float(
        max(
            abs(arrays["measured_absolute_L2"] - arrays["measured_absolute_L2_order96"])
        )
    )
    summary["max_sampled_pointwise"] = max(
        float(np.max(abs(arrays[e.id + "_wave"] - arrays[e.id + "_analytical"])))
        for e in graph.edges
    )
    assert (
        summary["max_sampled_L2"]
        <= summary["wave_bound"] + summary.get("data_rounding_L2_estimate", 0) + 1e-13
    )
    np.savez_compressed(work / "wave_samples.npz", **arrays)
    save(work / "summary.json", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    verify_release()
    a.out.mkdir(parents=True, exist_ok=False)
    run(a.out)
