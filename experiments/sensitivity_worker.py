"""Isolated v1 settings sensitivity; no release source is edited."""
import argparse, json, sys, time
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--release", required=True)
p.add_argument("--graph", required=True)
p.add_argument("--variant", required=True)
p.add_argument("--out", required=True)
a = p.parse_args()
sys.path.insert(0, str(Path(a.release).resolve()))
from verify_release import verify_release

verify_release()
import numpy as np
from fractions import Fraction as F
from metric_graph_solver.benchmarks import case, quadrature_grid
from metric_graph_solver.stopping_benchmarks import draft_data
from metric_graph_solver.assurance_benchmarks import draft_reference
from metric_graph_solver.validated import EdgeData, verify_wave, Integrals
from metric_graph_solver.core import wave
import solver_revision_v2.discovery as discovery
from solver_revision_v2.bounded_transfer import solve_spatial

variants = {
    "default": {},
    "coarse_window": {"frequency_tolerance_times_graph_scale": "2e-8"},
    "fine_window": {"frequency_tolerance_times_graph_scale": "2e-12"},
    "taylor_1e30": {"taylor_tolerance": "1e-30"},
}
recovery_seconds = []
original = discovery._recover_windows


# A timer only: the same callable receives the same arguments and returns unchanged.
def observe(*args, **kwargs):
    t = time.perf_counter()
    try:
        return original(*args, **kwargs)
    finally:
        recovery_seconds.append(time.perf_counter() - t)


discovery._recover_windows = observe
r = dict(
    graph=a.graph,
    variant=a.variant,
    settings_overrides=variants[a.variant],
    accepted=False,
)
try:
    t = time.perf_counter()
    graph, exact = case(a.graph)
    f = draft_data(a.graph, graph)
    g = {e.id: EdgeData() for e in graph.edges}
    setup = time.perf_counter() - t
    t = time.perf_counter()
    s = solve_spatial(graph, 3.25 * np.pi, settings=variants[a.variant])
    spatial = time.perf_counter() - t
    r.update(
        spatial_status=s.status,
        reason=s.reason,
        selected_verifier=s.selected_verifier,
        diagnostics=s.discovery_diagnostics,
    )
    if s.status != "resolved":
        raise RuntimeError("Spatial obligation unresolved")
    t = time.perf_counter()
    u = wave(s.spectrum, f, g)
    projection = time.perf_counter() - t
    t = time.perf_counter()
    v = verify_wave(u, f, g, 10.0, atol=1e-12, rtol=1e-8)
    verification = time.perf_counter() - t
    # Taylor setting override above belongs to the spatial API. Wave verification
    # intentionally retains its public default settings in all variants.
    if v.certificate["status"] != "requested_accuracy_established":
        raise RuntimeError("Wave obligation unresolved")
    search_recover = s.seconds["discovery_and_shared_recovery"]
    rec = sum(recovery_seconds)
    r["seconds"] = dict(
        setup=setup,
        search_excluding_recovery=search_recover - rec,
        recovery=rec,
        independent_band_count=s.seconds["independent_coverage"],
        spatial_verification=s.seconds["adaptive_verification"],
        spatial_total=spatial,
        projection=projection,
        wave_verification=verification,
        total=setup + spatial + projection + verification,
    )
    pi = Integrals().pi()
    err = F(0)
    for k, (ref, _) in zip(s.spectrum.frequencies[1:], exact[1:]):
        interval = pi * F(round(2 * ref / np.pi), 2)
        err = max(err, abs(F(float(k)) - interval.lo), abs(F(float(k)) - interval.hi))
    contained = True
    for group in s.spatial["groups"]:
        lo, hi = map(F, group["eigenvalue_enclosure_exact"])
        for index in group["mode_indices"]:
            ref = pi * F(round(2 * exact[index][0] / np.pi), 2)
            ref = ref * ref
            contained &= lo <= ref.lo <= ref.hi <= hi
    if len(s.spectrum.frequencies) != 10 or not contained:
        raise AssertionError("Analytical count/containment failed")
    maximum = 0.0
    for t in [0.0, 0.37, 1.0, 10.0]:
        e2 = sum(
            float(
                np.dot(
                    w,
                    abs(v.evaluate(e.id, x, t) - draft_reference(a.graph, e.id, x, t))
                    ** 2,
                )
            )
            for e, x, w in quadrature_grid(graph, 64)
        )
        maximum = max(maximum, float(np.sqrt(e2)))
    if maximum > 1e-8:
        raise AssertionError("Measured analytical wave diagnostic failed")
    r.update(
        accepted=True,
        status="resolved",
        positive_directions=9,
        frequency_error_upper=float(err),
        analytical_containment=True,
        maximum_measured_wave_L2=maximum,
        recovery_digits=[
            b.diagnostics["recovery_decimal_digits"] for b in s.spectrum.blocks
        ]
        if hasattr(s.spectrum.blocks[0], "diagnostics")
        else [],
        raw_span_bound=max(
            g["raw_subspace_distance_upper_display"] for g in s.spatial["groups"]
        ),
        wave_bound=v.certificate["uniform_graph_L2_bound_display"],
        wave_target=v.certificate["conservative_target_display"],
        spatial=s.spatial,
    )
except Exception as exc:
    import traceback

    r.update(
        status="unresolved_or_error", reason=repr(exc), traceback=traceback.format_exc()
    )
Path(a.out).write_text(json.dumps(r, indent=2) + "\n")
print(a.graph, a.variant, r["accepted"])
