"""External, fail-closed consistency monitor for the frozen metric-graph v1.

Rechecks provenance, dimensions and rational acceptance algebra. It does NOT
recompute integral enclosures or independently prove graph eigenvalues.
"""
import argparse, hashlib, json, math, os, signal, subprocess, sys, time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parent / "solver"
MANIFEST_SHA256 = "7f8579188a1310b2b8b89a8589b07aa82da1612d150c46d4093e751d4b7384d9"
POLICY = dict(
    version="monitor-0.1",
    solver_version="1.0.0",
    model="kirchhoff_neumann_laplacian",
    release_manifest_sha256=MANIFEST_SHA256,
    max_raw_span_bound="1e-8",
    max_wave_atol="1e-12",
    max_wave_rtol="1e-8",
)
OBLIGATIONS = [
    "original_model",
    "whole_band_count",
    "group_counts",
    "independence_and_normalization",
    "spatial_error_bounds",
    "public_output_transfer",
]


class Violation(Exception):
    def __init__(self, code, message, observed=None, target=None):
        super().__init__(message)
        self.issue = dict(code=code, message=message)
        if observed is not None:
            self.issue["observed"] = str(observed)
        if target is not None:
            self.issue["target"] = str(target)


def need(condition, code, message, observed=None, target=None):
    if not condition:
        raise Violation(code, message, observed, target)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def strict_json(raw):
    def constant(s):
        raise ValueError("Nonfinite JSON constant: " + s)

    def pairs(items):
        d = {}
        for k, v in items:
            if k in d:
                raise ValueError("Duplicate JSON key: " + k)
            d[k] = v
        return d

    return json.loads(raw, parse_constant=constant, object_pairs_hook=pairs)


def number(value):
    v = float(value)
    if not math.isfinite(v):
        raise ValueError("Finite numerical value required")
    return v


def rational_float(value):
    return F(number(value))


def verify_payload(root, expected=MANIFEST_SHA256):
    root = Path(root).resolve()
    raw = (root / "MANIFEST_SHA256.json").read_bytes()
    need(
        digest(raw) == expected,
        "source_manifest_changed",
        "The release manifest differs from the pinned public package.",
        digest(raw),
        expected,
    )
    manifest = strict_json(raw)
    for name, expected_file in manifest["files"].items():
        p = (root / name).resolve()
        need(
            root in p.parents,
            "unsafe_source_path",
            "A release path escapes its directory.",
        )
        need(
            p.is_file() and digest(p.read_bytes()) == expected_file,
            "source_file_changed",
            "A recorded release file is missing or changed: " + name,
        )
    return len(manifest["files"])


def request_contract(request):
    if not isinstance(request, dict):
        raise ValueError("Graph request must be an object")
    if request.get("model") != POLICY["model"]:
        raise ValueError("Unsupported spatial model")
    settings = request.get("settings", {})
    if not isinstance(settings, dict):
        raise ValueError("settings must be an object")
    target = F(str(settings.get("raw_span_bound_target", "1e-8")))
    if not 0 < target <= F(POLICY["max_raw_span_bound"]):
        raise ValueError(
            "raw_span_bound_target must be positive and at most1e-8 under this policy"
        )
    cutoff = number(request["cutoff"])
    if cutoff <= 0:
        raise ValueError("Positive cutoff required")
    edges = request["edges"]
    parent = {}
    normalized = []
    ids = set()
    if not isinstance(edges, list) or not edges:
        raise ValueError("Nonempty edge list required")

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    for edge in edges:
        eid = edge["id"]
        u = edge["start"]
        v = edge["end"]
        L = number(edge["length"])
        if not isinstance(eid, str) or not eid or eid in ids:
            raise ValueError("Distinct nonempty string edge IDs required")
        if type(u) not in (int, str) or type(v) not in (int, str):
            raise ValueError("Vertex labels must be integer or string")
        if L <= 0:
            raise ValueError("Positive edge length required")
        ids.add(eid)
        parent.setdefault(u, u)
        parent.setdefault(v, v)
        parent[find(v)] = find(u)
        normalized.append(
            dict(id=eid, start=u, end=v, length=L, length_exact=str(F(L)))
        )
    components = len({find(v) for v in parent})
    wave = request.get("wave")
    w = None
    if wave is not None:
        if not isinstance(wave, dict):
            raise ValueError("wave must be an object")
        T = rational_float(wave["time_horizon"])
        atol = rational_float(wave.get("atol", 1e-12))
        rtol = rational_float(wave.get("rtol", 1e-8))
        # Policy values use the same binary64 conversion as the frozen runner.
        if T < 0 or atol < 0 or rtol < 0 or atol + rtol <= 0:
            raise ValueError("Invalid wave horizon/tolerances")
        if atol > F(float(POLICY["max_wave_atol"])) or rtol > F(
            float(POLICY["max_wave_rtol"])
        ):
            raise ValueError(
                "Wave tolerances exceed the recorded policy; no automatic relaxation is allowed"
            )
        w = dict(T=T, atol=atol, rtol=rtol)
    return dict(
        cutoff=cutoff,
        target=target,
        graph=normalized,
        components=components,
        wave=w,
        method=request.get("method", "phase_adaptive"),
    )


def norm_interval(row):
    lo, hi = F(row["lower_exact"]), F(row["upper_exact"])
    need(
        0 <= lo <= hi, "invalid_norm_interval", "A reported norm enclosure is invalid."
    )
    return lo, hi


def count_record(record, k, components):
    need(
        record["status"]
        == "band count established by rational inertia and conforming bounds",
        "count_not_established",
        "A required count is not established.",
    )
    need(
        F(record["cutoff"]) == k and F(record["cutoff_squared_exact"]) == k * k,
        "count_input_mismatch",
        "A count witness belongs to a different threshold.",
    )
    need(
        record["zero_modes"] == components,
        "zero_count_mismatch",
        "Component count differs from the count witness.",
    )
    n = record["positive_count"]
    need(
        type(n) == int and n >= 0,
        "invalid_integer_count",
        "A spectral count is not a nonnegative integer.",
    )
    return n


def audit_success(request, result, input_sha):
    """Reject inconsistent accepted evidence; no exact benchmark solution is used."""
    c = request_contract(request)
    K = F(c["cutoff"])
    zeros = c["components"]
    need(
        result["accepted"] is True,
        "not_accepted",
        "This routine requires an accepted record.",
    )
    need(
        result["version"] == "1.0.0" and result["model"] == POLICY["model"],
        "model_mismatch",
        "Reported version/model differs from the contract.",
    )
    need(
        result["source_manifest_sha256"] == MANIFEST_SHA256
        and result["input_sha256"] == input_sha,
        "provenance_mismatch",
        "Result source or input hash differs from this attempt.",
    )
    expected_status = (
        "spatial_and_wave_resolved"
        if c["wave"] is not None
        else "spatial_only_resolved"
    )
    need(
        result["status"] == expected_status,
        "scope_mismatch",
        "Reported success does not cover the requested scope.",
        result["status"],
        expected_status,
    )
    need(
        result["worker_exit_code"] == 0,
        "worker_exit_conflict",
        "An accepted result has a nonzero worker exit.",
    )
    need(
        result["graph"] == c["graph"]
        and result["cutoff"] == c["cutoff"]
        and result["method"] == c["method"],
        "request_mismatch",
        "Reported geometry, cutoff or method differs from the request.",
    )
    need(
        result["spatial_status"] == "resolved",
        "spatial_status_conflict",
        "Accepted result lacks resolved spatial status.",
    )
    s = result["spectrum"]
    frequencies = s["frequencies"]
    blocks = s["blocks"]
    n = count_record(s["independent_band_count"], K, zeros)
    need(
        s["positive_count_estimate"] == n and s["zero_modes"] == zeros,
        "spectrum_count_conflict",
        "Spectrum metadata and independent count disagree.",
    )
    need(
        len(frequencies) == zeros + n
        and all(number(k) == 0 for k in frequencies[:zeros]),
        "mode_count_mismatch",
        "Stored frequency list has the wrong dimension/zero prefix.",
    )
    expanded = [0.0] * zeros
    edge_count = len(c["graph"])
    for b in blocks:
        q = b["size"]
        k = number(b["k"])
        coeff = b["coefficients"]
        need(
            type(q) == int and q > 0 and 0 < k < c["cutoff"],
            "invalid_block",
            "Invalid block dimension or frequency.",
        )
        need(
            len(coeff) == 2 * edge_count and all(len(row) == q for row in coeff),
            "coefficient_dimension_mismatch",
            "Coefficient block has the wrong dimensions.",
        )
        for row in coeff:
            for v in row:
                number(v)
        expanded.extend([k] * q)
    need(
        expanded == frequencies,
        "mode_count_mismatch",
        "Actual coefficient blocks do not match the frequency list.",
    )
    spatial = result["spatial"]
    need(
        spatial["status"] == "all_spatial_groups_enclosed"
        and spatial["all_raw_subspaces_nontrivially_bounded"] is True,
        "spatial_certificate_conflict",
        "Accepted result lacks complete bounded spatial groups.",
    )
    counts = {F(0): 0}
    for b in spatial["coverage_boundaries"]:
        k = F(b["boundary"])
        if k == 0:
            need(
                b["certificate"]["positive_count"] == 0,
                "zero_boundary_conflict",
                "Positive count at zero must be zero.",
            )
        else:
            counts[k] = count_record(b["certificate"], k, zeros)
    need(
        counts.get(K) == n,
        "band_boundary_missing",
        "The upper-band boundary count is missing or inconsistent.",
    )
    indices = []
    previous = F(0)
    maximum = F(0)
    for g in spatial["groups"]:
        need(
            g["status"] == "spatial_group_enclosed",
            "group_not_enclosed",
            "A required spectral group is unresolved.",
        )
        q = g["dimension"]
        ix = g["mode_indices"]
        a, b = map(F, g["frequency_group_boundary_exact"])
        need(
            type(q) == int and q > 0 and len(ix) == q and len(set(ix)) == q,
            "invalid_group_dimension",
            "A group has inconsistent indices/dimension.",
        )
        need(
            a == previous and 0 <= a < b <= K,
            "group_partition_mismatch",
            "Group boundaries do not partition the requested band.",
        )
        need(
            a in counts and b in counts and counts[b] - counts[a] == q,
            "group_count_mismatch",
            "Independent boundary counts disagree with the group dimension.",
        )
        previous = b
        indices.extend(ix)
        gamma = F(g["gram_lower_exact"])
        r2 = F(g["residual_frobenius_squared_upper_exact"])
        delta = F(g["outside_gap_lower_exact"])
        mu = F(g["centre_eigenvalue_exact"])
        need(
            gamma > 0 and r2 >= 0 and delta > 0 and a * a < mu < b * b,
            "invalid_spatial_bounds",
            "Gram/residual/gap/centre data are invalid.",
        )
        need(
            delta <= min(mu - a * a, b * b - mu),
            "gap_overstated",
            "The reported outside gap exceeds the interval separation.",
        )
        gp = gamma - r2 / (delta * delta)
        need(
            gp > 0,
            "projection_not_established",
            "The computed group has no established full-rank exact-group projection.",
        )
        radius = F(g["eigenvalue_radius_upper_exact"])
        need(
            radius >= 0 and radius * radius * gp >= r2,
            "eigenvalue_radius_too_small",
            "Reported eigenvalue radius does not dominate the residual bound.",
        )
        lo, hi = map(F, g["eigenvalue_enclosure_exact"])
        flo, fhi = map(F, g["frequency_enclosure_exact"])
        need(
            a * a <= lo <= hi <= b * b
            and lo <= max(a * a, mu - radius)
            and hi >= min(b * b, mu + radius),
            "invalid_eigenvalue_enclosure",
            "Reported eigenvalue enclosure is inconsistent with its bound.",
        )
        need(
            0 <= flo <= fhi and flo * flo <= lo and fhi * fhi >= hi,
            "invalid_frequency_enclosure",
            "Frequency enclosure does not cover the eigenvalue enclosure.",
        )
        raw_gamma = F(g["raw_mode_gram_lower_exact"])
        corr2 = F(g["correction_frobenius_squared_upper_exact"])
        bound = F(g["raw_subspace_distance_upper_exact"])
        need(
            raw_gamma > 0
            and corr2 >= 0
            and 0 <= bound <= c["target"]
            and g["raw_subspace_nontrivial_bound"] is True,
            "raw_span_target_not_met",
            "A reported raw-span bound does not meet the requested target.",
            bound,
            c["target"],
        )
        # Exact equivalent of b*sqrt(g0) >= sqrt(r2)/delta+sqrt(corr2).
        X = bound * bound * raw_gamma
        A = r2 / (delta * delta)
        B = corr2
        gap = X - A - B
        need(
            gap >= 0 and gap * gap >= 4 * A * B,
            "raw_transfer_bound_too_small",
            "Reported raw-span bound is smaller than its own residual/correction transfer requires.",
        )
        maximum = max(maximum, bound)
    need(
        sorted(indices) == list(range(zeros, zeros + n)),
        "group_indices_mismatch",
        "Groups omit, duplicate or invent positive mode indices.",
    )
    need(
        (n == 0 and not spatial["groups"]) or previous == K,
        "incomplete_group_partition",
        "Positive groups do not cover the band.",
    )
    metrics = dict(
        positive_directions=n,
        zero_directions=zeros,
        groups=len(spatial["groups"]),
        raw_span_upper_exact=str(maximum),
        raw_span_target_exact=str(c["target"]),
    )
    if c["wave"] is not None:
        w = result["wave"]
        asked = c["wave"]
        T = F(w["time_horizon_exact"])
        atol = F(w["requested_atol_exact"])
        rtol = F(w["requested_rtol_exact"])
        need(
            T == asked["T"] and atol == asked["atol"] and rtol == asked["rtol"],
            "wave_request_mismatch",
            "Wave horizon/tolerances differ from the request.",
        )
        need(
            w["status"] == "requested_accuracy_established",
            "wave_status_conflict",
            "Accepted wave lacks an established full-wave bound.",
        )
        f0, _ = norm_interval(w["data_norm_enclosures"]["displacement"])
        g0, _ = norm_interval(w["data_norm_enclosures"]["velocity"])
        scale = F(w["initial_data_scale_lower_exact"])
        need(
            0 <= scale <= f0 + T * g0,
            "wave_scale_overstated",
            "The conservative relative-error scale is overstated.",
        )
        _, ef = norm_interval(w["initial_displacement_error"])
        _, eg = norm_interval(w["initial_velocity_error"])
        rho = F(w["equation_residual_uniform_upper_exact"])
        bound = F(w["uniform_graph_L2_bound_exact"])
        target = F(w["conservative_target_exact"])
        need(
            rho >= 0 and target == atol + rtol * scale,
            "wave_target_mismatch",
            "The wave target does not match the requested tolerance and scale.",
        )
        need(
            ef + T * eg + T * T * rho / 2 <= bound <= target,
            "wave_bound_not_met",
            "The reported wave bound is inconsistent or exceeds its target.",
            bound,
            target,
        )
        need(
            len(result["displacement_coefficients"])
            == len(result["velocity_coefficients"])
            == zeros + n,
            "projection_dimension_mismatch",
            "Wave projections have inconsistent dimensions.",
        )
        metrics.update(
            wave_bound_exact=str(bound),
            wave_target_exact=str(target),
            time_horizon_exact=str(T),
        )
    return metrics


def classify(request, result, input_sha, exit_code):
    try:
        need(
            isinstance(result, dict),
            "malformed_result",
            "Solver result must be a JSON object.",
        )
        if result.get("accepted") is True:
            need(
                exit_code == 0,
                "exit_status_conflict",
                "Solver reports success but the process exit was nonzero.",
            )
            metrics = audit_success(request, result, input_sha)
            return dict(
                status="ACCEPTED",
                accepted=True,
                message="All requested v1 guarantees were reported and their monitored acceptance checks passed.",
                metrics=metrics,
                obligations={
                    k: "reported_and_consistency_checked"
                    for k in OBLIGATIONS
                    + (["wave_error"] if request.get("wave") is not None else [])
                },
            )
        need(
            result.get("accepted") is False,
            "missing_acceptance_flag",
            "Solver record has no explicit false/true acceptance flag.",
        )
        status = result.get("status")
        need(
            status not in ["spatial_only_resolved", "spatial_and_wave_resolved"],
            "success_flag_conflict",
            "A success status has accepted=False.",
        )
        reason = result.get("reason") or status
        if status == "invalid_input":
            kind = "INVALID_INPUT"
            action = "Correct the input. No numerical guarantee is claimed."
        elif status in ["unexpected_error", "unexpected_exit"]:
            kind = "EXECUTION_ERROR"
            action = "Preserve this attempt and investigate the implementation or environment before retrying."
        elif status in [
            "discovery_unresolved",
            "recovery_unresolved",
            "coverage_unresolved",
            "spatial_bound_not_established",
            "wave_accuracy_not_established",
            "deadline_exhausted",
        ]:
            kind = "UNRESOLVED"
            action = "Keep the same accuracy target. Inspect the failed stage; refine only the relevant work in a separately recorded attempt."
        else:
            raise Violation(
                "unknown_status",
                "The solver returned an unrecognized status: " + str(status),
            )
        return dict(
            status=kind,
            accepted=False,
            solver_status=status,
            message=str(reason),
            next_action=action,
            stage=result.get("stage", status),
            obligations={k: "not_established_by_this_monitor" for k in OBLIGATIONS},
        )
    except Violation as exc:
        return dict(
            status="CONTRACT_VIOLATION",
            accepted=False,
            message=str(exc),
            issues=[exc.issue],
            next_action="Reject this result. Preserve all evidence and investigate; do not loosen the target or use partial output.",
        )
    except (KeyError, ValueError, TypeError, IndexError, OverflowError) as exc:
        return dict(
            status="CONTRACT_VIOLATION",
            accepted=False,
            message="Accepted evidence is missing, malformed or inconsistent: "
            + repr(exc),
            next_action="Reject and inspect the saved solver record.",
        )


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--release", type=Path, default=RELEASE)
    p.add_argument("--timeout", type=float, default=120.0)
    a = p.parse_args(argv)
    if not math.isfinite(a.timeout) or a.timeout <= 0:
        p.error("timeout must be finite and positive")
    out = a.out.resolve()
    if out.exists():
        p.error(
            "Output directory already exists; use a fresh path. Existing evidence was not changed."
        )
    out.mkdir(parents=True)
    start = time.monotonic()
    deadline = start + a.timeout
    raw = None
    request = None
    stage = "input"
    try:
        raw = a.input.read_bytes()
        (out / "request.json").write_bytes(raw)
        request = strict_json(raw)
        request_contract(request)
        stage = "source_integrity"
        count = verify_payload(a.release)
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            result = dict(
                status="UNRESOLVED",
                accepted=False,
                message="Time budget exhausted before numerical work.",
                stage="deadline",
                next_action="Record a new attempt with an explicitly larger resource budget; targets remain unchanged.",
            )
        else:
            stage = "solver"
            reserve = min(1.0, remaining / 10)
            worker_budget = max(0.000001, remaining - reserve)
            command = [
                sys.executable,
                str(a.release.resolve() / "run_graph.py"),
                "--input",
                str(out / "request.json"),
                "--out",
                str(out / "solver_run"),
                "--timeout",
                str(worker_budget),
            ]
            process = subprocess.Popen(
                command,
                cwd=a.release.resolve(),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                start_new_session=True,
            )
            try:
                stdout, stderr = process.communicate(
                    timeout=max(0.000001, deadline - time.monotonic())
                )
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                stdout, stderr = process.communicate()
                result = dict(
                    status="UNRESOLVED",
                    accepted=False,
                    message="Monitored attempt exceeded its wall-clock work budget; partial files are rejected.",
                    stage="deadline",
                    next_action="Preserve evidence; decide whether a new resource budget is justified.",
                )
            else:
                stage = "evidence_check"
                path = out / "solver_run/result.json"
                if not path.is_file():
                    result = dict(
                        status="EXECUTION_ERROR",
                        accepted=False,
                        message="Solver finished without an authoritative result.json.",
                        solver_exit_code=process.returncode,
                        next_action="Inspect solver_stderr.log; no partial result is accepted.",
                    )
                else:
                    result_raw = path.read_bytes()
                    record = strict_json(result_raw)
                    result = classify(request, record, digest(raw), process.returncode)
                    result["solver_result_sha256"] = digest(result_raw)
            (out / "solver_stdout.log").write_text(stdout)
            (out / "solver_stderr.log").write_text(stderr)
            if time.monotonic() > deadline:
                result = dict(
                    status="UNRESOLVED",
                    accepted=False,
                    message="Work budget expired before monitored acceptance completed.",
                    stage="deadline",
                    next_action="Keep the target; review resource requirements in a new attempt.",
                )
        result["verified_release_files"] = count
    except Violation as exc:
        result = dict(
            status="SOURCE_INTEGRITY_ERROR"
            if stage == "source_integrity"
            else "CONTRACT_VIOLATION",
            accepted=False,
            message=str(exc),
            issues=[exc.issue],
            next_action="Restore the pinned v1 source or investigate this attempt. Do not accept its output.",
        )
    except (ValueError, KeyError, TypeError, OverflowError, OSError) as exc:
        result = dict(
            status="INVALID_INPUT" if stage == "input" else "EXECUTION_ERROR",
            accepted=False,
            message=repr(exc),
            stage=stage,
            next_action="Correct input or investigate saved evidence; no guarantee is claimed.",
        )
    except Exception as exc:
        result = dict(
            status="EXECUTION_ERROR",
            accepted=False,
            message="Unexpected monitor failure: " + repr(exc),
            stage=stage,
            next_action="Preserve evidence and investigate the monitor. No result is accepted.",
        )
    result.update(
        monitor_version=POLICY["version"],
        policy=POLICY,
        input_sha256=digest(raw) if raw is not None else None,
        requested_work_budget_seconds=a.timeout,
        work_elapsed_seconds=time.monotonic() - start,
        monitor_source_sha256=digest(Path(__file__).read_bytes()),
        scope="Consistency/provenance monitor; does not independently recompute integral enclosures or certify implementation correctness. Final report writing is outside the work timer.",
    )
    (out / "contract.json").write_text(json.dumps(result, indent=2) + "\n")
    print("[" + result["status"] + "] " + result["message"])
    print("Record: " + str(out / "contract.json"))
    return 0 if result["accepted"] else 1 if result["status"] == "UNRESOLVED" else 2


if __name__ == "__main__":
    raise SystemExit(main())
