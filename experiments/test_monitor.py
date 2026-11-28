"""False-acceptance, provenance, refusal and actual end-to-end monitor tests."""
import copy, json, subprocess, sys, tempfile, unittest
from pathlib import Path
import monitor

HERE = Path(__file__).resolve().parent


def case(name="star"):
    p = monitor.RELEASE / "validation/extracted_runs" / name
    raw = (p / "input.json").read_bytes()
    return (
        json.loads(raw),
        json.loads((p / "result.json").read_text()),
        monitor.digest(raw),
    )


class MonitorTests(unittest.TestCase):
    def test_saved_examples_have_consistent_algebra(self):
        for name in ["star", "pumpkin", "tadpole", "circle_spatial"]:
            req, result, sha = case(name)
            r = monitor.classify(req, result, sha, 0)
            self.assertEqual(r["status"], "ACCEPTED", (name, r))

    def test_reject_too_small_claimed_raw_bound(self):
        req, r, sha = case()
        r["spatial"]["groups"][0]["raw_subspace_distance_upper_exact"] = "0"
        v = monitor.classify(req, r, sha, 0)
        self.assertEqual(v["status"], "CONTRACT_VIOLATION")
        self.assertEqual(v["issues"][0]["code"], "raw_transfer_bound_too_small")

    def test_reject_bound_exceeding_target_even_with_success_flag(self):
        req, r, sha = case()
        r["spatial"]["groups"][0]["raw_subspace_distance_upper_exact"] = "1/1000000"
        self.assertEqual(
            monitor.classify(req, r, sha, 0)["issues"][0]["code"],
            "raw_span_target_not_met",
        )

    def test_reject_removed_actual_modes_with_old_metadata(self):
        req, r, sha = case()
        r["spectrum"]["blocks"].pop()
        self.assertEqual(
            monitor.classify(req, r, sha, 0)["status"], "CONTRACT_VIOLATION"
        )

    def test_reject_missing_groups(self):
        req, r, sha = case()
        r["spatial"]["groups"].pop()
        self.assertEqual(
            monitor.classify(req, r, sha, 0)["status"], "CONTRACT_VIOLATION"
        )

    def test_reject_forged_boundary_count(self):
        req, r, sha = case()
        r["spatial"]["coverage_boundaries"][1]["certificate"]["positive_count"] += 1
        self.assertEqual(
            monitor.classify(req, r, sha, 0)["issues"][0]["code"],
            "group_count_mismatch",
        )

    def test_reject_overstated_gap(self):
        req, r, sha = case()
        r["spatial"]["groups"][0]["outside_gap_lower_exact"] = "1000000"
        self.assertEqual(
            monitor.classify(req, r, sha, 0)["issues"][0]["code"], "gap_overstated"
        )

    def test_reject_undersized_eigenvalue_radius(self):
        req, r, sha = case()
        r["spatial"]["groups"][0]["eigenvalue_radius_upper_exact"] = "0"
        self.assertEqual(
            monitor.classify(req, r, sha, 0)["issues"][0]["code"],
            "eigenvalue_radius_too_small",
        )

    def test_reject_wave_bound_that_omits_residual(self):
        req, r, sha = case()
        r["wave"]["uniform_graph_L2_bound_exact"] = "0"
        self.assertEqual(
            monitor.classify(req, r, sha, 0)["issues"][0]["code"], "wave_bound_not_met"
        )

    def test_reject_changed_horizon(self):
        req, r, sha = case()
        r["wave"]["time_horizon_exact"] = "1"
        self.assertEqual(
            monitor.classify(req, r, sha, 0)["issues"][0]["code"],
            "wave_request_mismatch",
        )

    def test_reject_input_or_source_mismatch(self):
        for field in ["input_sha256", "source_manifest_sha256"]:
            req, r, sha = case()
            r[field] = "wrong"
            self.assertEqual(
                monitor.classify(req, r, sha, 0)["issues"][0]["code"],
                "provenance_mismatch",
            )

    def test_nonzero_exit_never_accepts(self):
        req, r, sha = case()
        self.assertEqual(
            monitor.classify(req, r, sha, 1)["status"], "CONTRACT_VIOLATION"
        )

    def test_missing_evidence_and_unknown_status_fail_closed(self):
        req, r, sha = case()
        del r["spatial"]
        self.assertEqual(
            monitor.classify(req, r, sha, 0)["status"], "CONTRACT_VIOLATION"
        )
        self.assertEqual(
            monitor.classify(req, dict(accepted=False, status="invented"), sha, 0)[
                "status"
            ],
            "CONTRACT_VIOLATION",
        )
        self.assertEqual(
            monitor.classify(req, [], sha, 0)["status"], "CONTRACT_VIOLATION"
        )

    def test_normal_refusal_is_not_a_contract_violation(self):
        req, _, sha = case()
        r = monitor.classify(
            req,
            dict(
                accepted=False,
                status="coverage_unresolved",
                reason="mesh budget exhausted",
            ),
            sha,
            1,
        )
        self.assertEqual(r["status"], "UNRESOLVED")
        self.assertFalse(r["accepted"])

    def test_invalid_input_and_execution_error_differ(self):
        req, _, sha = case()
        self.assertEqual(
            monitor.classify(req, dict(accepted=False, status="invalid_input"), sha, 1)[
                "status"
            ],
            "INVALID_INPUT",
        )
        self.assertEqual(
            monitor.classify(
                req, dict(accepted=False, status="unexpected_error"), sha, 1
            )["status"],
            "EXECUTION_ERROR",
        )

    def test_no_tolerance_relaxation(self):
        req, _, _ = case()
        req["settings"] = {"raw_span_bound_target": "1e-6"}
        with self.assertRaises(ValueError):
            monitor.request_contract(req)
        req, _, _ = case()
        req["wave"]["rtol"] = 1e-6
        with self.assertRaises(ValueError):
            monitor.request_contract(req)

    def test_duplicate_json_keys_are_rejected(self):
        with self.assertRaises(ValueError):
            monitor.strict_json('{"cutoff":1,"cutoff":2}')

    def test_payload_modification_is_detected(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            f = root / "source.py"
            f.write_text("original")
            raw = json.dumps(
                dict(files={"source.py": monitor.digest(f.read_bytes())})
            ).encode()
            (root / "MANIFEST_SHA256.json").write_bytes(raw)
            self.assertEqual(monitor.verify_payload(root, monitor.digest(raw)), 1)
            f.write_text("changed")
            with self.assertRaises(monitor.Violation):
                monitor.verify_payload(root, monitor.digest(raw))

    def execute(self, request, timeout=120.0):
        with tempfile.TemporaryDirectory() as t:
            folder = Path(t)
            inp = folder / "request.json"
            inp.write_text(json.dumps(request))
            out = folder / "run"
            p = subprocess.run(
                [
                    sys.executable,
                    str(HERE / "monitor.py"),
                    "--input",
                    str(inp),
                    "--out",
                    str(out),
                    "--timeout",
                    str(timeout),
                ],
                capture_output=True,
                text=True,
                timeout=130,
            )
            return p.returncode, json.loads((out / "contract.json").read_text())

    def test_real_star_wave_is_accepted(self):
        req, _, _ = case()
        code, r = self.execute(req)
        self.assertEqual((code, r["status"]), (0, "ACCEPTED"), r)

    def test_real_search_budget_refusal_is_unresolved(self):
        req, _, _ = case()
        req["settings"] = {"max_discovery_evaluations": 1}
        code, r = self.execute(req)
        self.assertEqual((code, r["status"]), (1, "UNRESOLVED"), r)

    def test_real_tiny_deadline_rejects_partial_outputs(self):
        req, _, _ = case()
        code, r = self.execute(req, 0.000001)
        self.assertEqual((code, r["status"]), (1, "UNRESOLVED"), r)
        self.assertFalse(r["accepted"])

    def test_real_contracted_path_and_disconnected_loops(self):
        graphs = [
            [
                dict(id="a", start=0, end=1, length=0.5),
                dict(id="b", start=1, end=2, length=0.5),
            ],
            [
                dict(id="a", start=0, end=0, length=1.0),
                dict(id="b", start=1, end=1, length=2.0),
            ],
        ]
        for edges in graphs:
            req = dict(
                model=monitor.POLICY["model"], edges=edges, cutoff=10.210176124166829
            )
            code, r = self.execute(req)
            self.assertEqual((code, r["status"]), (0, "ACCEPTED"), r)

    def test_existing_output_directory_is_preserved(self):
        with tempfile.TemporaryDirectory() as t:
            folder = Path(t)
            keep = folder / "keep"
            keep.write_text("original")
            code = subprocess.run(
                [
                    sys.executable,
                    str(HERE / "monitor.py"),
                    "--input",
                    "missing",
                    "--out",
                    str(folder),
                ],
                capture_output=True,
                text=True,
            ).returncode
            self.assertNotEqual(code, 0)
            self.assertEqual(keep.read_text(), "original")


if __name__ == "__main__":
    unittest.main()
