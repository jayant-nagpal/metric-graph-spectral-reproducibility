# Harness version 1: execution and reference details

This implements the milestone-7 protocol without changing its graphs, bands, methods, requested bounds or budgets. The solver modules remain byte-identical to the registered milestone-6 implementation. The new code is in study_harness, separate from the solver. Independent mathematical/code review is still pending.

## Reference construction

Analytical modes use independently coded common/contrast channels, global path/cycle coordinates, tadpole integer/half-integer/loop channels and the two-loop flower families. Every frequency family must agree with the frozen manifest. High-degree contrast vectors use the explicit Helmert basis. Disconnected modes have zero values outside their component. Canonical shape functions are pulled back by x -> L-x for coordinate reversal. The reference does not read the spectral vertex matrix, singular vectors or numerical roots to construct itself.

Bounded pi arithmetic is shared with the validation module. Thus analytical formulas are independent of discovery, but the entire arithmetic implementation is not independent. Function norms, subspace distances, coordinate invariance and FEM comparisons are measured diagnostics. They are never labelled interval certificates.

The stable subspace metric is ||QB - QE(QE^T QB)||_2 after weighted QR, with a separate sampled-rank check. It avoids subtracting a singular value close to one from one. References are integrated with the registered composite Gauss rules. A sampled discrepancy beyond an asserted bound uses a diagnostic allowance of ten quadrature changes plus 1e-10. This allowance is a secondary reference-check safeguard, not the solver's acceptance threshold and not a rigorous quadrature-error bound.

A scaled frequency mismatch or disjoint analytical eigenvalue enclosure is retained. A valid reference interval that only partly overlaps an asserted interval is inconclusive rather than proof of contradiction. Zero-mode dimension is compared with a separately traversed component count.

Mixed-graph FEM uses its own node enumeration and cell loops, never coverage.py's assembly. It computes 4/8/16-cell-per-edge consistent-mass generalized eigenproblems and refinement diagnostics. Its upper count is left unknown when the omitted-index condition is unavailable. It does not use the dense floating eigenvalues as proved enclosures.

The path wave reference uses actual piecewise input functions, even reflection at the two Neumann endpoints and d'Alembert's formula. Constant edgewise velocities are integrated with a periodic primitive. This handles nonzero mean velocity and multiple traversals. Norm comparisons use rounded corrected samples and numerical quadrature, so their stability is separately reported. Other graph/data pairs do not receive an invented independent time-solution oracle.

## Execution and stage reporting

One child process is owned by the parent at a time. The parent starts a separate process group, records wall time, terminates that group at the registered deadline and refuses partial results. Atomic stage files identify the last reached stage. Logs, requests, raw worker results and parent-classified results are preserved.

Discovery and the legacy shared recovery remain a combined call. The harness explicitly performs the same independent count afterward, followed by spatial assurance, rather than hiding that count inside discovery. This makes count failures separately visible without altering the proposed roots, recovery or count arithmetic. Known recovery exception messages classify recovery failures. The original exception text and combined stage are retained, so no unsupported finer location is claimed.

Wave qualification may reuse an accepted, hash-checked spatial record. The reuse is explicit and is not a fresh end-to-end timing. Missing spatial prerequisites are setup errors. Existing unresolved spatial outputs produce visible blocked wave tasks and cannot be silently overwritten. Fresh timing attempts rebuild the entire workflow.

Full spatial group certificates, mode coefficients and exact wave-decision fields are saved. The wave bound/scale/target algebra is recomputed before saving a successful status. Saved modal coefficients allow replay of the same corrected mathematical field. Rounded field samples remain distinct from interval samples.

## Failure and reference handling

An unresolved solver output can disagree with an exact reference because the solver already declined to accept it. The diagnostic label unresolved_output_reference_mismatch records that expected distinction and retains the reason. It does not become a successful result, and it does not by itself halt other declared cases.

A contradiction with an asserted enclosure, a disagreement for accepted output, an inconsistency in the reference's own registered channel formulas, or an unexpected exception pauses the batch for investigation. These cases are not downgraded merely because another stage was unresolved. A conservative wave bound that fails its target is recorded as wave_bound_not_established. It does not prove the actual field is inaccurate.

## Timing and provenance

The parent deadline includes startup and output writing. Stage/solver timings start inside the worker and exclude process imports and final JSON serialization. Data preparation is recorded separately and excluded from solver totals, as required by the protocol. Parent wall time remains available so these costs are not concealed. Reference work happens in separate, sequential attempts and is not charged as solver time.

Timing summaries exclude warm-ups, retain unsuccessful repetitions and mark a three-repeat comparison eligible only when all three outputs resolve and their references are checked. No speed ratio is generated from incomplete runs. Qualification timings are diagnostics, not the registered repeated performance study.

Every attempt is tied to a sealed source/protocol hash and an exact request fingerprint. Original registration hashes are checked before sealing and execution. Saved prerequisite artifacts are hash-checked. Results may only be reused through explicit resume with matching requests/source hashes. Existing or incomplete attempts are preserved. Solver-source changes require the version/amendment process, not silent edits during a run.

The qualification mode selects the three original base graphs in their registered low bands, nine attempts across three methods. It does not additionally include their later orientation variants. Full spatial mode retains all 80 points per method. This selection is reported explicitly in run_summary.json. The entire broader study is never labelled complete by finishing a selected batch.

## Checks and remaining limits

The harness checks analytical function orthonormality across all 33 reference graphs, including high-band 32-edge cases, deliberately missing/duplicated/shifted modes, orientation pullback, independent FEM on a path/circle, a nonzero-velocity reflected wave, certificate algebra, timeouts, unexpected exits and blocked-output preservation. These are self-authored qualification tests, not external review or a new general reliability theorem.

The frozen source bundle and raw qualification records support reproducibility. Independent proof/code review, the full declared study and analysis of its eventual outcomes remain outstanding. The published Poisson discrepancy and fractional-time extension retain their earlier separate status.
