# Milestone 8: execution/reference harness

The new harness implements the already registered study. Solver files and milestone-7 inputs/criteria are unchanged. This milestone builds and qualifies the machinery; it does not claim completion of the broader study.

- [Execution and reference details](Execution%20and%20Reference%20Details.md): independence, status semantics, deadlines, measured diagnostics and cost scope.
- `harness_registration.json`: code/protocol seal created before the first registered attempt.
- `source_snapshot/`: frozen source and qualification tests.
- `tests.log`, `tests_replay.log`: working/frozen test evidence.
- `qualification/`: first selected low-band anchor batch, nine declared spatial attempts.
- `qualification_replay/`: frozen-copy replay of that batch.
- `audit_results.json`: hash, decision and replay checks. Timing differences are excluded from mathematical replay equality.

The analytical reference formulas do not consume computed roots or eigenfunctions. The shared pi-enclosure primitive and measured quadrature limits are disclosed. Mixed-graph FEM is diagnostic. A path has a separate reflected-wave reference; other graphs are not assigned an exact wave oracle for the new data.

From the root, with pinned solver dependencies installed:

```sh
python -m unittest discover -s tests -v
python -m study_harness.runner seal
python -m study_harness.runner run --mode qualify --out outputs/solver_milestone_8/qualification
```

A different existing seal or result is refused. Use explicit resume for matching completed attempts, or a new output directory for a separately recorded replay. Do not edit sealed code and then continue the same batch.

Full study commands, for later execution, are:

```sh
python -m study_harness.runner run --mode spatial --out outputs/broader_study/spatial
python -m study_harness.runner run --mode wave --spatial-dir outputs/broader_study/spatial --out outputs/broader_study/wave
python -m study_harness.runner run --mode timing --out outputs/broader_study/timing
```

Run these sequentially and inspect any pause before proceeding. All cases and methods are selected by default in those modes. The registered 120-second deadline is enforced per attempt. A whole-study runtime or universal successful result is not promised. Independent review remains pending.
