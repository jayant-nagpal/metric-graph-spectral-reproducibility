# Milestone 7: broader study predeclared

Preparation only. No new solver experiments or performance results are claimed.

- [Study protocol](Study%20Protocol.md): questions, graph families, references, acceptance criteria, budgets, reporting and amendment rules.
- `study_manifest.json`: 36 base graphs, 80 spatial points per method, 48 wave points per method and 12 timing points per method. Includes exact stored input values and analytical frequency-family specifications.
- `prepare_study.py`: standard-library-only input builder and structural validator. It never imports the solver. Refuses to overwrite a different existing manifest.
- `preparation_checks.json`: manifest counts and preparation status, not solver pass rates.
- `registration_sha256.json`: protocol/input/solver-source hashes, not an external preregistration service.
- `source_snapshot/`: frozen preparation documents and current solver/tests for reproducibility. No experiment outputs are included as new results.

Thirty-three base graphs have analytical frequency formulas. Three mixed graphs require separate floating FEM reference checks, explicitly diagnostic. A wave residual certificate is not an exact wave oracle for every graph/data pair. See the protocol for these distinctions.

To reproduce the preparation, from the workspace or frozen root:

```sh
python outputs/solver_milestone_7/prepare_study.py
```

Next: implement and validate the protocol's execution/reference harness, freeze it before running, then begin the analytical-anchor qualification batch. Independent mathematical/code review is still pending. The current 41 solver test methods belong to milestone 6; no solver changes were made during preparation.
