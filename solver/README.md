# Metric graph spectral solver v1.0.0

Locked scientific prototype, 22 November 2026. This release freezes the current H spatial workflow, exact arithmetic optimizations and verified quadrant reduction. It is not Brio's executable, a proof of publication novelty, or an independently reviewed/formally verified program. Random-graph results are not yet part of v1 validation.

## What it solves

The fixed scalar unweighted operator A=-d²/dx² on finite undirected metric multigraphs with positive finite lengths. All vertex values are continuous and outward derivatives sum to zero. Leaves are Neumann. Loops contribute two endpoint incidences, parallel edges stay distinct and disconnected components each contribute a constant zero mode. Isolated vertices have no edge-L2 state in this input format. Coordinates may be reversed; they do not represent physical directed transport.

Compute a requested finite band 0<k<K with lambda=k², multiplicity-aware numerical eigenfunctions and spatial error checks. Optionally solve u_tt+A u=0 with supported real polynomial/finite-trigonometric initial expressions and verify a graph-L2 error bound over [0,T]. Resource limits can produce an unresolved result. Arbitrary graph completion, arbitrary data, alternate vertex laws, potentials, nonlinear/fractional PDEs and universal machine precision are not promised. Gaussian callables in older APIs do not receive this release's complete verified-wave status.

## Quick start on Jay's Mac

From this extracted release folder, use the already tested Python environment:

```sh
/Users/jnagpal/anaconda3/bin/python verify_release.py
/Users/jnagpal/anaconda3/bin/python run_graph.py --input examples/star.json --out runs/star_01 --timeout 120
/Users/jnagpal/anaconda3/bin/python run_graph.py --input examples/pumpkin.json --out runs/pumpkin_01 --timeout 120
/Users/jnagpal/anaconda3/bin/python run_graph.py --input examples/tadpole.json --out runs/tadpole_01 --timeout 120
```

A completed wave run prints `spatial_and_wave_resolved; accepted=True`. A spatial-only run prints `spatial_only_resolved; accepted=True`. Both exit0. Unresolved/deadline outputs have accepted=False and exit1. Missing files, invalid release hashes or command-line usage may exit with an error. Never treat a leftover `_worker_result.json` or sample file as accepted evidence: read `result.json`.

Always choose a new output folder. Runs do not overwrite previous evidence. The parent enforces one worker deadline covering graph construction, discovery, recovery, checking, projection, wave verification and requested samples, including worker startup. Source-hash verification and copying the input occur before that worker timer. `parent_wall_seconds` records the broader attempt after creating the output directory.

## Portable environment

Recorded versions: Python3.11.7, NumPy1.26.4, SciPy1.11.4, mpmath1.3.0, Matplotlib3.8.0. Package versions and the tested Python version identify the scientific environment, not a claim that these are the latest versions. BLAS/platform differences can change timings, rounded modes and bases inside repeated eigenspaces.

With an installed Python3.11, create a separate environment:

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r metric_graph_solver/requirements-visual.txt
.venv/bin/python verify_release.py
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python -m metric_graph_solver.visual_check --out runs/textbook_01
```

The plotting command freshly recomputes the three examples and produces `report.html`, PNG/PDF figures, JSON certificates and NPZ arrays. It needs Matplotlib; the non-plotting runner needs only requirements.txt. Tests include preserved thin historical fixtures so old seals can be checked without access to Jay's workspace. The source hashes protect against accidental changes; this is not a digital signature or a mathematical proof.

## Inputs and settings

Use the bundled JSON examples as the schema. `edges` contains unique id, start/end vertex labels and a positive numerical length. Vertex labels are integers or strings. Numeric lengths and cutoff become binary64 values; these exact supplied floating values define the computational graph. Their difference from intended symbolic lengths is not automatically included in the error bound.

Optional `wave` contains displacement/velocity for every edge, horizon, absolute/relative tolerance and requested sample times. Data are polynomial coefficients in increasing power order, plus sine/cosine pairs [amplitude,frequency]. Rational strings such as `"1/5"` remain exact rational values. The example frequency strings encode the original binary64-pi parameters exactly, not symbolic true pi. Unknown keys/backends are rejected by this runner. No input is silently made mean-zero or vertex-compatible.

Primary backend: `phase_adaptive`. `rcond_10` and `rcond_100` are our labelled reconstructions with common recovery/verification, not the authors' code. Degree-two contraction is applied on the primary route only when its exact total lengths remain binary64-representable. Other cases delegate the preserved unreduced route. Future results must record the selected path; not every case exercises every fallback.

Defaults: scaled frequency-window target2e-10, phase precisions60/90 decimal digits, maximum20,000 discovery eigensolves, recovery diagnostic tolerance1e-8, coverage budget4096 cells/five refinements, group gap1e-5 in scaled frequency, rational Taylor target1e-42/256 terms, raw spatial span bound1e-8. A narrow discovery window is not a certified frequency error. A small recovery residual alone is not acceptance. Optional settings overrides must be recorded and change the experiment; see the algorithm description.

## Outputs

`input.json` preserves the exact request. `result.json` records status, graph/input/source hashes, selected verifier, stage times, full spatial certificate and returned frequencies/coefficient blocks. Coefficient rows alternate (sine,cosine) for each edge; columns are numerical eigenfunctions. Zero modes precede positive blocks in the frequency/projection arrays. Repeated eigenvalues allow basis rotations, so compare whole eigenspaces rather than individual coefficient signs.

For wave runs it also saves displacement/velocity projections, corrected edge expressions with exact rational enclosure endpoints and the full wave certificate. `samples.npz` contains ordinary rounded samples if requested. Load it with `numpy.load(path, allow_pickle=False)`. These are not pointwise true-solution error certificates.

The uniform wave target is atol+rtol*(||f||+T||g||), using a fixed initial-data scale. Acceptance compares exact rational endpoints. The bound concerns the vertex-conforming corrected mathematical reconstruction for the specified expressions, not arbitrary uncertain geometry, symbolic pi or every rounded sample. A spatial certificate alone is not a full PDE certificate. Group enclosures need not separate close eigenvalues or prove exact degeneracy.

## Reproduce the optimization comparison

The archived before/after source and original fixed pilot are included under benchmarks/quadrant. Both phase discovery and the Brio-style reconstruction receive the arithmetic change. Use a fresh directory:

```sh
python benchmarks/quadrant/compare.py --out runs/quadrant_comparison_01
```

The runner checks archived hashes, uses one BLAS thread, rotates condition order and runs one warmup plus three measured attempts per graph/version/backend under120-second worker deadlines. It writes timing ranges and checks unchanged numerical modes/projections. Mathematical certificate values may differ across versions because internal evaluation changes. Numerical reference containment and all requested targets must pass. The saved evidence in validation/pre_release records the original observations; reproduce the experiment, not exact wall-clock numbers.

## How this relates to Brio

The edgewise representation, vertex matrix, SVD recovery, graph normalization and modal evolution follow the same spectral foundation. Our primary root search uses adaptive phase counts rather than rcond minimization. Independent rational counts, eigenspace error bounds, full-wave verification and refusal are additional layers. The comparison baseline substitutes declared scan/minimizer/rank choices where a unique author executable is unavailable. It is therefore not a word-for-word execution of their software.

See docs/algorithm.tex and docs/algorithm.pdf for the paper-style description, settings and run protocol. The proof notes in docs are working arguments requiring independent review. Existing arbitrary-graph mathematical formulation must not be described as demonstrated reliability on every graph. No general speed or precision superiority over Brio is claimed.

## Release qualification

The self-contained suite passes126 test methods:119 solver regression methods plus seven runner checks. Fresh star, pumpkin and tadpole graph-file runs all return spatial_and_wave_resolved with ten directions, matching the frozen pilot modes/projections. A one-loop spatial-only run, extracted-archive checks and the regenerated textbook report are recorded in validation. These are implementation checks, not an independent mathematical review.

## Version rule

MANIFEST_SHA256.json fixes this release's recorded files. Generated runs and validation logs are outside the source seal. Do not edit sealed files to improve a future result. Any numerical change after v1 needs a separately identified revision. The planned random graph will be generated outside the source tree with a recorded seed/topology/length list and run against this exact release.
