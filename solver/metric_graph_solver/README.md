# Metric-graph spectral solver

This is an experimental, rerunnable solver for the fixed scalar Kirchhoff–Neumann graph Laplacian `A = -d²/dx²`. Its primary equation is `u_tt + A u = 0`. The auxiliary problem is `A u = F`, with zero mean on each connected component. It uses the common spatial model developed in Section 4 of the draft.

The implementation now connects every stage of a **finite-band** solve. It does **not** yet give a certified approximation of an arbitrary infinite-series solution.

## Run

From `/Users/jnagpal/Documents/Codex/2026-10-12/you`:

```sh
/Users/jnagpal/anaconda3/bin/python -m unittest discover -s tests -v
/Users/jnagpal/anaconda3/bin/python -m metric_graph_solver.benchmarks
/Users/jnagpal/anaconda3/bin/python -m metric_graph_solver.assurance_benchmarks
/Users/jnagpal/anaconda3/bin/python -m metric_graph_solver.stopping_benchmarks
/Users/jnagpal/anaconda3/bin/python -m metric_graph_solver.stress_benchmarks
```

Tested environment: Python 3.11.7, NumPy 1.26.4, SciPy 1.11.4 and mpmath 1.3.0. No additional installation was needed on this machine. A version snapshot is in requirements.txt. mpmath is used for local close-mode recovery.

The second command writes diagnostics, eigenfunction coefficients, projected data, wave samples and Poisson samples into `outputs/solver_milestone_1`. It discovers the frequencies without receiving the analytical answers. It then compares with the exact answers.

The third command records draft-derived worked-solution checks, independent rational coverage counts, close-mode stress tests and infinite-series wave/Poisson tail checks in `outputs/solver_milestone_2`. See that folder's Mathematical Assurance.md for the proof, source roles and limitations.

The fourth command exercises the new residual-based whole-wave stopping rule for explicit real polynomial/trigonometric data. It writes `outputs/solver_milestone_3/stopping_results.json`. The proof and input/output scope are documented beside that report.

The fifth command tests broader topologies, extreme length partitions, close groups and long horizons. It writes `outputs/solver_milestone_4/stress_results.json`. Each milestone folder records its particular source revision. Later defaults can change numerical results on a rerun; implementation digests distinguish these revisions.

## Spatial eigenvalue and subspace assurance

`certify_spatial(spectrum)` independently checks the whole-band and group counts, corrects the mode shapes into the operator domain and encloses exact group eigenvalues using residual, Gram and outside-gap bounds. It also bounds the graph-L2 distance of the **raw numerical mode span** from the true invariant subspace by accounting for the correction. This avoids applying operator-domain theorems to raw functions that only approximately satisfy vertex conditions.

Each group reports rational eigenvalue/frequency intervals, corrected-space principal-angle bounds and raw-space distance bounds. A group may contain several distinct eigenvalues. Counts, rank or gap failures remain unresolved. Bounds may be conservative. These are spatial guarantees under the specified graph model, not proofs of exact multiplicity, Euclidean coefficient-vector equality or formal verification. See the complete milestone-4 proof before using them in a different temporal problem.

The default groups neighbouring windows within 1e−5 in scaled frequency; `cluster_gap` can change this. Grouping is a practical choice, while the independent counts and residual inequalities determine validity. Tight single-root groups may exceed the coverage budget.

## Verified stopping for explicit real expressions

This route corrects small mode endpoint mismatches with cubic Hermite polynomials, then bounds the error of the **corrected reconstruction** directly from initial mismatch and the wave-equation residual. It does not assume exact numerical eigenvectors or silently drop an unknown eigenspace term. The ordinary spectral backend and its independent coverage check remain.

For example, this exact rational quartic datum has infinitely many cosine modes:

```python
from fractions import Fraction as F
import numpy as np
from metric_graph_solver import Edge, Graph, EdgeData, solve_wave_verified

graph = Graph([Edge(f"e{j}", 0, j+1, 1.0) for j in range(3)])
f = {e.id: EdgeData(polynomial=(F(1,90), 0, F(-1,12), F(1,12), F(-1,48)))
     for e in graph.edges}
g = {e.id: EdgeData() for e in graph.edges}
result = solve_wave_verified(graph, f, g,
                            cutoffs=[3.25*np.pi, 6.25*np.pi],
                            time_horizon=1.0, atol=1e-5)
print(result.status)
print(result.history)
if result.status == "requested_accuracy_established":
    print(result.solution.evaluate_interval("e0", F(1,2), F(1,2)).report())
```

The first cutoff is insufficient; the second establishes the requested bound. The decision uses rational norm enclosures and a full residual inequality, not measured agreement with a reference solution. A reference is used separately to test the implementation.

`EdgeData` accepts real rational polynomial coefficients and finite `(amplitude, frequency)` sine/cosine terms. Float parameters mean their exact binary64 values. Arbitrary callables remain supported by `wave` but cannot receive this new verified status. The first validated implementation does not support complex data or uncertain/symbolic parameters.

The uniform graph-L2 target for horizon T is `atol + rtol*(||f|| + T*||g||)`, relative to a fixed **initial-data scale**, not the possibly vanishing instantaneous solution norm. With `rtol=0`, it is simply an absolute error target. Success concerns the lifted mathematical reconstruction on the specified graph. `evaluate_interval` supplies rational sample enclosures of that reconstruction. Ordinary `evaluate` samples are rounded and are not themselves interval-certified. An L2 error guarantee is not a pointwise true-solution error guarantee.

Statuses distinguish `requested_accuracy_established`, `schedule_exhausted_accuracy_not_established` and `unresolved`. A failed sufficient bound does not prove the actual error exceeds the target. Finite cutoff, coverage and Taylor budgets prevent endless refinement. See the milestone-3 proof before extending the method to other operators or time laws.

## Use the tadpole directly

The tail coordinate goes from the leaf to the junction. The loop starts and ends at the junction. Its length is 2 here, and the tail length is 1.

```python
import numpy as np
from metric_graph_solver import Edge, Graph, discover, wave

graph = Graph([
    Edge("tail", "leaf", "junction", 1.0),
    Edge("loop", "junction", "junction", 2.0),
])
spectrum = discover(graph, cutoff=3.25*np.pi)
f = {
    "tail": lambda x: np.cos(np.pi*x) + 2*np.cos(np.pi*x/2),
    "loop": lambda s: np.cos(np.pi*(s-1)) + np.sin(np.pi*s)
                      - np.cos(np.pi*(s-1)/2),
}
g = {"tail": lambda x: 0.0, "loop": lambda s: 0.0}
solution = wave(spectrum, f, g)
x = np.linspace(0, 1, 101)
values_on_tail = solution.evaluate("tail", x, time=0.4)
print(spectrum.report())
```

Each data callable receives the coordinate on its own edge. All edge IDs must be supplied. Complex-valued data are supported. The API returns complex arrays even when the data are real.

## What the solver does

1. Validate positive finite lengths and unique edge IDs. Find connected components. Preserve both endpoints of every loop and every parallel edge separately.
2. Scale lengths by the largest edge length. Construct the unitary scattering matrix. Edge orientation supplies coordinates, not physical directed transport.
3. Use aggregate endpoint phases to estimate the number of positive modes below each cut. Subdivide until every retained frequency window meets the requested width. Refuse resonant/ambiguous cuts or exhausted arithmetic/budgets. Require independent whole-band count agreement using exact rational FEM inertia and conforming bounds by default.
4. Refine inside each counted window. Recover its entire near-nullspace from the real edge matrix. Compare count with numerical rank and require separation from the discarded directions.
5. Normalize with the physical graph-L2 Gram matrix. Check continuity, outgoing flux, block normalization and cross-frequency graph orthogonality. Do not mix distinct-frequency modes to repair a bad Gram matrix.
6. Project displacement, velocity or forcing using adaptive quadrature. Handle each component's constant mode separately. Reject Poisson forcing incompatible with any component to the declared tolerance.
7. Apply every retained modal formula and reconstruct on every edge. Save the computed spatial data and actual solution samples in the benchmark run.

The inner product is `<v,u> = sum_e integral conjugate(v_e) u_e`. Thus projections are `<phi_j,f>`. A positive mode has time amplitude `f_j cos(k_j t) + g_j sin(k_j t)/k_j`. A zero mode has amplitude `f_j + t g_j`. Poisson amplitudes are `F_j/k_j²`, with the component constants chosen to be zero.

## Meaning of the tolerances and status

- `frequency_tolerance=2e-10` is an **absolute physical-frequency window width**, not a certified frequency error. Scaling converts it to the internal frequency coordinate.
- `recovery_tolerance=1e-8` bounds measured, dimensionless trace/flux residuals and Gram errors. For graph-normalized modes, traces are multiplied by `sqrt(length_scale)` and outgoing fluxes by `length_scale**1.5`. This is a declared diagnostic policy, not an error theorem.
- The phase-cut guard is `128 * machine_epsilon * matrix_dimension * max(1, phase_scale)`. The factor 128 is an engineering safety factor. It has not been proved to bound eigensolver error. The phase-count integer check cannot detect every wrong branch choice. Both checks are necessary diagnostics, not certification.
- The rank guard combines window width, the measured matrix derivative and a roundoff allowance. It is not a universal SVD cutoff or proof of multiplicity.
- At a refined candidate, discarded directions must be separated from its actual retained singular values plus a roundoff allowance. A broad discovery window is not used as a surrogate for that residual. Close neighbouring windows, or a shortest scaled edge below 1e−6, trigger local 60-digit recovery. These switches are engineering policies, not precision certificates.
- A multi-count window is labelled **numerical cluster; exact degeneracy unproved**. Its returned directions share an approximate frequency for finite-resolution reconstruction. Very close distinct roots can occupy that window. Tighten the window or obtain stronger analysis before interpreting it as an exact eigenspace. Long-time phase error can grow with time times frequency uncertainty.
- Quadrature estimates are reported separately. They are not rigorous bounds for arbitrary input functions, particularly unresolved oscillations or singularities.
- `compatibility_atol` is an absolute tolerance on each normalized constant-mode projection of the source. It has source units and must change appropriately when rescaling a problem. Acceptance includes the estimated quadrature error. The source is never silently mean-corrected.
- A successful call means the finite-band diagnostic gates and, by default, the independent whole-band count passed. `verify_coverage=False` explicitly opts out. `coverage_options` can set `max_cells`/`max_refinements`. The count proof covers the exact canonical input floats, using C=hmax/3, consistent-mass P1 bounds and rational inertia. It does not certify narrow windows or eigenfunctions. `ResolutionError` means no complete result is returned. There is no fallback that silently drops a troublesome window.

## Coverage and solution-error tools

`certify_band_count(graph, cutoff)` establishes a positive spectral count or refuses the request within its mesh budget. `check_coverage(spectrum)` additionally checks cumulative group boundaries and reports unresolved boundaries separately. A close-root boundary can require much more work than a whole-band count.

`audit_projection(spectrum, data)` directly estimates the graph-L2 error in reconstructing input data using independently refined quadrature. `wave_tail_bound` and `poisson_tail_bound` supply conditional exact-tail inequalities from caller-justified regularity/norm bounds. `wave_error_budget` keeps the tail, frequency and quadrature terms separate and leaves the total unknown while spatial eigenspace error is unbounded. See Mathematical Assurance.md before treating any indicator as a bound.

The generic `wave_error_budget` remains an indicator report and does not automatically consume a spatial certificate. Use the separate verified whole-wave route for its supported data class. Do not silently replace a missing total bound in the generic route with unrelated bounds.

## What has been tested

Exact star, pumpkin, tadpole, circle and disconnected star-plus-circle examples use **all modes** in `0 < k < 3.25*pi`, plus their component constants. Nonzero complex displacement and velocity exercise every retained direction. Independent Gauss–Legendre integration checks graph norms, eigenspace projections and wave errors at four times. Poisson data are manufactured from the same analytical modes. These finite-mode examples have no true omitted tail.

Other tests cover length rescaling, orientation reversal, a perturbed pumpkin, invalid inputs, incompatible component means, resonant cutoffs, exhausted discovery budgets and requests below the arithmetic resolution. An unequal-length graph containing a loop and parallel edges is cross-checked against an independently assembled consistent-mass P1 finite-element problem. Evaluated FEM brackets are floating-point cross-checks, not validated enclosures.

## Remaining work before general reliability claims

Finer individual resolution inside certified close groups, broader conditioning/input-uncertainty and topology tests, independent proof/code review, broader verified input representations and fair total-cost comparison with a clearly identified Brio baseline. Spectral group assurance and a full residual-based wave stopping rule are now implemented under their stated assumptions; arbitrary-callable and Poisson routes retain their earlier limitations. General reliability and superiority remain unestablished. No speed, novelty or universal-precision claim is made.

The model accepts finite metric multigraphs with positive finite lengths, self-loops, parallel edges and disconnected edge-bearing components. Input support is broader than demonstrated numerical reliability. Potentials, weighted/directed operators, spatial fractional operators and time-dependent vertex conditions are outside this implementation. Spatial eigenpairs and data projections remain available for the co-author's later fractional-time work.

## Saved arrays

Each graph's `.npz` contains ordered physical `frequencies`, `edge_ids`, `edge_lengths`, `positive_edge_coefficients` with rows `(A_e0,B_e0,A_e1,B_e1,...)`, `zero_edge_values`, displacement/velocity projections and Poisson coefficients. Positive edge shapes are `A sin(k*x) + B cos(k*x)`. Component constants precede positive blocks in the ordered frequencies/projections. For edge ID `e0`, `e0_x`, `e0_wave` and `e0_poisson` contain samples. Wave samples have axes `(time, position)` and use `sample_times`. The companion JSON records frequency windows and cluster dimensions. Load with `numpy.load(path, allow_pickle=False)`.

## References and their roles

These are existing, previously verified project references. No new numerical performance result is attributed to them.

- Brio, Caputo and Kravitz (2022), *Spectral solutions of PDEs on networks*, Applied Numerical Mathematics 172, 99–117. [DOI](https://doi.org/10.1016/j.apnum.2021.09.021). Exact edge solutions, vertex matrix and spectral PDE construction. This code is our implementation, not the authors' unchanged software.
- Berkolaiko (2017), *An elementary introduction to quantum graphs*, Contemporary Mathematics 700, 41–72. [Author preprint](https://arxiv.org/abs/1603.07356). Standard vertex conditions, scattering formulation and graph examples. Graph support is established mathematics, not a novelty claim.
- Grieser (2013), *Monotone unitary families*, Proceedings of the American Mathematical Society 141, 997–1005. [DOI](https://doi.org/10.1090/S0002-9939-2012-11552-7). Monotone eigenphase framework. Its theory motivates discovery but does not certify our floating-point implementation.
- Arioli and Benzi (2018), *A finite element method for quantum graphs*, IMA Journal of Numerical Analysis 38, 1119–1163. [DOI](https://doi.org/10.1093/imanum/drx029). Independent variational discretization. The componentwise mean-zero treatment and the project's working enclosure derivation must be justified separately for the pure Neumann problem.
- [NIST DLMF 24.8.1](https://dlmf.nist.gov/24.8.E1). Verified Fourier/Bernoulli identity for the independent infinite-series reference. It supplies no performance claim.
- Georgoulis, Lakkis and Makridakis (2013), IMA Journal of Numerical Analysis 33(4), 1245–1264, [DOI 10.1093/imanum/drs057](https://doi.org/10.1093/imanum/drs057). Published prior work on reconstruction-based wave error control. Its Dirichlet FEM bounds are not directly transferred to our graph; the distinct Hermite-lift/propagator proof is written out in milestone 3. No novelty or benchmark-superiority inference.
- Davis and Kahan (1970), SIAM Journal on Numerical Analysis 7(1), 1–46, [DOI 10.1137/0707001](https://doi.org/10.1137/0707001), and Tropp's [Caltech Matrix Analysis notes](https://www.tropp.caltech.edu/notes/Tro22-Matrix-Analysis-LN.pdf), Lecture 11. Established subspace-angle context. Verification limits and our distinct graph count/residual/raw-transfer proof are recorded in milestone 4.

Details of the count identity and conditional FEM bounds remain in `outputs/alternative_routes/Phase Count - Working Derivation.md` and `outputs/alternative_routes/FEM Eigenvalue Bounds - Working Derivation.md`.

## Labelled comparison baseline (milestone 5)

`python -m metric_graph_solver.poisson_audit` audits the published pumpkin experiment against direct integration and a separate symmetry-based spectral calculation. `python -m metric_graph_solver.comparison_benchmarks` runs the predeclared eight-case comparison. Run tests and these experiments sequentially for timing interpretation. See outputs/solver_milestone_5 for the contract, raw evidence and limitations.

`baseline.discover_baseline` reconstructs the paper's rcond-scan strategy with explicitly documented local choices. It shares mode recovery and all downstream checks with phase-count discovery. It is not the authors' executable. Baseline recovery windows are not root certificates.

The rational coverage count now condenses each edge's private P1 interior with an integer Sturm recurrence and assembles an exact vertex Schur complement. It computes the same inertia and uses the same conforming bounds as before. The former full rational elimination is retained as a cross-check. Singular comparison blocks trigger refinement/refusal, not a guessed count.

## Proof audit (milestone 6)

See outputs/solver_milestone_6 for the assumption/proof/implementation map and independent-review checklist. The public coverage checker additionally rejects actual mode-dimension mismatch even with stale metadata. Wave certificates explicitly label coverage as stored discovery metadata, not revalidated by the wave-residual check. Forty-one test methods cover the current version. Independent review and general-reliability claims remain open.

## Visual check of the three main examples

Run `python -m metric_graph_solver.visual_check` from the project root. This
recomputes the current H spatial solve and complete ordinary-wave check for
star, pumpkin and tadpole benchmarks, then saves an HTML report, PNG/PDF plots,
JSON certificates and NPZ arrays in a fresh output folder. Plotting needs the
optional `requirements-visual.txt` dependencies. Jay's existing environment
already has them. `RUN THREE GRAPH CHECK.command` is a Mac launcher in the
project root. Detailed instructions and scope are in
`outputs/paper_focus_2026-11-20/Run the Three Graph Checks.md`.

This focused run uses nine positive directions and one constant per graph,
manuscript finite-mode displacement, zero velocity and time horizon 10. Its
current-version end-to-end results do not imply a broad H PDE qualification,
all-fallback coverage or superiority over Brio.
