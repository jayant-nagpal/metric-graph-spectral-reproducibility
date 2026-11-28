# Broader spatial study: version 1, declared before execution

18 November 2026. Status: input/protocol preparation complete, experiments not started. Independent mathematical/code review remains pending. The machine-readable study_manifest.json fixes graph records, binary64 lengths/cutoffs, reference frequency families, tasks and settings. The solver is unchanged from milestone 6.

## 1. Question and scope

For which of these declared graph, length-ratio and frequency-band cases does the existing pipeline establish complete spatial outputs and the requested supported wave bound within a fixed budget? How do the two explicitly reconstructed rcond baselines behave under the same output requirements?

This is a deterministic challenge set, not a random sample of all metric graphs. Its success fraction cannot estimate a population-wide reliability probability. Do not call a graph count, a close matrix residual, an observed error and a full solution bound the same result. Fractional-time evolution, different vertex laws, potentials, weighted/magnetic operators and uncertain input parameters are outside this study.

## 2. Fixed graph set: 36 base graphs

| Family | Cases | Purpose |
|---|---:|---|
| Original star, pumpkin and straight-tail/circular-loop tadpole | 3 | Preserve the manuscript's analytical anchors |
| Paths/cycles: 4, 16, 64 edges crossed with length ratios 1, 2^20, 2^40 | 18 | Separate added degree-two vertices from changed physics, test short edges and orientation |
| Equal stars/pumpkins with 8 or 32 edges | 4 | Test high degree and large repeated eigenspaces |
| Two-loop flowers: lengths 1 and binary64(1+delta), delta = 0, 1e-6, 1e-9, 1e-12 | 4 | Test exact repetition, close levels and unresolved clustering |
| Tadpole with each original edge split into 4 or 16 parts | 2 | Check invariance of the same tail-1/loop-2 model |
| Deterministic mixed loop/parallel/chord graphs on 8, 16, 32 vertices | 3 | Broader topology with separately assembled numerical references |
| Disconnected star-plus-circle and pumpkin-plus-tadpole | 2 | Check component constants and overlapping component spectra |

All records are explicit in the manifest. Short-edge families use powers of two to define their ratios exactly. Mixed graphs include canonical stored approximations to sqrt(2) and sqrt(3), and the reference problem uses those same stored lengths. No graph is changed after observing an outcome.

Each base graph has two physical cutoffs: K = binary64(c*pi/L_total), with c = 12.25 or 48.25. L_total is summed as an exact rational and converted as specified in prepare_study.py. The stored cutoff, not its ideal expression, defines the band. Neither a resonant nor difficult cutoff is silently moved. These approximately control band size by total length, not by a fixed number of distinct levels. Some low bands can be empty, notably a large equal star. Report these separately from successful nonempty bands.

Eight named cases also have a low-band variant reversing every coordinate and reversing edge order: star_3, pumpkin_3, tadpole, path_16_ratio_2p40, cycle_16_ratio_2p40, flower_delta_1em9, mixed_16 and disconnected_star_circle. Lengths/IDs are preserved. Fields transform by x -> L-x on reversed edges. Canonical edge indices stay attached to IDs for data definition. These are invariance checks, not eight independent graph samples.

Total: 80 spatial points per method, comprising 72 base graph-band points and eight variants. Run all three declared methods, giving 240 spatial attempts.

## 3. Spatial references and their limits

Thirty-three base graphs have independently specified analytical frequency families. The families are formulas, not roots extracted from the trial matrix. They are not supplied to discovery. Coincident families add multiplicities. Reference functions are constructed independently and compared as whole subspaces, using graph-L2 integration and orientation maps.

- A subdivided path has frequencies n*pi/L_total, simple. A cycle has 2n*pi/L_total, double. Degree-two continuity and Kirchhoff balance join global derivatives, proving subdivision invariance.
- An equal m-edge star of edge length L has n*pi/L, simple for n>=1, and (n+1/2)*pi/L with multiplicity m-1 for n>=0. The common channel is proportional to cos(n*pi*x/L). Contrast amplitude vectors have zero sum and use the half-integer sine functions.
- An equal m-edge pumpkin has n*pi/L with multiplicity m, n>=1: one common cosine channel and m-1 zero-sum sine channels. The two-vertex flux laws give the same single sum constraint at these frequencies. Off resonance the endpoint/flux system has no nonzero solution. This is the existing three-edge derivation with m channels, not a new spectral theorem.
- The tail-1/loop-2 tadpole has integer-pi frequencies of multiplicity two and half-integer-pi frequencies of multiplicity one. Its original and subdivided versions use the manuscript derivation. The loop remains a closed edge geometrically, even when represented with degree-two subdivision vertices.
- The two-loop flower uses the three established families 2n*pi/L1, 2n*pi/L2 and 2n*pi/(L1+L2), adding coincident multiplicities, with the loop-localized and coupled reference functions in milestone 4.
- A disconnected union uses the union of component spectra, and one zero mode per component.

For stars and pumpkins an independent zero-sum orthonormal amplitude basis can use the Helmert vectors: the r-th vector has its first r entries 1/sqrt(r(r+1)), next entry -r/sqrt(r(r+1)), and the rest zero. Common shapes have factor sqrt(2/(mL)); contrast shapes have factor sqrt(2/L). No arbitrary eigenvector sign/rotation is used as an error metric.

Analytical frequency intervals use bounded pi, not float pi as an exact constant. Reusing the existing rational pi primitive makes the formulas independent of discovery, but not the arithmetic entirely independent. This dependency must be disclosed. Near-coincident families may be validated as one group without claiming exact degeneracy. If a reference cannot separate a cutoff, its result is reference_inconclusive rather than a guessed count.

For the three mixed graphs, independently assemble consistent-mass P1 stiffness/mass matrices without calling coverage.py's assembly or the spectral matrix. Use 4, 8 and 16 uniform cells per edge, with a maximum of 2048 nodes, and the symmetric generalized eigensolver. Compare ordered eigenvalues, count brackets and refinement behaviour. A floating check allowance of 1e-8*(1+lambda_h) is a diagnostic allowance, not a proved eigensolver-error bound. Floating Ritz-derived lower/upper comparisons are not certificates. Record reference_inconclusive if cutoff separation or reference budget fails. Do not convert agreement with this reference into a validated accuracy claim.

Exact-count/spatial assurance still comes from the solver's own documented conditional arguments. Separately assembled FEM is an independent discretization cross-check, not independent proof of that code. The current scope therefore gives analytical eigenvalue formulas on 33 base graphs and numerical comparisons on three, not 36 analytical solution oracles.

## 4. Methods, budgets and spatial acceptance

Compare the existing phase-count method with our two Brio-style rcond reconstructions. They share recovery, graph normalization, physical checks and assurance. Author code is not available to this study; our scan/polish choices are not attributed to the authors.

The manifest fixes: 20,000 discovery evaluations; dimensionless frequency-neighbourhood target 2e-10 (physical frequency_tolerance = 2e-10/graph.scale); recovery tolerance 1e-8; baseline scan steps pi/(10*L_total) and pi/(100*L_total), rcond threshold 1e-10 and rank threshold 1e-9; existing automatic local 60-digit recovery; 4096 coverage cells and five refinements; scaled group-gap parameter 1e-5; Taylor term budget 256 and remainder target 1e-42. No per-case retuning or extra precision rescue is hidden.

Each solver attempt has a 120-second wall budget for the entire requested task. A future executor must use one isolated solver process at a time, record stage transitions and enforce the deadline from outside that process. Record timeouts as budget outcomes, never mathematical counterexamples. Reference computations are separate and have their own 120-second budget per graph-band reference. Oracle results and graphs' expected roots must not be inputs to discovery. Memory usage is recorded, not claimed to have a portable enforced bound.

A spatial point succeeds only if independent band count agrees with actual returned dimension, all requested physical/normalization checks pass, all counted groups are enclosed, and every raw-mode span has an authoritative exact distance bound <=1e-8. A whole-band count alone is insufficient. Empty bands must have an independently established zero positive count.

Reference metrics are additional, separately reported obligations: analytical count/multiplicity agreement; scaled frequency error L_total*|k_computed-k_reference| <=1e-8; containment of analytical eigenvalue intervals in group enclosures; measured graph-L2 subspace distances; and coordinate/order invariance. Integrate subspace comparisons with composite Gauss orders 96 and 192, splitting edges into ceil(K*L_e/(4*pi)) cells, minimum one. Record quadrature changes. Unstable comparisons are reference_inconclusive, not proven contradictions.

A contradiction with an analytical formula or a stable reference discrepancy larger than an asserted enclosure pauses execution for investigation. Preserve all files, identify the failed assumption/implementation/reference, and create an explicit amendment before rerunning. Do not drop or repair a case silently. References are fallible software too.

## 5. Wave tasks: a separate end-to-end check

Six sentinels are fixed: star_3, pumpkin_3, tadpole, path_64_ratio_2p40, flower_delta_1em9 and mixed_16. For each, test both bands, two data choices and T=1,100, giving 48 wave points per method (144 across methods).

Data are deliberately specified independently of computed eigenmodes:

- bump: on every edge, f(x)=(x/L)^2*(1-x/L)^2, g=0. Coefficients are exact rational expressions in the stored length. This has an infinite spectral expansion in general. Short edges may make its derivatives large. Failure to establish a small error is an informative result, not a reason to remove the input.
- rough_trig: on canonical edge index j, f(x)=(-1)^j*cos(k*x), k=binary64(pi/L), and g=(-1)^j/(j+1). Edgewise values can disagree at vertices. They are valid H data for the mild solution, although generally not classical compatible data. Canonical-index assignments are preserved under coordinate/order transformations.

No data smoothness is inferred from the graph's appearance. The uniform graph-L2 target is atol=1e-12 plus rtol=1e-8 times ||f||+T||g||. All initial mismatch, including omitted modes, and the equation residual must enter the verified bound. A measured error cannot override a failed bound.

The wave result primarily tests the residual certificate, not an independent exact time-evolution oracle on every sentinel. For the subdivided path, additionally use the interval's even-reflection/d'Alembert solution for the actual edgewise input functions and record independently integrated measured errors. Other sentinel wave statuses remain bound-based until a separate reference is implemented. Spatial analytical references are not automatically exact wave references for these chosen data.

Reuse of a declared spectral result for wave qualification is allowed and must be recorded. It is not a fresh timing measurement. If spatial output is unresolved, retain the wave task as blocked_by_spatial_output in the combined contract, rather than omit it or inflate the denominator. A stand-alone wave bound can be recorded separately but does not turn that combined failure into success.

## 6. Timing and analysis plan

Time the same six sentinels at both bands, bump data and T=1. These 12 tasks per method each receive one warm-up and three fresh end-to-end repetitions, giving 144 attempts including warm-ups. Rotate method order by repetition. Include graph setup, discovery/recovery/count, spatial assurance, projection and wave verification. Record data preparation and external references separately. Do not overlap solver runs, reference computations or tests with timed runs.

Attempt every declared timing point and report unresolved repetitions. Compare median/min/max only among implementations meeting the same output contract. Do not count an unresolved early exit as a speed win. Repetitions describe local timing variation, not a statistical theorem. Do not combine these timings with milestone-5 timings as if they were one controlled experiment.

Primary reports: outcomes by family, band, edge count, length ratio and method; nonempty and empty bands separately; group dimensions and whether levels are separated or clustered; achieved exact bounds versus requested targets; reference quality; precision/budget use; and all stage costs. The study's deterministic selection does not justify confidence intervals for reliability on arbitrary graphs. No single weighted score or population-wide ranking is planned.

## 7. Outcome vocabulary and version discipline

Keep these distinct: resolved; discovery_unresolved; recovery_unresolved; coverage_unresolved; spatial_bound_not_established; wave_bound_not_established; blocked_by_spatial_output; deadline_exhausted; reference_inconclusive; reference_disagreement; unexpected_exception. A failed sufficient bound is not proof of an inaccurate computed field. Unexpected exceptions must be preserved and investigated, not relabelled as normal numerical refusal.

Seal this protocol, the manifest and current solver-source hashes. Build and check the execution/reference harness next, then seal its version before the first attempt. It may not change declared inputs, tolerances or graph selection. Solver fixes or protocol changes require a dated, separately hashed amendment with reasons and all earlier results retained. A local hash is a provenance aid, not a trusted third-party preregistration timestamp.

Execute in the manifest's family/low-high order, beginning with the three analytical anchors. These are qualification anchors, not new independent benchmark discoveries. Independent proof/code review remains pending throughout and must be disclosed in any report or manuscript claim.
