# What the 41 tests actually check

The first audit, 16 November 2026, covered 19 Python test methods. The stopping milestone added six and the spatial/stress milestone adds six more, making 31, with several graph/time/parameter cases inside them. These are methods, not external benchmark datasets, independent algorithms or a proof for all graphs. Recorded results belong to their stated implementation revisions.

| # | Test method | Reference and actual assertion |
|---|---|---|
| 1 | exact_end_to_end_all_graphs | Analytical spectra/functions for star, pumpkin, tadpole, circle and disconnected star-plus-circle. Checks count/dimension, scaled frequency errors, graph Gram errors, eigenspace projection residuals, wave relative graph-L2 errors and mean-zero Poisson relative graph-L2 error. |
| 2 | scaling | Repeats the full tadpole analytical comparison at length factors 1e−3 and 1e3, with corresponding frequency/time/source-unit scaling. |
| 3 | orientation_and_edge_order | Reverses both tadpole coordinates and changes edge ordering, transforms the same input field accordingly, then compares projected reconstructed values at 101 positions per edge. Sampled maximum difference <1e−8. |
| 4 | componentwise_compatibility_not_global_mean | Two disconnected circles with opposite constant sources have global mean zero but fail component compatibility, so Poisson must refuse. Constant velocities 1 and −2 with zero displacement must give values 3 and −6 at t=3. |
| 5 | circle_condition_number_trap | Exact circle spectrum: three positive levels below 3.25pi, each with two independent modes. Asserts block sizes [2,2,2]. |
| 6 | perturbed_pumpkin_separates | Lengths 1,1+1e−6,1+2e−6: asserts nine positive directions in nine single-count windows. This alone is not an independent exact-frequency comparison. |
| 7 | incommensurate_graph_against_independent_fem | Graph with unequal lengths, a loop and parallel edges. Independently assembles consistent-mass P1 stiffness/mass matrices, compares count and checks computed spectral eigenvalues against evaluated FEM brackets with 1e−8 allowance. Floating bracket checks are not certificates. |
| 8 | failure_is_explicit | Near-root cutoff, 1e−16 frequency-window request, exhausted discovery budget and incomplete edge data must raise the appropriate error. |
| 9 | bad_input | Empty graph, zero/NaN lengths and duplicate edge IDs must be rejected. |
| 10 | worked_solutions_from_latex_draft | Manually transcribed star/pumpkin/tadpole worked solutions identified by manuscript labels. Asserts wave errors <1e−8, coefficient-block squared-norm errors <1e−9, relative energy errors <1e−9 and direct continuity/flux residuals <1e−8. Also checks JSON serialization. |
| 11 | infinite_series_poisson_tail | Uses N=6 in the infinite-series reference runner. Asserts measured Poisson tail agrees with its analytical tail to relative discrepancy <1e−7. The shared runner also checks initial and t=1 wave tails to <1e−8 relative discrepancy. Checks serialization. |
| 12 | exact_rational_inertia_pivots | Four small symmetric matrices, including zero-diagonal 2-by-2 pivot cases. Compares rational elimination's negative count with SciPy's symmetric eigensolver. An isolated zero pivot must be refused. This is numerical cross-validation, not formal verification of the elimination program. |
| 13 | exact_band_and_group_counts | Analytical expected positive counts 9/9/9/6/15 on the five exact graphs. Rational FEM count must match. Independent cumulative counts at boundaries between discovered groups must all be established within the test budget. |
| 14 | coverage_does_not_guess_at_resonance | Near-root comparison and insufficient coverage-mesh budget must refuse. Explicitly disabling independent coverage must leave the certificate absent. |
| 15 | independent_count_rejects_missing_group | Deletes the first returned star spectral group while retaining the original count declaration. Independent cumulative coverage must detect disagreement and reject it. |
| 16 | close_pumpkin_high_precision_recovery | Perturbations 1e−6 and 1e−9: nine single-count windows, graph Gram error <1e−11, 60-digit local recovery recorded and independent rational total count nine. No analytical error bound for each perturbed-pumpkin eigenvector is established by this test. |
| 17 | nearby_exact_circles_separate_with_correct_subspaces | Two disconnected circles of lengths 2 and 2(1+1e−9). Compares frequencies with exact formula 2pi n/L to <3e−14. Six two-direction blocks must remain localized on the correct circle, with other-component coefficient norm <1e−11. |
| 18 | unseparated_cluster_not_declared_exact | Pumpkin perturbation 1e−12: accepts three three-direction numerical clusters at current resolution, but requires explicit “exact degeneracy unproved” labels. Tests honest reporting, not successful separation. |
| 19 | infinite_series_projection_and_wave_tail | For N=3,6,12, compares directly integrated projection residual and wave error at t=1 to sqrt((3/2)sum_(n>N)n^(−8)), with relative discrepancy <1e−8. Checks decrease, conservative conditional tail bound and that unknown total error is not labelled an achieved target. |
| 20 | taylor_intervals_and_integrals | Rational sine/cosine point and moment enclosures, including negative/tiny frequencies, compared with 100-digit mpmath evaluations/integration. High-precision references are cross-checks; mathematical enclosure comes from explicit remainder bounds. |
| 21 | expression_product_integrals | Mixed polynomial/sine/cosine norm-square enclosure, including nearly equal frequencies, compared with high-precision integration. Rational square-root rounding is checked against the exact input square. |
| 22 | finite_trig_wave_and_vertex_lift | Verified star/pumpkin/tadpole real trigonometric data must meet a full 1e−8 error bound over the declared interval. Corrected mode endpoint value differences and outgoing derivative sums must enclose zero. Certificate must serialize. |
| 23 | stopping_includes_infinite_tail | Exact rational quartic star data with an infinite cosine expansion: first cutoff must not establish 1e−5, second must. A single insufficient cutoff must not establish 1e−8. Full bound compared with the independently known initial tail. |
| 24 | wrong_data_or_frequencies_cannot_hide_behind_a_tail | Incorrect initial reconstruction and a deliberately shifted active frequency must not meet the target. Arbitrary callables are refused by the verified input route. Taylor-budget exhaustion must report unresolved, and a decreasing cutoff schedule is rejected. |
| 25 | zero_modes_and_certified_time_scope | Disconnected constant velocities reconstruct the known linear-in-time solution within sample enclosures. Absolute and fixed-data-scale relative targets are checked. Evaluation outside the declared horizon is refused. |
| 26 | large_phase_and_moments | Rational pi/argument-reduced trigonometric enclosures and moment recurrences checked against 120-digit references, including phases up to 1e12. |
| 27 | original_spatial_enclosures | Original star/pumpkin/tadpole/circle group eigenvalue intervals must enclose rigorous analytical pi-based reference intervals. Corrected and raw subspace bounds must be nontrivial and small. |
| 28 | new_topology_reference_enclosures | Subdivided paths with large length ratios, an unequal cycle and equal/unequal/close flowers: compare independent analytical spectra with rational group enclosures. Mixed loops/parallel-edge/leaf graph additionally checked against independent floating FEM brackets. |
| 29 | corrupt_subspace_is_not_certified | Duplicate numerical columns must not establish a full-rank group; removing all positive modes must be rejected by independent count verification. |
| 30 | short_edge_lift_improvement | Same numerical modes/data on the ratio-1e12 path: the former mean correction fails 1e−8, while the revised length-aware correction establishes it. Confirms higher-precision recovery is recorded. |
| 31 | long_time_sampling_and_projection | Interval sample at T=1000.37 must remain narrow and its wave target established. At T=1000000.37 the sufficient bound must not claim 1e−8. A 24-mode scalar projection is checked against analytical coefficients. No timing threshold. |

## What “error” means

For a graph field h, its squared graph-L2 norm is the sum of the edge integrals of |h|². Relative wave error is ||U_computed−U_reference|| / ||U_reference||, for the nonzero reference fields used here. The integral is evaluated with independent Gauss–Legendre quadrature, so this measured error is not an interval-certified integral or a continuous pointwise supremum.

The main finite-mode test requires scaled absolute frequency errors, graph orthogonality error, eigenspace projection residual, relative wave error and relative Poisson error below 1e−8. The analytical reference basis must itself have Gram error below 1e−11. Wave samples are checked at t=0,0.37,2,10 for unit scale. Draft worked solutions use t=0,0.37,1,10. These thresholds are our declared test gates, not tolerances attributed to Brio.

Multiplicity means the number of independent eigenfunctions. A pumpkin may have only three different positive frequencies in the band but nine independent directions. Computed repeated eigenfunctions can change sign or rotate within the same eigenspace. Tests therefore compare whole graph-function subspaces and invariant coefficient-block norms, then compare the actual reconstructed field. They do not demand equality of arbitrary coefficient vectors.

## Independence and limits

Analytical reference roots are not supplied to discovery. Numerical integration is still used to evaluate most norm comparisons. The finite-element comparison is a different spatial approximation but targets the same operator. Circle, scaling and orientation checks test invariances/known identities. Refusal/status tests establish that specified mistakes do not silently report success.

The draft's initial squared-norm identity is currently recorded by integrating the **reference data** and comparing with its analytical norm. This is a reference-consistency diagnostic, not a separate assertion in the worked-solution pass criterion. Prior summaries should be read with that qualification. Likewise, some intermediate-time infinite-series errors and quadrature indicators are recorded without separate assertions.

These tests do not yet provide a full total-error guarantee, arbitrary-graph reliability, independently verified perturbed-pumpkin eigenvector errors, continuous pointwise error bounds, extreme-length-ratio coverage, arbitrary long-time accuracy, formal verification of code, or a matched-cost comparison with Brio or external graph packages. A recorded diagnostic and a pass/fail assertion are different things.

That preceding limitation describes the original 19-test route. The added validated route now supplies a **full uniform graph-L2 wave bound for explicitly specified real polynomial/trigonometric data and the conforming corrected reconstruction**, using the residual proof in outputs/solver_milestone_3. It does not upgrade the original arbitrary-callable route, imply a pointwise true-solution bound, or establish the other broad claims listed above. The two routes' statuses must remain distinct.

Milestone 4 additionally supplies count/gap/Gram-based spectral group enclosures and raw mode-span error bounds. These are the explicitly defined function-space bounds in its proof, subject to successful count/rank/gap checks and the model assumptions. They do not prove exact degeneracy, formal code correctness, universal reliability or superiority over Brio.

## Milestone 5 additions: 37 methods in total

Six further methods in `test_baseline.py` check: the Eq. (41) signed-row matrix identity; condensed exact inertia against the retained full rational elimination; singular-interior refusal and an intermediate zero Sturm determinant; consistent constant alignment in the Poisson relative-error denominator; full repeated-direction recovery on the original three graphs; and explicit baseline refusal for missing circle coverage, exhausted budget and invalid tolerance. These are regression/cross-validation tests, not six independent external benchmarks.

The matched eight-case experiment is recorded separately in outputs/solver_milestone_5. Its assurance statements have their own scope and do not remove the general limitations above.

## Milestone 6 additions: 41 methods in total

Four adversarial methods in test_proof_audit.py check that stale positive-count metadata cannot validate an empty returned mode list, a genuinely empty band remains valid, correct counts cannot validate duplicate function directions, and a valid zero-wave residual bound does not imply spectral coverage. The coverage reporting repair and explicit wave-metadata label are documented in outputs/solver_milestone_6. These tests target separate proof obligations, not external benchmark superiority.
