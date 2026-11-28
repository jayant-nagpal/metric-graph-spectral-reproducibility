# Baseline and primary-source audit

16 November 2026. Scope: the paper's spectral approach, not its other spatial methods.

## Sources and use

- Brio, Caputo and Kravitz (2022), *Spectral solutions of PDEs on networks*, Applied Numerical Mathematics 172, 99–117. DOI https://doi.org/10.1016/j.apnum.2021.09.021. Published PDF supplied by Jay, especially §3, Eq. (41), §5.2 and Fig. 12. Used for the spectral formulation and the published pumpkin experiment. This source defines the replication target; publication alone does not independently validate each quantitative statement.
- Author preprint: https://arxiv.org/abs/2104.15048 and https://arxiv.org/html/2104.15048v1. Used to cross-check equations and the stated search procedure against the published PDF. Not an independent validation dataset.
- Publisher record: https://www.sciencedirect.com/science/article/abs/pii/S0168927421002750. Used to verify bibliographic identity.
- Author publication page: https://sites.google.com/site/jeanguycaputo/publications. Checked, alongside targeted author/title/software searches, for implementation provenance. No author implementation was identified in these checked sources. This does not establish that none exists. No claim below is about execution of their original code.

The published PDF is copied into the frozen bundle and hashed. No newly discovered algorithm is adopted merely because a search result mentions it.

## Specified versus reconstructed

The paper describes an edgewise sine/cosine matrix, the common frequency factor removed from Kirchhoff rows, reciprocal one-norm condition estimation, a graphically estimated minimum spectral gap, subintervals about one tenth of that gap, a custom derivative-free bracket/minimization procedure, SVD recovery and analytical graph normalization. It does not supply enough stopping, rank and quadrature settings to reconstruct its executable uniquely.

Our `baseline.py` therefore implements a **Brio-style reconstruction**. It uses a declared uniform Weyl-scale heuristic rather than an oracle minimum gap, LAPACK reciprocal condition estimation and SciPy bounded minimization. A separately declared safeguarded SVD/Newton polish removes the latter minimizer's practical stopping floor. Full-kernel SVD recovery, normalization, physical checks, independent count, projection and assurance are shared with our phase-count method. None of these unspecified choices is attributed to the authors. Loop endpoint bookkeeping extends the matrix to our chosen scope and is likewise our adaptation.

For the published pumpkin, our matrix equals Eq. (41) after multiplying rows by diag(-1,-1,1,-1,-1,-1). This preserves the exact one-norm condition number, including its inverse factor. The identity is tested. The narrow windows returned by the baseline are recovery neighbourhoods, not certified root brackets. Full multiplicity is recovered where the search supplies an adequate neighbourhood. Independent counts reject missed directions.

## Fresh Poisson reconciliation

Use lengths sqrt(2), sqrt(3), sqrt(5), the derivative-Gaussian source on edge 2 and Delta u = F. Remove the tiny nonzero graph mean explicitly to satisfy compatibility. With A = -Delta, the solution coefficients are minus the source coefficients divided by the positive eigenvalues. Align one global additive constant consistently.

Three calculations are compared: phase-count recovery, the labelled baseline, and an independent pumpkin symmetry decomposition with pole-separated scalar root searches and separately constructed cosine/sine modes. The direct integrated edge solution is the reference field. Projection is cross-checked with two Gauss orders and adaptive quadrature. Equal-edge, length-aware, coarse-grid least-squares and minimax constant choices are audited. Counting the zero mode, using a frequency cutoff and selecting coefficients are explicitly different experiments.

All three calculations give approximately 3.04e-5 sampled maximum error for the first fifty positive modes. No tested constant convention removes the discrepancy with the printed fifty-mode 1e-8 statement. A frequency cutoff of 50 retains 84 modes and gives about 2.35e-9. That does not identify the authors' intended convention. The published figure was visually inspected and does not visually corroborate the printed value at fifty modes. No plot data were digitized or treated as an exact oracle.

The cause remains unconfirmed. Retain the discrepancy rather than alter the benchmark to force agreement. Poisson maximum errors are sampled estimates, not continuous supremum certificates. The omitted-coefficient lower diagnostics use approximate coefficients and are not validated numerical lower endpoints. This audit is separate from the verified finite-expression wave route.
