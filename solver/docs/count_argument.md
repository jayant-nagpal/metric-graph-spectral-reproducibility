# Coverage, close modes and error accounting

Working proof and implementation record, 16 November 2026. These arguments apply only to the fixed scalar Kirchhoff–Neumann Laplacian. They do not establish novelty or replace external mathematical/code review.

## 1. What we can now establish about coverage

Let K>0 be a requested frequency cutoff and E=K². The target is the number of positive graph eigenvalues below E, counting multiplicity. Every edge length and K are interpreted as the exact real value represented by the canonical input binary64 number. This distinction matters if an input was intended to mean an uncertain measurement, an exact radical or mathematical pi.

Use conforming continuous P1 finite elements with consistent mass and private edge-interior nodes. Loop endpoints attach to the same original vertex but remain separate endpoint records. Parallel edges have separate interiors. Both component constants and all positive eigenvalues must be counted correctly.

Write lambda_j for the positive exact graph eigenvalues and lambda_h,j for positive discrete Ritz eigenvalues, in increasing order with multiplicity. For maximum cell length h, the graph argument in `outputs/alternative_routes/FEM Eigenvalue Bounds - Working Derivation.md` gives

\[
 \frac{\lambda_{h,j}}{1+C^2\lambda_{h,j}}
 \leq \lambda_j\leq\lambda_{h,j},\qquad
 \lambda_{n_h+1}\geq C^{-2}.
\]

It is valid with C=h/pi and hence with the slightly larger **rational** C=h/3, since pi>3. The looser constant avoids computing or rounding pi in the count proof.

Here is the supporting argument. On each cell, u−I_h u vanishes at its endpoints and its derivative is energy-orthogonal to every linear test function. Subtracting componentwise means makes I_h into the mean-zero Ritz projection R_h and decreases the L2 interpolation error. Therefore

\[
 a(u-R_hu,v_h)=0,\qquad
 \|u-R_hu\|\leq C\|u-R_hu\|_a.
\]

For T=A^{-1} on the componentwise mean-zero space and T_h=R_hT, apply the error equation to e=Tf−T_hf. It gives

\[
 \|e\|_a^2=\langle e,f\rangle
 \leq C\|e\|_a\|f\|,\qquad
 \|T-T_h\|\leq C^2.
\]

Both inverse operators are positive self-adjoint and T_h has finite rank. Min–max gives 0≤1/lambda_j−1/lambda_h,j≤C² for represented indices. Inversion yields the lower denominator bound. For omitted indices, the eigenvalues of T_h are zero, yielding lambda_(n_h+1)≥C^(−2). Constants have been removed explicitly throughout. No eigenvalue simplicity or spectral gap is assumed.

Let N_h(x) count the positive discrete eigenvalues strictly below x. If C²E<1, the enclosures imply

\[
 N_h(E)\leq N_\Gamma(E)
 \leq N_h\!\left(\frac{E}{1-C^2E}\right).
\]

When these two integers agree, the graph count is established. The omitted-index bound ensures that no unrepresented graph eigenvalue has been ignored. Singular discrete comparisons are refused or retried on a finer mesh. A cutoff too close to a true graph eigenvalue may remain unresolved within the resource budget.

### Computing those integers without floating-point eigensolver errors

Each cell contributes stiffness `[[1,-1],[-1,1]]/h` and mass `h*[[2,1],[1,2]]/6`. With rational h and rational comparison threshold x, every entry of K_h−x M_h is rational. Positive definiteness of M_h implies that the negative inertia of this pencil equals the number of discrete eigenvalues below x, including the component zeros. Subtract the known component count afterward.

The code performs exact symmetric elimination using Python `Fraction`. A nonzero scalar pivot contributes one negative direction precisely when it is negative. A zero scalar pivot with a nonzero off-diagonal uses the block `[[0,a],[a,b]]`, whose determinant is −a². It contributes one positive and one negative direction. Schur complements are congruences, so inertia is preserved. An isolated zero pivot means an exactly singular comparison and is refused. Interior edge nodes are eliminated before original vertices to limit fill.

No computed eigenvalue, reciprocal-condition threshold, rounded sign, rounded pi or floating-point matrix factorization determines these counts. Mesh selection can be conservative without invalidating the proof. The implementation has explicit mesh/refinement budgets and tests the 2-by-2 pivot case. This establishes the **band count** under the stated model and bound argument. It does not establish every reported narrow window, eigenfunction or solution error.

`discover` now requires this independent band-count agreement by default. Explicitly opting out leaves the old floating-point count status. `check_coverage` additionally checks cumulative counts at boundaries between returned groups. A tiny gap may require an impractical mesh. That boundary is reported unresolved even when the whole-band count is established.

## 2. What changed for close roots

The old rank gate demanded that the first discarded singular value exceed a multiple of the entire discovery-window allowance. That can reject an accurate isolated root merely because another root is nearby. The retained directions must still fit the window allowance, but separation at the refined candidate is now checked against its **actual retained singular values plus an arithmetic allowance**.

Ordinary precision can still give small residuals and inaccurate eigenvectors when gaps are small. For neighbouring windows separated by less than 1e−5 in the scaled frequency coordinate, recovery now uses 60 decimal digits locally, with exact conversion of the original float lengths. The 1e−5 switch is an engineering trigger, not a theorem or a Brio threshold. The rest of discovery remains in ordinary precision. Results return to ordinary precision only after recovering the vectors, then undergo the same physical and graph-normalization checks. Users may request local higher precision explicitly.

Pumpkin length perturbations of 1e−6 and 1e−9 now give nine distinct single-count windows and graph orthogonality errors near 1e−15. For 1e−12, the current requested resolution retains three three-direction clusters. Their exact degeneracy is **not** asserted. Closely spaced circles with known spectra independently check frequency positions and component-localized eigenspaces. Established global counts do not turn an unresolved cluster into a repeated eigenvalue.

These are accuracy checks and practical safeguards. Arbitrary separation, exact multiplicity detection and a universal success guarantee remain outside the current implementation.

## 3. The draft is an independent validation source

The benchmark runner manually transcribes the worked solutions from the existing LaTeX source, identified by equation labels and a saved source SHA-256 digest. No reference root enters discovery. A source edit requires reviewing the transcription.

The checks use the star's `eq:worked-data`/`eq:worked-solution`, the tadpole's `eq:tp-worked-f1` through `eq:tp-worked-u2`, and the pumpkin's `eq:pk-worked-data`/`eq:pk-worked-wave`.

For L=1, their exact initial squared norms are 5/2, 11/2 and 17/2 for star, tadpole and pumpkin. Their wave energies are 7pi²/8, 13pi²/8 and 29pi²/4. Repeated-mode coefficient **block norms** are compared because a numerical orthonormal basis can rotate within an eigenspace. Individual vector signs or rotated coefficients need not match the draft's chosen basis.

Independent spatial quadrature compares reconstructed fields and energy. Direct endpoint evaluations check continuity and signed derivative sums. Existing full-spectrum checks compare eigenspaces, including all repeated directions. An energy match alone does not establish the phase or field accuracy.

## 4. Next stage implemented: projection and truncation

For data f and its computed retained reconstruction f_N, `audit_projection` directly integrates |f−f_N|². This avoids subtracting nearly equal Parseval sums. Composite Gauss–Legendre quadrature, refined independently of coefficient quadrature, checks the observed graph-L2 residual. This residual includes truncation, projection and spatial-mode errors. It is an **estimate**, because arbitrary black-box callables can hide spikes or oscillations from finite samples.

For an exact retained spectral projection, every omitted positive frequency is at least K. Put B_f≥||A^(r/2)f|| and B_g≥||A^(s/2)g||, where r,s are 0,1 or 2. Here order 0 means the graph-L2 norm, order 1 the continuous H1 form norm, and order 2 the operator-domain norm ||A h||. These norms describe regularity, not a change to our spatial operator. Parseval and |sin(kt)/k|≤min(|t|,1/k) give, for |t|≤T,

\[
 \|U(t)-U_N(t)\|
 \leq \frac{B_f}{K^r}
 +\min(T,K^{-1})\frac{B_g}{K^s}.
\]

This is a bound for the **exact omitted tail**. The caller must justify the supplied norm bounds and domain conditions. They cannot be inferred rigorously from a few numerical derivatives or small coefficients. Component zero modes are retained separately. For compatible Poisson forcing F, the exact omitted tail obeys ||u−u_N||≤||F||/K².

The implementation evaluates these inequalities using exact rational conversion of the input cutoff, horizon and norm upper bounds. Its `exact_bound` string is authoritative. The ordinary `bound` number is a rounded display value, not an outward-rounded endpoint.

For retained frequency uncertainty delta_k, the elementary integral formula sin(kt)/k=integral_0^t cos(ks) ds gives time factors bounded by T delta_k for displacement and T² delta_k/2 for velocity. `wave_error_budget` records the corresponding window-based indicator and quadrature indicator. The current windows are not certified and the eigenspace error remains unknown, so the report deliberately has `total_error_bound: null` and does not declare a target met.

### An independent infinite-series check

On each edge of the unit star choose

\[
 F(x)=\sum_{n=1}^\infty\frac{\cos(n\pi x)}{n^4}
 =\pi^4\left(\frac1{90}-\frac{x^2}{12}
 +\frac{x^3}{12}-\frac{x^4}{48}\right),\quad 0\leq x\leq2.
\]

Extend F periodically with period 2. Restricted to [0,1], its derivative vanishes at both ends and the common edge values satisfy the graph conditions. Its wave solution for zero velocity is `[F(x+t)+F(x−t)]/2`. This gives a closed reference involving infinitely many modes. The Fourier identity is the n=2 specialization of [NIST DLMF 24.8.1](https://dlmf.nist.gov/24.8.E1).

After N common cosine modes the exact initial tail is

\[
 \epsilon_N=\sqrt{\frac32\sum_{n>N}n^{-8}}.
\]

At t=1 the error has the same norm. The factor 3/2 comes from three edges, each with integral cos²(npi x)=1/2. The operator norm needed for an order-2 bound is ||AF||=pi⁴/sqrt(60).

The experiment supplies 14 as a genuine upper bound on that norm, using pi<22/7 and sqrt(60)>7. It supplies 2 as an upper bound on ||F||, since the integral test gives zeta(8)<8/7. Thus a rounded evaluation of an exact norm is not silently treated as a rigorous upper bound. These are deliberately conservative inequalities.

For Poisson forcing F the mean-zero exact solution is

\[
 u(x)=\pi^4\left(\frac1{945}-\frac{x^2}{180}
 +\frac{x^4}{144}-\frac{x^5}{240}+\frac{x^6}{1440}\right).
\]

Direct differentiation gives −u''=F. Its derivative vanishes at both ends and its edge mean is zero. Its exact tail norm is sqrt(3/(2pi⁴) sum_(n>N) n^(−12)). Both infinite-tail formulas are compared with independently integrated numerical errors.

For N=3,6,12, the measured initial errors agree with 0.00529486652, 0.000643713164 and 0.0000665424024. They are not near roundoff and do not meet 1e−8 in this run. This distinguishes a real truncation error from successful frequency recovery.

## 5. Sources and applicability

- [Arioli–Benzi, DOI 10.1093/imanum/drx029](https://doi.org/10.1093/imanum/drx029): graph weak formulation and conforming finite elements. Author manuscript rechecked. Their paper is not cited as proving this exact graph count certificate. The separate graph interpolation/inverse-operator proof above handles our componentwise mean-zero Neumann problem.
- [Grieser, DOI 10.1090/S0002-9939-2012-11552-7](https://doi.org/10.1090/S0002-9939-2012-11552-7): monotone unitary framework for primary discovery. It does not certify the ordinary-precision phase arithmetic.
- Brio–Caputo–Kravitz, DOI 10.1016/j.apnum.2021.09.021: spectral edge representation and modal solution framework, as previously verified. No author tolerance or runtime claim is inferred from our new policies.
- [NIST DLMF 24.8.1](https://dlmf.nist.gov/24.8.E1), checked directly: Bernoulli-polynomial cosine identity used only to construct an independent infinite-series reference. This is a mathematical reference, not numerical algorithm benchmark evidence.

The remaining work is narrower: validated per-window/eigenspace error, extreme conditioning and input uncertainty, practical target-driven truncation, and matched-accuracy comparison. Global counts and tail inequalities are now distinct, implemented pieces of that work. Neither alone establishes a complete total-error guarantee.
