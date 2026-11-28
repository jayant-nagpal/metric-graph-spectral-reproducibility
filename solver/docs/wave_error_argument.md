# A complete wave-error bound for a specified input class

16 November 2026. Working mathematical/implementation record. The long-term goals remain general reliability and an evidence-based comparison with Brio. This milestone establishes a narrower, reviewable stopping criterion. It does not establish either long-term goal or a novelty claim.

## 1. Why change the error analysis?

The previous error budget left a computed-eigenspace error unbounded. We could not honestly add the remaining indicators and declare success. A separate error bound for each eigenvector would introduce spectral-gap issues, particularly at repeated/close levels.

Instead, test the reconstructed wave against the original equation. If a sufficiently regular approximation has the right vertex conditions, its initial mismatch and equation residual control its full solution error. This avoids requiring that every approximate mode be an individually certified eigenfunction. The spectral backend is unchanged.

The key word is **right vertex conditions**. A sine/cosine edge function with small vertex residual is not automatically in the domain of the graph Laplacian. Applying an operator-domain error theorem to it without repairing that defect would be invalid.

## 2. Operator, data and the exact solution

Let H be the direct sum of edge L2 spaces. Let A be the nonnegative self-adjoint operator −d²/dx² with continuous vertex values, zero sums of outgoing derivatives and Neumann leaves. The graph is finite, its edge lengths are positive and finite, and loops/parallel edges keep distinct endpoint records. Disconnected components are allowed.

For H data f and g, define

\[
 C(t)=\cos(t\sqrt A),\qquad S(t)=\frac{\sin(t\sqrt A)}{\sqrt A}.
\]

The quotient at eigenvalue zero means its continuous extension, t. The spectral theorem gives the mild H-valued wave solution U(t)=C(t)f+S(t)g. For the smooth compatible examples this agrees with the classical solution. The estimates we need are simply

\[
 \|C(t)\|\leq1,\qquad\|S(t)\|\leq |t|.
\]

They follow mode by mode from |cos z|≤1 and |sin z|≤|z|, including the component zero modes. No positive spectral gap is used.

## 3. A vertex-conforming correction

Revision note: this section records the original mean-target policy used in milestone 3. Milestone 4 replaces the default with enclosed, length-aware targets to avoid amplifying endpoint noise on short edges. It preserves the shared-value and exact-flux requirements below, so the Hermite and wave-stability proofs are unchanged. The original policy remains selectable. Historical result files were not overwritten.

The numerical solver returns finite edge shapes phi_j, frequencies k_j≥0 and coefficients f_j,g_j. Their floating values are now treated as exact real parameters of a proposed approximation. Accurate numerical discovery remains desirable, but the error argument below does not assume exact roots or exact eigenvectors.

For each shape and vertex choose a single rational target value. The code averages the numerically evaluated endpoint values after exact rational conversion. For each endpoint record choose a rational outgoing derivative close to the numerical one, then subtract the rational mean of all those outgoing derivatives at the vertex. The target outgoing sum is therefore **exactly zero**. A loop contributes two records. A leaf's target outgoing derivative becomes zero.

Convert outgoing targets to coordinate derivatives: plus at a start, minus at an end. On an edge of length L, let delta_v0, delta_v1 be the desired changes in endpoint values and delta_d0, delta_d1 the desired changes in coordinate derivatives. The unique cubic correction p has coefficients

\[
\begin{aligned}
 p_0&=\delta_{v0},&p_1&=\delta_{d0},\\
 p_2&=3(\delta_{v1}-\delta_{v0})/L^2
       -(2\delta_{d0}+\delta_{d1})/L,\\
 p_3&=2(\delta_{v0}-\delta_{v1})/L^3
       +(\delta_{d0}+\delta_{d1})/L^2.
\end{aligned}
\]

Direct substitution gives p(0)=delta_v0, p(L)=delta_v1, p'(0)=delta_d0 and p'(L)=delta_d1. Therefore psi_j=phi_j+p_j is edgewise H2 and lies in D(A). The exact correction uses the true sine/cosine endpoint values of the specified rational parameters. The code encloses these values and the resulting correction coefficients with rational intervals. A box member chosen independently at each coefficient need not satisfy the vertex laws. The uniquely defined exact Hermite correction does, and the boxes enclose that correction.

For a component constant shape the correction is zero. We do not add a new Dirichlet condition or change the operator. This changes the approximate function so that it belongs to the domain of the original operator. Corrected shapes need not be orthogonal. The subsequent bound makes no orthogonality assumption.

The corrected shapes are also **not being declared eigenfunctions**: in general A psi_j differs from k_j² psi_j by the residual below. They are a conforming verification representation. The original numerical eigenpair interface remains available, with its existing spectral-error limitations. Do not pass the corrected shapes to a fractional-time spectral formula as if they were exact eigenfunctions.

Define the corrected finite reconstruction

\[
 V(t)=\sum_j a_j(t)\psi_j,
 \quad a_j(t)=f_j\cos(k_jt)+g_j\frac{\sin(k_jt)}{k_j},
\]

with a_j(t)=f_j+t g_j at k_j=0. Every finite sum V(t) is in D(A).

## 4. Full-error inequality

Set R(t)=V_tt(t)+A V(t) and e(t)=U(t)−V(t). Then

\[
 e_{tt}+Ae=-R,\quad e(0)=f-V(0),\quad e_t(0)=g-V_t(0).
\]

Spectral variation of constants, with the zero-mode extension above, gives

\[
 e(t)=C(t)e(0)+S(t)e_t(0)
       -\int_0^tS(t-s)R(s)\,ds.
\]

Consequently, if eps_f≥||f−V(0)||, eps_g≥||g−V_t(0)|| and rho≥sup_(|s|≤T)||R(s)||, then

\[
 \boxed{\sup_{|t|\leq T}\|U(t)-V(t)\|
       \leq \varepsilon_f+T\varepsilon_g+\tfrac12T^2\rho.}
\]

For negative t use the same argument with reversed time and |t|. For energy data the identity follows from the wave propagators. For general H data the same bounded-propagator formula defines the mild solution; the finite reconstruction and its continuous H-valued residual make the integral meaningful.

This bound covers **all** initial reconstruction error, including omitted modes, coefficient quadrature error and approximate mode shapes. The residual covers subsequent frequency/operator error. A missing mode is not ignored: it contributes to the initial mismatch unless the data do not excite it. No separate tail assumption, sampled tail estimate or unbounded eigenspace-error term is omitted from this inequality.

It does not by itself validate uncertain model parameters or a different PDE. The independent band-count check remains enabled in the normal solver because complete spatial spectral coverage is also a project goal, even though that count is not needed to prove the displayed residual inequality.

### A computable residual

Each raw edge shape obeys −phi_j''=k_j² phi_j exactly as a function of its specified real parameters. Since a_j''=−k_j²a_j,

\[
 R(t)=\sum_j a_j(t)r_j,\qquad
 r_j=-p_j''-k_j^2p_j.
\]

These r_j are just edgewise cubic polynomials. For |t|≤T,

\[
 \rho=\sum_j\left(|f_j|+min(T,k_j^{-1})|g_j|\right)\|r_j\|
\]

is an upper bound, using T instead of the minimum at zero. The code bounds every norm with intervals and uses the triangle inequality. This may be conservative; it is not a claim of an optimal estimator or fast high-frequency verification.

## 5. How the norms are bounded computationally

Revision note: milestone 4 retains the small-argument series below and adds argument reduction and integration-by-parts recurrences for larger arguments. Its proof and precision caveats are documented separately.

This first verified route requires explicit **real polynomial plus finite sine/cosine data on each edge**, represented by EdgeData. Rational coefficients stay rational. Float constants mean their exact binary64 values. Expressions are immutable. Arbitrary callables continue to work in the original solver but are refused by this verified route. Complex data, uncertain lengths and symbolic pi/radical parameters need additional supported representations and are not certified here.

Products of these expressions reduce to polynomial moments and sine/cosine moments. The product identities are used before integration, including close or zero difference frequencies. Integral moments are enclosed directly by their Taylor series, avoiding division by a tiny difference frequency. For example,

\[
 \int_0^L x^p\cos(kx)\,dx
 =\sum_{j=0}^N\frac{(-1)^jk^{2j}L^{p+2j+1}}
 {(2j)!(p+2j+1)}+\mathcal R_N,
\]

\[
 |\mathcal R_N|\leq
 \frac{|k|^{2N+2}L^{p+2N+3}}
 {(2N+2)!(p+2N+3)}.
\]

The remainder follows from Taylor's theorem and the global bound one on sine/cosine derivatives, then integration against x^p≥0. It does not rely on the first few terms decreasing. The sine and pointwise formulas are analogous. Arithmetic and comparisons are exact Python Fraction operations. Non-point interval endpoints are rounded **outward** to a rational 1e−80 grid to limit integer growth. Norm square roots use integer-square-root lower/upper rounding on a 1e−30 grid. The Taylor remainder target defaults to 1e−42 with a finite term budget.

No unvalidated floating norm, eigensolver residual or coefficient quadrature estimate decides success. Proposed numerical modal coefficients can be inaccurate; their actual effect is included in the mismatch and residual norms. Negative lower endpoints of a squared-norm enclosure are clipped to zero, since the exact squared norm is nonnegative. A negative upper endpoint is an inconsistency and raises an error. A Taylor budget failure is unresolved, not successful.

These fixed grids impose precision floors. Large phases may exhaust the Taylor budget, and checking many modes costs work. This is an intentionally simple first validated arithmetic route, not an arbitrary-precision or universal-performance guarantee.

## 6. Stopping decision

The request is a horizon T and tolerances atol≥0, rtol≥0, at least one positive. Define the fixed data scale S=||f||+T||g||. The requested uniform **absolute** graph-L2 error is atol+rtol*S. This relative scale refers to initial data, not to the instantaneous ||U(t)||, which may vanish. Previous benchmark relative errors against ||U_exact(t)|| remain separate measurements.

The code obtains a rigorous lower bound S_lower≤S and accepts only if

\[
 B=\varepsilon_f+T\varepsilon_g+T^2\rho/2
 \leq \mathrm{atol}+\mathrm{rtol}\,S_{\mathrm{lower}}.
\]

Because the right side is conservative, acceptance implies the requested criterion. If the inequality fails, the result says **accuracy_not_established**, not that the actual error necessarily exceeds the target. A conservative bound may fail even for a good answer.

The adaptive controller uses an explicitly finite increasing cutoff schedule. It stops at the first accepted bound. It otherwise returns **schedule_exhausted_accuracy_not_established**. A discovery, coverage or interval-arithmetic failure returns **unresolved**, with the reason. It never silently skips a troublesome spectral window or converts a partial result into success.

The accepted object is VerifiedWave and evaluates the **corrected** reconstruction. Its evaluate_interval method supplies exact rational sample boxes. Ordinary evaluate samples use floating arithmetic and are labelled rounded samples. The uniform theorem concerns the mathematical reconstruction, not floating-output rounding or pointwise true-solution error. A graph-L2 bound does not imply a pointwise error bound.

## 7. Evidence and scope

The runner checks the three draft-shaped examples over T=10 and an infinite-series polynomial datum that requires a second cutoff. It also demonstrates honest refusal with an insufficient cutoff schedule. Tests separately check Taylor intervals against high-precision references, mixed expression products, exact lift endpoint laws, a deliberately shifted frequency, wrong initial data, component zero modes and the declared time range.

The finite trigonometric data use binary64 pi values as explicit parameters. Their certificate is for those exactly specified expressions. Measured comparison against the manuscript's true-pi formulas is an additional check; its tiny input-representation difference is not silently claimed to be certified. The infinite-series polynomial datum has exact rational coefficients, so its certificate has no pi-input ambiguity.

The argument is topology-independent within our stated model, but software validation still covers only tested examples. Proof/implementation correctness require independent review before publication-strength certification claims. Poisson currently retains its earlier checks and conditional tail bound; this new complete stopping route is for the homogeneous wave equation. Fractional-time dynamics require a different stability analysis and are not covered by this wave bound.

## 8. References and precise roles

- Existing project references Brio–Caputo–Kravitz (2022), DOI 10.1016/j.apnum.2021.09.021, and Berkolaiko (2017), arXiv:1603.07356, supply the spatial operator/spectral setup. Their numerical codes or tolerances are not being claimed as ours.
- Georgoulis, Lakkis and Makridakis (2013), *A posteriori L-infinity(L2)-error bounds for finite element approximations to the wave equation*, IMA Journal of Numerical Analysis 33(4), 1245–1264, [DOI 10.1093/imanum/drs057](https://doi.org/10.1093/imanum/drs057), [author preprint](https://arxiv.org/abs/1003.3641). Publication metadata checked against the institutional record; preprint introduction, Section 2 assumptions and Section 3 reconstruction/error relation inspected. It establishes prior work on reconstruction-based wave error control. Its Dirichlet polygonal-domain FEM theorem is **not** directly applied to our graph, Hermite correction or rational arithmetic. Our simpler graph propagator argument is written out above. No claim that reconstruction-based control is novel.
- The elementary sine/cosine product identities and Taylor remainder arguments are explicitly derived/used above. High-precision numerical cross-checks support the interval implementation but are not proofs that the whole program is bug-free.

Attempted UCSD abstract-wave lecture-note URLs were unavailable to the browser and are not used as verified sources. The new published reference does not establish benchmark superiority, general reliability or formal verification of this implementation.
