# Spatial enclosures and stress-driven corrections

Working derivation and implementation record, 16 November 2026. General reliability and demonstrated improvement over Brio remain end goals. The arguments below apply to the fixed finite scalar Kirchhoff–Neumann graph model. Independent proof/code review remains necessary. No novelty or universal-success claim is made.

## 1. What was still missing?

A small matrix residual does not bound an eigenfunction's forward error. The wave certificate controls a particular reconstructed solution, but our spatial outputs need their own assurance, especially before another temporal law is attached to them.

At a repeated or very close level the appropriate object is the whole invariant subspace. The implementation now combines an independently established count, a gap to the rest of the spectrum, conforming functions and validated residual/Gram integrals. It then transfers the result back to the original numerical mode span. Signs and rotations within a repeated eigenspace are immaterial.

## 2. Notation and assumptions

Let A be our nonnegative self-adjoint graph Laplacian in the graph-L2 Hilbert space H. The graph may contain loops, parallel edges and disconnected edge-bearing components. Each component's constant space is treated separately.

Choose a positive spectral group J=(a²,b²), with 0≤a<b. Independent rational FEM counts must establish that J contains exactly q eigenvalues, including multiplicity. The zero modes are excluded even if a=0. Let P be the orthogonal projector onto that exact q-dimensional invariant subspace.

Let psi_1,...,psi_q be the Hermite-corrected numerical functions. They belong to D(A), as proved in milestone 3. Their map from coefficient vectors to graph functions is

\[
 \Psi c=\sum_{j=1}^q c_j\psi_j.
\]

Choose a centre mu strictly inside (a²,b²), and set

\[
 d=\min(\mu-a^2,b^2-\mu)>0,\qquad
 R=(A-\mu)\Psi.
\]

All quantities use physical eigenvalue units k², not frequency units k. The bound d separates mu from every eigenvalue outside J, including zero.

Validated integrals give a Gram lower bound g>0 such that

\[
 \|\Psi c\|^2\geq g\|c\|_2^2.
\]

The code obtains g from interval Gram entries and a Gershgorin row bound. Real inner products are computed by polarization of squared norms. A nonpositive lower bound is unresolved, not assumed positive.

Let r² be an upper bound on the residual Frobenius quantity

\[
 \sum_{j=1}^q\|(A-\mu)\psi_j\|^2.
\]

By Cauchy–Schwarz, ||Rc||≤r||c||_2, including complex coefficient vectors. For a group containing different approximate frequencies, use

\[
 (A-\mu)\psi_j
 =(-p_j''-k_j^2p_j)+(k_j^2-\mu)\psi_j.
\]

Thus the residual includes internal frequency spread. Treating a close group together does not assert its eigenvalues are equal.

## 3. Bound the corrected subspace error

On the complement of J, the spectral theorem gives

\[
 \|(I-P)\Psi c\|\leq d^{-1}\|Rc\|
 \leq (r/d)\|c\|_2.
\]

Together with the Gram lower bound,

\[
 \sup_{v\in\mathrm{ran}\Psi,\ \|v\|=1}\|(I-P)v\|
 \leq \eta:=\frac{r}{d\sqrt g}.
\]

When eta<1, the projection of the computed span onto the exact group is injective. Both dimensions are q, so it is also onto. For equal-dimensional finite subspaces, the displayed distance is the sine of their largest principal angle and equals the norm of the difference of their orthogonal projectors. This is a function-space statement in the physical graph norm, not Euclidean orthogonality of edge coefficients.

The implemented squared comparison is r²<d²g, performed rationally before square roots. If it fails, the group is unresolved. No inverse spectral gap between members *inside* the group is needed.

## 4. Enclose every eigenvalue in the group

Orthogonal decomposition gives

\[
 \|P\Psi c\|^2
 =\|\Psi c\|^2-\|(I-P)\Psi c\|^2
 \geq (g-r^2/d^2)\|c\|_2^2.
\]

Set g_P=g−r²/d²>0. Because P commutes with A,

\[
 \|(A-\mu)P\Psi c\|=\|PRc\|\leq r\|c\|_2.
\]

Every vector y in the exact group can be represented as P Psi c. Hence

\[
 \|(A-\mu)y\|\leq\frac{r}{\sqrt{g_P}}\|y\|.
\]

Apply this to each exact eigenfunction in J. **Every** group eigenvalue satisfies

\[
 |\lambda-\mu|\leq\beta:=r/\sqrt{g_P}.
\]

The final enclosure intersects [mu−beta,mu+beta] with [a²,b²]. Frequencies use outward rational square-root bounds. This argument controls the entire counted group, not merely the distance to some unspecified eigenvalue. For q=1 it encloses the individual eigenvalue. For q>1 it does not prove exact degeneracy or separate unresolved members.

The band count is independently recomputed by certify_spatial; stale discovery metadata is not enough. Missing groups are rejected. The spectral interval boundaries are chosen between returned groups and must pass their own count checks. A narrow boundary that exceeds the FEM budget is unresolved. Nearby levels can instead be certified as a larger group. The 1e−5 scaled gap used to form default groups is an engineering choice, not an eigenvalue separation theorem.

## 5. Transfer the result to the raw numerical modes

Let Phi contain the original sine/cosine functions and C=Psi−Phi their correction. These raw functions need not belong to D(A), so no operator-domain theorem is applied to them.

Validated integrals give ||Cc||≤c_F||c||_2 and a raw Gram lower bound g_0>0. Then

\[
 \|(I-P)\Phi c\|
 \leq\|(I-P)\Psi c\|+\|Cc\|
 \leq(r/d+c_F)\|c\|_2.
\]

Therefore the raw span has the bound

\[
 \eta_0=\frac{r/d+c_F}{\sqrt{g_0}}.
\]

The code reports min(1,eta_0) and separately says whether the bound is nontrivial. A missing positive raw Gram bound is not hidden. This directly addresses the spatial eigenvector/subspace output obligation while respecting vertex-domain caveats. For a simple eigenvalue it controls the eigenfunction up to sign/phase. For a group it controls the span, not an arbitrary basis alignment.

The zero eigenspace is exactly the span of component constants. Stored normalization factors remain floating approximations, which is distinct from the exactness of that span.

## 6. Actual failure: long-time interval evaluation

The before-fix probe established a whole-wave error target at T=1000, then failed to enclose a reconstruction sample because direct Taylor expansion of sin(kT) exceeded its finite term budget. The mathematical wave bound remained valid, but the numerical workflow was incomplete at that sample.

### Bounded argument reduction

The corrected evaluator first encloses pi using the Machin identity

\[
 \pi=16\arctan(1/5)-4\arctan(1/239).
\]

This identity can be checked without numerical pi: if alpha=atan(1/5), tan(2alpha)=5/12 and tan(4alpha)=120/119. Subtracting atan(1/239) gives tangent one. The angle lies between zero and pi/2, so it equals pi/4. Each arctangent is bounded by its alternating rational series and first omitted term.

Choose an integer number of turns using the rational midpoint of the pi enclosure. Subtract **an interval** for those turns, not an exact rounded multiple of pi. Evaluate sine/cosine at the midpoint of the reduced interval, then enlarge by its radius using the 1-Lipschitz property. Intersect with [−1,1]. The identity is valid for any integer turn choice; closeness only improves efficiency. Very large phases can still widen the enclosure through pi uncertainty, rather than producing an unjustified narrow answer.

### Stable moment evaluation

For small z=kL, the existing directly integrated Taylor series avoids division by a small difference frequency. For larger |z|, normalized moments use integration by parts:

\[
 C_0=\sin z/z,\quad S_0=(1-\cos z)/z,
\]
\[
 C_p=\sin z/z-(p/z)S_{p-1},\qquad
 S_p=-\cos z/z+(p/z)C_{p-1}.
\]

Multiply by L^(p+1) to restore physical units. The implementation uses this recurrence only for |z|>max(1,p+1); otherwise it uses the series. Interval propagation accounts for rounding and cancellation. This avoids huge Taylor polynomials for high-frequency moments while preserving the small-frequency limit.

Tests compare enclosures with 120-digit references at phases up to 1e12 and for mixed polynomial/trigonometric moments. These cross-checks support, but do not formally verify, the implementation.

## 7. Actual failure: local corrections on very short edges

A path partition with an edge of length 1e−12 has the same physical Neumann spectrum as the unpartitioned interval. The first tested active mode nevertheless produced a useless full-wave bound above 200 and unresolved spatial groups under the original recovery/correction policy. This was a conservative certificate failure, not evidence of an error of size 200 in the raw wave.

Cubic correction coefficients contain L^(−2) and L^(−3). Averaging separately rounded endpoint traces can turn O(machine-epsilon) value inconsistencies into very large second derivatives on a short edge.

The revised policy uses enclosed endpoint values/derivatives and rational midpoints as targets. It anchors a vertex value to an incident shortest edge and assigns the outgoing-sum adjustment to an incident longest edge. The endpoint derivative targets still sum exactly to zero. At a leaf the derivative target is zero. The Hermite proof needs only shared values and exact flux balance, so it remains valid. This is a local conditioning precaution, not a global optimal correction theorem.

Raw recovery also automatically uses 60 decimal digits when the scaled shortest edge is below 1e−6. This conservative trigger is an engineering policy, not a proved precision threshold. Requests and achieved enclosures remain separate. The original mean-target policy remains selectable for paired comparisons.

On the reported length-ratio case, using the **same updated numerical modes**, the mean policy gives a full bound near 1.59e−6, while the length-aware policy gives a bound below 1e−15. Spatial enclosures also become useful. This is a specific regression result, not a guarantee for every extreme graph or a comparison with Brio.

## 8. New independent analytical references

### A subdivided path or cycle

Inserting degree-two Kirchhoff vertices only enforces continuity of the function and its global derivative. A path of total length L therefore has Neumann frequencies n*pi/L, simple for n≥1. A cycle of circumference L has frequencies 2n*pi/L, double, with global cosine/sine functions. Edge reversal changes only the local expression of the global distance coordinate. These references test topology, orientation and severe length ratios without using the trial matrix.

### Two loops meeting at one vertex

Let two loop lengths be L1 and L2, with both ends of both loops attached to one vertex. The positive spectrum, counted with multiplicity, is the union

\[
 \{2n\pi/L_1\},\quad\{2n\pi/L_2\},\quad
 \{2n\pi/(L_1+L_2)\},\qquad n\geq1.
\]

The first two families are normalized loop-localized sine functions. For the third, put k=2n*pi/(L1+L2). A normalized coupled function is

\[
 \sqrt{\frac2{L_1+L_2}}
 \left((-1)^n\cos(k(s-L_1/2)),\ \cos(k(s-L_2/2))\right).
\]

The endpoint values agree because k(L1+L2)/2=n*pi. The outgoing derivative sum vanishes by the corresponding sine identity. Its squared norm is one because sin(kL1)+sin(kL2)=0. It remains well defined when both midpoint cosine denominators would vanish; no division by those cosines is used.

For completeness, use u_i=A_i sin(ks)+B cos(ks), with common vertex value B. The two endpoint equations and flux equation form a 3-by-3 system whose determinant is

\[
 8\sin(kL_1/2)\sin(kL_2/2)\sin(k(L_1+L_2)/2).
\]

Its zeros are precisely the three families. When families coincide, the localized sine functions and coupled cosine function give independent directions. At simultaneous odd-half-loop resonances the displayed coupled formula gives the required sine contrast directly. The zero mode is the single graph constant. These elementary calculations supply additional exact references, not a claim of new spectral theory.

Frequencies are checked using rational pi enclosures, not just a floating pi approximation. Function-subspace comparisons additionally use independent spatial quadrature and remain measured diagnostics.

## 9. What the stress run establishes and leaves open

Eight cases cover subdivided paths, edge-length ratios around 1e6 and 1e12, an unequal cycle, equal/unequal/nearly equal two-loop flowers and a graph combining loops, parallel edges, bridges and a leaf. All base-band groups are enclosed in this run. Twenty-nine positive eigenvalues are checked against independent analytical formulas. The remaining mixed graph has an independent floating consistent-mass FEM cross-check. It is not an analytical reference or an interval-certified FEM eigensolver.

Wave tests use different declared targets for different tasks: 1e−8 on the manufactured path mode, 1e−2 on the more general polynomial bump data, at T=1. Coarse cutoffs that do not establish those targets are refined. Wave refinement certifies its expanded band count and full solution error; the base-band group enclosures are not silently claimed to cover newly added groups.

A separate T study uses the exact even-reflection solution of the interval wave equation as an independent reference for the specified input-float datum. At T about 1e6 the current full bound does not establish 1e−8, even though the measured reference error is much smaller. This is correctly reported as failure of a sufficient bound. Neither a narrow reconstruction sample enclosure nor a small measured error upgrades that status.

Stage timings are recorded. Total experiment time includes analytical/reference checks and independent FEM work. The 24-mode projection diagnostic is an internal single run, not a controlled speedup or Brio comparison. The scalar projection kernel now evaluates only the requested mode instead of constructing the whole basis at every quadrature point. Mandatory validation costs must be included according to the requested output contract in the future comparison.

## 10. References and verification limits

- Davis and Kahan (1970), *The Rotation of Eigenvectors by a Perturbation. III*, SIAM Journal on Numerical Analysis 7(1), 1–46, [DOI 10.1137/0707001](https://doi.org/10.1137/0707001). Publisher metadata/abstract and author publication record checked. Used for established residual/gap/subspace-angle context. Full article was not inspected, and no specific theorem from it is asserted to validate our code.
- Tropp (2022), *ACM 204: Matrix Analysis*, Caltech CMS Lecture Notes 2022-01, [DOI 10.7907/nwsv-df59](https://doi.org/10.7907/nwsv-df59), [author notes](https://www.tropp.caltech.edu/notes/Tro22-Matrix-Analysis-LN.pdf). Lecture 11's spectral-projector discussion and the equal-dimensional projector/principal-angle exercise were inspected. Used for the geometric interpretation. Our graph residual/count and raw-transfer arguments are written out independently above.
- Existing Brio, Berkolaiko, Arioli–Benzi and wave-reconstruction references retain their earlier, documented roles. The new moment/argument-reduction identities are explicitly justified here. No literature novelty or superior performance is inferred.
