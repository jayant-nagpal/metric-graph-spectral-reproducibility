# A cheaper complete helper-to-public transfer bound

Self-contained working derivation for the SAME finite unweighted Kirchhoff–Neumann operator and original graph-L2 metric. It introduces no new eigenvalue theorem. Independent review of the derivation and implementation remains pending. Earlier count/Gram/gap/residual hypotheses still apply.

For one original edge, x in [0,L], let a helper column be h(x)=Ah sin(kh x)+Bh cos(kh x), and the fixed public column be p(x)=Ap sin(kp x)+Bp cos(kp x). All these parameters mean the exact real numbers represented by their stored rational/binary64 values. Orientation and coordinate conversion are already encoded in the edge coefficients.

Sine and cosine are 1-Lipschitz, by the fundamental theorem of calculus and their derivative bounds. Split h-p into coefficient changes at frequency kp plus frequency changes with coefficients Ah,Bh. Consequently

|h(x)-p(x)| <= c+d*x,

c=|Ah-Ap|+|Bh-Bp|, d=|kh-kp|*(|Ah|+|Bh|).

Integrating the squared nonnegative envelope gives the exact rational upper bound

||h-p||²_edge <= c² L+c*d*L²+d² L³/3.

Sum this bound over all original edges and columns in a group. Call the resulting upper bound D². Then the helper-minus-public column operator has operator norm at most its Frobenius norm, which is at most D. For difference columns dj and coefficient vector z, the triangle and Cauchy–Schwarz inequalities give ||sum(zj*dj)|| <= sum(|zj|*||dj||) <= ||z||₂*sqrt(sum(||dj||²)). This explains the column-operator bound without an additional spectral theorem. It is a bound on the COMPLETE raw-function difference, including both frequency and coefficient changes. No small-angle approximation or cancellation assumption is used.

A Gram matrix contains the pairwise graph-L2 inner products of the columns. Its lower bound gh means every coefficient combination z has squared norm at least gh*||z||₂². Inner products conjugate the first slot, as in the existing model. Let gh be an established lower bound for the Gram matrix of the RAW helper group, supplied by the existing full spatial certificate. For any coefficient vector z, ||Hraw*z|| >= sqrt(gh)*||z||. By the reverse triangle inequality,

||P*z|| >= [sqrt(gh)-D]*||z||.

Thus if a rigorous lower bound for sqrt(gh) exceeds a rigorous upper bound for D, their squared positive difference supplies a valid PUBLIC Gram lower bound gp. Otherwise this route refuses to establish independence. This avoids recomputing a public Gram matrix without assuming it equals the helper Gram matrix.

The existing helper certificate also bounds the Frobenius norm of its conforming polynomial correction by Ch. The full corrected-helper minus public difference is therefore at most Ch+D by the triangle inequality. Set C²=(Ch+D)² using outward rational square-root bounds. With the existing helper residual Frobenius bound R and outside gap delta, the unchanged public-span transfer theorem gives

public span distance <= [R/delta + C]/sqrt(gp).

All quantities entering the decision are outward rational bounds. The final predicate still requires every group, independent counts, positive Gram/gap, the residual projection hypothesis, and the SAME requested 1e-8 raw-span target. Failed independence or an insufficient bound remains a refusal.

Compared with full trig-product integration of the difference, the new envelope can be more conservative. It reduces work, not the numerical error of the returned modes. The public frequency/coefficient arrays remain unchanged. The helper's existing count, residual, Gram and eigenvalue-enclosure calculations remain complete. Positive groups use this transfer; the component-constant zero-mode span retains its existing interpretation.

Exact mapped helper parameters will be saved so that the rational envelope and Gram/triangle arithmetic can be recomputed from the certificate and public spectrum. Cross-checks will compare the envelope to independently integrated differences and the existing validated expression calculations on small examples. These are implementation checks, not a substitute for the proof or independent review.

If the envelope route cannot establish the requested public bound, the existing full-transfer integration remains a final fallback under the SAME total deadline. Counts and the helper proposal are reused. Neither an insufficient envelope nor a partial full-transfer calculation is accepted.
