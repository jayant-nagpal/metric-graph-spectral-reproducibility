# Verified quadrant reduction

Started 21 November 2026; qualification continued 22 November 2026. This is established argument reduction adapted to our exact rational verification, not a new trigonometric algorithm or a spectral novelty claim.

For z rational, choose an integer q near 2z/pi_mid, where pi_mid is the midpoint of the existing rational pi enclosure. No correctness claim requires this integer to be the exact nearest one. The addition identities hold for every integer q:

    z = q*pi/2 + r.

If Pi encloses pi, then R = [z,z] - q*Pi/2 encloses the true residual r, including all outward rounding. Let c be the exact midpoint of R and delta its radius. The trigonometric identities identify sin(z) or cos(z) with a signed sin(r) or cos(r), depending on q modulo4. The current Taylor routine encloses that function at c. Since absolute real sine/cosine derivatives are at most1, enlarging that enclosure by delta encloses the function at r. Restoring the exact sign and intersecting with [-1,1] preserve validity.

For |z|<=1 the same unreduced Taylor routine is retained. For larger phases, the chosen residual midpoint is approximately within pi/4. This typically decreases terms and rational numerator/denominator growth, especially near multiples of pi/2. The Taylor tolerance remains1e-42 and the moment/Gram/residual/transfer/acceptance formulas remain unchanged.

The original public z, frequencies, graph lengths and recovered coefficients are not rounded or snapped. The cache remains keyed by original exact rational (kind,z); only internal series arguments change. Large q amplifies pi uncertainty, and that full uncertainty is preserved. If it becomes too large, the resulting bounds can be inconclusive; the change does not manufacture precision.

The external final spatial/solution target is1e-8 in the pilot. This is distinct from machine epsilon and from the internal Taylor target. Our unchanged numerical spectra continue to be checked against analytical references; a complete solution is only guaranteed within its stated graph-L2 bound and assumptions.

Primary identities and series: NIST DLMF §4.21 https://dlmf.nist.gov/4.21 and §4.19 https://dlmf.nist.gov/4.19. Our Lipschitz enclosure propagation is the explicit reasoning above. High-precision reference tests support implementation, not formal verification of the program.
