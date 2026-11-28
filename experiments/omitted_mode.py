"""Enclose one omitted coefficient using interval arithmetic and analytic Gaussian tails."""
import argparse
import json
from pathlib import Path
from mpmath import iv

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=Path, required=True)
output = parser.parse_args().out
iv.dps = 40
L = [iv.sqrt(n) for n in [2, 3, 5]]
c, w = iv.mpf("0.865"), iv.mpf("0.15")


def phases(k):
    return [k * l / 2 for l in L]


def secular(k, even):
    t = [iv.sin(z) / iv.cos(z) for z in phases(k)]
    return sum(t if even else [1 / f for f in t])


def pos(x):
    assert x.a > 0 or x.b < 0, x
    return bool(x.a > 0)


K = iv.mpf(32)
pole_counts = []
for even in [True, False]:
    poles = []
    for l in L:
        for n in range(1, 31):
            p = (2 * n - 1 if even else 2 * n) * iv.pi / l
            if pos(K - p):
                poles.append(p)
    # One zero between consecutive poles. In the initial interval from zero,
    # only the cotangent sum has a positive root. Check the last partial interval.
    pole_counts.append(len(poles) - int(even) + int(pos(secular(K, even)) == even))
assert sum(pole_counts) == 53, pole_counts
lo, hi = "32.02048410298", "32.02048410300"
k = iv.mpf([lo, hi])
for z in phases(iv.mpf(["32", hi])):
    pos(iv.sin(z))
    pos(iv.cos(z))
even = pos(secular(iv.mpf(lo), True)) != pos(secular(iv.mpf(hi), True))
assert not even  # the bracket encloses an odd-sector root
assert pos(secular(K, True)) == pos(secular(iv.mpf(hi), True))
assert pos(secular(K, False)) == pos(secular(iv.mpf(lo), False))
assert pos(secular(iv.mpf(lo), False)) != pos(secular(iv.mpf(hi), False))
theta = phases(k)
D = [1 / (iv.cos(z) if even else iv.sin(z)) for z in theta]
N = iv.sqrt(
    sum(
        d * d * (l / 2 + (1 if even else -1) * iv.sin(k * l) / (2 * k))
        for d, l in zip(D, L)
    )
)
# Sine/cosine coefficients on the forced edge, in the coordinate starting at vertex 1.
A = D[1] / N * (iv.sin(theta[1]) if even else iv.cos(theta[1]))
B = D[1] / N * (iv.cos(theta[1]) if even else -iv.sin(theta[1]))
alpha = (
    iv.sqrt(iv.pi)
    * w
    / k
    * iv.exp(-((w * k / 2) ** 2))
    * (A * iv.cos(k * c) - B * iv.sin(k * c))
)
exterior = (
    (iv.exp(-((c / w) ** 2)) + iv.exp(-(((L[1] - c) / w) ** 2)))
    * iv.sqrt(A * A + B * B)
    / k**2
)
bound = (abs(alpha) - exterior) / iv.sqrt(sum(L))
assert bound.a > iv.mpf("8.54e-6"), bound
out = {
    "count_below_frequency_32": sum(pole_counts),
    "even_odd_counts": pole_counts,
    "omitted_root_bracket": [lo, hi],
    "sector": "even" if even else "odd",
    "abs_coefficient_whole_line": str(abs(alpha)),
    "exterior_coefficient_error_bound": str(exterior),
    "conservative_sup_lower_bound": 8.54e-6,
    "interval_for_single_mode_inequality": str(bound),
    "scope": "mpmath.iv interval check for exact radicals and decimal forcing parameters. Applies to every approximation in the first-50 mode space plus any constant.",
}
with output.open("x") as stream:
    stream.write(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
