"""Independent 80-digit radical-geometry roots and omitted-mode diagnostic.
These high-precision computations are diagnostics, not interval certificates.
"""
import argparse
from pathlib import Path
import sys, json
import mpmath as mp
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--run", type=Path, required=True, help="Folder produced by pumpkin_poisson.py"
)
here = parser.parse_args().run
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "solver"))
from metric_graph_solver.poisson_audit import parity_reference

mp.mp.dps = 80
L = [mp.sqrt(n) for n in [2, 3, 5]]
refs = parity_reference(60)
out = []
for approx, _, sector in refs:
    fun = lambda k: sum(
        mp.tan(k * l / 2) if sector == "even" else mp.cot(k * l / 2) for l in L
    )
    k = mp.findroot(
        fun,
        (
            mp.mpf(float(approx)) - mp.mpf("1e-8"),
            mp.mpf(float(approx)) + mp.mpf("1e-8"),
        ),
        solver="secant",
    )
    out.append((k, sector))
a = np.load(here / "arrays.npz")
diff = max(abs(mp.mpf(float(z)) - q[0]) for z, q in zip(a["frequencies"], out))
k, sector = out[50]
theta = [k * l / 2 for l in L]
D = [1 / (mp.cos(t) if sector == "even" else mp.sin(t)) for t in theta]
N = mp.sqrt(
    sum(
        d * d * (l / 2 + (1 if sector == "even" else -1) * mp.sin(k * l) / (2 * k))
        for d, l in zip(D, L)
    )
)
shape = (
    lambda x: D[1]
    / N
    * (mp.cos(k * (x - L[1] / 2)) if sector == "even" else mp.sin(k * (x - L[1] / 2)))
)
F = (
    lambda x: -2
    * (x - mp.mpf(".865"))
    / mp.mpf(".15") ** 2
    * mp.exp(-(((x - mp.mpf(".865")) / mp.mpf(".15")) ** 2))
)
beta = mp.quad(
    lambda x: F(x) * shape(x), [0, mp.mpf(".5"), mp.mpf(".865"), mp.mpf("1.2"), L[1]]
)
alpha = -beta / k**2
lower = abs(alpha) / mp.sqrt(sum(L))
r = {
    "digits": 80,
    "geometry": "symbolic sqrt(2),sqrt(3),sqrt(5)",
    "positive_modes": len(out),
    "max_primary_frequency_discrepancy": str(diff),
    "mode51_frequency": str(k),
    "mode51_poisson_coefficient": str(alpha),
    "exact_basis_tail_sup_lower_diagnostic": str(lower),
    "argument": "For exact ordered truncation, |alpha_51| <= ||tail_50||_infinity * ||phi_51||_L1 <= ||tail_50||_infinity * sqrt(total length). Constant alignment does not alter a positive-mode coordinate.",
    "scope": "80-digit roots/quadrature support the analytical omitted-mode diagnostic; these are not validated interval endpoints.",
}
(here / "high_precision_check.json").write_text(json.dumps(r, indent=2) + "\n")
print(json.dumps(r, indent=2))
