"""Reproduce the Gaussian Poisson experiment on Brio et al.'s pumpkin."""
import argparse
from pathlib import Path
import sys, json, time, hashlib
import numpy as np

release = Path(__file__).resolve().parents[1] / "solver"
sys.path.insert(0, str(release))
from verify_release import verify_release

verify_release()
from metric_graph_solver import poisson_audit as p
from solver_revision_v2.discovery import discover_adaptive
from scipy.special import erf

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=Path, required=True)
out = parser.parse_args().out
out.mkdir(parents=True, exist_ok=False)
start = time.perf_counter()
s = discover_adaptive(
    p.GRAPH, 60.0, coverage_options=dict(max_cells=4096, max_refinements=3)
)
k, m = p.positive_arrays(s)
refs = p.parity_reference(60.0)
kr = np.array([r[0] for r in refs])
mr = np.array([r[1] for r in refs])
beta, alpha = p.coefficients(k, m, 360)
b2, a2 = p.coefficients(k, m, 240)
br, ar = p.coefficients(kr, mr, 360)
if len(k) != 101 or len(k) != len(kr) or max(abs(k - kr)) > 1e-10:
    raise RuntimeError("Spectral disagreement")
errors = [
    p.error_metrics(k, m, alpha, np.arange(n), 4001)
    for n in [10, 20, 30, 40, 49, 50, 60, 80, 100]
]
fifty = p.error_metrics(k, m, alpha, np.arange(50), 16001)
parity = p.error_metrics(kr, mr, ar, np.arange(50), 16001)
cut = p.error_metrics(k, m, alpha, np.flatnonzero(k <= 50), 16001)
# Direct formula in paper Eqs50-52, with3sqrt(pi)/40 on edge2.
changes = []
for j, L in enumerate(p.LENGTHS):
    x = np.linspace(0, L, 4001)
    printed = [
        lambda x: -0.04431134627263788525 + 0.06267946415920350157 * x,
        lambda x: 0.08862269254527577050
        - 0.10232143801160161859 * x
        + 3 * np.sqrt(np.pi) / 40 * erf((200 * x - 173) / 30),
        lambda x: -0.04431134627263788525 + 0.03964197385239476854 * x,
    ][j](x)
    changes.append(printed - p.exact(j, x))
allvalues = np.concatenate(changes)
shift = float(np.mean(allvalues))
printed_error = max(float(np.max(abs(v - shift))) for v in changes)
row = dict(
    status="completed",
    scope="fresh frozen-v1 adaptive discovery, exact band count, Gaussian Poisson projection and independent floating parity/reference checks; not a full per-group spatial or continuous-sup certificate",
    lengths=p.LENGTHS.tolist(),
    cutoff=60,
    positive_directions=len(k),
    band_count=s.coverage_certificate,
    max_frequency_difference_parity=float(max(abs(k - kr))),
    projection_240_360_difference=float(max(abs(beta - b2))),
    fifty_positive=fifty,
    independent_parity_fifty=parity,
    cutoff_fifty=cut,
    printed_exact_solution_difference_after_constant=printed_error,
    removed_forcing_mean=p.MEAN,
    errors=errors,
    seconds=time.perf_counter() - start,
    source_manifest_sha256=hashlib.sha256(
        (release / "MANIFEST_SHA256.json").read_bytes()
    ).hexdigest(),
    conclusion="Fifty-positive-mode1e-8 assertion not reproduced; cause not established. Frequency cutoff50 is a different experiment.",
)
(out / "results.json").write_text(json.dumps(row, indent=2) + "\n")
np.savez_compressed(
    out / "arrays.npz",
    frequencies=k,
    coefficients=m,
    beta=beta,
    alpha=alpha,
    reference_frequencies=kr,
    reference_coefficients=mr,
    reference_alpha=ar,
    lengths=p.LENGTHS,
)
print(
    json.dumps(
        {
            key: row[key]
            for key in [
                "positive_directions",
                "max_frequency_difference_parity",
                "projection_240_360_difference",
                "fifty_positive",
                "printed_exact_solution_difference_after_constant",
                "seconds",
            ]
        },
        indent=2,
    )
)
