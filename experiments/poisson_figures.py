"""Regenerate manuscript figures and tabulated modes from saved replication arrays."""
import argparse
from pathlib import Path
import sys, json
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "solver"))
from metric_graph_solver import poisson_audit as p

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--run", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
here, assets = args.run, args.out
assets.mkdir(parents=True, exist_ok=True)
a = np.load(here / "arrays.npz", allow_pickle=False)
r = json.loads((here / "results.json").read_text())
k = a["frequencies"]
m = a["coefficients"]
alpha = a["alpha"]
colors = ["#507F9A", "#BA8655", "#626970"]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": "#30363A",
        "axes.edgecolor": "#A2A7AA",
        "legend.frameon": False,
        "savefig.dpi": 220,
    }
)
fig = plt.figure(figsize=(7.3, 5.5), layout="constrained")
gs = fig.add_gridspec(2, 2)
axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
# Align both solutions to zero graph mean using 16001 samples per edge.
for n, style in [(50, "--"), (100, ":")]:
    xx = []
    vv = []
    rr = []
    ww = []
    for e, L in enumerate(p.LENGTHS):
        x = np.linspace(0, L, 16001)
        v = alpha[:n] @ (
            m[:n, e, 0, None] * np.sin(k[:n, None] * x)
            + m[:n, e, 1, None] * np.cos(k[:n, None] * x)
        )
        ref = p.exact(e, x)
        w = np.ones(len(x)) * L / (len(x) - 1)
        w[[0, -1]] /= 2
        xx.append(x)
        vv.append(v)
        rr.append(ref)
        ww.append(w)
    meanv = sum(v @ w for v, w in zip(vv, ww)) / p.TOTAL
    meanr = sum(v @ w for v, w in zip(rr, ww)) / p.TOTAL
    for e, (x, v, ref) in enumerate(zip(xx, vv, rr)):
        if n == 50:
            axes[0].plot(
                x / p.LENGTHS[e],
                ref - meanr,
                color=colors[e],
                lw=1.4,
                label=f"Edge {e+1}: reference",
            )
        axes[0].plot(
            x[::100] / p.LENGTHS[e],
            (v - meanv)[::100],
            style,
            color=colors[e],
            lw=0.9,
            label=f"{n} modes" if e == 0 else None,
        )
        if n == 50:
            axes[1].plot(
                x / p.LENGTHS[e],
                v - ref - meanv + meanr,
                color=colors[e],
                lw=1.1,
                label=f"Edge {e+1}",
            )
axes[0].set(
    xlabel="Relative arclength x / L",
    ylabel="Mean-zero displacement",
    title="Poisson solution",
)
axes[0].legend(fontsize=6.6, loc="upper right")
axes[1].set(
    xlabel="Relative arclength x / L",
    ylabel="Signed error",
    title="First 50 positive modes",
)
axes[1].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
axes[1].legend(fontsize=7)
n = [v["positive_modes"] for v in r["errors"]]
err = [v["mean_aligned_sampled_max"] for v in r["errors"]]
l2 = [v["mean_aligned_graph_L2"] for v in r["errors"]]
axes[2].semilogy(n, err, "o-", c=colors[0], ms=3, label="Sampled maximum")
axes[2].semilogy(n, l2, "s--", c=colors[1], ms=3, label="Graph L2 estimate")
axes[2].axhline(1e-8, c="#626970", lw=0.8, ls=":", label="Reported 1e-8 level")
axes[2].set(
    xlabel="Positive modes retained", ylabel="Absolute error", title="Truncation study"
)
axes[2].legend(fontsize=7)
for ax in axes:
    ax.grid(axis="y", alpha=0.13)
fig.savefig(assets / "brio_pumpkin_replication.png")
plt.close(fig)
# Actual numerical eigenfunction coefficients, not an analytical basis substituted for output.
rows = []
for j in range(8):
    rows.append(
        {
            "mode": j + 1,
            "frequency": float(k[j]),
            "eigenvalue": float(k[j] ** 2),
            "edge_sine_cosine_coefficients": m[j].tolist(),
            "poisson_coordinate": float(alpha[j]),
        }
    )
(assets / "first_modes.json").write_text(json.dumps(rows, indent=2) + "\n")
tex = r"""\begin{table}[tb]\centering\small
\begin{tabular}{@{}rrrr@{}}\toprule
Mode & $\widehat k_j$ & $\widehat\lambda_j=\widehat k_j^2$ & $\widehat\alpha_j$\\\midrule
"""
for q in rows:
    tex += f"{q['mode']} & {q['frequency']:.10f} & {q['eigenvalue']:.10f} & ${q['poisson_coordinate']:.5e}$\\\\\n"
tex += r"""\bottomrule\end{tabular}
\caption{First eight positive modes on the radical-length pumpkin. The Poisson coordinate is $\widehat\alpha_j=-\langle\widehat\phi_j,F-\overline F\rangle_\Gamma/\widehat k_j^2$. Signs depend on the returned eigenfunction. Full edge coefficients and all 101 modes are retained in the reproduction data.}\label{tab:pumpkin-modes}\end{table}
"""
# Correct scientific TeX notation
import re

tex = re.sub(
    r"([+-]?\d\.\d+)e([+-]\d+)",
    lambda q: q[1] + r"\times10^{" + str(int(q[2])) + "}",
    tex,
)
(assets / "table_pumpkin_modes.tex").write_text(tex)
# Supplement plot of three exact mode shapes (L=1).
fig, axes = plt.subplots(1, 3, figsize=(10, 2.8), layout="constrained")
x = np.linspace(0, 1, 401)
s = np.linspace(0, 2, 801)
families = [
    (np.zeros_like(x), np.sin(np.pi * s), "Loop-only"),
    (
        np.sqrt(2 / 3) * np.cos(np.pi * x),
        np.sqrt(2 / 3) * np.cos(np.pi * (s - 1)),
        "Integer symmetric",
    ),
    (
        2 / np.sqrt(3) * np.cos(np.pi * x / 2),
        -np.cos(np.pi * (s - 1) / 2) / np.sqrt(3),
        "Half-integer symmetric",
    ),
]
for ax, (tail, loop, name) in zip(axes, families):
    ax.plot(x, tail, c=colors[0], label="Tail")
    ax.plot(s, loop, c=colors[2], ls="--", label="Loop")
    ax.set(xlabel="Arclength", ylabel="Normalized amplitude", title=name)
    ax.grid(axis="y", alpha=0.13)
axes[0].legend(fontsize=8)
fig.savefig(assets / "tadpole_mode_families.png")
plt.close(fig)
# Direct source-family quadrature checks. These support the algebra, not a new theorem.
z, w = np.polynomial.legendre.leggauss(160)
x = (z + 1) / 2
s = z + 1
checks = []
for n in range(1, 7):
    norm2 = float(
        (3 / 2)
        * (
            np.dot(w / 2, np.cos(n * np.pi * x) ** 2)
            + np.dot(w, np.cos(n * np.pi * s) ** 2)
        )
    )
    checks.append(
        {
            "n": n,
            "printed_integer_family_squared_norm": norm2,
            "corrected_squared_norm": norm2 * 4 / 9,
        }
    )
(assets / "tadpole_normalization_check.json").write_text(
    json.dumps(checks, indent=2) + "\n"
)
print("Figures, first-mode table and tadpole norm checks saved.")
