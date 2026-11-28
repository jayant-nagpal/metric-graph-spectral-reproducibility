"""Plot the saved wave fields over schematic graph embeddings."""
from pathlib import Path
import argparse
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np

TIME = 0.37
COLORS = ("#236d87", "#ad512d", "#37806b")
plt.rcParams.update(
    {
        "font.size": 9,
        "pdf.fonttype": 42,
        "axes.labelcolor": "#243b48",
        "text.color": "#243b48",
        "axes.formatter.use_mathtext": True,
    }
)


def embedding(graph, edge, s):
    """s is fractional arclength, independent of the schematic embedding."""
    if graph == "Star":
        angle = np.pi / 2 + edge * 2 * np.pi / 3
        return s * np.cos(angle), s * np.sin(angle)
    if graph == "Pumpkin":
        return 2 * s - 1, (1 - edge) * 0.63 * np.sin(np.pi * s)
    if edge == 0:
        return s - 1.0, np.zeros_like(s)
    return (1 - np.cos(2 * np.pi * s)) / np.pi, np.sin(2 * np.pi * s) / np.pi


def wave_panel(ax, name, data):
    at = np.flatnonzero(np.isclose(data["times"], TIME))
    assert len(at) == 1 and data["times"][at[0]] == TIME
    present_vertices = set()
    for i, edge in enumerate(data["edge_ids"]):
        x = data[f"{edge}_x"]
        X, Y = embedding(name, i, x / data["edge_lengths"][i])
        reference = data[f"{edge}_analytical"][at[0]]
        computed = data[f"{edge}_wave"][at[0]]
        color = COLORS[i]
        wall = np.column_stack(
            (np.r_[X, X[::-1]], np.r_[Y, Y[::-1]], np.r_[reference, np.zeros_like(Y)])
        )
        ax.add_collection3d(
            Poly3DCollection(
                [wall], facecolor=color, alpha=0.095, edgecolor="none", zorder=1
            )
        )
        ax.plot(
            X, Y, np.zeros_like(X), color="#384a54", linewidth=1.1, alpha=0.75, zorder=2
        )
        ax.plot(X, Y, reference, color=color, lw=1.7, zorder=4)
        ix = np.unique(np.r_[np.arange(0, len(X), 18), len(X) - 1])
        ax.plot(
            X[ix],
            Y[ix],
            computed[ix],
            marker="o",
            mfc="white",
            mec=color,
            mew=0.8,
            ms=2.8,
            linestyle="none",
            zorder=5,
        )
        present_vertices.update(
            (round(a, 10), round(b, 10)) for a, b in zip(X[[0, -1]], Y[[0, -1]])
        )
    for x, y in present_vertices:
        ax.plot([x], [y], [0], marker="o", ms=3, color="#263440", zorder=3)
    ax.set_title(name, fontsize=12, fontweight="bold", pad=0)
    ax.set(
        xlim=(-1.11, 1.11),
        ylim=(-1.03, 1.03),
        zlim=(-3, 3),
        xticks=[],
        yticks=[],
        zticks=[-2, 0, 2],
    )
    if name == "Star":
        ax.set_zlabel(r"$u_e(x,0.37)$", labelpad=1)
    ax.tick_params(axis="z", pad=-3, labelsize=8)
    ax.set_box_aspect((1, 0.90, 0.78))
    ax.set_proj_type("ortho")
    ax.view_init(elev=23, azim=-57 if name == "Star" else -68)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.fill = False
        axis.pane.set_edgecolor("#d6dce0")
        axis._axinfo["grid"]["color"] = (0.83, 0.87, 0.89, 0.65)


def error_panel(ax, data, bound):
    times = data["times"]
    error = data["measured_absolute_L2"]
    mask = error > 0
    ax.semilogy(times[mask], error[mask], color=COLORS[0], lw=1.15)
    ax.axhline(bound, ls="--", lw=1.1, color="#475767")
    ax.set(xlim=(0, 10), ylim=(1e-16, 1e-12), xlabel="Time", xticks=[0, 5, 10])
    ax.grid(axis="y", alpha=0.2)
    ax.spines[["right", "top"]].set_visible(False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--classic", type=Path, required=True)
    parser.add_argument("--pumpkin", type=Path, required=True)
    parser.add_argument("--bounds", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    pumpkin = args.pumpkin
    classic_bounds = json.loads(args.bounds.read_text(encoding="utf-8"))
    pumpkin_bound = json.loads(
        (pumpkin / "data_enclosure.json").read_text(encoding="utf-8")
    )
    cases = (
        (
            "Star",
            args.classic / "star_arrays.npz",
            classic_bounds["star"]["reference_wave_bound"],
        ),
        (
            "Pumpkin",
            pumpkin / "wave_samples.npz",
            pumpkin_bound["combined_continuous_graph_L2_bound"],
        ),
        (
            "Tadpole",
            args.classic / "tadpole_arrays.npz",
            classic_bounds["tadpole"]["reference_wave_bound"],
        ),
    )
    fig = plt.figure(figsize=(7.35, 8.15))
    fig.subplots_adjust(left=0.02, right=0.98, top=0.91, bottom=0.067)
    gs = fig.add_gridspec(3, 2, width_ratios=[1, 1], hspace=0.30, wspace=0.26)
    for row, (name, path, bound) in enumerate(cases):
        ax = fig.add_subplot(gs[row, 0], projection="3d", computed_zorder=False)
        bx = fig.add_subplot(gs[row, 1])
        with np.load(path, allow_pickle=False) as data:
            wave_panel(ax, name, data)
            error_panel(bx, data, bound)
        ax.set_zlabel(r"$u_e(x,0.37)$", labelpad=1, fontsize=9)
        ax.set_title(name, fontsize=12, fontweight="bold", pad=1)
        bx.set_title(
            f"{name} error over time", fontsize=10, fontweight="bold", loc="left"
        )
        bx.set_ylabel(r"Graph-$L^2$ error")
        bx.tick_params(labelsize=9)
    fig.legend(
        handles=[
            Line2D([0], [0], color="#384a54", lw=1.2, label="Graph at zero height"),
            Line2D(
                [0],
                [0],
                color=COLORS[0],
                lw=1.6,
                label="Analytical profile / sampled error",
            ),
            Line2D(
                [0],
                [0],
                color=COLORS[0],
                marker="o",
                mfc="white",
                lw=0,
                label="Computed samples",
            ),
            Line2D([0], [0], color="#475767", ls="--", label="Uniform error bound"),
        ],
        ncols=2,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.993),
        frameon=False,
        fontsize=9,
    )
    fig.savefig(args.out / "wave_snapshots_3d.pdf", bbox_inches="tight")
    fig.savefig(args.out / "wave_snapshots_3d.png", dpi=175, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
