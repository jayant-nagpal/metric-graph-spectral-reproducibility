"""Plot the star and tadpole diagnostics and the measured stage timings."""
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def plot_classic(results, bounds, output):
    for name in ("star", "tadpole"):
        record = load(results / f"{name}_results.json")
        wave = record["wave_certificate"]
        groups = record["spatial"]["groups"]
        indices = range(1, len(groups) + 1)
        distances = [group["raw_subspace_distance_upper_display"] for group in groups]
        fig, (a, b) = plt.subplots(1, 2, figsize=(8.3, 3.1), layout="constrained")
        a.semilogy(indices, distances, "o-", color="#507f9a", label="Subspace bound")
        a.axhline(1e-8, color=".5", ls=":", label="Spatial target")
        a.set(
            xlabel="Counted spectral group",
            ylabel="Subspace distance",
            ylim=(1e-17, 4e-8),
        )
        a.set_xticks(indices)
        with np.load(results / f"{name}_arrays.npz", allow_pickle=False) as data:
            b.semilogy(
                data["times"],
                np.maximum(data["measured_absolute_L2"], 1e-18),
                color="#507f9a",
                label="Measured reference error",
            )
        b.axhline(
            bounds[name]["reference_wave_bound"],
            color="#ba8655",
            ls="--",
            label="Uniform reference bound",
        )
        b.axhline(
            wave["conservative_target_display"], color=".5", ls=":", label="Wave target"
        )
        b.set(xlabel="Time", ylabel="Graph-L2 wave error", ylim=(1e-18, 1e-7))
        a.legend(fontsize=8, frameon=False, loc="lower left")
        b.legend(fontsize=7, frameon=False, loc="lower right")
        fig.savefig(output / f"{name}_accuracy.png", dpi=180)
        plt.close(fig)


def plot_timing(stage_measures, output):
    rows = [
        next(
            row
            for row in stage_measures["sensitivity"]
            if row["graph"] == graph and row["variant"] == "default"
        )
        for graph in ("star", "tadpole")
    ]
    stages = [
        ("setup", "Setup", "#c9ced5"),
        ("search_excluding_recovery", "Search", "#b04822"),
        ("recovery", "Recovery", "#e08b63"),
        ("independent_band_count", "Band count", "#d6b57b"),
        ("spatial_verification", "Spatial verification", "#36728b"),
        ("projection", "Projection", "#94baaa"),
        ("wave_verification", "Wave verification", "#225848"),
    ]
    fig, ax = plt.subplots(figsize=(8, 2.75), layout="constrained")
    start = np.zeros(2)
    for key, label, color in stages:
        values = np.array([1000 * row["times"][key]["median"] for row in rows])
        ax.barh([0, 1], values, left=start, height=0.44, color=color, label=label)
        start += values
    ax.set(
        yticks=[0, 1],
        yticklabels=["Star", "Tadpole"],
        xlabel="Stage median time (ms)",
        xlim=(0, max(160, max(start) * 1.04)),
    )
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=0.18)
    ax.legend(
        ncols=4,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        frameon=False,
        fontsize=8.5,
    )
    fig.savefig(output / "algorithm_stage_timing.pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("classic", "bounds", "stage-measures", "out"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    plot_classic(args.classic, load(args.bounds), args.out)
    plot_timing(load(args.stage_measures), args.out)


if __name__ == "__main__":
    main()
