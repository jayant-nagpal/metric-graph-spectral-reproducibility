"""Recreate the stage-timing audit with fresh one-thread worker processes."""
import argparse
import json
from pathlib import Path
from statistics import median
import subprocess
import sys

HERE = Path(__file__).resolve().parent
GRAPH_NAMES = ("star", "pumpkin", "tadpole")
VARIANTS = ("default", "coarse_window", "fine_window", "taylor_1e30")


def run_audit(out):
    out.mkdir(parents=True)
    summaries = []
    for graph in GRAPH_NAMES:
        measured = {variant: [] for variant in VARIANTS}
        for repetition in range(-1, 3):
            offset = (repetition + 1) % len(VARIANTS)
            for variant in VARIANTS[offset:] + VARIANTS[:offset]:
                path = out / f"{graph}_{variant}_{repetition}.json"
                command = [
                    sys.executable,
                    str(HERE / "sensitivity_worker.py"),
                    "--release",
                    str(HERE.parent / "solver"),
                    "--graph",
                    graph,
                    "--variant",
                    variant,
                    "--out",
                    str(path),
                ]
                subprocess.run(command, check=True, timeout=120)
                run = json.loads(path.read_text(encoding="utf-8"))
                if not run["accepted"]:
                    raise RuntimeError(f"{graph} {variant}: {run['reason']}")
                if repetition >= 0:
                    measured[variant].append(run["seconds"])
        for variant, rows in measured.items():
            times = {
                key: {"median": median(row[key] for row in rows)} for key in rows[0]
            }
            summaries.append({"graph": graph, "variant": variant, "times": times})
    (out / "stage_measures.json").write_text(
        json.dumps({"sensitivity": summaries}, indent=2) + "\n", encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    run_audit(parser.parse_args().out)


if __name__ == "__main__":
    main()
