"""Run the manuscript experiments from a checkout of this repository."""
import argparse
from datetime import datetime
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SOLVER = ROOT / "solver"
EXPERIMENTS = ROOT / "experiments"
EVIDENCE = ROOT / "evidence"


def command(*args, cwd=ROOT):
    argv = [sys.executable, *map(str, args)]
    print("Running", " ".join(map(str, args)), flush=True)
    subprocess.run(argv, cwd=cwd, check=True)


def experiment(script, *args):
    command(EXPERIMENTS / script, *args)


def run_waves(out):
    experiment("classic_waves.py", "--out", out / "classic")
    experiment("pumpkin_wave.py", "--out", out / "pumpkin")
    experiment("pumpkin_wave_enclosure.py", "--run", out / "pumpkin")


def run_poisson(out):
    experiment("pumpkin_poisson.py", "--out", out)
    experiment("pumpkin_radical_roots.py", "--run", out)
    experiment("omitted_mode.py", "--out", out / "one_mode_check.json")


def run_timings(out):
    experiment("stage_timing.py", "--out", out / "stages")
    experiment("count_timing.py", "--out", out / "count_reduction.json")
    command(SOLVER / "benchmarks" / "quadrant" / "compare.py", "--out", out / "matched")


def draw_figures(out, waves=None, poisson=None, timings=None):
    if waves is None:
        classic = SOLVER / "validation" / "textbook"
        pumpkin = EVIDENCE / "wave"
        bounds = pumpkin / "classic_reference_bounds.json"
    else:
        classic, pumpkin = waves / "classic", waves / "pumpkin"
        bounds = classic / "reference_bounds.json"

    if poisson is None:
        poisson = EVIDENCE / "poisson"
    stages = (
        EVIDENCE / "timing" / "stage_measures.json"
        if timings is None
        else timings / "stages" / "stage_measures.json"
    )
    experiment(
        "diagnostic_figures.py",
        "--classic",
        classic,
        "--bounds",
        bounds,
        "--stage-measures",
        stages,
        "--out",
        out,
    )
    experiment(
        "wave_figures.py",
        "--classic",
        classic,
        "--pumpkin",
        pumpkin,
        "--bounds",
        bounds,
        "--out",
        out,
    )
    experiment("poisson_figures.py", "--run", poisson, "--out", out)


def run_tests():
    command("-m", "unittest", "discover", "-s", "tests", cwd=SOLVER)
    command("-m", "unittest", "discover", "-s", "experiments", "-p", "test_monitor.py")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "task",
        choices=("quick", "all", "waves", "poisson", "timings", "figures", "tests"),
    )
    parser.add_argument("--out", type=Path, help="New directory for generated files")
    args = parser.parse_args()
    command(SOLVER / "verify_release.py")
    config = os.environ
    for variable in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "BLIS_NUM_THREADS",
    ):
        config[variable] = "1"
    if args.task == "tests":
        run_tests()
        return

    timestamp = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    out = (args.out or ROOT / "runs" / f"{args.task}-{timestamp}").resolve()
    out.mkdir(parents=True)
    config["MPLCONFIGDIR"] = str(out / ".matplotlib")
    if args.task == "quick":
        command(
            SOLVER / "run_graph.py",
            "--input",
            SOLVER / "examples" / "star.json",
            "--out",
            out / "star",
            "--timeout",
            120,
            cwd=SOLVER,
        )
    elif args.task == "all":
        waves, poisson, timings = out / "waves", out / "poisson", out / "timings"
        run_waves(waves)
        run_poisson(poisson)
        run_timings(timings)
        draw_figures(out / "figures", waves=waves, poisson=poisson, timings=timings)
        run_tests()
    elif args.task == "waves":
        run_waves(out)
    elif args.task == "poisson":
        # The experiment creates its own result folder.
        run_poisson(out / "poisson")
    elif args.task == "timings":
        run_timings(out)
    elif args.task == "figures":
        draw_figures(out)
    print(f"Results saved in {out}")


if __name__ == "__main__":
    try:
        main()
    except FileExistsError as error:
        raise SystemExit(
            f"Choose a new output folder. Already exists: {error.filename}"
        )
    except subprocess.CalledProcessError as error:
        raise SystemExit(
            f"Replay stopped at command exit code {error.returncode}. Inspect the saved results."
        )
