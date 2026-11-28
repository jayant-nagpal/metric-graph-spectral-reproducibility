"""Recompute the star and tadpole waves and bound the effect of stored pi."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solver"))

from metric_graph_solver.validated import Integrals, sqrt_upper
from metric_graph_solver.visual_check import run_case


def corrected_bound(name, row):
    path = ROOT / "solver" / "examples" / f"{name}.json"
    request = json.loads(path.read_text(encoding="utf-8"))
    pi = Integrals().pi()
    stored_pi = Fraction(float("3.141592653589793"))
    square = Fraction(0)
    for edge in request["edges"]:
        terms = request["wave"]["displacement"][edge["id"]]
        derivative_bound = Fraction(0)
        for coefficient, frequency in terms["sine"] + terms["cosine"]:
            k = Fraction(frequency)
            multiple = k / stored_pi
            if multiple not in (Fraction(1, 2), 1, 2):
                raise ValueError(f"Unexpected frequency in {name}: {frequency}")
            exact_k = pi * multiple
            derivative_bound += abs(Fraction(coefficient)) * max(
                abs(k - exact_k.lo), abs(k - exact_k.hi)
            )
        square += derivative_bound**2 * Fraction(edge["length"]) ** 3 / 3
    data_error = sqrt_upper(square)
    wave_error = Fraction(row["wave_certificate"]["uniform_graph_L2_bound_exact"])
    return {
        "pi_data_error_exact": str(data_error),
        "reference_wave_bound_exact": str(data_error + wave_error),
        "reference_wave_bound": float(data_error + wave_error),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    bounds = {}
    for name in ("star", "tadpole"):
        result = run_case(name, args.out)
        bounds[name] = corrected_bound(name, result)
    (args.out / "reference_bounds.json").write_text(
        json.dumps(bounds, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
