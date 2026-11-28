"""Enclose the data mismatch from rounding the manufactured parity modes."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
from mpmath import iv

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--run", type=Path, required=True, help="Folder produced by pumpkin_wave.py"
)
HERE = parser.parse_args().run
input_data = json.loads((HERE / "input.json").read_text())
summary = json.loads((HERE / "summary.json").read_text())
iv.dps = 65


def rational(value):
    f = Fraction(value)
    return iv.mpf(f.numerator) / f.denominator


lengths = [rational(e["length"]) for e in input_data["edges"]]
sine_coefficients = []
root_ranges = []
for even, root in zip([False, True], summary["parity_frequencies"]):
    center = iv.mpf(root)
    radius = iv.mpf("1e-54")
    a, b = center - radius, center + radius
    k = iv.mpf([a.a, b.b])
    phase = [k * L / 2 for L in lengths]
    for z in phase:
        assert all(w.a > 0 or w.b < 0 for w in (iv.sin(z), iv.cos(z)))

    def secular(endpoint):
        z = [endpoint * L / 2 for L in lengths]
        return sum(iv.tan(w) if even else iv.cot(w) for w in z)

    f_a, f_b = secular(a), secular(b)
    assert (f_a.b < 0 and f_b.a > 0) if even else (f_a.a > 0 and f_b.b < 0)
    sine_coefficients.append([iv.tan(z) if even else iv.cot(z) for z in phase])
    root_ranges.append(k)

edge_bounds = []
for i, (L, edge) in enumerate(zip(lengths, input_data["edges"])):
    bound = iv.mpf(0)
    data = input_data["wave"]["displacement"][edge["id"]]
    assert list(map(Fraction, data["polynomial"])) == [Fraction(1, 4)]
    assert list(
        map(Fraction, input_data["wave"]["velocity"][edge["id"]]["polynomial"])
    ) == [Fraction(1, 10)]
    for kind, actual_coefficients in [
        ("sine", [row[i] for row in sine_coefficients]),
        ("cosine", [-1, 1]),
    ]:
        for j, ((a, k), actual) in enumerate(zip(data[kind], actual_coefficients)):
            a, k = rational(a), rational(k)
            bound += (
                abs(a - iv.mpf(actual) / (j + 1)) + abs(a) * abs(k - root_ranges[j]) * L
            )
    edge_bounds.append(bound)

upper = iv.sqrt(sum(L * eps**2 for L, eps in zip(lengths, edge_bounds))).b
data_rounding_bound = Fraction("1.50e-15")
if not upper < rational(data_rounding_bound):
    raise RuntimeError("The displacement rounding bound could not be established.")
cert = json.loads((HERE / "certificate.json").read_text())
total = Fraction(cert["uniform_graph_L2_bound_exact"]) + data_rounding_bound
if total > Fraction(cert["conservative_target_exact"]):
    raise RuntimeError("The combined wave and rounding bound exceeds the saved target.")
result = dict(
    root_intervals=list(map(str, root_ranges)),
    data_rounding_bound=float(data_rounding_bound),
    combined_continuous_graph_L2_bound=float(total),
    combined_continuous_graph_L2_bound_exact=str(total),
    reference_geometry="Exact binary64 interval lengths in the solver input",
    method="Pole-free sign brackets, interval amplitudes and sine/cosine Lipschitz bound. Wave stability transfers the displacement-data error.",
)
with (HERE / "data_enclosure.json").open("x") as stream:
    stream.write(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
