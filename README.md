# Verified spectral solutions on Kirchhoff–Neumann metric graphs

Reproduction repository for the study by Jayant Nagpal and Vaibhav Mehandiratta. The solver treats each edge as an interval and joins the edge solutions by continuity and Kirchhoff flux balance. This repository includes the fixed inputs, solver, analytical comparisons, numerical records and figure scripts.

<p align="center">
  <img src="evidence/figures/wave_snapshots.png" width="640"
       alt="Three metric-graph wave snapshots beside their sampled errors and uniform bounds">
</p>

The left panels show displacement at time 0.37. The right panels show sampled errors and uniform graph-L² bounds. This norm is the square root of the sum of the integrals of squared error over the edges.

| Wave benchmark | Positive modes | Recorded uniform graph-L² bound on [0, 10] |
| --- | ---: | ---: |
| Star | 9 | 2.379 × 10⁻¹³ |
| Pumpkin, lengths √2, √3, √5 | 12 | 2.300 × 10⁻¹³ |
| Tadpole, tail 1 and circumference 2 | 9 | 3.303 × 10⁻¹³ |

The Gaussian Poisson study on the pumpkin is a separate test. Its sampled maximum error is about 3.04 × 10⁻⁵ with 50 positive modes and 5.60 × 10⁻⁹ with 80. The omitted-mode analysis gives a continuous lower bound of 8.54 × 10⁻⁶ for any approximation in the span of the first 50 positive modes and the constant.

## Start here

Download and unzip the repository. Use [the step-by-step guide](docs/reproduce.md) to open a terminal in the repository folder, install Python 3.11 and the pinned packages, and run:

    python reproduce.py quick
    python reproduce.py all

The first command checks one star input. The second recomputes the study, redraws the numerical figures and runs the regression tests. Each computation writes to a new folder.

## Repository contents

| Path | Contents |
| --- | --- |
| [docs/reproduce.md](docs/reproduce.md) | Download, setup and replay instructions for macOS, Linux and Windows |
| [docs/numerical-supplement/main.tex](docs/numerical-supplement/main.tex) | Numerical supplement and additional benchmark tables |
| [docs/claim-to-replay.md](docs/claim-to-replay.md) | Map from manuscript claims to replay commands and output files |
| [docs/reference-audit.md](docs/reference-audit.md) | Bibliography verification and the role of each source |
| [experiments/](experiments/) | Portable experiment and plotting scripts |
| [evidence/](evidence/) | Recorded numerical results and manuscript figures |
| [solver/](solver/) | Frozen v1.0.0 solver, fixtures and tests |
| [docs/replay-validation.md](docs/replay-validation.md) | Fresh-environment replay checks |
| [CITATION.cff](CITATION.cff) | Citation metadata |

The timing comparison with the reciprocal-condition search uses a reconstruction of the published method. Timing ranges describe runs on the recorded system. The equal-edge pumpkin in the frozen solver is a separate multiplicity calibration.
