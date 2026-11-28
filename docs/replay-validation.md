# Clean-environment replay

The full reproduction command ran in a fresh Python 3.11.7 virtual environment with the pinned dependencies installed from PyPI. All 126 solver tests and 23 monitor tests passed.

| Check | Fresh replay |
| --- | --- |
| Star wave | 9 positive modes, uniform reference bound about 2.00 × 10⁻¹³ |
| Pumpkin wave | 12 positive modes, uniform reference bound about 2.06 × 10⁻¹³ including the input-rounding adjustment |
| Tadpole wave | 9 positive modes, uniform reference bound about 3.20 × 10⁻¹³ |
| Pumpkin Poisson | 101 positive modes below 60, sampled error about 3.04 × 10⁻⁵ at 50 modes and 5.60 × 10⁻⁹ at 80 |
| Omitted mode 54 | Continuous lower bound greater than 8.54 × 10⁻⁶ |
| Timing | Stage and count studies completed. All 36 measured before/after attempts passed the recorded comparison criteria. |
| Figures | The numerical panels, timing chart and first-mode table were regenerated from the new runs. |

The article reports the publication records, which retain their original rounded values. A replay generates its own values and timing ranges.

Version 1.0.1 generalizes the setup instructions and removes machine-specific paths. Its manifest verifies the portable package, including the copies of the benchmark sources needed for replay. The recorded numerical tables and figures retain the manuscript's original values.
