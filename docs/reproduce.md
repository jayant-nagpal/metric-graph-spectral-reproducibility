# Reproduce the numerical experiments

On GitHub, choose **Code → Download ZIP** and unzip the download. If you received the ZIP directly from the authors, start by unzipping that file. Open a terminal in the extracted folder next to `README.md` and `reproduce.py`. The commands below run from that folder. Git and LaTeX are optional for the numerical experiments.

## 1. Set up Python

Install [Python 3.11](https://www.python.org/downloads/) or use a Python 3.11 installation you already have. The recorded and clean-install checks used Python 3.11.7. A virtual environment keeps these package versions separate from other projects.

On macOS, open Terminal. Type `cd `, drag the extracted folder into the window, and press Enter. On Linux, open a terminal in the folder with your file manager, or type `cd` followed by the folder path. Run one line at a time.

    python3.11 --version
    python3.11 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    python -m pip check

On Windows, open PowerShell in the extracted folder. Run the commands below. Using the environment's Python directly avoids changing the PowerShell execution policy.

    py -3.11 --version
    py -3.11 -m venv .venv
    .\.venv\Scripts\python.exe -m pip install -r requirements.txt
    .\.venv\Scripts\python.exe -m pip check

For the commands available in native Windows, substitute `.\.venv\Scripts\python.exe` for `python`. Use Linux under Windows Subsystem for Linux (WSL) for the full replay and the monitor tests, which use POSIX process groups. In WSL, follow the Linux setup instructions and create a separate Python environment. If installation reports missing wheels, confirm that you are using 64-bit Python 3.11 on a platform supported by the pinned NumPy and SciPy releases. Package installation requires internet access.

## 2. Run one star calculation

    python reproduce.py quick

The first message reports whether the solver files match the release checksums. Follow the printed results path and open `star/result.json` in a text editor. The expected status is `spatial_and_wave_resolved` with `accepted: true`. The band has nine positive modes and one component constant. Frequencies are square roots of eigenvalues. The JSON fields group the settings, returned modes and error bounds.

## 3. Recompute the study

    python reproduce.py all

This recomputes the wave and Poisson results, replays the two timing studies and the counting benchmark, redraws the numerical figures and runs the tests. It takes longer than the quick check. Leave the terminal open until it prints the results folder. Saved publication results are under `evidence/`. The replay creates a separate directory under `runs/`.

You can also run just one part.

| Command | Purpose |
| --- | --- |
| `python reproduce.py waves` | Compute and verify the three waves and compare them with the analytical families. |
| `python reproduce.py poisson` | Recompute the Gaussian Poisson study and the omitted-mode lower bound. |
| `python reproduce.py timings` | Replay the instrumented stage runs, exact pencil comparison and matched arithmetic timings. |
| `python reproduce.py figures` | Redraw the figures from the archived numerical records. |
| `python reproduce.py tests` | Run the frozen solver and monitor tests. |

Append `--out runs/my-first-full-run` to choose an output folder. Use a new directory for each replay. Enclose paths with spaces in double quotes.

## 4. Read the results

| Path inside a full run | What to check |
| --- | --- |
| `waves/classic/star_results.json` and `waves/classic/tadpole_results.json` | Each should pass. See `spatial.groups` for the eigenspace checks. The uniform wave bounds including the stored-π adjustment are in `waves/classic/reference_bounds.json`. |
| `waves/pumpkin/summary.json` and `waves/pumpkin/data_enclosure.json` | The count is 12 positive modes below frequency 8. The enclosure adds the displacement error due to rounding the input. The stored binary64 edge lengths define the reference graph. |
| `poisson/results.json` | The count is 101 positive modes below frequency 60. The `errors` records give the sampled maximum and quadrature estimate at the requested mode counts. |
| `poisson/high_precision_check.json` | An 80-digit parity calculation provides a comparison against exact radical lengths. |
| `poisson/one_mode_check.json` | The interval check isolates mode 54 and establishes the continuous truncation lower bound. |
| `timings/stages/stage_measures.json` | Stage medians. The timing figure sums these medians. |
| `timings/count_reduction.json` | Both routines produce the same integer on each tested pencil. |
| `timings/matched/comparison_summary.json` | Matched before/after timing ranges and agreement of the returned modes and coefficients within each comparison. |
| `figures/` | Numerical figures, numerical mode table and plotting diagnostics. |

Compare statuses, mode counts and error scales with those in the paper. BLAS and platform differences can change the last digits, the choice of basis inside a repeated eigenspace, and the elapsed times. If a mode changes sign, its coefficient changes sign as well. The reconstructed wave is unchanged. Sampled errors and estimates from quadrature describe the evaluation grid. The wave certificate gives a graph-L² bound for the corrected mathematical reconstruction at all times in the stated interval.

## 5. Diagnose a failure or try a different graph

If the checksum step fails, obtain a fresh copy. The checksum includes the original line endings. If an experiment stops early, look at the last command printed in the terminal and the partial records in the run directory. In a general graph run, check `status`, `accepted` and `reason` in `result.json` before using mode lists or samples. An unresolved result means a requested check was not established at the supplied settings.

To run a graph directly, first use the bundled input:

    python solver/run_graph.py --input solver/examples/star.json --out runs/my-star --timeout 120

Copy the example JSON before editing. Each edge has a unique ID, a start vertex, an end vertex and a positive length. Parallel edges keep distinct IDs. A loop has the same start and end vertex. Leaves have Neumann conditions. For a spatial-only run, remove the `wave` object and the comma preceding it. To specify wave data, use a polynomial coefficient list in increasing powers and optional sine or cosine `[amplitude, frequency]` pairs.

## 6. Compile the numerical supplement

Upload the contents of `docs/numerical-supplement/` as an Overleaf project with `main.tex` as the main document. With a local TeX installation, you can run `latexmk -pdf main.tex` from inside that directory.
