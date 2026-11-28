# Manuscript claims and replay commands

Run commands from the repository root after the [Python setup](reproduce.md). The recorded publication outputs and new replay outputs are separate. Last-digit values and timings can vary across systems.

| Manuscript evidence | Command | Where to check the result |
| --- | --- | --- |
| Star and tadpole wave fields, eigenspaces, exact-family frequency checks and stored-π adjustment | `python reproduce.py waves` and `python reproduce.py timings` | `waves/classic/*_results.json` and `reference_bounds.json` give the mode-space and wave checks. Instrumented `timings/stages/{star,tadpole}_default_0.json` files include the analytical frequency-error upper bounds. |
| Pumpkin wave and parity reference, including the constant velocity mode | `python reproduce.py waves` | `waves/pumpkin/summary.json`, `spatial.json`, `certificate.json` and `data_enclosure.json` give the mode count, reference roots and wave bound. |
| Gaussian Poisson solution, direct integration, 50/80/100-mode errors, independent parity and 80-digit comparisons | `python reproduce.py poisson` | `results.json` includes the 16,001-point 50-mode comparison and the 4,001-point convergence records. `arrays.npz` stores the modes and coefficients. `high_precision_check.json` compares with exact radical lengths at 80 digits. |
| Continuous lower bound from omitted mode 54 | `python reproduce.py poisson` | `one_mode_check.json` records the pole counts, root bracket and interval inequality on the exact radical-length graph. |
| Stage costs and matched arithmetic comparison | `python reproduce.py timings` | `stages/stage_measures.json` and `matched/comparison_summary.json` contain the stage medians, before/after results and timing ranges. |
| Equal integer counts in full elimination and vertex condensation | `python reproduce.py timings` | `count_reduction.json` records both integers on every run, the matrix sizes and the timed comparisons. |
| Circle example, monitor checks and distinct success, refusal and invalid-input cases | `python reproduce.py tests` plus the commands below | The solver tests replay the circle checks. The monitor suite and example requests test the status distinctions. |
| Numerical figures | `python reproduce.py figures` or `python reproduce.py all` | The first uses the publication records. The full command uses fresh wave, Poisson and timing results. |

## Acceptance examples

From a POSIX shell, run these three requests through the monitor.

    python experiments/monitor.py --input evidence/monitor/accepted_star/request.json --out runs/monitor-accepted
    python experiments/monitor.py --input evidence/monitor/limited_search/request.json --out runs/monitor-unresolved
    python experiments/monitor.py --input evidence/monitor/invalid_length/request.json --out runs/monitor-invalid

Read each `contract.json` for the expected statuses `ACCEPTED`, `UNRESOLVED` and `INVALID_INPUT`. The last two cases intentionally return nonzero exit codes. The recorded verdicts are in [evidence/monitor](../evidence/monitor/).

## Analytical statements and published comparisons

The exact graph-mode derivations, operator estimates and limits of the reciprocal-condition indicator are proved in the manuscript. The code provides benchmark checks of those results. The visual reading of Brio et al.'s Figure 12 is a comparison with their published article. The original executable and raw plot data are outside this repository. [Brio et al., Section 5.2 and Figure 12](https://doi.org/10.1016/j.apnum.2021.09.021)
