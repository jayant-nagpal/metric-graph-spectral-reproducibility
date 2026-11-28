# Step 1 results: verified quadrant reduction

Completed 22 November 2026. Proposed/declared 21 November; no random graph generated.

## Outcome

| Graph | Phase before (ms) | Phase after (ms) | Speedup | Runtime reduction | Optimized Brio-style (ms) |
|---|---:|---:|---:|---:|---:|
| Star | 415.13 | 303.86 | 1.366x | 26.8% | 315.61 |
| Pumpkin | 305.72 | 276.55 | 1.105x | 9.5% | 268.14 |
| Tadpole | 460.73 | 216.71 | 2.126x | 53.0% | 215.75 |

Both methods receive the same change. Comparing optimized methods to one another gives small/mixed differences on these three graphs, with overlapping three-repeat ranges. This does not establish consistent superiority over the reconstructed baseline or the original authors. Each method is materially faster than its own frozen predecessor in this batch.

These are incremental gains beyond the code frozen at step1 start (which already contains milestone23 arithmetic improvements). Do not multiply cross-day ratios or compare absolute times across unrelated batches: current load/hardware-clock effects were not isolated. Use the matched within-batch before/after measurements.

## Why the change is valid

Use exact quadrant identities to reduce internal sine/cosine arguments to near zero, then evaluate the existing rational Taylor enclosure. Restore quadrant/sign and add the full uncertainty from the rational pi enclosure using the derivative bound1. No public frequency is rounded or snapped. The cache still uses exact original arguments. The full justification is in Reduction Proof.md. Same 1e-42 Taylor target, outward rounding and final acceptance targets. It is a standard numerical technique, not a new special-function algorithm.

## Accuracy and qualification

- 119 regression methods pass, including four new quadrant/boundary/large-phase/budget tests.
- All 36 measured attempts and 12 warmups resolved. Public frequencies, recovered coefficients and data projections are identical before/after for each method/graph. New certificates satisfy unchanged targets; primitive intervals can differ because the evaluation changes.
- Analytical eigenvalues lie inside group enclosures on the main examples. Largest recorded absolute frequency-reference upper endpoint is below5.83e-16 there. Machine-level root agreement does not mean the full PDE solution has a machine-epsilon error guarantee.
- Uniform main-example wave bounds remain approximately2.38e-13 (star),4.37e-12 (pumpkin),3.30e-13 (phase tadpole), below the same recorded targets. Full rational values are retained.
- Before/after deterministic controls both pass:48-positive-mode star and the unequal sqrt(2),sqrt(3),sqrt(5) pumpkin with12 positive directions. Star references are exact families; unequal-pumpkin references are an independent floating parity calculation, not an interval oracle. Nonzero constant velocity is included in the unequal control.
- Six frozen-after spatial-to-wave replay records match the corresponding new records exactly. Fresh textbook visual report and exported-field audit pass.
- Huge-argument tests deliberately preserve potentially uninformative pi-uncertainty intervals; they are not a claim of machine precision at arbitrary phase.

## Method screen and matrix reduction

NIST DLMF4.21 and4.19 provide the adopted identities/series. Existing exact degree-two contraction remains enabled. A new vertex-only condensation needs exceptional-mode treatment (Harrell–Maltsev2024), and equilateral/Newton-trace strategies (Dröge–Weller preprint2023) need separate validation. They were screened, not adopted from abstracts or claimed faster. We did not change the graph equation or introduce a pole-sensitive reduction in this final pass.

## Timing protocol and reproduction

Sequential fresh processes, one BLAS thread, rotated condition order, one warmup and three measured repeats per case/version/backend; external deadline120s. Three main graph geometries, cutoff3.25*pi, nine positive directions plus constant, wave horizon10, atol1e-12, rtol1e-8 and spatial target1e-8. Sum setup/spatial/projection/wave-verification stage times. Exclude process startup, independent oracle calculations and plotting consistently. All outcomes and ranges retained.

```sh
cd '/Users/jnagpal/Documents/Codex/2026-10-12/you'
/Users/jnagpal/anaconda3/bin/python outputs/solver_milestone_24/compare.py --out outputs/quadrant_speed_rerun_01
```

Choose a new directory; frozen hashes are checked and overwrites refused. Normal visual command uses the new code: `python -m metric_graph_solver.visual_check`.

## Next step, not executed here

A seeded random metric-graph test with declared size/length range/cutoff, fixed budgets and independent checks. Record unresolved cases and times without quietly tuning the graph or discarding failures. This is step2, not evidence already obtained. Drafting follows that bounded test, not an endless optimization search.
