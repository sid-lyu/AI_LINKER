# Active-learning batch (expected improvement)

## Why

Batch 1 is a **calibration batch with controls**: it tells us whether the assay works
and whether the model's ranking is useful. Once batch 1 is measured, batch 2 should
maximize **information gain per experiment**, not just predicted performance.

## Acquisition

`EI = sigma · (z · Φ(z) + φ(z))`, where `z = (μ − -4.0) / sigma`, μ = Chemprop predicted logS, sigma = ensemble std.

Target logS = -4.0 (≈ 0.08 mg/mL for MW 800).

## EI top 10

| ID | architecture | pred_logS | pred_std | expected_improvement | release_score | synth_score |
|---|---|---|---|---|---|---|
| EXP-00221 | A_amide_carbonate | -3.406 | 0.328 | 0.599 | 0.600 | 0.613 |
| EXP-00607 | A_amide_carbonate | -3.545 | 0.249 | 0.458 | 0.600 | 0.600 |
| EXP-00596 | A_amide_carbonate | -3.672 | 0.207 | 0.333 | 0.600 | 0.617 |
| EXP-00189 | A_amide_carbonate | -3.751 | 0.394 | 0.312 | 0.600 | 0.610 |
| EXP-00624 | A_amide_carbonate | -3.773 | 0.337 | 0.278 | 0.600 | 0.622 |
| EXP-00268 | A_amide_carbonate | -3.756 | 0.282 | 0.274 | 0.600 | 0.613 |
| EXP-00210 | A_amide_carbonate | -3.782 | 0.325 | 0.267 | 0.600 | 0.620 |
| EXP-00186 | A_amide_carbonate | -3.817 | 0.314 | 0.238 | 0.600 | 0.620 |
| EXP-00156 | A_amide_carbonate | -3.846 | 0.358 | 0.233 | 0.600 | 0.617 |
| EXP-00220 | A_amide_carbonate | -3.849 | 0.335 | 0.223 | 0.600 | 0.624 |

## How to use

- **Batch 1 (now):** controls + AI-top + PEG series (see `reports/high_precision_screening.md`).
- **Batch 2 (after batch 1):** EI top candidates, chosen to reduce uncertainty around the decision boundary.
- **Diversity:** at most 2 per architecture, so the batch does not collapse onto one linker family.
- **Decision:** update the model with batch 1 labels, recompute EI, then synthesize batch 2.

## Caveats

- EI uses the ensemble std as uncertainty; it is not calibrated on conjugates.
- The target logS is a project choice; if the target is 0.5 mg/mL, change it and rerun.
- EI is only meaningful after batch 1 provides at least a few experimental labels.

## Files

- `results/metrics/active_learning_candidates.csv`
- `results/figures/active_learning_ei.png`