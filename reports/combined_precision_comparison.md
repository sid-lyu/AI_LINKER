# Combined precision ranking: pilot + expanded

## Question

Is there a candidate that is **actually better** than the original PILOT-0026?

The previous ranking only used the 8,214 expanded library; PILOT-0026 was not in that pool.
This report puts the 207 pilot candidates and the 8,214 expanded candidates in one pool,
recomputes the consensus/LCB on the combined distribution, and relaxes the filter so that
the real positive control is not excluded (RotBonds ≤ 30, MW ≤ 1050).

Filter pass: **677 / 8421**.

## Where PILOT-0026 lands

- LCB rank: **3** of 677 filtered candidates.
- LCB: 2.062
- Chemprop: -3.24; XGBoost: -4.12; ESOL: -7.69
- Disagreement: 0.87; ensemble std: 0.32

| ID | source | architecture | pred_logS | pred_xgb | esol_logS | consensus | disagreement | pred_std | release_score | synth_score | RotBonds | lcb_score |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PILOT-0026 | pilot | A_amide_carbonate | -3.24 | -4.12 | -7.69 | 2.68 | 0.87 | 0.32 | 0.60 | 0.61 | 27 | 2.06 |

## Top 20 by LCB (combined pool)

| ID | source | architecture | pred_logS | pred_xgb | esol_logS | consensus | disagreement | pred_std | release_score | synth_score | RotBonds | lcb_score |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| EXP-00615 | expanded | A_amide_carbonate | -3.28 | -4.15 | -8.03 | 2.61 | 0.96 | 0.19 | 0.60 | 0.60 | 25 | 2.24 |
| EXP-00608 | expanded | A_amide_carbonate | -3.89 | -3.71 | -7.45 | 2.10 | 0.25 | 0.22 | 0.60 | 0.62 | 24 | 2.13 |
| PILOT-0026 | pilot | A_amide_carbonate | -3.24 | -4.12 | -7.69 | 2.68 | 0.87 | 0.32 | 0.60 | 0.61 | 27 | 2.06 |
| EXP-00596 | expanded | A_amide_carbonate | -3.67 | -3.91 | -7.95 | 2.25 | 0.63 | 0.21 | 0.60 | 0.62 | 22 | 2.00 |
| EXP-00326 | expanded | A_amide_carbonate | -3.89 | -3.65 | -7.83 | 2.09 | 0.44 | 0.19 | 0.60 | 0.61 | 18 | 1.90 |
| EXP-00327 | expanded | A_amide_carbonate | -4.13 | -3.64 | -7.72 | 1.85 | 0.26 | 0.19 | 0.60 | 0.63 | 19 | 1.79 |
| PILOT-0025 | pilot | A_amide_carbonate | -3.68 | -4.11 | -7.61 | 2.22 | 0.53 | 0.32 | 0.60 | 0.62 | 24 | 1.78 |
| EXP-00618 | expanded | A_amide_carbonate | -3.08 | -4.54 | -7.98 | 2.73 | 1.16 | 0.34 | 0.60 | 0.59 | 30 | 1.75 |
| EXP-00523 | expanded | A_amide_carbonate | -4.16 | -3.64 | -7.72 | 1.81 | 0.25 | 0.21 | 0.60 | 0.62 | 19 | 1.74 |
| EXP-00589 | expanded | A_amide_carbonate | -4.35 | -3.77 | -7.38 | 1.60 | 0.10 | 0.21 | 0.60 | 0.63 | 21 | 1.74 |
| EXP-00333 | expanded | A_amide_carbonate | -4.09 | -3.42 | -7.67 | 1.95 | 0.30 | 0.24 | 0.60 | 0.61 | 24 | 1.73 |
| EXP-00733 | expanded | A_amide_carbonate | -4.05 | -3.95 | -7.84 | 1.85 | 0.33 | 0.21 | 0.60 | 0.62 | 18 | 1.67 |
| EXP-00607 | expanded | A_amide_carbonate | -3.55 | -4.82 | -7.57 | 2.19 | 0.83 | 0.25 | 0.60 | 0.60 | 23 | 1.66 |
| EXP-00624 | expanded | A_amide_carbonate | -3.77 | -3.87 | -7.57 | 2.18 | 0.40 | 0.34 | 0.60 | 0.62 | 23 | 1.63 |
| EXP-00332 | expanded | A_amide_carbonate | -3.84 | -3.81 | -7.79 | 2.10 | 0.44 | 0.27 | 0.60 | 0.60 | 23 | 1.63 |
| EXP-00522 | expanded | A_amide_carbonate | -3.87 | -4.64 | -7.83 | 1.88 | 0.59 | 0.19 | 0.60 | 0.61 | 18 | 1.62 |
| EXP-00221 | expanded | A_amide_carbonate | -3.41 | -4.43 | -7.90 | 2.41 | 0.88 | 0.33 | 0.60 | 0.61 | 25 | 1.60 |
| EXP-00530 | expanded | A_amide_carbonate | -3.69 | -4.02 | -8.29 | 2.18 | 0.78 | 0.27 | 0.60 | 0.61 | 20 | 1.59 |
| EXP-00571 | expanded | A_amide_carbonate | -4.09 | -3.97 | -7.88 | 1.81 | 0.33 | 0.24 | 0.60 | 0.63 | 19 | 1.55 |
| EXP-00621 | expanded | A_amide_carbonate | -3.97 | -3.67 | -7.79 | 2.00 | 0.36 | 0.31 | 0.60 | 0.60 | 25 | 1.54 |

## Candidates better than PILOT-0026 on BOTH Chemprop and XGBoost

Count: **0**

No filtered candidate beats PILOT-0026 on both models.

## Recommended first batch (combined pool)

| priority | ID | source | architecture | role | pred_logS | pred_xgb | pred_std | disagreement | release_score | synth_score | lcb_score |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | EXP-00615 | expanded | A_amide_carbonate | AI top-1 (A, piperazine-PEG linker; combined LCB rank 1) | -3.28 | -4.15 | 0.19 | 0.96 | 0.60 | 0.60 | 2.24 |
| 1 | PILOT-0021 | pilot | A_amide_carbonate | negative control (A, ethanolamine, short) | -5.55 | -6.01 | 0.18 | 1.00 | 0.60 | 0.67 | -0.40 |
| 1 | PILOT-0026 | pilot | A_amide_carbonate | positive control (A, PEG6, carbonate) | -3.24 | -4.12 | 0.32 | 0.87 | 0.60 | 0.61 | 2.06 |
| 2 | PILOT-0025 | pilot | A_amide_carbonate | PEG series (A, PEG5) | -3.68 | -4.11 | 0.32 | 0.53 | 0.60 | 0.62 | 1.78 |
| 2 | PILOT-0061 | pilot | B_ester_carbonate | release chemistry check (B, PEG6, carbonate; lactonization risk) | -3.71 | -4.36 | 0.30 | 0.67 | 0.80 | 0.61 | 1.66 |
| 3 | EXP-00608 | expanded | A_amide_carbonate | AI most model-consistent (A, PEG-amide; low disagreement) | -3.89 | -3.71 | 0.22 | 0.25 | 0.60 | 0.62 | 2.13 |
| 3 | PILOT-0024 | pilot | A_amide_carbonate | PEG series (A, PEG4) | -4.15 | -4.11 | 0.31 | 0.18 | 0.60 | 0.63 | 1.48 |

### Decision rule

1. PILOT-0026 (positive control) must be soluble; if not, the assay/linkage is wrong.
2. PILOT-0021 (negative control) must be poorly soluble; if not, the assay is not discriminating.
3. PILOT-0026 must release MSA-2/SN38 and show STING/cytotoxicity; if not, fix release chemistry first.
4. EXP-00615 should be at least as good as PILOT-0026; if it is, the AI found a real new chemistry (piperazine linker). If it is worse, the AI's extra complexity did not buy solubility.
5. PEG4/PEG5/PEG6 should trend monotonically; if yes, the local SAR is useful.

## Interpretation

- **EXP-00615 is the most interesting new candidate**: a piperazine-PEG linker, essentially tied with PILOT-0026 on Chemprop (−3.28 vs −3.24) and with lower ensemble uncertainty. It is **promising**, not proven better.
- **EXP-00608 is the most model-consistent candidate**: Chemprop and XGBoost agree (disagreement 0.25), but its predicted solubility is lower. It is a safe analog, not a likely improvement.
- **PILOT-0026 remains the safest, literature-validated candidate**: it ranks #3 and is within model noise of #1.
- **No candidate beats PILOT-0026 on both Chemprop and XGBoost.** Candidates that win on one model but lose on the other are not robust.
- The expanded library's very high Chemprop predictions (E carbamates, logS −2.6 to −3.1) fail the release/flexibility filter and disagree strongly with XGBoost; they are likely false positives.
- The honest conclusion: **the AI found a promising new chemistry (EXP-00615) but not a guaranteed better molecule.** The first wet-lab batch is how we tell the difference.

## Files

- `results/metrics/combined_precision_all.csv`
- `results/metrics/combined_precision_top20.csv`
- `results/metrics/calibration_batch_combined.csv`
- `reports/combined_precision_comparison.md`