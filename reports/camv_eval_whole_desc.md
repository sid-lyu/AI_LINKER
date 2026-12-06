# CAMV-Net evaluation

Checkpoint: `models/camv/whole_desc_seed0.pt`

## AqSolDB test (n=950, scaffold-disjoint)

| model | RMSE | MAE | R2 | Spearman |
|---|---:|---:|---:|---:|
| CAMV-Net | 1.086 | 0.776 | 0.780 | 0.891 |
| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |
| XGBoost 30 descriptors (reference) | 1.090 | 0.776 | 0.778 | 0.893 |
| Consensus 0.5 Chemprop + 0.5 XGBoost (reference) | 0.977 | 0.693 | 0.822 | 0.915 |

## Benchmark v2 tasks

| task | model | AUC (95% CI) | pairs |
|---|---|---:|---:|
| LP water | chemprop | 0.958 [0.75, 1.00] | 24 |
| LP water | esol | 0.750 [0.38, 1.00] | 24 |
| LP water | clogp | 0.750 [0.38, 1.00] | 24 |
| LP water | xgboost | 0.708 [0.33, 1.00] | 24 |
| LP water | camv | 0.542 [0.17, 1.00] | 24 |
| LP water | mw | 0.417 [0.08, 0.83] | 24 |
| LP all aqueous | clogp | 0.810 [0.50, 1.00] | 42 |
| LP all aqueous | xgboost | 0.786 [0.48, 1.00] | 42 |
| LP all aqueous | esol | 0.738 [0.43, 1.00] | 42 |
| LP all aqueous | chemprop | 0.643 [0.29, 0.93] | 42 |
| LP all aqueous | camv | 0.476 [0.14, 0.81] | 42 |
| LP all aqueous | mw | 0.476 [0.14, 0.81] | 42 |
| Combined primary | clogp | 0.816 [0.55, 1.00] | 49 |
| Combined primary | esol | 0.796 [0.51, 0.98] | 49 |
| Combined primary | chemprop | 0.653 [0.29, 0.96] | 49 |
| Combined primary | camv | 0.592 [0.24, 0.88] | 49 |
| Combined primary | mw | 0.571 [0.24, 0.88] | 49 |
| Combined primary | xgboost | 0.531 [0.20, 0.86] | 49 |
| Combined + irinotecan | clogp | 0.839 [0.59, 1.00] | 56 |
| Combined + irinotecan | esol | 0.768 [0.48, 0.96] | 56 |
| Combined + irinotecan | chemprop | 0.696 [0.38, 0.96] | 56 |
| Combined + irinotecan | camv | 0.643 [0.32, 0.89] | 56 |
| Combined + irinotecan | xgboost | 0.589 [0.27, 0.86] | 56 |
| Combined + irinotecan | mw | 0.536 [0.23, 0.84] | 56 |
| Combined + DTS-108 | clogp | 0.839 [0.59, 1.00] | 56 |
| Combined + DTS-108 | chemprop | 0.696 [0.37, 0.98] | 56 |
| Combined + DTS-108 | esol | 0.696 [0.41, 0.95] | 56 |
| Combined + DTS-108 | camv | 0.643 [0.34, 0.91] | 56 |
| Combined + DTS-108 | xgboost | 0.589 [0.29, 0.88] | 56 |
| Combined + DTS-108 | mw | 0.500 [0.21, 0.80] | 56 |
| Combined + both | clogp | 0.859 [0.64, 1.00] | 64 |
| Combined + both | chemprop | 0.734 [0.45, 0.98] | 64 |
| Combined + both | camv | 0.688 [0.39, 0.94] | 64 |
| Combined + both | esol | 0.672 [0.38, 0.92] | 64 |
| Combined + both | xgboost | 0.641 [0.34, 0.89] | 64 |
| Combined + both | mw | 0.469 [0.19, 0.77] | 64 |

## Candidate rank agreement

| library | n | Spearman CAMV vs Chemprop | top-50 overlap |
|---|---:|---:|---:|
| pilot | 207 | 0.910 | 0.660 |
| expanded | 8214 | 0.845 | 0.240 |
| beam | 2000 | 0.357 | 0.000 |
| mini | 35 | 0.708 | nan |

## Ablations

| run | variant | pretrained | best epoch | test RMSE | test R2 | test Spearman |
|---|---|---|---:|---:|---:|---:|
| whole_desc_seed0 | whole_desc | False | 23 | 1.086 | 0.780 | 0.891 |
| full_ssl_seed0 | full | True | 25 | 1.104 | 0.773 | 0.885 |
| _smoke_whole | whole | False | 2 | 1.595 | 0.525 | 0.767 |

## Interpretation

- CAMV-Net is a custom fragment-aware multi-view model, not a wrapper around Chemprop.
- The AqSolDB test is in-domain; the benchmark v2 is the out-of-domain test.
- Candidate rank agreement with Chemprop is a sanity check, not a correctness proof.
- All benchmark numbers are small-n and should be read with the bootstrap CIs.
