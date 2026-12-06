# CAMV ensemble and Chemprop blend

Checkpoints: models/camv/whole_desc_seed0.pt, models/camv/full_ssl_seed0.pt, models/camv/full_ssl_distill_w02.pt, models/camv/whole_desc_fp_seed0.pt

## AqSolDB

| model | split | n | RMSE | MAE | R2 | Spearman |
|---|---|---:|---:|---:|---:|---:|
| CAMV ensemble | test | 950 | 1.014 | 0.697 | 0.808 | 0.903 |
| Chemprop | test | 950 | 1.006 | 0.698 | 0.811 | 0.903 |
| Blend (w chosen on valid) | test | 950 | 0.990 | 0.682 | 0.817 | 0.907 |
| Blend (w chosen on valid) | valid | 935 | 0.965 | 0.674 | 0.824 | 0.910 |

Blend weight on Chemprop (chosen on validation): **0.40**; CAMV weight = 0.60.

## Benchmark v2

| task | model | AUC (95% CI) | pairwise | pairs |
|---|---|---:|---:|---:|
| LP water | chemprop | 0.958 [0.75, 1.00] | 0.958 | 24 |
| LP water | blend | 0.958 [0.75, 1.00] | 0.958 | 24 |
| LP water | camv_ensemble | 0.792 [0.46, 1.00] | 0.792 | 24 |
| LP water | clogp | 0.750 [0.38, 1.00] | 0.750 | 24 |
| LP all aqueous | clogp | 0.810 [0.50, 1.00] | 0.810 | 42 |
| LP all aqueous | blend | 0.738 [0.43, 1.00] | 0.738 | 42 |
| LP all aqueous | camv_ensemble | 0.643 [0.33, 0.93] | 0.643 | 42 |
| LP all aqueous | chemprop | 0.643 [0.29, 0.93] | 0.643 | 42 |
| Combined primary | clogp | 0.816 [0.55, 1.00] | 0.816 | 49 |
| Combined primary | blend | 0.735 [0.43, 0.98] | 0.735 | 49 |
| Combined primary | camv_ensemble | 0.673 [0.35, 0.92] | 0.673 | 49 |
| Combined primary | chemprop | 0.653 [0.29, 0.96] | 0.653 | 49 |
| Combined + irinotecan | clogp | 0.839 [0.59, 1.00] | 0.839 | 56 |
| Combined + irinotecan | blend | 0.768 [0.48, 0.98] | 0.768 | 56 |
| Combined + irinotecan | camv_ensemble | 0.714 [0.41, 0.93] | 0.714 | 56 |
| Combined + irinotecan | chemprop | 0.696 [0.38, 0.96] | 0.696 | 56 |
| Combined + DTS-108 | clogp | 0.839 [0.59, 1.00] | 0.839 | 56 |
| Combined + DTS-108 | blend | 0.768 [0.50, 0.98] | 0.768 | 56 |
| Combined + DTS-108 | camv_ensemble | 0.696 [0.39, 0.93] | 0.696 | 56 |
| Combined + DTS-108 | chemprop | 0.696 [0.37, 0.98] | 0.696 | 56 |
| Combined + both | clogp | 0.859 [0.64, 1.00] | 0.859 | 64 |
| Combined + both | blend | 0.797 [0.55, 0.97] | 0.797 | 64 |
| Combined + both | camv_ensemble | 0.734 [0.45, 0.95] | 0.734 | 64 |
| Combined + both | chemprop | 0.734 [0.45, 0.98] | 0.734 | 64 |

## Interpretation

- The blend weight is selected on AqSolDB validation, not on the external benchmark.
- If the optimal Chemprop weight is near 1.0, the external data do not support adding CAMV.
- The benchmark is small; CIs are wide.
