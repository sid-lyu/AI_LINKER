# XGBoost on AqSolDB + CASR-1 only

- Train: **16,763**; valid: **1,916**; AqSolDB test: **950**.
- Only AqSolDB + CASR-1 (drug-like, room-temperature aqueous); Biogen/ASAP/BigSolDB excluded.
- Strict split: no AqSolDB test compound or test scaffold in train/valid.

## Test metrics

| model | n | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|---:|
| XGBoost (AqSolDB-only, reference) | 950 | 1.090 | 0.776 | 0.778 | 0.893 |
| XGBoost (full merged, 19k) | 950 | 1.173 | 0.819 | 0.743 | 0.868 |
| **XGBoost (AqSolDB + CASR-1, 16.8k)** | 950 | **1.180** | **0.823** | **0.740** | **0.867** |

## Files

- `results/metrics/casr1_xgb_test_metrics.csv`
- `results/predictions/casr1_xgb_test_predictions.csv`