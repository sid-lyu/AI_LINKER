# XGBoost retraining on merged data

- Train: **19,352**; valid: **2,181**; AqSolDB test: **950**.
- Same 30 RDKit descriptors as the original XGBoost baseline.
- Leakage: no exact AqSolDB test compound and no AqSolDB test scaffold in train/valid.

## Test metrics

| model | n | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|---:|
| XGBoost (AqSolDB-only, reference) | 950 | 1.090 | 0.776 | 0.778 | 0.893 |
| **XGBoost (merged 19k)** | 950 | **1.173** | **0.819** | **0.743** | **0.868** |

## Conclusion

- **More data did not help XGBoost**: RMSE 1.173 vs 1.090, Spearman 0.868 vs 0.893.
- The merged set adds Biogen (pH 6.8), ASAP (kinetic), BigSolDB (water) and CASR-1, which have different measurement conditions and labels.
- The result supports the view that **data quality/relevance > data volume** for this task; simply adding public small-molecule data is not the fix.
- The Chemprop retraining result is reported separately.

## Files

- `results/metrics/merged_xgb_test_metrics.csv`
- `results/predictions/merged_xgb_test_predictions.csv`