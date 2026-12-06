# XGBoost on merged data with AqSolDB-priority labels

- Train: **19,352**; valid: **2,181**; AqSolDB test: **950**.
- Same rows as the merged-strict experiment; AqSolDB compounds use the original AqSolDB logS.
- External-only compounds keep the merged logS.

## Test metrics

| model | n | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|---:|
| XGBoost (AqSolDB-only, reference) | 950 | 1.090 | 0.776 | 0.778 | 0.893 |
| XGBoost (merged median labels) | 950 | 1.173 | 0.819 | 0.743 | 0.868 |
| **XGBoost (merged, AqSolDB-priority labels)** | 950 | **1.185** | **0.823** | **0.738** | **0.863** |

## Conclusion

- AqSolDB-priority labels did **not** improve the test result (RMSE 1.185 vs 1.173; Spearman 0.863 vs 0.868).
- Label mismatch is therefore **not** the main cause of the merged-data degradation.
- The more likely cause is **domain/condition heterogeneity** (pH 6.8, kinetic solubility, solvent data, different source populations).
- Implication: more small-molecule data is not the fix; **in-domain conjugate labels** are.

## Files

- `results/metrics/merged_xgb_aqpriority_metrics.csv`
- `results/predictions/merged_xgb_aqpriority_predictions.csv`