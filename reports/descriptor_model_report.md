# Descriptor-based solubility baselines

Target: AqSolDB `logS` (mol/L). Split: scaffold split from `01_curate_aqsoldb.py`.

## Metrics

| model | split | n | RMSE | MAE | R² | Spearman |
|---|---|---:|---:|---:|---:|---:|
| mean_baseline | train | 8095 | 2.381 | 1.896 | 0.000 | nan |
| mean_baseline | valid | 935 | 2.303 | 1.858 | -0.001 | nan |
| mean_baseline | test | 950 | 2.315 | 1.883 | -0.000 | nan |
| random_forest | train | 8095 | 0.543 | 0.354 | 0.948 | 0.976 |
| random_forest | valid | 935 | 1.163 | 0.850 | 0.745 | 0.867 |
| random_forest | test | 950 | 1.160 | 0.828 | 0.749 | 0.879 |
| xgboost | train | 8095 | 0.457 | 0.338 | 0.963 | 0.978 |
| xgboost | valid | 935 | 1.102 | 0.790 | 0.771 | 0.878 |
| xgboost | test | 950 | 1.090 | 0.776 | 0.778 | 0.893 |

## Top features

| feature | mean importance |
|---|---:|
| MolLogP | 0.2533 |
| MolMR | 0.0869 |
| NOCount | 0.0590 |
| Chi1v | 0.0447 |
| LabuteASA | 0.0377 |
| MinPartialCharge | 0.0337 |
| FractionCSP3 | 0.0317 |
| MolWt | 0.0308 |
| MaxAbsPartialCharge | 0.0298 |
| Chi0v | 0.0296 |

## Notes

- Models are trained on the full curated SMILES (including salts/mixtures).
- Descriptor features are RDKit 2D descriptors; missing values are filled with train medians.
- XGBoost uses the validation split for early stopping.
- The test set is scaffold-disjoint; performance is a realistic estimate for new scaffolds.
- These models are small-molecule baselines. MSA-2–SN38 conjugates are out-of-domain; use predictions for ranking and attach uncertainty.

## Files

- `models/descriptor_rf.joblib`, `models/descriptor_xgb.joblib`
- `results/metrics/descriptor_models_metrics.csv`
- `results/predictions/descriptor_models_predictions.csv`
- `results/feature_importance_descriptor.csv`
- `results/figures/descriptor_parity.png`
- `results/figures/descriptor_feature_importance.png`