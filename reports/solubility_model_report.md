# Solubility model report

Target: AqSolDB `logS` (mol/L). Split: scaffold split from `01_curate_aqsoldb.py` (seed 735).

## Metrics

| model | split | n | RMSE | MAE | R² | Spearman |
|---|---|---:|---:|---:|---:|---:|
| mean_baseline | train | 8095 | 2.381 | 1.896 | 0.000 | NA |
| mean_baseline | valid | 935 | 2.303 | 1.858 | -0.001 | NA |
| mean_baseline | test | 950 | 2.315 | 1.883 | -0.000 | NA |
| random_forest | train | 8095 | 0.543 | 0.354 | 0.948 | 0.976 |
| random_forest | valid | 935 | 1.163 | 0.850 | 0.745 | 0.867 |
| random_forest | test | 950 | 1.160 | 0.828 | 0.749 | 0.879 |
| xgboost | train | 8095 | 0.457 | 0.338 | 0.963 | 0.978 |
| xgboost | valid | 935 | 1.102 | 0.790 | 0.771 | 0.878 |
| xgboost | test | 950 | 1.090 | 0.776 | 0.778 | 0.893 |
| chemprop | train | 8095 | 0.823 | 0.572 | 0.880 | 0.937 |
| chemprop | valid | 935 | 1.005 | 0.712 | 0.809 | 0.907 |
| chemprop | test | 950 | 1.022 | 0.723 | 0.805 | 0.904 |

## Main result

On the scaffold-disjoint test set, **chemprop** is best: RMSE 1.022, MAE 0.723, R² 0.805, Spearman 0.904.

## Notes

- Models are trained on the full curated SMILES (including salts/mixtures).
- Test scaffolds are disjoint from train scaffolds; this is a realistic estimate for new chemotypes.
- Chemprop: 318 K parameters, hidden dim 300, depth 3, dropout 0.1, batch 64, early stopping (best epoch 22).
- Descriptor models: RDKit 2D descriptors + RandomForest / XGBoost.
- The MSA-2–SN38 conjugates are outside the AqSolDB applicability domain. Use these models for **ranking**, not absolute solubility claims; calibrate experimentally.
- A Chemprop ensemble and conformal/ensemble uncertainty are the next step for screening.

## Files

- `models/chemprop_solubility/model_0/best.pt`
- `models/descriptor_rf.joblib`, `models/descriptor_xgb.joblib`
- `results/metrics/chemprop_metrics.csv`
- `results/metrics/solubility_model_comparison.csv`
- `results/predictions/chemprop_combined_predictions.csv`
- `results/figures/chemprop_parity.png`
- `results/figures/model_comparison.png`