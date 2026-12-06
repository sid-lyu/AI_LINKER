# Chemprop 5-model ensemble report

Target: AqSolDB `logS` (mol/L). Scaffold split seed 735.

## Ensemble vs single model (test)

| Model | n | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|---:|
| chemprop_single | 950 | 1.022 | 0.723 | 0.805 | 0.904 |
| chemprop_ensemble | 950 | 1.006 | 0.698 | 0.811 | 0.903 |

## Ensemble metrics (all splits)

| Split | n | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|---:|
| train | 8095 | 0.738 | 0.495 | 0.904 | 0.949 |
| valid | 935 | 0.990 | 0.686 | 0.815 | 0.906 |
| test | 950 | 1.006 | 0.698 | 0.811 | 0.903 |

## Individual ensemble members (test)

| Model | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|
| model_0 | 1.022 | 0.723 | 0.805 | 0.904 |
| model_1 | 1.026 | 0.727 | 0.804 | 0.899 |
| model_2 | 1.053 | 0.721 | 0.793 | 0.892 |
| model_3 | 0.999 | 0.699 | 0.814 | 0.908 |
| model_4 | 1.055 | 0.731 | 0.792 | 0.892 |

## Uncertainty diagnostics (test)

| Metric | Value |
|---|---:|
| Mean ensemble std | 0.199 |
| Median ensemble std | 0.175 |
| Mean absolute error | 0.698 |
| Spearman(std, abs error) | 0.214 |
| Coverage ±1σ | 0.200 |
| Coverage ±2σ | 0.377 |
| Coverage ±1.96σ | 0.365 |

> Chemprop writes the **ensemble variance** in the `logS_unc` column; the report converts it to standard deviation with `sqrt(logS_unc)`.

## Notes

- The 5 members use the same scaffold split and training config but different random seeds.
- Ensemble averaging slightly changes the point predictions; the main value is the uncertainty estimate.
- Ensemble disagreement is **not calibrated**. Coverage may be below nominal, especially for low-solubility outliers.
- Next: conformal calibration on a held-out calibration set / experimental conjugates; then use mean + std for multi-objective ranking.
- Conjugates remain out-of-domain; use the ensemble for relative ranking, not absolute claims.

## Files

- `models/chemprop_solubility_ensemble/model_0..4/best.pt`
- `results/predictions/chemprop_ensemble_combined_predictions.csv`
- `results/metrics/chemprop_ensemble_metrics.csv`
- `results/metrics/chemprop_ensemble_member_metrics.csv`
- `results/metrics/chemprop_ensemble_comparison.csv`
- `results/metrics/ensemble_uncertainty_diagnostics.csv`
- `results/metrics/ensemble_uncertainty_bins.csv`
- `results/figures/chemprop_ensemble_parity.png`
- `results/figures/chemprop_ensemble_uncertainty.png`
- `results/figures/ensemble_vs_single.png`