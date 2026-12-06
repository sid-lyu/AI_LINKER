# CheMeleon fine-tuning result

## Model

- CheMeleon D-MPNN foundation model: **9.3M params** (8.7M message passing + 615K FFN).
- Pretrained on ~1M PubChem molecules with Mordred descriptors; fine-tuned on AqSolDB.
- Same AqSolDB train 8,095 / valid 935 / test 950 as Chemprop.

## Test metrics

| model | n | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|---:|
| Chemprop ensemble (reference) | 950 | 1.006 | 0.698 | 0.811 | 0.903 |
| XGBoost (reference) | 950 | 1.090 | 0.776 | 0.778 | 0.893 |
| **CheMeleon fine-tuned** | 950 | **1.094** | **0.784** | **0.777** | **0.889** |

## Interpretation

- If CheMeleon beats Chemprop, the model architecture/pretraining is a useful lever.
- If it does not, the bottleneck is data/domain, not model capacity.
- This is a single seed; an ensemble of 3-5 seeds would be the next step if promising.

## Files

- `results/metrics/chemeleon_test_metrics.csv`
- `results/predictions/chemeleon_test_predictions.csv`
- `models/chemprop_chemeleon/model_0/best.pt`