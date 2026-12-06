# Chemprop solubility model card

## Model

- **Architecture:** Chemprop 2.3.1 directed message-passing neural network (D-MPNN, `BondMessagePassing`)
- **Parameters:** 318 K
- **Hidden dimension:** 300
- **Depth:** 3
- **Dropout:** 0.1
- **Aggregation:** NormAggregation
- **Target:** AqSolDB `logS` (mol/L)
- **Checkpoint:** `models/chemprop_solubility/model_0/best.pt`
- **Config:** `models/chemprop_solubility/config.toml`
- **Ensemble:** 5 models in `models/chemprop_solubility_ensemble/model_0..4/`; ensemble test RMSE 1.006, R² 0.811 (see `reports/chemprop_ensemble_report.md`)

## Training data

| Split | n | logS mean | logS median | MW mean |
|---|---:|---:|---:|---:|
| train | 8,095 | -2.90 | -2.58 | 248.3 |
| valid | 935 | -2.83 | -2.73 | 253.9 |
| test | 950 | -2.90 | -2.71 | 260.8 |

- Split: Murcko scaffold split, seed 735; scaffold overlap = 0.
- Input: full curated SMILES (including salts/mixtures).
- Early stopping: best epoch 22, stopped at epoch 37.

## Performance

| Split | n | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|---:|
| train | 8,095 | 0.823 | 0.572 | 0.880 | 0.937 |
| valid | 935 | 1.005 | 0.712 | 0.809 | 0.907 |
| test | 950 | **1.022** | **0.723** | **0.805** | **0.904** |

Descriptor baselines on the same test split:

| Model | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|
| Chemprop | **1.022** | **0.723** | **0.805** | **0.904** |
| XGBoost (RDKit descriptors) | 1.090 | 0.776 | 0.778 | 0.893 |
| RandomForest (RDKit descriptors) | 1.160 | 0.828 | 0.749 | 0.879 |
| Mean baseline | 2.315 | 1.883 | 0.000 | NA |

## Intended use

- Rank small molecules by predicted aqueous solubility for prioritization.
- Compare candidate linkers/conjugates **relatively**; the model is not calibrated for absolute solubility of large conjugates.
- Use as one component of a multi-objective screening score (solubility + release + synthesizability + activity).

## Limitations

- **Applicability domain:** trained on AqSolDB small molecules; MSA-2–SN38 conjugates (MW ~800–1500) are out-of-domain. Treat predictions as relative rankings and attach uncertainty.
- **Salts/mixtures:** the model is trained on the curated SMILES as provided; counterions may influence predictions.
- **Heterogeneous labels:** AqSolDB aggregates literature solubility data with different methods/conditions.
- **Worst performance** is at very low solubility (logS < -8); those compounds are underrepresented and harder.
- **Ensemble uncertainty is not calibrated.** The 5-model ensemble provides a disagreement signal, but ±1σ/±2σ coverage is far below nominal (see `reports/chemprop_ensemble_report.md`). Use it for ranking/flagging, not as a confidence interval; conformal or experimental calibration is the next step.
- **No experimental calibration yet.** The final screening model should be calibrated on synthesized MSA-2–SN38 conjugates.

## Reproduce

```bash
cd /downloads/MY_WORKSPACE/WORKS/AI_LINKER
source env/activate.sh

chemprop train \
  -i data/processed/train.csv data/processed/valid.csv data/processed/test.csv \
  -o models/chemprop_solubility \
  -s SMILES \
  --target-columns logS \
  -t regression \
  --metrics rmse mae r2 \
  --epochs 100 \
  --patience 15 \
  --batch-size 64 \
  --accelerator gpu --devices 1 \
  --message-hidden-dim 300 \
  --depth 3 \
  --dropout 0.1 \
  --ensemble-size 1 \
  --data-seed 42 \
  --pytorch-seed 42

python scripts/03_evaluate_models.py
```

Prediction:

```bash
chemprop predict \
  -i data/processed/test.csv \
  -o results/predictions/chemprop_test.csv \
  --model-paths models/chemprop_solubility/model_0/best.pt \
  -s SMILES \
  --accelerator gpu --devices 1
```

> Note: `chemprop predict` writes predictions into a column named `logS`; the true labels are in the input file. `scripts/03_evaluate_models.py` merges by `ID` to keep the true label and prediction separate.

## Files

- `models/chemprop_solubility/model_0/best.pt`
- `models/chemprop_solubility/model_0/checkpoints/best-epoch=22-val_loss=0.18.ckpt`
- `models/chemprop_solubility/config.toml`
- `results/metrics/chemprop_metrics.csv`
- `results/metrics/solubility_model_comparison.csv`
- `results/predictions/chemprop_combined_predictions.csv`
- `results/figures/chemprop_parity.png`
- `results/figures/model_comparison.png`
- `reports/solubility_model_report.md`
