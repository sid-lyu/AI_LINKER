# ChemBERTa-2 fine-tuning report

## Setup

- Checkpoint: `DeepChem/ChemBERTa-77M-MTR`
- Tokenizer: RobertaTokenizer, vocab size 591
- Max sequence length: 256 (truncation for very long SMILES)
- Epochs: 30; batch size 32; learning rate 3e-05; fp16=True
- Same scaffold split as Chemprop/AqSolDB; target = logS (mol/L)

> Note: ChemBERTa-2's `77M` in the checkpoint name refers to the **number of molecules used for pretraining**, not 77M parameters. This checkpoint is a small RoBERTa (3 layers, hidden 384, ~3.4M parameters).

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
| chemberta | train | 8095 | 0.938 | 0.672 | 0.845 | 0.919 |
| chemberta | valid | 935 | 1.136 | 0.827 | 0.757 | 0.871 |
| chemberta | test | 950 | 1.335 | 0.909 | 0.668 | 0.831 |

## Interpretation

- ChemBERTa-2 test: RMSE **1.335**, MAE 0.909, R² 0.668, Spearman 0.831.
- Chemprop test: RMSE **1.022**, MAE 0.723, R² 0.805, Spearman 0.904.
- Difference (ChemBERTa − Chemprop): RMSE **+0.313**, R² **−0.137**, Spearman **−0.073**.

**Conclusion:** on this 8k-molecule AqSolDB scaffold split, the small Chemprop D-MPNN outperforms the 3.4M-parameter ChemBERTa-2. This is consistent with data-limited solubility benchmarks; it does not prove that all deep models fail.

- ChemBERTa-2 shows overfitting: train RMSE 0.938 vs test RMSE 1.335.
- The pretrained checkpoint is a small RoBERTa (3 layers, hidden 384); the `77M` in its name refers to pretraining molecules, not parameters.
- For reference, the 5-model Chemprop ensemble test RMSE is 1.006 and R² 0.811; ChemBERTa remains worse than both the single model and the ensemble.
- The next reserved test is MolFormer-XL (~47M parameters), which is a more meaningful "deep model" comparison.
- Conjugates remain out-of-domain; experimental calibration is required.

## Caveats

- The checkpoint is small (~3.4M params), not a 77M-parameter model.
- A few very long SMILES are truncated at 256 tokens.
- AqSolDB labels are heterogeneous; target is not a uniform PBS pH 7.4 endpoint.
- Test scaffold split is honest but small; differences of ~0.05 RMSE may not be significant.

## Files

- `models/chemberta_solubility/best/`
- `results/metrics/chemberta_metrics.csv`
- `results/metrics/solubility_model_comparison_with_chemberta.csv`
- `results/predictions/chemberta_combined_predictions.csv`
- `results/figures/chemberta_parity.png`
- `results/figures/chemberta_training_curve.png`
- `results/figures/chemberta_vs_chemprop.png`