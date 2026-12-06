# Retraining on merged data: more data did not help

## Experiment

- **Baseline:** AqSolDB train 8,095 → AqSolDB test 950.
- **Retrain:** merged strict train 19,352 / valid 2,181 → same AqSolDB test 950.
- Strict split: no exact AqSolDB test compound and no AqSolDB test scaffold in train/valid.
- Chemprop: same 318K D-MPNN, 5-model ensemble, 100 epochs, early stopping.
- XGBoost: same 30 RDKit descriptors, 1,200 trees, early stopping.

## Results (same test set)

| Model | Training data | n train | RMSE | MAE | R² | Spearman |
|---|---|---:|---:|---:|---:|---:|
| **Chemprop (AqSolDB-only)** | AqSolDB | 8,095 | **1.006** | **0.698** | **0.811** | **0.903** |
| Chemprop (merged) | AqSolDB + CASR-1 + Biogen + ASAP + BigSolDB | 19,352 | 1.207 | 0.806 | 0.728 | 0.855 |
| **XGBoost (AqSolDB-only)** | AqSolDB | 8,095 | **1.090** | **0.776** | **0.778** | **0.893** |
| XGBoost (merged) | full merged | 19,352 | 1.173 | 0.819 | 0.743 | 0.868 |
| XGBoost (merged, AqSolDB-priority labels) | full merged, original AqSolDB labels | 19,352 | 1.185 | 0.823 | 0.738 | 0.863 |
| XGBoost (AqSolDB + CASR-1) | AqSolDB + CASR-1 only | 16,763 | 1.180 | 0.823 | 0.740 | 0.867 |

## Interpretation

1. **More data made both models worse.** Chemprop 1.006 → 1.207; XGBoost 1.090 → 1.173.
2. **It is not a label-priority artefact.** Using the original AqSolDB labels for AqSolDB compounds did not help (1.185).
3. **It is not only the “weird” sources.** Restricting to AqSolDB + CASR-1 (drug-like, room-temperature aqueous) still gave 1.180, worse than AqSolDB-only.
4. **The AqSolDB test is source-specific.** Adding data from other sources shifts the model; the model learns source/protocol patterns that do not transfer to the AqSolDB test.
5. **Data volume is not the bottleneck.** More small-molecule data of different provenance does not improve this test; data consistency/relevance does.

## What this means for the project

- Keep the **AqSolDB-only Chemprop ensemble** as the current best small-molecule solubility model.
- Do **not** assume that a bigger public dataset will improve conjugate predictions. The conjugate problem is a **domain + label** problem, not a volume problem.
- The highest-value data remains **20–50 experimental conjugates** (and 50–200 literature/patent conjugates), not another 20k small molecules.
- Model-side levers to test next:
  - **CheMeleon** (10M-param D-MPNN foundation model, pretrained on 1M molecules);
  - **Uni-Mol** (3D foundation model);
  - multi-task learning (solubility + logD + permeability);
  - source-aware/domain-adaptation training if merged data are used.

## Caveats

- The merged data are heterogeneous by design (pH 6.8, kinetic, water/solvent, different protocols); this is a stress test, not a clean “more of the same” experiment.
- The test set is small molecules, not conjugates.
- The result does not mean “data never helps”; it means **more data of the wrong provenance can hurt**.
- A source-aware model (source embedding, weighting, or fine-tuning on AqSolDB after pretraining) might use the merged data better; this was not tested here.

## Files

- `reports/merged_split_report.md`
- `reports/merged_xgb_retraining.md`
- `reports/merged_xgb_aqpriority.md`
- `reports/casr1_xgb_retraining.md`
- `results/metrics/merged_chemprop_ensemble_metrics.csv`
- `results/metrics/merged_xgb_test_metrics.csv`
- `results/metrics/merged_xgb_aqpriority_metrics.csv`
- `results/metrics/casr1_xgb_test_metrics.csv`
- `models/chemprop_merged_strict_ensemble/`
