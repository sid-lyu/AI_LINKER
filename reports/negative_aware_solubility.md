# Negative-aware solubility modelling

## Setup

- Binary labels from AqSolDB: soluble logS >= -3.0; insoluble logS <= -5.0; ambiguous dropped.
- AqSolDB binary train 6158, valid 656, test 692.
- Literature benchmark: 4 soluble + 4 insoluble linker-payloads (conditional/relative excluded).

## Results

| model | dataset | AUC | accuracy | pairwise |
|---|---|---:|---:|---:|
| aqsoldb_classifier | AqSolDB_test | 0.985 | 0.949 | nan |
| aqsoldb_classifier | lit_benchmark | 0.688 | 0.750 | 0.688 |
| aqsoldb_regression | lit_benchmark | 0.688 | nan | 0.688 |
| merged_negatives_classifier | AqSolDB_test | 0.981 | 0.929 | nan |
| merged_negatives_classifier | lit_benchmark | 0.688 | nan | 0.688 |

## Leave-one-out literature augmentation

Train on AqSolDB + the other 7 literature compounds, predict the held-out one. `weight` multiplies the literature rows.

| weight | LOO AUC | LOO pairwise | LOO accuracy |
|---:|---:|---:|---:|
| 1.0 | 0.375 | 0.375 | 0.500 |
| 5.0 | 0.312 | 0.312 | 0.250 |
| 20.0 | 0.250 | 0.250 | 0.250 |
| 50.0 | 0.312 | 0.312 | 0.500 |
| 100.0 | 0.250 | 0.250 | 0.500 |

## Interpretation

- If the classifier AUC on the literature benchmark is high, an explicit soluble/insoluble head captures the prior better than regression.
- If LOO AUC rises with weight, literature hard negatives add signal; if it falls, the rows are too few/too biased.
- Merged public negatives are a stress test: more low-logS small molecules may or may not transfer to linker-payloads.
- The literature benchmark is tiny (n=8); these are directional results, not final estimates.

## Files

- `results/metrics/negative_aware_metrics.csv`
- `results/metrics/negative_aware_loo.csv`
- `results/predictions/negative_aware_benchmark_predictions.csv`