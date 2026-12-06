# Recall–rank cascade prototype

## What this tests

The expensive oracle is the 5-model Chemprop ensemble trained on AqSolDB.
The recall stage is a set of cheap signals that must recover the oracle top-K
while evaluating only a small fraction of the library. This is a **silver-oracle**
evaluation: it measures agreement with the expensive model, not experimental truth.

## Library

- **8,214 unique MSA-2–linker–SN38 conjugates** assembled from 30 bivalent spacer fragments.
- Architectures: {'E_amide_carbamate': 3208, 'B_ester_carbonate': 1469, 'A_amide_carbonate': 899, 'C_amide_ester': 899, 'F_ester_carbamate': 899, 'D_ester_ester': 840}
- MW: 767.9–1021.1
- cLogP: 3.75–9.95
- TPSA: 169.5–257.9
- Hard-filter pass rate: 93.3%

## Cheap channels

- **rules**: TPSA (40%), synthesizability (30%), release heuristic (20%), low cLogP (10%).
- **surrogate**: XGBoost on 30 RDKit descriptors, trained on AqSolDB (9,980 small molecules; the 22,901 merged set is not used here).
- **hybrid**: 50% surrogate + 20% TPSA + 15% synth + 15% release − 10% cLogP.
- **similarity_pilot**: max Morgan Tanimoto to the 207 pilot conjugates.
- **similarity_linker**: linker-only Morgan similarity to the pilot linkers.
- **similarity_combined**: mean of the two similarity z-scores.
- **rrf**: reciprocal-rank fusion of rules + surrogate + similarity_pilot + similarity_linker.
- **union**: top-K/4 from each of the four channels, then fill by hybrid score.
- **diversity**: round-robin one molecule per linker scaffold, then fill by rules score.

## Recall of the composite oracle

| budget_k | budget_frac | channel | hits | recall | enrichment_factor | oracle_topk_filter_pass |
|---|---|---|---|---|---|---|
| 82 | 1.0% | random_all | 3 | 0.037 | 3.665 | 1.000 |
| 82 | 1.0% | random_filtered | 1 | 0.012 | 1.222 | 1.000 |
| 82 | 1.0% | rules | 15 | 0.183 | 18.324 | 1.000 |
| 82 | 1.0% | surrogate | 1 | 0.012 | 1.222 | 1.000 |
| 82 | 1.0% | hybrid | 14 | 0.171 | 17.102 | 1.000 |
| 82 | 1.0% | similarity_pilot | 0 | 0.000 | 0.000 | 1.000 |
| 82 | 1.0% | similarity_linker | 0 | 0.000 | 0.000 | 1.000 |
| 82 | 1.0% | similarity_combined | 0 | 0.000 | 0.000 | 1.000 |
| 82 | 1.0% | rrf | 3 | 0.037 | 3.665 | 1.000 |
| 82 | 1.0% | union | 4 | 0.049 | 4.886 | 1.000 |
| 82 | 1.0% | diversity | 12 | 0.146 | 14.659 | 1.000 |
| 205 | 2.5% | random_all | 4 | 0.020 | 0.782 | 1.000 |
| 205 | 2.5% | random_filtered | 4 | 0.020 | 0.782 | 1.000 |
| 205 | 2.5% | rules | 70 | 0.341 | 13.682 | 1.000 |
| 205 | 2.5% | surrogate | 30 | 0.146 | 5.864 | 1.000 |
| 205 | 2.5% | hybrid | 56 | 0.273 | 10.945 | 1.000 |
| 205 | 2.5% | similarity_pilot | 11 | 0.054 | 2.150 | 1.000 |
| 205 | 2.5% | similarity_linker | 9 | 0.044 | 1.759 | 1.000 |
| 205 | 2.5% | similarity_combined | 8 | 0.039 | 1.564 | 1.000 |
| 205 | 2.5% | rrf | 27 | 0.132 | 5.277 | 1.000 |
| 205 | 2.5% | union | 37 | 0.180 | 7.232 | 1.000 |
| 205 | 2.5% | diversity | 44 | 0.215 | 8.600 | 1.000 |
| 411 | 5.0% | random_all | 24 | 0.058 | 1.167 | 1.000 |
| 411 | 5.0% | random_filtered | 19 | 0.046 | 0.924 | 1.000 |
| 411 | 5.0% | rules | 191 | 0.465 | 9.288 | 1.000 |
| 411 | 5.0% | surrogate | 124 | 0.302 | 6.030 | 1.000 |
| 411 | 5.0% | hybrid | 168 | 0.409 | 8.169 | 1.000 |
| 411 | 5.0% | similarity_pilot | 36 | 0.088 | 1.751 | 1.000 |
| 411 | 5.0% | similarity_linker | 41 | 0.100 | 1.994 | 1.000 |
| 411 | 5.0% | similarity_combined | 36 | 0.088 | 1.751 | 1.000 |
| 411 | 5.0% | rrf | 113 | 0.275 | 5.495 | 1.000 |
| 411 | 5.0% | union | 128 | 0.311 | 6.224 | 1.000 |
| 411 | 5.0% | diversity | 103 | 0.251 | 5.009 | 1.000 |
| 821 | 10.0% | random_all | 86 | 0.105 | 1.048 | 1.000 |
| 821 | 10.0% | random_filtered | 86 | 0.105 | 1.048 | 1.000 |
| 821 | 10.0% | rules | 467 | 0.569 | 5.691 | 1.000 |
| 821 | 10.0% | surrogate | 311 | 0.379 | 3.790 | 1.000 |
| 821 | 10.0% | hybrid | 473 | 0.576 | 5.764 | 1.000 |
| 821 | 10.0% | similarity_pilot | 174 | 0.212 | 2.120 | 1.000 |
| 821 | 10.0% | similarity_linker | 153 | 0.186 | 1.864 | 1.000 |
| 821 | 10.0% | similarity_combined | 179 | 0.218 | 2.181 | 1.000 |
| 821 | 10.0% | rrf | 372 | 0.453 | 4.533 | 1.000 |
| 821 | 10.0% | union | 411 | 0.501 | 5.009 | 1.000 |
| 821 | 10.0% | diversity | 232 | 0.283 | 2.827 | 1.000 |

## Correlation with the oracle

- XGBoost logS vs Chemprop logS: Spearman **0.451**
- Hybrid score vs composite oracle: Spearman **0.764**

## Interpretation

- The surrogate is expected to be the strongest single cheap channel because it is trained on the same small-molecule data as the oracle.
- The rules channel encodes the multi-objective prior (polarity, release, synthesizability) and can recover candidates that the surrogate misses.
- Similarity to the pilot library is a **cold-start** signal: it uses only prior conjugate designs, not oracle labels.
- RRF/union should be at least as good as the best single channel; if not, the channels are too correlated or the fusion weights are wrong.
- The diversity channel trades top-K recall for scaffold coverage; it is a **portfolio** channel, not a top-K maximizer.

## Caveats

- **Silver oracle, not truth.** The Chemprop ensemble is out-of-domain for conjugates; agreement with it is not evidence of experimental solubility.
- **Prior-library leakage.** The similarity channel uses the 207 pilot conjugates, which were designed from literature-validated linkers. This is legitimate prior knowledge, but it is not a blind test.
- **Heuristic release scores.** Release is a rule, not a measured rate.
- **Hard-filter bias.** The filter removes high-cLogP candidates; the oracle top-K pass rate is reported so the effect is visible.
- **No wet-lab calibration yet.** The next step is to synthesize a small set and measure PBS pH 7.4 solubility/release.

## Files

- `data/processed/expanded_conjugates.csv`
- `results/predictions/expanded_conjugates_ensemble.csv`
- `results/metrics/recall_cascade_metrics.csv`
- `results/metrics/recall_cascade_selected.csv`
- `results/figures/recall_vs_budget.png`
- `results/figures/recall_bar_k200.png`
- `results/figures/recall_score_correlation.png`
- `results/figures/recall_architecture_composition.png`