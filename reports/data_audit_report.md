# Data audit report

## AqSolDB vs pilot conjugates

| dataset | split | n | mw_median | mw_p95 | mw_max | clogp_median | tpsa_median | logS_mean | logS_median | logS_sd | pct_mw_gt_500 | pct_mw_gt_700 | pct_multifragment | pct_charged | sd_gt_0_5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AqSolDB | train | 8095 | 221.26 | 489.25 | 1528.72 | 2.01 | 46.61 | -2.90 | -2.58 | 2.38 | 4.8 | 1.8 | 11.0 | 1.3 | 4.2 |
| AqSolDB | valid | 935 | 225.25 | 519.85 | 1650.35 | 2.15 | 52.32 | -2.83 | -2.73 | 2.30 | 5.3 | 2.4 | 10.1 | 1.4 | 4.2 |
| AqSolDB | test | 950 | 226.29 | 553.93 | 2285.68 | 2.16 | 52.05 | -2.90 | -2.71 | 2.32 | 5.8 | 2.9 | 12.2 | 1.3 | 4.2 |
| AqSolDB | all | 9980 | 222.25 | 494.56 | 2285.68 | 2.04 | 48.84 | -2.89 | -2.62 | 2.37 | 4.9 | 1.9 | 11.0 | 1.3 | 4.2 |
| Pilot conjugates | all | 207 | 824.95 | 941.44 | 977.05 | 5.56 | 189.58 | NA | NA | NA | 100.0 | 100.0 | NA | NA | NA |

## Label quality

- AqSolDB `SD` > 0.5 log units: 4.2% of rows.
- Multi-source / multi-fragment rows: 11.0%.
- Charged molecules: 1.3%.
- AqSolDB aggregates heterogeneous literature assays; pH/temperature are not uniformly recorded.

## Correlations with logS

| feature | spearman_with_logS |
|---|---|
| parent_logp | -0.7123676639528191 |
| parent_mw | -0.5431505084452977 |
| parent_heavy_atoms | -0.5096878657818792 |
| parent_rings | -0.39447109057350704 |
| parent_aromatic_rings | -0.3668109613751181 |
| parent_hbd | 0.25602984640208065 |
| parent_tpsa | 0.17480540741639994 |
| n_fragments | 0.16832161720183533 |
| parent_rotb | -0.14706043395859172 |
| parent_hba | 0.05688914280465016 |
| formal_charge | 0.012210644594939542 |

## Model error analysis (Chemprop, test)

| grouping | group | n | rmse | mae |
|---|---|---|---|---|
| MW_quartile | Q1 | 224 | 1.1501408282245549 | 0.7345228431339285 |
| MW_quartile | Q2 | 231 | 0.7747079610767562 | 0.5769776765034633 |
| MW_quartile | Q3 | 236 | 0.9975946749759602 | 0.733080166790678 |
| MW_quartile | Q4 | 259 | 1.116408617266401 | 0.8347972044687259 |
| AqSolDB_Group | G1 | 765 | 1.0289534152267124 | 0.7328573747227451 |
| AqSolDB_Group | G2 | 24 | 1.0757700507414578 | 0.8135135378583334 |
| AqSolDB_Group | G3 | 103 | 0.7592976599171412 | 0.5658040645757282 |
| AqSolDB_Group | G4 | 16 | 1.4401135535953706 | 1.0716674787125 |
| AqSolDB_Group | G5 | 42 | 1.2183840413992904 | 0.7488009660023809 |
| multi_fragment | single | 834 | 0.8893725636781554 | 0.6473246006532374 |
| multi_fragment | multi | 116 | 1.694177449489359 | 1.2686692974956895 |
| charged | neutral | 938 | 1.021121147510028 | 0.7212771461998934 |
| charged | charged | 12 | 1.1025004934330127 | 0.8730326932333332 |

## Split integrity

| pair | inchikey_overlap | parent_inchikey_overlap | scaffold_overlap |
|---|---|---|---|
| train-valid | 0 | 0 | 0 |
| train-test | 0 | 0 | 0 |
| valid-test | 0 | 0 | 0 |

## Applicability domain

| comparison | n | median_max_tanimoto | p10 | p90 | frac_gt_0.2 | frac_gt_0.3 | frac_gt_0.4 | frac_gt_0.5 |
|---|---|---|---|---|---|---|---|---|
| AqSolDB_test_vs_train | 950 | 0.516 | 0.333 | 0.790 | 0.995 | 0.934 | 0.773 | 0.515 |
| Pilot_conjugates_vs_AqSolDB_train | 207 | 0.198 | 0.188 | 0.220 | 0.454 | 0.000 | 0.000 | 0.000 |

## Interpretation

- AqSolDB is small-molecule data; the pilot conjugates are substantially larger and have different property ranges.
- If conjugate nearest-neighbor Tanimoto is low, the model is extrapolating; predicted solubility must be treated as relative ranking only.
- The label set is heterogeneous and noisy; adding more curated, condition-matched data should help more than adding parameters.
- The biggest data gap is not 'more small molecules' but 'conjugate-like molecules with measured solubility'.

## Files

- `results/metrics/data_audit_summary.csv`
- `results/metrics/data_audit_correlations.csv`
- `results/metrics/data_audit_model_errors.csv`
- `results/metrics/data_audit_split_overlap.csv`
- `results/metrics/data_audit_applicability.csv`
- `results/figures/data_mw_distribution.png`
- `results/figures/data_correlation_heatmap.png`
- `results/figures/data_error_by_mw_group.png`
- `results/figures/data_applicability_domain.png`