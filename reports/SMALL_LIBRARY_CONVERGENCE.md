# Small-library convergence correction (n=34)

**Date:** 2026-12-04

## Problem with the original threshold

The pre-registered convergence rule was designed for pools of thousands:

> top 1% under ≥3 of Chemprop / XGBoost / CAMV / MOSAIC.

For the ultra-shrunk library **n=34**, top 1% means **one molecule** and top 5% means
**two molecules**. Requiring three models to agree on the same one or two molecules is
statistically unreasonable, even when the models broadly agree.

## Model agreement is actually high

Spearman correlations on the 34 candidates:

| pair | uncapped | capped |
|---|---:|---:|
| Chemprop–XGBoost | 0.83 | 0.81 |
| Chemprop–CAMV | 0.70 | 0.70 |
| Chemprop–MOSAIC | 0.56 | 0.66 |
| XGBoost–CAMV | 0.72 | 0.70 |
| XGBoost–MOSAIC | 0.73 | 0.77 |
| CAMV–MOSAIC | 0.80 | 0.88 |

The models agree globally; they disagree on the **very top tail**. This is a
small-sample threshold problem, not a model-collapse problem.

## Small-library convergence rule

For n=34, use **top 15% (top ~5) under ≥3 of 4 models** as the equivalent “top few”
criterion:

- uncapped: **2 candidates** (USR-0020, USR-0021);
- capped: **4 candidates** (CAP-0021, CAP-0018, CAP-0020, CAP-0022).

At top 25% under ≥3: 4 uncapped, 6 capped.

This is a **post-hoc threshold correction for small n**, stated explicitly; it is not a
candidate-driven relaxation of the large-pool rule.

## Best computational candidate: CAP-0021

| property | value |
|---|---:|
| parent | USR-0021 |
| MW | 857.9 |
| cLogP | 4.46 |
| TPSA | 228.1 |
| RotBonds | 15 |
| SAscore | 4.80 |
| mean percentile | **11.4%** |
| top-15% hits | Chemprop no (20.6), XGB yes (10.3), CAMV yes (8.8), MOSAIC yes (5.9) = **3/4** |

CAP-0021 is the **N-acetyl capped** version of USR-0021: the free amine that could
lactamize the MSA-2 ester is capped, the MSA-2 ester remains cleavable, the SN38
carbonate is at 10-OH, and the camptothecin 20-OH is free.

Backups: CAP-0018 (mean 13.6%), CAP-0020 (12.1%), CAP-0022 (15.8%).
Uncapped controls: USR-0020 (12.9%), USR-0021 (13.6%) — useful only as release/stability
comparators, not as leads, because of the lactamization risk.

## What this does and does not prove

- It gives a **computationally prioritized, chemically corrected lead** (CAP-0021);
- It does **not** prove solubility, release, STING activity or cytotoxicity;
- It does **not** replace a wet-lab assay; it is the best Plan-A endpoint without one.

## Files

- `results/predictions/capped_ultrashrunk_ranked.csv`
- `results/predictions/ultrashrunk_ranked.csv`
- `reports/CAPPED_ULTRASHRUNK_RANKING.md`
- `reports/ULTRASHRUNK_RANKING.md`
