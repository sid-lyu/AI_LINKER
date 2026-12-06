# Pre-registration: 94k stress test（预注册：9.4 万大库压力测试）

**Date:** 2026-12-04  
**Status:** written before any new scoring or model training. No result has been seen at the time of writing.

## Purpose

The shortlist（候选清单）**PILOT-0026 / EXP-00615 / EXP-00608** was fixed earlier from the
8,421-candidate combined pool. This is a **stress test（压力测试）**, not a discovery run:
it asks whether the three remain high-percentile when the candidate pool is expanded
~11× and one new, independent model family is added.

This protocol is fixed in advance so that no model, weight, filter or metric is chosen
after seeing the result.

## Candidate pool

- Primary pool: `data/processed/large_conjugates.csv` — **94,783** unique 2-fragment conjugates.
- Same first-batch chemistry filter as the original screening:
  - `msa2_linkage == "amide"`;
  - `release_score >= 0.50`, where `release_score = 0.5·MSA2 + 0.5·SN38`, with
    MSA-2 amide 0.30 / ester 0.70; SN38 carbonate 0.90 / ester 0.60 / carbamate 0.40;
  - `synth_score >= 0.40`;
  - `MW <= 1050`, `cLogP <= 7.5`, `TPSA >= 170`, `HBD <= 6`, `HBA <= 22`, `RotBonds <= 30`.
- Secondary pool: all 94,783 without filtering.

## Membership (checked before registration)

- PILOT-0026: present in the 94,783 pool by canonical SMILES.
- EXP-00615: present.
- EXP-00608: **not present**. It will be reported as a **score percentile**
  (fraction of the pool with a lower predicted logS), explicitly labelled
  “not a member rank”, not forced into the pool.

## Models (fixed)

1. **Chemprop 5-model ensemble** — the existing AqSolDB model, unchanged
   (`models/chemprop_solubility_ensemble/model_0..4/best.pt`).
2. **XGBoost on 30 RDKit descriptors** — the existing model, unchanged
   (`models/descriptor_xgb.joblib`).
3. **New independent model family: Kernel Ridge Regression (KRR) on Morgan fingerprint**
   - Morgan radius 2, 2048 bits, binary;
   - trained on `data/processed/train.csv` (AqSolDB, logS);
   - fixed grid on validation: `alpha ∈ {0.1, 1.0}`, `gamma ∈ {1e-4, 3e-4, 1e-3}`;
   - choose the validation-RMSE winner once; report test RMSE / Spearman;
   - no candidate or benchmark information is used in training or selection.

## Metrics (fixed)

- For each model: predicted logS on the pool; rank among the filtered pool
  (higher predicted logS = better); **percentile = rank / n_pool**.
- Primary aggregation: **equal-weight rank average** of the three models
  (no tuned weights), then percentile in the filtered pool.
- Sensitivity: for Chemprop only, rank at `pred ± 1·ensemble_std` to show the
  uncertainty band; no uncertainty is invented for XGBoost/KRR.
- Report both filtered and unfiltered percentiles.

## Pre-specified interpretation

Using the rank-average percentile in the filtered 94k pool:

- **Support（支持）**: all three ≥ 95th percentile (top 5%).
- **Mixed（混合）**: at least one between 90th and 95th, or results differ by model.
- **Contradiction（不支持）**: any candidate < 90th percentile under the majority of models.

For EXP-00608, the score percentile is used in place of a member rank, and this
substitution is stated in every table.

## What will not happen

- No change of model, hyperparameter grid, filter, weight or pool after seeing results.
- No adding the three candidates to any training set.
- No reporting only the favourable rankings.
- The result is **internal stress-test evidence**, not external validation.
