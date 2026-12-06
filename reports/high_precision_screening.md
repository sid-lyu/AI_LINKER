# Precision-first screening

## Why this exists

The previous recall–rank prototype optimized **recall of the Chemprop oracle**.
For a wet-lab-constrained project the objective is different: maximize the
probability that the **few synthesized compounds are correct**. This report
builds a conservative, multi-evidence ranking and a calibration batch.

> **Update:** this report ranks only the 8,214 expanded library. For the apples-to-apples comparison including the 207 pilot candidates (and PILOT-0026), see `reports/combined_precision_comparison.md`. In the combined ranking, **EXP-00615 is #1** and **PILOT-0026 is #3**; no candidate beats PILOT-0026 on both Chemprop and XGBoost.

## What can and cannot be guaranteed

- Split-conformal calibration on AqSolDB gives a **90% interval of ±1.61 log units** for absolute logS.
  Even on in-domain small molecules, absolute solubility cannot be certified tightly.
- For conjugates (out of domain), the interval is wider and not formally guaranteed.
- Therefore the model can **rank** candidates much better than it can **guarantee absolute solubility**.
- The only way to certify a candidate is a wet-lab measurement; the first batch must be a **calibration batch with controls**, not a Hail Mary on one compound.

## Conformal calibration (AqSolDB)

| alpha | nominal_coverage | q_log_units | test_coverage | mean_interval_width |
|---|---|---|---|---|
| 0.05 | 0.95 | 2.03 | 0.943 | 4.05 |
| 0.10 | 0.90 | 1.61 | 0.912 | 3.23 |
| 0.20 | 0.80 | 1.10 | 0.819 | 2.20 |

## Multi-model consensus

- **Chemprop ensemble** (5 D-MPNN models): primary deep model.
- **XGBoost** on 30 RDKit descriptors: independent classical model; on AqSolDB test, Chemprop+XGBoost averaging improves RMSE 1.006→0.977 and Spearman 0.903→0.915.
- **ESOL** (Delaney linear model): orthogonal physics-inspired estimate. It is much weaker on AqSolDB test (RMSE 2.00, Spearman 0.78), so it gets only **5%** weight; 15% hurts the consensus (RMSE 1.003 vs 0.975).
- **ChemBERTa-2** is deliberately **not** in the average: it is weaker on AqSolDB (RMSE 1.335) and drags the consensus down. It can be used as a disagreement flag.

## Conservative ranking

`LCB = 0.70·z(Chemprop) + 0.25·z(XGBoost) + 0.05·z(ESOL) − 0.50·disagreement − 0.30·uncertainty + 0.10·z(AD_pilot)`

Hard filters for the first batch: MSA-2 amide (no lactonization), release ≥ 0.50, synth ≥ 0.40, MW ≤ 1000, cLogP ≤ 7.5, TPSA ≥ 170, HBD ≤ 6, HBA ≤ 22, RotBonds ≤ 25.

Precision-filter pass: **637 / 8214** conjugates.

Pass rate by architecture:

| architecture | sum | count | pct |
|---|---|---|---|
| A_amide_carbonate | 637 | 899 | 70.9% |
| B_ester_carbonate | 0 | 1469 | 0.0% |
| C_amide_ester | 0 | 899 | 0.0% |
| D_ester_ester | 0 | 840 | 0.0% |
| E_amide_carbamate | 0 | 3208 | 0.0% |
| F_ester_carbamate | 0 | 899 | 0.0% |

**Only architecture A (amide + carbonate) passes the strictest first-batch filter** because it avoids MSA-2 ester lactonization and keeps carbonate release. B is excluded from the strict set but is included in the calibration batch as a release-chemistry check (with a lactonization flag).

## High-confidence top 20 (diverse)

| ID | architecture | pred_logS | pred_xgb | esol_logS | consensus | disagreement | pred_std | release_score | synth_score | ad_pilot | lcb_score |
|---|---|---|---|---|---|---|---|---|---|---|---|
| EXP-00608 | A_amide_carbonate | -3.89 | -3.71 | -7.45 | 2.12 | 0.24 | 0.22 | 0.60 | 0.62 | 0.97 | 2.16 |
| EXP-00596 | A_amide_carbonate | -3.67 | -3.91 | -7.95 | 2.27 | 0.62 | 0.21 | 0.60 | 0.62 | 0.89 | 2.03 |
| EXP-00326 | A_amide_carbonate | -3.89 | -3.65 | -7.83 | 2.11 | 0.42 | 0.19 | 0.60 | 0.61 | 0.82 | 1.93 |
| EXP-00327 | A_amide_carbonate | -4.13 | -3.64 | -7.72 | 1.86 | 0.24 | 0.19 | 0.60 | 0.63 | 0.86 | 1.82 |
| EXP-00523 | A_amide_carbonate | -4.16 | -3.64 | -7.72 | 1.83 | 0.23 | 0.21 | 0.60 | 0.62 | 0.89 | 1.77 |
| EXP-00333 | A_amide_carbonate | -4.09 | -3.42 | -7.67 | 1.96 | 0.28 | 0.24 | 0.60 | 0.61 | 0.88 | 1.76 |
| EXP-00589 | A_amide_carbonate | -4.35 | -3.77 | -7.38 | 1.61 | 0.10 | 0.21 | 0.60 | 0.63 | 0.97 | 1.76 |
| EXP-00733 | A_amide_carbonate | -4.05 | -3.95 | -7.84 | 1.86 | 0.32 | 0.21 | 0.60 | 0.62 | 0.86 | 1.69 |
| EXP-00607 | A_amide_carbonate | -3.55 | -4.82 | -7.57 | 2.22 | 0.84 | 0.25 | 0.60 | 0.60 | 0.88 | 1.69 |
| EXP-00624 | A_amide_carbonate | -3.77 | -3.87 | -7.57 | 2.20 | 0.40 | 0.34 | 0.60 | 0.62 | 0.94 | 1.66 |
| EXP-00332 | A_amide_carbonate | -3.84 | -3.81 | -7.79 | 2.12 | 0.43 | 0.27 | 0.60 | 0.60 | 0.84 | 1.65 |
| EXP-00522 | A_amide_carbonate | -3.87 | -4.64 | -7.83 | 1.90 | 0.59 | 0.19 | 0.60 | 0.61 | 0.82 | 1.64 |
| EXP-00221 | A_amide_carbonate | -3.41 | -4.43 | -7.90 | 2.44 | 0.88 | 0.33 | 0.60 | 0.61 | 0.91 | 1.63 |
| EXP-00571 | A_amide_carbonate | -4.09 | -3.97 | -7.88 | 1.82 | 0.32 | 0.24 | 0.60 | 0.63 | 0.88 | 1.58 |
| EXP-00621 | A_amide_carbonate | -3.97 | -3.67 | -7.79 | 2.02 | 0.35 | 0.31 | 0.60 | 0.60 | 0.91 | 1.57 |
| EXP-00617 | A_amide_carbonate | -3.86 | -4.46 | -7.88 | 1.95 | 0.56 | 0.31 | 0.60 | 0.62 | 0.97 | 1.48 |
| EXP-00368 | A_amide_carbonate | -4.34 | -3.45 | -7.99 | 1.67 | 0.42 | 0.21 | 0.60 | 0.62 | 0.86 | 1.47 |
| EXP-00311 | A_amide_carbonate | -4.53 | -4.21 | -7.26 | 1.32 | 0.30 | 0.12 | 0.60 | 0.62 | 0.82 | 1.46 |
| EXP-00212 | A_amide_carbonate | -4.35 | -3.62 | -7.59 | 1.64 | 0.16 | 0.26 | 0.60 | 0.63 | 0.90 | 1.44 |
| EXP-00655 | A_amide_carbonate | -4.39 | -3.62 | -8.05 | 1.57 | 0.38 | 0.21 | 0.60 | 0.61 | 0.89 | 1.44 |

## First wet-lab calibration batch

The batch is designed so that **every compound answers a question**.

| priority | ID | architecture | role | pred_logS | pred_std | release_score | synth_score | source |
|---|---|---|---|---|---|---|---|---|
| 1 | EXP-00608 | A_amide_carbonate | AI high-confidence candidate | -3.89 | 0.22 | 0.60 | 0.62 | expanded |
| 1 | PILOT-0021 | A_amide_carbonate | negative control (A, ethanolamine, short) | -5.55 | 0.18 | 0.60 | 0.67 | pilot |
| 1 | PILOT-0026 | A_amide_carbonate | positive control (A, PEG6, carbonate) | -3.24 | 0.32 | 0.60 | 0.61 | pilot |
| 2 | PILOT-0025 | A_amide_carbonate | PEG series (A, PEG5) | -3.68 | 0.32 | 0.60 | 0.62 | pilot |
| 2 | PILOT-0061 | B_ester_carbonate | release chemistry check (B, PEG6, carbonate; lactonization risk) | -3.71 | 0.30 | 0.80 | 0.61 | pilot |
| 3 | EXP-00596 | A_amide_carbonate | AI high-confidence candidate | -3.67 | 0.21 | 0.60 | 0.62 | expanded |
| 3 | PILOT-0024 | A_amide_carbonate | PEG series (A, PEG4) | -4.15 | 0.31 | 0.60 | 0.63 | pilot |

### What about efficacy?

The model predicts **solubility and release**, not STING activation or SN38 cytotoxicity.
Efficacy is an assumption that must be tested:

- MSA-2 amide/carbonate must release parent MSA-2 that can dimerize and activate STING.
- SN38 10-OH carbonate must release SN38; the 20-OH lactone must remain intact.
- The calibration batch must include a **STING reporter assay** (THP-1 ISG / HEK-Blue IFN-β) and **SN38 cytotoxicity**.
- If the positive control is soluble but inactive, the linker/release chemistry is wrong — stop and fix chemistry before optimizing solubility.

### Decision rule

1. Positive control (PILOT-0026) must be soluble; if not, the assay/linkage is wrong — stop and fix the assay.
2. Negative control (PILOT-0021) must be poorly soluble; if not, the assay is not discriminating.
3. Positive control must release MSA-2/SN38 and show STING/cytotoxicity; if not, fix the release chemistry.
4. AI-top should be at least as good as the positive control in solubility **and** activity.
5. PEG4/PEG5/PEG6 should show a monotonic trend; if yes, the model's local SAR is useful.
6. If rank order matches, proceed to the next active-learning batch. If not, recalibrate before synthesizing more.

## New AI components

- **Deep ensemble** (Chemprop 5 models) for mean + disagreement.
- **Conformal prediction** for honest absolute intervals.
- **Multi-model consensus** (deep + classical + physics-inspired) for robustness.
- **Conservative LCB ranking** for precision under uncertainty.
- **Active learning / expected improvement** (implemented in `14_active_learning.py`; see `reports/active_learning_batch.md`) for choosing informative second-round experiments.
- **Retrieval-augmented evidence** (next step): nearest known conjugates/literature as a prior.
- **LLM/RAG extraction** (next step): structured linker-payload solubility/release data from patents/papers.

## Caveats

- No experimental conjugate labels yet; conformal coverage is validated on AqSolDB, not on conjugates.
- ESOL is a crude linear model; it is used only as an orthogonal signal.
- The hard filters may exclude some genuinely good candidates; they are deliberately conservative for the first batch.
- The 8,214 library is unbalanced (E architecture dominant); the top-20 diversity cap mitigates this.

## Files

- `results/metrics/high_precision_all.csv`
- `results/metrics/high_precision_top20.csv`
- `results/metrics/high_precision_top20_diverse.csv`
- `results/metrics/calibration_batch.csv`
- `results/metrics/conformal_coverage.csv`
- `results/metrics/active_learning_candidates.csv`
- `results/figures/high_precision_consensus.png`
- `results/figures/high_precision_top20.png`
- `reports/active_learning_batch.md`