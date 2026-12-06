# Linker-payload benchmark v2: model evaluation（模型评估）

> 术语：linker–payload（连接子–载荷）、conjugate（偶联物）、prodrug（前药）、
> in-domain（域内）、out-of-domain / OOD（域外）、benchmark（基准测试）、
> AUC（排序正确率）、bootstrap 95% CI（自助法 95% 置信区间）、pairwise（成对正确率）。
> 完整对照见 [GLOSSARY.md](GLOSSARY.md)。

## Task（任务）

Rank known **soluble**（可溶）payload conjugates above known **insoluble**（不可溶）ones. This is an out-of-domain test（域外测试）: the models were trained on small molecules from AqSolDB, while every benchmark compound is a large linker-payload, prodrug, or conjugate.

- Tier 1: 13 intact ADC linker-payloads from Matsuda et al., ACS Omega 2026 (PMC13689249).
- Tier 2: 7 discrete payload prodrugs/conjugates with measured or explicit aqueous solubility.
- Tier 3: 1 text-only polymer conjugate, excluded from model evaluation.
- No exact SMILES overlap with the AqSolDB train/valid/test splits.

## Headline（要点）

- **Clean Tier-1 water task（干净 Tier-1 水任务；4 vs 6, 24 pairs 对）:** Chemprop AUC **0.958**; XGBoost 0.708; ESOL 0.750; cLogP 0.750.
- **Combined primary（联合主任务；7 vs 7, 49 pairs；adds SN38 glucuronides 加入 SN38 葡萄糖醛酸苷）:** cLogP **0.816**, ESOL 0.796, Chemprop **0.653**, XGBoost 0.531.
- **Sensitivity（敏感性）incl. irinotecan + DTS-108（8 vs 8, 64 pairs）:** cLogP 0.859, Chemprop 0.734.

The clean linker-payload water task supports the Chemprop ranking; the combined prodrug task does not. This is a domain-gap result: the model compresses predictions and under-rates the glucuronide esters. Simple cLogP is a strong baseline on both. All bootstrap CIs are wide and overlap, so these are descriptive rankings, not statistically significant model differences.

## Results by task（分任务结果）

| task（任务） | model（模型） | AUC（排序正确率；bootstrap 95% CI 置信区间） | pairwise（成对正确率） | n_pos（正例） | n_neg（负例） | pairs（对数） |
|---|---|---:|---:|---:|---:|---:|
| LP water (4 vs 6) | chemprop | 0.958 [0.75, 1.00] | 0.958 | 4 | 6 | 24 |
| LP water (4 vs 6) | esol | 0.750 [0.38, 1.00] | 0.750 | 4 | 6 | 24 |
| LP water (4 vs 6) | clogp | 0.750 [0.38, 1.00] | 0.750 | 4 | 6 | 24 |
| LP water (4 vs 6) | xgboost | 0.708 [0.33, 1.00] | 0.708 | 4 | 6 | 24 |
| LP water (4 vs 6) | tpsa | 0.583 [0.17, 0.92] | 0.583 | 4 | 6 | 24 |
| LP water (4 vs 6) | mw | 0.417 [0.08, 0.83] | 0.417 | 4 | 6 | 24 |
| LP all aqueous (7 vs 6) | clogp | 0.810 [0.50, 1.00] | 0.810 | 7 | 6 | 42 |
| LP all aqueous (7 vs 6) | xgboost | 0.786 [0.48, 1.00] | 0.786 | 7 | 6 | 42 |
| LP all aqueous (7 vs 6) | esol | 0.738 [0.43, 1.00] | 0.738 | 7 | 6 | 42 |
| LP all aqueous (7 vs 6) | chemprop | 0.643 [0.29, 0.93] | 0.643 | 7 | 6 | 42 |
| LP all aqueous (7 vs 6) | tpsa | 0.595 [0.26, 0.90] | 0.595 | 7 | 6 | 42 |
| LP all aqueous (7 vs 6) | mw | 0.476 [0.14, 0.81] | 0.476 | 7 | 6 | 42 |
| Combined primary (7 vs 7) | clogp | 0.816 [0.55, 1.00] | 0.816 | 7 | 7 | 49 |
| Combined primary (7 vs 7) | esol | 0.796 [0.51, 0.98] | 0.796 | 7 | 7 | 49 |
| Combined primary (7 vs 7) | chemprop | 0.653 [0.29, 0.96] | 0.653 | 7 | 7 | 49 |
| Combined primary (7 vs 7) | mw | 0.571 [0.24, 0.88] | 0.571 | 7 | 7 | 49 |
| Combined primary (7 vs 7) | xgboost | 0.531 [0.20, 0.86] | 0.531 | 7 | 7 | 49 |
| Combined primary (7 vs 7) | tpsa | 0.429 [0.12, 0.76] | 0.429 | 7 | 7 | 49 |
| Combined + irinotecan (7 vs 8) | clogp | 0.839 [0.59, 1.00] | 0.839 | 7 | 8 | 56 |
| Combined + irinotecan (7 vs 8) | esol | 0.768 [0.48, 0.96] | 0.768 | 7 | 8 | 56 |
| Combined + irinotecan (7 vs 8) | chemprop | 0.696 [0.38, 0.96] | 0.696 | 7 | 8 | 56 |
| Combined + irinotecan (7 vs 8) | xgboost | 0.589 [0.27, 0.86] | 0.589 | 7 | 8 | 56 |
| Combined + irinotecan (7 vs 8) | mw | 0.536 [0.23, 0.84] | 0.536 | 7 | 8 | 56 |
| Combined + irinotecan (7 vs 8) | tpsa | 0.500 [0.18, 0.80] | 0.500 | 7 | 8 | 56 |
| Combined + DTS-108 (8 vs 7) | clogp | 0.839 [0.59, 1.00] | 0.839 | 8 | 7 | 56 |
| Combined + DTS-108 (8 vs 7) | chemprop | 0.696 [0.37, 0.98] | 0.696 | 8 | 7 | 56 |
| Combined + DTS-108 (8 vs 7) | esol | 0.696 [0.41, 0.95] | 0.696 | 8 | 7 | 56 |
| Combined + DTS-108 (8 vs 7) | xgboost | 0.589 [0.29, 0.88] | 0.589 | 8 | 7 | 56 |
| Combined + DTS-108 (8 vs 7) | tpsa | 0.500 [0.20, 0.79] | 0.500 | 8 | 7 | 56 |
| Combined + DTS-108 (8 vs 7) | mw | 0.500 [0.21, 0.80] | 0.500 | 8 | 7 | 56 |
| Combined + both (8 vs 8) | clogp | 0.859 [0.64, 1.00] | 0.859 | 8 | 8 | 64 |
| Combined + both (8 vs 8) | chemprop | 0.734 [0.45, 0.98] | 0.734 | 8 | 8 | 64 |
| Combined + both (8 vs 8) | esol | 0.672 [0.38, 0.92] | 0.672 | 8 | 8 | 64 |
| Combined + both (8 vs 8) | xgboost | 0.641 [0.34, 0.89] | 0.641 | 8 | 8 | 64 |
| Combined + both (8 vs 8) | tpsa | 0.562 [0.27, 0.83] | 0.562 | 8 | 8 | 64 |
| Combined + both (8 vs 8) | mw | 0.469 [0.19, 0.77] | 0.469 | 8 | 8 | 64 |

## Predictions

| tier | compound | class | measured | Chemprop | XGBoost | ESOL | cLogP | TPSA |
|---|---|---|---:|---:|---:|---:|---:|---:|
| T1_ADC_linker_payload | vedotin (MC-VC-PAB-MMAE) | water_insoluble | insoluble | -3.81 | -3.82 | -8.79 | 5.08 | 347 |
| T1_ADC_linker_payload | zovodotin (MT-VC-ZD2044) | water_soluble | 50 mM | -2.32 | -2.97 | -6.15 | 1.52 | 362 |
| T1_ADC_linker_payload | APL-1091 (MC-EXO-EEVC-MMAE) | water_insoluble | insoluble | -3.20 | -3.06 | -8.73 | 3.06 | 509 |
| T1_ADC_linker_payload | APL-1092 (MC-EXO-EEVC-exatecan) | buffer_soluble | 30 mM (acetate only) | -3.69 | -2.74 | -7.54 | 1.93 | 461 |
| T1_ADC_linker_payload | mafodotin (MC-MMAF) | water_insoluble | insoluble | -3.33 | -5.32 | -6.27 | 3.83 | 212 |
| T1_ADC_linker_payload | deruxtecan (MC-GGFG-DXd) | water_insoluble | insoluble | -3.58 | -2.42 | -5.19 | 0.28 | 303 |
| T1_ADC_linker_payload | MC-beta-glucuronide-MMAE | buffer_soluble | 30 mM (acetate only) | -3.78 | -3.01 | -7.58 | 2.78 | 379 |
| T1_ADC_linker_payload | MC-EVC-PAB-MMAE | water_insoluble | insoluble | -3.63 | -3.73 | -8.84 | 4.43 | 413 |
| T1_ADC_linker_payload | Mal-PEG2-GGFG-exatecan | water_soluble | 50 mM | -3.28 | -2.40 | -4.97 | -0.54 | 341 |
| T1_ADC_linker_payload | Mal-PEG8-VC-PAB-MMAE | water_soluble | 50 mM | -1.63 | -3.76 | -8.66 | 4.04 | 421 |
| T1_ADC_linker_payload | CL2A-SN38 | water_soluble | >=50 mM | -1.39 | -3.40 | -8.03 | 3.17 | 411 |
| T1_ADC_linker_payload | MC-beta-glucuronide-exatecan | buffer_soluble | 30 mM (acetate only) | -4.30 | -2.28 | -5.37 | 0.08 | 332 |
| T1_ADC_linker_payload | MC-Val-Cit-PAB-MMAF | water_insoluble | insoluble | -3.81 | -3.68 | -8.54 | 4.65 | 364 |
| T2_payload_prodrug | SN38-G (SN-38 10-O-glucuronide) | water_soluble | 62.8 mg/mL | -3.51 | -4.00 | -3.27 | -0.09 | 198 |
| T2_payload_prodrug | SN38-Gmet (methyl glucuronide ester) | water_soluble | 3.86 mg/mL | -4.16 | -3.98 | -3.40 | 0.00 | 187 |
| T2_payload_prodrug | SN38-Geth (ethyl glucuronide ester) | water_soluble | 1.5 mg/mL | -4.24 | -3.80 | -3.66 | 0.39 | 187 |
| T2_payload_prodrug | SN38 (7-ethyl-10-hydroxycamptothecin) | water_insoluble | insoluble | -4.09 | -3.87 | -4.03 | 2.35 | 102 |
| T2_payload_prodrug | irinotecan (free base) | water_insoluble | insoluble | -4.54 | -4.58 | -6.07 | 4.09 | 114 |
| T2_payload_prodrug | EZN-2208 (multiarm PEG-Gly-SN38) | soluble_relative | 400-1000x (relative) | -2.67 | -3.24 | -14.86 | 5.99 | 630 |
| T2_payload_prodrug | DTS-108 (Vectocell peptide-SN38) | qualitative_soluble | highly soluble (qual.) | -3.06 | -1.64 | -10.07 | -5.24 | 1229 |

## Rank correlation with measured logS

Rows with a numeric water logS: **9** (buffer-only values excluded). Several water-soluble LPs share the same 50 mM upper-test value, so ties dominate; treat this as a directional check, not a calibration.

| model | Spearman rho |
|---|---:|
| chemprop | 0.679 |
| xgboost | 0.366 |
| esol | -0.096 |
| clogp | -0.392 |
| tpsa | 0.778 |
| mw | 0.418 |

TPSA has the strongest rank correlation on this numeric subset (0.778), slightly above Chemprop (0.679); cLogP's negative rho is the expected direction (higher cLogP = lower solubility), so its absolute value is comparable. The subset is dominated by ties at the 50 mM LP test concentration and by the SN38 prodrug series, so this is not a calibration result.


## Interpretation

- **Clean Tier-1 water task supports Chemprop.** It ranks 23/24 soluble-insoluble pairs correctly (AUC 0.958), matching the v1 direction (0.938). XGBoost (0.708), ESOL (0.750) and cLogP (0.750) are clearly weaker on the same 10 compounds.
- **The combined task does not support Chemprop superiority.** Adding the three SN38 glucuronide prodrugs drops Chemprop to 0.653, below cLogP (0.816) and ESOL (0.796). The model predicts Gmet/Geth around -4.2 logS even though they are 6.6 and 2.5 mM soluble, so it under-rates glycoside prodrugs. This is a real domain-gap limitation.
- **cLogP is a strong baseline, not a straw man.** On the 13-LP water task it reaches 0.750; on the 7-vs-6 LP task 0.810; on the combined task 0.816. v1's cLogP 0.625 was sample-dependent (4 vs 4, with deruxtecan/zovodotin as confounders). The correct claim is that ALogP fails on specific outliers (deruxtecan has cLogP 0.28 but is insoluble; Mal-PEG8-VC-PAB-MMAE has cLogP 4.04 but is soluble), not that ALogP is globally insufficient.
- **`LP all aqueous` is a stress test, not a fair model test.** It counts the three acetate-only LPs as positives, but the model is trained to predict water solubility and correctly gives them low water logS. The drop to 0.643 should not be read as a model failure; it quantifies pH-dependent solubility outside the model's target.
- **XGBoost is unstable across tasks** (0.708 / 0.786 / 0.531), so the 0.5/0.5 consensus is not automatically safer than Chemprop alone on this domain.
- **Irinotecan is excluded from the primary task** because the PubChem/HMDB value is for the free base (0.107 g/L); the clinical hydrochloride salt is water-soluble. Including it as a negative is reported only as a sensitivity analysis.
- **DTS-108** is qualitative ('highly soluble') and ~3.2 kDa; it is a sensitivity-only positive, not a primary benchmark row.
- **EZN-2208** is a relative 400-1000x improvement with no absolute mM value; it is excluded from binary tasks and reported only as a relative positive.

## Caveats

- The benchmark is small. Tier 1 has 10 compounds in the water task; the combined primary task has 14 compounds / 49 pairs. These are directional estimates.
- Bootstrap 95% CIs are wide and overlap across models. At this n, no model-vs-model difference should be called statistically significant; the ranking is descriptive.
- Tier 1 and Tier 2 use different assays (UV-Vis filtration vs HPLC saturation). Do not compare absolute logS across tiers.
- 13 LPs from a single 2026 study is the public ceiling for intact, SMILES-resolved linker-payloads with measured aqueous solubility. A 30-50 structure benchmark would require vendor data, inferred labels from fold-changes, or non-discrete polymer conjugates. Those were deliberately excluded.
- 'Insoluble' is an operational label: no visible dissolution / no recovered concentration under the tested conditions, not a thermodynamic solubility of zero.

- Exact-match AqSolDB leakage: **none**.

## Files

- `results/metrics/linker_payload_benchmark_v2_tasks.csv`
- `results/predictions/linker_payload_benchmark_v2_predictions.csv`
- `data/processed/literature_linker_payload_benchmark_v2.csv`