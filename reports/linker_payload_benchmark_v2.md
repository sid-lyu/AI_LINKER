# Linker-payload / payload-conjugate solubility benchmark v2（连接子–载荷/载荷偶联物溶解度基准测试 v2）

> 术语：linker–payload（连接子–载荷）、conjugate（偶联物）、prodrug（前药）、
> benchmark（基准测试）、Tier（证据层级）、AUC（排序正确率）、CI（置信区间）。
> 完整对照见 [GLOSSARY.md](GLOSSARY.md)。

A **retrospective, evidence-graded benchmark**（回顾性、按证据分级的基准测试），not a training set（不是训练集）。Every row requires a discrete SMILES-resolved structure and a primary public source with an explicit aqueous-solubility observation.

## Composition（组成）

- Rows: **21**; with SMILES: **20**
- Tier 1 (intact ADC linker-payloads): **13**
- Tier 2 (discrete payload prodrugs/conjugates): **7**
- Tier 3 (text-only provenance): **1**
- Combined primary task: **7 soluble vs 7 insoluble**, **49 pairs**

## Tasks（任务）

| task（任务） | positives（正例） | negatives（负例） | pairs（对数） | notes（说明） |
|---|---:|---:|---:|---|
| LP water（LP 水任务） | 4 | 6 | 24 | 仅 Matsuda LP；水溶 vs 水不溶 |
| LP all aqueous（LP 全水相） | 7 | 6 | 42 | 醋酸盐缓冲液可溶的 LP 计为正例 |
| Combined primary（联合主任务） | 7 | 7 | 49 | Matsuda LP + 定量 SN38 前药；irinotecan 排除（盐型注意事项） |

## Rows

`quote_type=table_summary` for the 13 Matsuda LPs (a faithful summary of Table 2, not a verbatim sentence); `verbatim` for all other rows.

| tier | name | class | value | MW | cLogP | TPSA | n_PEG | source |
|---|---|---|---|---:|---:|---:|---:|---|
| T1_ADC_linker_payload | vedotin (MC-VC-PAB-MMAE) | water_insoluble | insoluble | 1317 | 5.08 | 347 | 0 | PMC13689249 |
| T1_ADC_linker_payload | zovodotin (MT-VC-ZD2044) | water_soluble | 50 mM | 1293 | 1.52 | 362 | 2 | PMC13689249 |
| T1_ADC_linker_payload | APL-1091 (MC-EXO-EEVC-MMAE) | water_insoluble | insoluble | 1632 | 3.06 | 509 | 0 | PMC13689249 |
| T1_ADC_linker_payload | APL-1092 (MC-EXO-EEVC-exatecan) | buffer_soluble | 30 mM (acetate only) | 1349 | 1.93 | 461 | 0 | PMC13689249 |
| T1_ADC_linker_payload | mafodotin (MC-MMAF) | water_insoluble | insoluble | 925 | 3.83 | 212 | 0 | PMC13689249 |
| T1_ADC_linker_payload | deruxtecan (MC-GGFG-DXd) | water_insoluble | insoluble | 1034 | 0.28 | 303 | 0 | PMC13689249 |
| T1_ADC_linker_payload | MC-beta-glucuronide-MMAE | buffer_soluble | 30 mM (acetate only) | 1324 | 2.78 | 379 | 0 | PMC13689249 |
| T1_ADC_linker_payload | MC-EVC-PAB-MMAE | water_insoluble | insoluble | 1446 | 4.43 | 413 | 0 | PMC13689249 |
| T1_ADC_linker_payload | Mal-PEG2-GGFG-exatecan | water_soluble | 50 mM | 1149 | -0.54 | 341 | 1 | PMC13689249 |
| T1_ADC_linker_payload | Mal-PEG8-VC-PAB-MMAE | water_soluble | 50 mM | 1627 | 4.04 | 421 | 7 | PMC13689249 |
| T1_ADC_linker_payload | CL2A-SN38 | water_soluble | >=50 mM | 1481 | 3.17 | 411 | 7 | PMC13689249 |
| T1_ADC_linker_payload | MC-beta-glucuronide-exatecan | buffer_soluble | 30 mM (acetate only) | 985 | 0.08 | 332 | 0 | PMC13689249 |
| T1_ADC_linker_payload | MC-Val-Cit-PAB-MMAF | water_insoluble | insoluble | 1331 | 4.65 | 364 | 0 | PMC13689249 |
| T2_payload_prodrug | SN38-G (SN-38 10-O-glucuronide) | water_soluble | 62.8 mg/mL | 569 | -0.09 | 198 | 0 | PMC12284848 |
| T2_payload_prodrug | SN38-Gmet (methyl glucuronide ester) | water_soluble | 3.86 mg/mL | 583 | 0.00 | 187 | 0 | PMC12284848 |
| T2_payload_prodrug | SN38-Geth (ethyl glucuronide ester) | water_soluble | 1.5 mg/mL | 597 | 0.39 | 187 | 0 | PMC12284848 |
| T2_payload_prodrug | SN38 (7-ethyl-10-hydroxycamptothecin) | water_insoluble | insoluble | 392 | 2.35 | 102 | 0 | PMC12284848 |
| T2_payload_prodrug | irinotecan (free base) | water_insoluble | insoluble | 587 | 4.09 | 114 | 0 | PubChem CID 60838 |
| T2_payload_prodrug | EZN-2208 (multiarm PEG-Gly-SN38) | soluble_relative | 400-1000x vs SN38 (relative) | 2300 | 5.99 | 630 | 4 | 10.1021/bc700333s |
| T2_payload_prodrug | DTS-108 (Vectocell peptide-SN38) | qualitative_soluble | highly soluble (qualitative) | 3171 | -5.24 | 1229 | 0 | 10.1158/1078-0432.ccr-07-4580 |
| T3_polymer_conjugate | mPEG2000-Val-Cit-PABC-SN38 (1a/1b) | qualitative_soluble | >19,000-fold (relative); absolute mg/mL unverified | - | - | - | - | 10.1021/acs.bioconjchem.6b00099 |

## Corrections to v1

- v1 used **CID 179264886** for MC-beta-glucuronide-MMAE (MW 1059.2). The Matsuda structure is **CID 122647277** (MW 1323.5). Fixed in v2.
- v1's **Val-Cit-PABC-SN38 58-61 mg/mL** row was misattributed. The accessible abstract reports **>19,000-fold** enhancement for the **mPEG2000-Val-Cit-PABC-SN38 nanoparticle prodrugs 1a/1b** (Bioconjug. Chem. 2016, DOI 10.1021/acs.bioconjchem.6b00099), not a discrete free drug-linker. The absolute 58-61 mg/mL value is **not verified** in the accessible text; v2 keeps only the relative claim as a text-only T3 row.
- v1 omitted **MC-EVC-PAB-MMAE, MC-beta-glucuronide-exatecan, MC-Val-Cit-PAB-MMAF** from the 13 Matsuda LPs. Added in v2.

## Why only 20 SMILES-resolved structures

A systematic Europe PMC search (abstract and full text) found only one study that measured aqueous solubility across a panel of intact ADC linker-payloads (Matsuda 2026, 13 LPs). Strict `linker-payload + water-soluble` abstract searches returned five records; none except Matsuda provided a multi-compound, structure-resolved aqueous-solubility panel. Most other public numbers are relative fold-changes, DMSO solubility, or vendor data. Reaching 30-50 **discrete, primary-source, aqueous-solubility** structures would require either inferring labels from ALogP/fold-changes or including vendor data; neither is appropriate for this benchmark.

## Files

- `data/processed/literature_linker_payload_benchmark_v2.csv`
- `data/processed/literature_linker_payload_pairs_v2.csv`
