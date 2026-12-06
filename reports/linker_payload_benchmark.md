# Linker-payload solubility benchmark (v1 — superseded)

> **Superseded by v2:** [`linker_payload_benchmark_v2.md`](linker_payload_benchmark_v2.md).
> v1 contains two provenance errors: (1) MC-beta-glucuronide-MMAE used CID 179264886
> (MW 1059.2) instead of the Matsuda structure CID 122647277 (MW 1323.5); (2) the
> "Val-Cit-PABC-SN38 58-61 mg/mL" row is misattributed — that value belongs to the
> mPEG2000 nanoparticle prodrugs 1a/1b, not a discrete free drug-linker. v1 is kept
> for audit only; do not cite its benchmark numbers.

SMILES-resolved positive/negative linker-payloads from the literature. This is a **retrospective benchmark**, not a training set.

- Compounds: **12**; with SMILES: **11**
- Soluble: 5; insoluble: 4; conditional: 2; relative: 1
- Soluble/insoluble pairs: **20**

## Rows

| name | label | solubility | MW | cLogP | TPSA | n_PEG_like | n_amide |
|---|---|---:|---:|---:|---:|---:|---:|
| zovodotin (MT-VC-ZD2044) | soluble | 50 mM | 1293 | 1.52 | 362 | 2.0 | 11.0 |
| Mal-PEG2-GGFG-exatecan | soluble | 50 mM | 1149 | -0.54 | 341 | 1.0 | 9.0 |
| Mal-PEG8-VC-PAB-MMAE | soluble | 50 mM | 1627 | 4.04 | 421 | 7.0 | 12.0 |
| CL2A-SN38 | soluble | >=50 mM | 1481 | 3.17 | 411 | 7.0 | 6.0 |
| vedotin (MC-VC-PAB-MMAE) | insoluble | insoluble | 1317 | 5.08 | 347 | 0.0 | 12.0 |
| APL-1091 (MC-EXO-EEVC-MMAE) | insoluble | insoluble | 1632 | 3.06 | 509 | 0.0 | 15.0 |
| mafodotin (MC-MMAF) | insoluble | insoluble | 925 | 3.83 | 212 | 0.0 | 7.0 |
| deruxtecan (MC-GGFG-DXd) | insoluble | insoluble | 1034 | 0.28 | 303 | 0.0 | 8.0 |
| APL-1092 (MC-EXO-EEVC-exatecan) | conditional | 30 mM (acetate) | 1349 | 1.93 | 461 | 0.0 | 11.0 |
| MC-beta-glucuronide-MMAE | conditional | acetate only | 1059 | 2.43 | 310 | 0.0 | 5.0 |
| EZN-2208 (PEG-Gly-SN38) | soluble_relative | 400–1000x (relative) | 2300 | 5.99 | 630 | 4.0 | 4.0 |
| Val-Cit-PABC-SN38 | soluble | >=58 mM | nan | nan | nan | nan | nan |

## Why this matters

- The benchmark contains both **positive** (soluble) and **negative** (insoluble) linker-payloads.
- ALogP alone cannot separate them (deruxtecan cLogP 0.29 is insoluble; vedotin 4.79 is insoluble; zovodotin 1.38 is soluble).
- It can be used to test model ranking (AUC / pairwise accuracy) and to calibrate a solubility decision threshold.

## Files

- `data/processed/literature_linker_payload_benchmark.csv`
- `data/processed/literature_linker_payload_pairs.csv`