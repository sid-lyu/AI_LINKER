# Focused branched library ranking

Library: 15,428 after the injectable branched-prodrug window (MW ≤1400, cLogP ≤7.5, TPSA ≥170, HBD ≤6, HBA ≤26, RotBonds ≤40, SA ≤6.0).

Primary model convergence: top 1% under ≥3 of Chemprop / XGBoost / CAMV / MOSAIC.

| rank | ID | MSA-2 linkage | CPT CID | branch | PEG acid | MW | RotBonds | SA | Chemprop% | XGB% | CAMV% | MOSAIC% | mean% | n_top1 |
|---:|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | FBR-009868 | ester | 86712443 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1277 | 38 | 5.85 | 0.41 | 2.87 | 0.16 | 0.11 | **0.89** | 3 |
| 2 | FBR-001947 | ester | 86712443 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1277 | 38 | 5.85 | 0.43 | 2.87 | 0.21 | 0.35 | **0.97** | 3 |
| 3 | FBR-009867 | ester | 86712443 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1277 | 38 | 5.84 | 0.30 | 2.87 | 0.68 | 0.10 | **0.99** | 3 |
| 4 | FBR-001946 | ester | 86712443 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1277 | 38 | 5.84 | 0.32 | 2.87 | 0.83 | 0.33 | **1.09** | 3 |
| 5 | FBR-009651 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.97 | 1.59 | 0.84 | 0.25 | 2.35 | **1.26** | 2 |
| 6 | FBR-009650 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.96 | 1.39 | 0.84 | 0.75 | 2.05 | **1.26** | 2 |
| 7 | FBR-009853 | ester | 86712443 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1277 | 38 | 5.85 | 1.67 | 2.87 | 1.11 | 0.23 | **1.47** | 1 |
| 8 | FBR-009624 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.93 | 2.87 | 0.84 | 0.92 | 1.48 | **1.53** | 2 |
| 9 | FBR-009881 | ester | 86712443 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1277 | 38 | 5.84 | 2.00 | 2.87 | 1.33 | 0.24 | **1.61** | 1 |
| 10 | FBR-001604 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1269 | 38 | 5.97 | 1.58 | 0.84 | 0.29 | 3.80 | **1.63** | 2 |
| 11 | FBR-001926 | ester | 86712443 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1277 | 38 | 5.85 | 1.77 | 2.87 | 1.18 | 0.79 | **1.65** | 1 |
| 12 | FBR-001966 | ester | 86712443 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1277 | 38 | 5.84 | 2.08 | 2.87 | 1.35 | 0.64 | **1.74** | 1 |
| 13 | FBR-001603 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1269 | 38 | 5.96 | 1.39 | 0.84 | 0.82 | 4.08 | **1.78** | 2 |
| 14 | FBR-004480 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.97 | 1.58 | 0.84 | 0.28 | 4.89 | **1.90** | 2 |
| 15 | FBR-009623 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.97 | 2.80 | 0.84 | 1.13 | 2.93 | **1.93** | 1 |
| 16 | FBR-009677 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.96 | 3.29 | 0.84 | 1.28 | 2.34 | **1.94** | 1 |
| 17 | FBR-009676 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.98 | 4.29 | 0.84 | 1.70 | 0.99 | **1.96** | 2 |
| 18 | FBR-004479 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.96 | 1.39 | 0.84 | 0.80 | 4.82 | **1.96** | 2 |
| 19 | FBR-009622 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.98 | 4.46 | 0.84 | 1.77 | 1.06 | **2.03** | 1 |
| 20 | FBR-001574 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1269 | 38 | 5.93 | 2.87 | 0.84 | 0.98 | 3.87 | **2.14** | 2 |
| 21 | FBR-004450 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.93 | 2.89 | 0.84 | 0.97 | 4.04 | **2.18** | 2 |
| 22 | FBR-009678 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.93 | 5.66 | 0.84 | 0.90 | 1.41 | **2.20** | 2 |
| 23 | FBR-004508 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.98 | 4.29 | 0.84 | 1.73 | 1.95 | **2.20** | 1 |
| 24 | FBR-001632 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1269 | 38 | 5.98 | 4.29 | 0.84 | 1.76 | 1.99 | **2.22** | 1 |
| 25 | FBR-004448 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCOCCC(=O)O | 1269 | 38 | 5.98 | 4.46 | 0.84 | 1.80 | 2.04 | **2.28** | 1 |
| 26 | FBR-001572 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1269 | 38 | 5.98 | 4.46 | 0.84 | 1.80 | 2.05 | **2.29** | 1 |
| 27 | FBR-008516 | ester | 86712443 | NC(CO)(CO)CO | OCCOCCOCCOCCOCCOCCC(=O)O | 1277 | 38 | 5.69 | 3.27 | 2.87 | 2.41 | 0.65 | **2.30** | 1 |
| 28 | FBR-001633 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1269 | 38 | 5.96 | 3.29 | 0.84 | 1.32 | 3.81 | **2.31** | 1 |
| 29 | FBR-004818 | ester | 86712443 | NC(CO)C(O)CO | OCCOCCOCCOCCC(=O)O | 1277 | 38 | 5.85 | 0.43 | 2.87 | 0.19 | 5.79 | **2.32** | 2 |
| 30 | FBR-001634 | ester | 176814637 | NC(CO)C(O)CO | OCCOCCOCCC(=O)O | 1269 | 38 | 5.93 | 5.64 | 0.84 | 0.94 | 2.51 | **2.48** | 2 |

## Caveats

- MSA-2 is attached by a **cleavable ester**; release to free MSA-2 must be measured.
- All candidates are virtual; no STING or cytotoxicity data.
- The window is for injectable prodrugs, not oral bioavailability.

