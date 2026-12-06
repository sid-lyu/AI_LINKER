# Round-2 search（第二轮多模型收敛搜索）

Protocol: [ROUND2_SEARCH_PREREG.md](ROUND2_SEARCH_PREREG.md) — written before CAMV/MOSAIC scoring.

Filtered A pool: **3,709** candidates.

Primary convergence（top 1% under ≥3 of 4）: **5**; after multi-objective gates: **2**.
Secondary（top 5% under ≥3 of 4）: **57**; after gates: **40**.

## Primary-convergent candidates（主收敛；top 1% under ≥3 of 4，after gates）

| rank | ID | linker | MW | RotBonds | SAscore | basic N | PEG | Chemprop% | XGB% | CAMV% | MOSAIC% | mean% | KRR% |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | LARGE-0003518 | CN(CCO)CCN(C)CCCN1CCN(C)CC1N | 982 | 20 | 4.95 | 4 | 0 | 0.94 | 1.55 | 0.81 | 0.05 | **0.84** | 14.4 |
| 2 | LARGE-0003215 | CN(CCN)CCN(C)CCC1CN(C)CCN1CO | 982 | 20 | 4.95 | 4 | 0 | 0.40 | 1.55 | 1.00 | 0.43 | **0.85** | 33.9 |

## Secondary-convergent candidates（次收敛；top 5% under ≥3 of 4，after gates，top 10）

| rank | ID | linker | MW | RotBonds | SAscore | basic N | PEG | Chemprop% | XGB% | CAMV% | MOSAIC% | mean% | KRR% |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | LARGE-0003518 | CN(CCO)CCN(C)CCCN1CCN(C)CC1N | 982 | 20 | 4.95 | 4 | 0 | 0.94 | 1.55 | 0.81 | 0.05 | **0.84** | 14.4 |
| 2 | LARGE-0003215 | CN(CCN)CCN(C)CCC1CN(C)CCN1CO | 982 | 20 | 4.95 | 4 | 0 | 0.40 | 1.55 | 1.00 | 0.43 | **0.85** | 33.9 |
| 3 | LARGE-0004444 | CN1CCN(CO)C(COCCOCCOCCN)C1 | 986 | 22 | 4.92 | 2 | 2 | 0.97 | 1.86 | 1.05 | 0.81 | **1.17** | 35.2 |
| 4 | LARGE-0004459 | CN1CCN(CO)C(COCCOCCOCN)C1 | 972 | 21 | 4.96 | 2 | 2 | 1.08 | 2.28 | 1.43 | 0.57 | **1.34** | 1.5 |
| 5 | LARGE-0004364 | CN1CCN(CCOCCOCCOCO)C(N)C1 | 972 | 21 | 4.93 | 2 | 2 | 1.56 | 2.28 | 2.21 | 0.08 | **1.53** | 7.2 |
| 6 | LARGE-0008512 | NCOCCOCCOCCOCCCN1CCN(CCO)CC1 | 1044 | 27 | 4.70 | 2 | 3 | 0.57 | 4.19 | 1.24 | 2.32 | **2.08** | 2.5 |
| 7 | LARGE-0004348 | CN1CCN(CCCOCCOCCOCO)C(N)C1 | 986 | 22 | 4.95 | 2 | 2 | 2.29 | 3.49 | 3.26 | 0.13 | **2.30** | 25.6 |
| 8 | LARGE-0004426 | CN1CCN(CO)C(CCN2CCN(CCN)CC2)C1 | 980 | 17 | 4.84 | 4 | 0 | 2.70 | 0.82 | 6.20 | 0.27 | **2.50** | 73.8 |
| 9 | LARGE-0006919 | NCCN1CCN(CCCOCCOCCOCCOCO)CC1 | 1044 | 27 | 4.66 | 2 | 3 | 1.13 | 4.19 | 1.91 | 2.88 | **2.53** | 30.7 |
| 10 | LARGE-0004336 | CN1CCN(CCCN2CCN(CCO)CC2)C(N)C1 | 980 | 17 | 4.86 | 4 | 0 | 4.50 | 0.82 | 5.58 | 0.03 | **2.73** | 21.7 |

## Original trio in the same pool（原三候选在同一池中的位置）

| ID | in pool | Chemprop% | XGB% | CAMV% | MOSAIC% | mean% | KRR% |
|---|---|---:|---:|---:|---:|---:|---:|
| PILOT-0026 | yes | 1.81 | 5.18 | 1.21 | 20.65 | **7.21** | 44.6 |
| EXP-00615 | yes | 2.26 | 5.28 | 4.02 | 2.70 | **3.57** | 39.9 |
| EXP-00608 | no (score rank) | 10.35 | 2.53 | 3.94 | 25.72 | **10.64** | 39.6 |

## Interpretation

- Percentiles are within the same filtered A pool; lower is better.
- **Yes, better model-supported candidates exist**: primary convergence yields 2 candidates
  with mean percentile <1% across the four models, versus 3.57–10.64% for the original trio.
- The secondary list contains PEG/piperazine analogs (PEG 2–4) that are closer to the validated
  chemistry, at mean percentiles ~1.2–3%. If KRR is added as a fifth view, **LARGE-0004459** is the
  best overall compromise (5-model mean 1.38%): PEG2, 2 basic N, SA 4.96, MW 972, RotBonds 21.
- Primary convergence requires top 1% under at least 3 of Chemprop / XGBoost / CAMV / MOSAIC;
  KRR is a sensitivity model only (test RMSE 1.545) and is not in the convergence count.
- **Correlation caveat:** on the A pool, Chemprop–CAMV Spearman is 0.969 (CAMV was distilled from
  Chemprop), Chemprop–XGBoost 0.558, Chemprop–MOSAIC 0.761, Chemprop–KRR 0.504. The four votes are
  therefore closer to ~3 effective views, not four independent models.
- Round-2 candidates are model-nominated; the original trio remains the literature/chemistry-anchored
  control set. No wet-lab validation is implied.

