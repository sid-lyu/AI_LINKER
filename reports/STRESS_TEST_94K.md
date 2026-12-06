# 94k stress test（9.4 万大库压力测试）

Protocol: [STRESS_TEST_94K_PREREG.md](STRESS_TEST_94K_PREREG.md) — written before scoring.

KRR (pre-registered new model): alpha=0.1, gamma=0.001; test RMSE **1.545**, MAE 1.209, R² 0.555, Spearman 0.747.

## Pool: filtered（同原筛选） — n=3,709

| candidate | pool member | Chemprop top% | XGBoost top% | KRR top% | rank-average top% | Chemprop ±1σ band |
|---|---|---:|---:|---:|---:|---:|
| PILOT-0026 | yes | 1.81% | 5.18% | 44.68% | **17.22%** | 0.51–5.34% |
| EXP-00615 | yes | 2.26% | 5.28% | 39.93% | **15.83%** | 1.29–4.07% |
| EXP-00608 | **no (score rank)** | 10.35% | 2.53% | 39.55% | **17.48%** | 6.69–14.91% |

| candidate | Chemprop logS | XGBoost logS | KRR logS |
|---|---:|---:|---:|
| PILOT-0026 | -3.24 | -4.12 | -5.77 |
| EXP-00615 | -3.28 | -4.15 | -5.67 |
| EXP-00608 | -3.89 | -3.71 | -5.67 |

## Pool: all（不过滤） — n=94,783

| candidate | pool member | Chemprop top% | XGBoost top% | KRR top% | rank-average top% | Chemprop ±1σ band |
|---|---|---:|---:|---:|---:|---:|
| PILOT-0026 | yes | 17.29% | 4.70% | 31.62% | **17.87%** | 14.58–20.16% |
| EXP-00615 | yes | 17.67% | 5.08% | 28.32% | **17.02%** | 15.99–19.36% |
| EXP-00608 | **no (score rank)** | 23.59% | 2.02% | 28.16% | **17.92%** | 21.34–26.08% |

| candidate | Chemprop logS | XGBoost logS | KRR logS |
|---|---:|---:|---:|
| PILOT-0026 | -3.24 | -4.12 | -5.77 |
| EXP-00615 | -3.28 | -4.15 | -5.67 |
| EXP-00608 | -3.89 | -3.71 | -5.67 |

## Pre-registered verdict

**Contradiction（不支持）**: at least one candidate is outside the top 10% under a majority of models.

## Interpretation

- `top%` = rank / pool size; lower is better. A pooled molecule with top% 1.0% is in the top 1% of the pool.
- EXP-00608 is **not a member** of the 94,783 library; its numbers are the rank its predicted score would have
  (score rank), not an actual member rank. This was fixed in the pre-registration.
- Membership is checked by **canonical SMILES**, not by ID: the large library uses `LARGE-*` IDs.
- **Verdict is driven by two things:** (i) KRR, the only new model family, puts all three at top ~40%
  and is much weaker (test RMSE 1.545 vs 1.006); (ii) EXP-00608 is at 10.35% under Chemprop, just outside
  the top 10%. PILOT-0026 and EXP-00615 are top 1.8–2.3% under Chemprop and top 5.2–5.3% under XGBoost.
- The pre-registered support criterion (rank-average top 5%) is **not met**; the equal-weight average is
  pulled to ~16–17% by KRR. No weight or model was changed after seeing this.
- Per candidate under the pre-registered rule: PILOT-0026 and EXP-00615 fail only under KRR (mixed);
  EXP-00608 is outside the top 10% under Chemprop (10.35%) and KRR (39.55%), i.e. majority — this is
  what triggers the overall **contradiction** verdict.
- The architecture filter does much of the work: without it, Chemprop puts PILOT-0026/EXP-00615 at ~17%
  because E/C architectures flood the top. The trio's standing is A-filter-dependent, not model-universal.
- The ±1σ band shifts the Chemprop score by one ensemble standard deviation; it is a sensitivity band, not a CI.
- **Independence caveat:** Chemprop (primary, weight 0.70) and XGBoost (weight 0.25) were part of the original
  selection. Only KRR is a genuinely new family; it is also much weaker (test RMSE 1.545 vs 1.006).
  Therefore this is a stress test of competition size and one weak independent view, not an independent validation.
- No model, weight, filter or pool was changed after seeing these numbers.

