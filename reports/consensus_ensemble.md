# Final consensus ranker（最终共识排序器）

> 术语：consensus（共识/集成排序）、rank average（排名平均）、cLogP（计算亲脂性）、
> D-MPNN（定向消息传递神经网络）、physics prior（物理先验）、AUC（排序正确率）、
> pairwise（成对正确率）、CI（置信区间）。完整对照见 [GLOSSARY.md](GLOSSARY.md)。

Fixed rule: equal-weight rank average of **Chemprop**, **CAMV+distill**, and **−cLogP**.
No benchmark-tuned weights; one model per family (D-MPNN, custom CAMV, physics prior).

## Benchmark v2（外部基准测试 v2）

| task（任务） | model（模型） | AUC（排序正确率；95% CI） | pairwise（成对正确率） | pairs（对数） |
|---|---|---:|---:|---:|
| Combined primary（联合主任务） | consensus | 0.816 [0.57, 1.00] | 0.816 | 49 |
| Combined primary（联合主任务） | clogp | 0.816 [0.55, 1.00] | 0.816 | 49 |
| Combined primary（联合主任务） | chemprop | 0.653 [0.29, 0.96] | 0.653 | 49 |
| Combined primary（联合主任务） | camv_distill | 0.612 [0.27, 0.90] | 0.612 | 49 |
| Combined + both（联合+两侧） | consensus | 0.859 [0.64, 1.00] | 0.859 | 64 |
| Combined + both（联合+两侧） | clogp | 0.859 [0.64, 1.00] | 0.859 | 64 |
| Combined + both（联合+两侧） | chemprop | 0.734 [0.45, 0.98] | 0.734 | 64 |
| Combined + both（联合+两侧） | camv_distill | 0.703 [0.38, 0.94] | 0.703 | 64 |
| LP all aqueous（LP 全水相） | consensus | 0.845 [0.60, 1.00] | 0.845 | 42 |
| LP all aqueous（LP 全水相） | camv_distill | 0.810 [0.52, 1.00] | 0.810 | 42 |
| LP all aqueous（LP 全水相） | clogp | 0.810 [0.50, 1.00] | 0.810 | 42 |
| LP all aqueous（LP 全水相） | chemprop | 0.643 [0.29, 0.93] | 0.643 | 42 |
| LP water（LP 水任务） | consensus | 1.000 [1.00, 1.00] | 1.000 | 24 |
| LP water（LP 水任务） | chemprop | 0.958 [0.75, 1.00] | 0.958 | 24 |
| LP water（LP 水任务） | camv_distill | 0.958 [0.75, 1.00] | 0.958 | 24 |
| LP water（LP 水任务） | clogp | 0.750 [0.38, 1.00] | 0.750 | 24 |

## Candidate consensus（候选共识；top 10 前 10 名）

### pilot

| rank（排名） | ID | architecture（架构） | camv logS（对数溶解度） | chemprop | cLogP（计算亲脂性） |
|---:|---|---|---:|---:|---:|
| 1 | PILOT-0172 | E_amide_carbamate | -3.10 | -3.17 | 4.89 |
| 2 | PILOT-0173 | E_amide_carbamate | -3.33 | -3.44 | 4.81 |
| 3 | PILOT-0170 | E_amide_carbamate | -3.52 | -3.59 | 4.87 |
| 4 | PILOT-0171 | E_amide_carbamate | -3.77 | -3.89 | 4.79 |
| 5 | PILOT-0160 | E_amide_carbamate | -3.42 | -3.55 | 5.20 |
| 6 | PILOT-0026 | A_amide_carbonate | -3.13 | -3.24 | 5.25 |
| 7 | PILOT-0159 | E_amide_carbamate | -3.44 | -3.56 | 5.20 |
| 8 | PILOT-0157 | E_amide_carbamate | -3.16 | -3.23 | 5.28 |
| 9 | PILOT-0158 | E_amide_carbamate | -3.18 | -3.23 | 5.28 |
| 10 | PILOT-0168 | E_amide_carbamate | -4.06 | -4.05 | 4.86 |

### expanded

| rank（排名） | ID | architecture（架构） | camv logS（对数溶解度） | chemprop | cLogP（计算亲脂性） |
|---:|---|---|---:|---:|---:|
| 1 | EXP-05968 | E_amide_carbamate | -3.32 | -3.46 | 4.38 |
| 2 | EXP-05970 | E_amide_carbamate | -3.34 | -3.47 | 4.38 |
| 3 | EXP-05967 | E_amide_carbamate | -3.35 | -3.52 | 4.38 |
| 4 | EXP-05784 | E_amide_carbamate | -3.55 | -3.61 | 4.34 |
| 5 | EXP-05969 | E_amide_carbamate | -3.50 | -3.61 | 4.38 |
| 6 | EXP-06339 | E_amide_carbamate | -3.18 | -3.49 | 4.68 |
| 7 | EXP-05781 | E_amide_carbamate | -3.55 | -3.68 | 4.34 |
| 8 | EXP-05971 | E_amide_carbamate | -3.55 | -3.76 | 4.30 |
| 9 | EXP-06966 | E_amide_carbamate | -3.27 | -3.27 | 4.73 |
| 10 | EXP-06963 | E_amide_carbamate | -3.26 | -3.35 | 4.73 |

### beam

| rank（排名） | ID | architecture（架构） | camv logS（对数溶解度） | chemprop | cLogP（计算亲脂性） |
|---:|---|---|---:|---:|---:|
| 1 | BEAM-003133 | E_amide_carbamate | -2.40 | -2.44 | 3.20 |
| 2 | BEAM-003135 | E_amide_carbamate | -2.42 | -2.55 | 3.20 |
| 3 | BEAM-000134 | A_amide_carbonate | -2.44 | -2.62 | 3.63 |
| 4 | BEAM-000934 | F_ester_carbamate | -2.43 | -2.66 | 3.63 |
| 5 | BEAM-003753 | E_amide_carbamate | -2.63 | -2.88 | 3.62 |
| 6 | BEAM-004287 | E_amide_carbamate | -2.63 | -3.04 | 3.43 |
| 7 | BEAM-003749 | E_amide_carbamate | -2.62 | -2.99 | 3.62 |
| 8 | BEAM-003757 | E_amide_carbamate | -2.59 | -3.07 | 3.28 |
| 9 | BEAM-004275 | E_amide_carbamate | -2.64 | -3.06 | 3.43 |
| 10 | BEAM-003755 | E_amide_carbamate | -2.68 | -2.99 | 3.62 |

### mini

| rank（排名） | ID | architecture（架构） | camv logS（对数溶解度） | chemprop | cLogP（计算亲脂性） |
|---:|---|---|---:|---:|---:|
| 1 | MINI-0035 | A_amide_carbonate | -2.80 | -3.36 | 4.05 |
| 2 | MINI-0032 | A_amide_carbonate | -3.28 | -3.74 | 3.98 |
| 3 | MINI-0034 | A_amide_carbonate | -3.24 | -3.72 | 4.08 |
| 4 | MINI-0031 | A_amide_carbonate | -2.66 | -3.19 | 4.81 |
| 5 | MINI-0022 | A_amide_carbonate | -2.97 | -3.40 | 4.79 |
| 6 | MINI-0017 | A_amide_carbonate | -2.98 | -3.42 | 4.73 |
| 7 | MINI-0011 | A_amide_carbonate | -3.56 | -3.74 | 4.24 |
| 8 | MINI-0010 | A_amide_carbonate | -3.40 | -3.72 | 4.72 |
| 9 | MINI-0013 | A_amide_carbonate | -3.24 | -3.59 | 4.82 |
| 10 | MINI-0030 | A_amide_carbonate | -3.65 | -4.11 | 4.06 |

## Interpretation（解读）

- The consensus keeps the perfect LP-water ranking (1.000) while improving the combined
  prodrug（联合前药）ranking over Chemprop and CAMV alone; cLogP remains a strong component.
- The benchmark（基准测试）is small; CIs（置信区间）are wide. The rule was fixed before evaluation.
- Candidate rankings are a solubility-only consensus（仅溶解度共识）；release/stability（释放/稳定性）priors still apply.
