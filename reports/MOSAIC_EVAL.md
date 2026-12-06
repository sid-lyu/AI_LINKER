# MOSAIC-Net evaluation（多目标评估）

Checkpoint: `models/mosaic_seed0.pt`
- drop_chem（化学先验置零消融）: **False**
- virtual hold-out（虚拟留出集）: 2,000 个结构，与 10000 个训练虚拟结构不相交

## AqSolDB test（溶解度）

| model | RMSE | MAE | R2 | Spearman |
|---|---:|---:|---:|---:|
| MOSAIC-Net | 1.004 | 0.706 | 0.812 | 0.910 |
| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |

## Benchmark v2（外部基准测试，溶解度头）

| task | model | AUC (95% CI) | pairs |
|---|---|---:|---:|
| combined_primary | mosaic | 0.878 [0.63, 1.00] | 49 |
| combined_primary | clogp | 0.816 [0.55, 1.00] | 49 |
| combined_primary | chemprop | 0.653 [0.29, 0.96] | 49 |
| combined_sens_both | mosaic | 0.891 [0.69, 1.00] | 64 |
| combined_sens_both | clogp | 0.859 [0.64, 1.00] | 64 |
| combined_sens_both | chemprop | 0.734 [0.45, 0.98] | 64 |
| lp_all_binary | mosaic | 0.810 [0.52, 1.00] | 42 |
| lp_all_binary | clogp | 0.810 [0.50, 1.00] | 42 |
| lp_all_binary | chemprop | 0.643 [0.29, 0.93] | 42 |
| lp_water | mosaic | 0.958 [0.75, 1.00] | 24 |
| lp_water | chemprop | 0.958 [0.75, 1.00] | 24 |
| lp_water | clogp | 0.750 [0.38, 1.00] | 24 |

## Virtual hold-out（规则弱标签）

| objective | metric | value |
|---|---|---:|
| release（释放等级） | accuracy | 1.000 |
| release（释放等级） | macro F1 | 1.000 |
| stability（稳定性） | accuracy | 1.000 |
| synthesis（合成可及性） | RMSE | 0.380 |
| synthesis（合成可及性） | MAE | 0.305 |

> release/stability 是**规则弱标签**（ester 快、carbonate 中、carbamate 慢；MSA-2 酯有内酯化风险），
> 不是实验动力学；这一节评估的是模型是否学到化学规则。

## Pareto 候选（preference weights: 0.4 solubility, 0.2 release, 0.2 stability, 0.2 synthesis）

> 排序中的 synthesis 轴使用 RDKit 精确计算的 SAscore（`sa_true`），不是模型预测值；
> `mosaic_sa` 只作为模型代理精度评估。

### pilot（n=207, Pareto=59）

模型预测与规则的一致性：release **0.976**、stability **0.995**；SA 代理 MAE **0.218**。

| rank | ID | architecture | logS | release_score | stability | SAscore(true) | Pareto |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | PILOT-0001 | A_amide_carbonate | -3.35 | 0.50 | 1.00 | 4.15 | True |
| 2 | PILOT-0164 | E_amide_carbamate | -3.64 | 0.50 | 1.00 | 4.08 | True |
| 3 | PILOT-0008 | A_amide_carbonate | -3.65 | 0.50 | 1.00 | 4.20 | True |
| 4 | PILOT-0021 | A_amide_carbonate | -4.21 | 0.50 | 1.00 | 3.99 | True |
| 5 | PILOT-0022 | A_amide_carbonate | -4.06 | 0.50 | 1.00 | 4.09 | True |
| 6 | PILOT-0018 | A_amide_carbonate | -4.32 | 0.50 | 1.00 | 4.01 | True |
| 7 | PILOT-0023 | A_amide_carbonate | -3.94 | 0.50 | 1.00 | 4.19 | True |
| 8 | PILOT-0068 | C_amide_ester | -4.63 | 0.99 | 1.00 | 4.31 | True |
| 9 | PILOT-0017 | A_amide_carbonate | -4.46 | 0.50 | 1.00 | 4.03 | True |
| 10 | PILOT-0026 | A_amide_carbonate | -3.30 | 0.50 | 1.00 | 4.51 | True |

**Preference: solubility-first（溶解度优先）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | PILOT-0001 | A_amide_carbonate | -3.35 | 0.50 | 1.00 | 4.15 |
| 2 | PILOT-0026 | A_amide_carbonate | -3.30 | 0.50 | 1.00 | 4.51 |
| 3 | PILOT-0164 | E_amide_carbamate | -3.64 | 0.50 | 1.00 | 4.08 |
| 4 | PILOT-0008 | A_amide_carbonate | -3.65 | 0.50 | 1.00 | 4.20 |
| 5 | PILOT-0107 | E_amide_carbamate | -3.52 | 0.00 | 1.00 | 4.30 |

**Preference: balanced（平衡）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | PILOT-0001 | A_amide_carbonate | -3.35 | 0.50 | 1.00 | 4.15 |
| 2 | PILOT-0164 | E_amide_carbamate | -3.64 | 0.50 | 1.00 | 4.08 |
| 3 | PILOT-0008 | A_amide_carbonate | -3.65 | 0.50 | 1.00 | 4.20 |
| 4 | PILOT-0021 | A_amide_carbonate | -4.21 | 0.50 | 1.00 | 3.99 |
| 5 | PILOT-0022 | A_amide_carbonate | -4.06 | 0.50 | 1.00 | 4.09 |

**Preference: stability-first（稳定性优先）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | PILOT-0068 | C_amide_ester | -4.63 | 0.99 | 1.00 | 4.31 |
| 2 | PILOT-0070 | C_amide_ester | -4.78 | 0.99 | 1.00 | 4.33 |
| 3 | PILOT-0072 | C_amide_ester | -5.05 | 1.00 | 1.00 | 4.25 |
| 4 | PILOT-0001 | A_amide_carbonate | -3.35 | 0.50 | 1.00 | 4.15 |
| 5 | PILOT-0164 | E_amide_carbamate | -3.64 | 0.50 | 1.00 | 4.08 |

### expanded（n=8214, Pareto=157）

模型预测与规则的一致性：release **0.981**、stability **0.969**；SA 代理 MAE **0.237**。

| rank | ID | architecture | logS | release_score | stability | SAscore(true) | Pareto |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | EXP-02627 | C_amide_ester | -3.25 | 1.00 | 1.00 | 4.25 | True |
| 2 | EXP-02626 | C_amide_ester | -3.54 | 1.00 | 1.00 | 4.20 | True |
| 3 | EXP-00266 | A_amide_carbonate | -2.73 | 0.50 | 1.00 | 4.16 | True |
| 4 | EXP-00225 | A_amide_carbonate | -2.45 | 0.50 | 1.00 | 4.32 | True |
| 5 | EXP-00265 | A_amide_carbonate | -2.34 | 0.50 | 1.00 | 4.39 | True |
| 6 | EXP-00259 | A_amide_carbonate | -2.60 | 0.50 | 1.00 | 4.29 | True |
| 7 | EXP-00264 | A_amide_carbonate | -2.89 | 0.50 | 1.00 | 4.18 | True |
| 8 | EXP-00267 | A_amide_carbonate | -2.74 | 0.50 | 1.00 | 4.27 | True |
| 9 | EXP-02629 | C_amide_ester | -4.43 | 1.00 | 1.00 | 4.10 | True |
| 10 | EXP-00270 | A_amide_carbonate | -2.76 | 0.50 | 1.00 | 4.27 | False |

**Preference: solubility-first（溶解度优先）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | EXP-00265 | A_amide_carbonate | -2.34 | 0.50 | 1.00 | 4.39 |
| 2 | EXP-00225 | A_amide_carbonate | -2.45 | 0.50 | 1.00 | 4.32 |
| 3 | EXP-00530 | A_amide_carbonate | -2.47 | 0.50 | 1.00 | 4.49 |
| 4 | EXP-00259 | A_amide_carbonate | -2.60 | 0.50 | 1.00 | 4.29 |
| 5 | EXP-00524 | A_amide_carbonate | -2.59 | 0.50 | 1.00 | 4.39 |

**Preference: balanced（平衡）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | EXP-02627 | C_amide_ester | -3.25 | 1.00 | 1.00 | 4.25 |
| 2 | EXP-02626 | C_amide_ester | -3.54 | 1.00 | 1.00 | 4.20 |
| 3 | EXP-00266 | A_amide_carbonate | -2.73 | 0.50 | 1.00 | 4.16 |
| 4 | EXP-00225 | A_amide_carbonate | -2.45 | 0.50 | 1.00 | 4.32 |
| 5 | EXP-00265 | A_amide_carbonate | -2.34 | 0.50 | 1.00 | 4.39 |

**Preference: stability-first（稳定性优先）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | EXP-02627 | C_amide_ester | -3.25 | 1.00 | 1.00 | 4.25 |
| 2 | EXP-02626 | C_amide_ester | -3.54 | 1.00 | 1.00 | 4.20 |
| 3 | EXP-02629 | C_amide_ester | -4.43 | 1.00 | 1.00 | 4.10 |
| 4 | EXP-02634 | C_amide_ester | -4.01 | 1.00 | 1.00 | 4.33 |
| 5 | EXP-02891 | C_amide_ester | -4.09 | 1.00 | 1.00 | 4.31 |

### beam（n=2000, Pareto=86）

模型预测与规则的一致性：release **1.000**、stability **1.000**；SA 代理 MAE **0.352**。

| rank | ID | architecture | logS | release_score | stability | SAscore(true) | Pareto |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | BEAM-002125 | A_amide_carbonate | -2.44 | 0.50 | 1.00 | 5.26 | True |
| 2 | BEAM-002122 | A_amide_carbonate | -2.46 | 0.50 | 1.00 | 5.26 | True |
| 3 | BEAM-002126 | A_amide_carbonate | -2.53 | 0.50 | 1.00 | 5.28 | True |
| 4 | BEAM-001573 | A_amide_carbonate | -3.49 | 0.50 | 1.00 | 4.85 | True |
| 5 | BEAM-002116 | A_amide_carbonate | -2.69 | 0.50 | 1.00 | 5.26 | False |
| 6 | BEAM-002119 | A_amide_carbonate | -2.69 | 0.50 | 1.00 | 5.27 | False |
| 7 | BEAM-002120 | A_amide_carbonate | -2.78 | 0.50 | 1.00 | 5.28 | False |
| 8 | BEAM-002013 | A_amide_carbonate | -2.87 | 0.50 | 1.00 | 5.26 | False |
| 9 | BEAM-001512 | A_amide_carbonate | -2.71 | 0.50 | 1.00 | 5.34 | False |
| 10 | BEAM-001509 | A_amide_carbonate | -2.74 | 0.50 | 1.00 | 5.33 | False |

**Preference: solubility-first（溶解度优先）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | BEAM-002125 | A_amide_carbonate | -2.44 | 0.50 | 1.00 | 5.26 |
| 2 | BEAM-002122 | A_amide_carbonate | -2.46 | 0.50 | 1.00 | 5.26 |
| 3 | BEAM-002126 | A_amide_carbonate | -2.53 | 0.50 | 1.00 | 5.28 |
| 4 | BEAM-002116 | A_amide_carbonate | -2.69 | 0.50 | 1.00 | 5.26 |
| 5 | BEAM-002119 | A_amide_carbonate | -2.69 | 0.50 | 1.00 | 5.27 |

**Preference: balanced（平衡）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | BEAM-002125 | A_amide_carbonate | -2.44 | 0.50 | 1.00 | 5.26 |
| 2 | BEAM-002122 | A_amide_carbonate | -2.46 | 0.50 | 1.00 | 5.26 |
| 3 | BEAM-002126 | A_amide_carbonate | -2.53 | 0.50 | 1.00 | 5.28 |
| 4 | BEAM-001573 | A_amide_carbonate | -3.49 | 0.50 | 1.00 | 4.85 |
| 5 | BEAM-002116 | A_amide_carbonate | -2.69 | 0.50 | 1.00 | 5.26 |

**Preference: stability-first（稳定性优先）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | BEAM-002125 | A_amide_carbonate | -2.44 | 0.50 | 1.00 | 5.26 |
| 2 | BEAM-002122 | A_amide_carbonate | -2.46 | 0.50 | 1.00 | 5.26 |
| 3 | BEAM-002126 | A_amide_carbonate | -2.53 | 0.50 | 1.00 | 5.28 |
| 4 | BEAM-001573 | A_amide_carbonate | -3.49 | 0.50 | 1.00 | 4.85 |
| 5 | BEAM-002116 | A_amide_carbonate | -2.69 | 0.50 | 1.00 | 5.26 |

### mini（n=35, Pareto=10）

模型预测与规则的一致性：release **1.000**、stability **1.000**；SA 代理 MAE **0.345**。

| rank | ID | architecture | logS | release_score | stability | SAscore(true) | Pareto |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | MINI-0011 | A_amide_carbonate | -2.22 | 0.50 | 1.00 | 4.38 | True |
| 2 | MINI-0009 | A_amide_carbonate | -2.54 | 0.50 | 1.00 | 4.38 | True |
| 3 | MINI-0017 | A_amide_carbonate | -2.20 | 0.50 | 1.00 | 4.47 | True |
| 4 | MINI-0021 | A_amide_carbonate | -2.53 | 0.50 | 1.00 | 4.52 | True |
| 5 | MINI-0025 | A_amide_carbonate | -2.65 | 0.50 | 1.00 | 4.54 | False |
| 6 | MINI-0030 | A_amide_carbonate | -2.60 | 0.50 | 1.00 | 4.62 | False |
| 7 | MINI-0024 | A_amide_carbonate | -2.67 | 0.50 | 1.00 | 4.55 | False |
| 8 | MINI-0022 | A_amide_carbonate | -2.29 | 0.50 | 1.00 | 4.83 | False |
| 9 | MINI-0033 | A_amide_carbonate | -2.71 | 0.50 | 1.00 | 4.65 | False |
| 10 | MINI-0028 | A_amide_carbonate | -2.77 | 0.50 | 1.00 | 4.58 | False |

**Preference: solubility-first（溶解度优先）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | MINI-0011 | A_amide_carbonate | -2.22 | 0.50 | 1.00 | 4.38 |
| 2 | MINI-0017 | A_amide_carbonate | -2.20 | 0.50 | 1.00 | 4.47 |
| 3 | MINI-0022 | A_amide_carbonate | -2.29 | 0.50 | 1.00 | 4.83 |
| 4 | MINI-0009 | A_amide_carbonate | -2.54 | 0.50 | 1.00 | 4.38 |
| 5 | MINI-0031 | A_amide_carbonate | -2.36 | 0.50 | 1.00 | 4.94 |

**Preference: balanced（平衡）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | MINI-0011 | A_amide_carbonate | -2.22 | 0.50 | 1.00 | 4.38 |
| 2 | MINI-0009 | A_amide_carbonate | -2.54 | 0.50 | 1.00 | 4.38 |
| 3 | MINI-0017 | A_amide_carbonate | -2.20 | 0.50 | 1.00 | 4.47 |
| 4 | MINI-0021 | A_amide_carbonate | -2.53 | 0.50 | 1.00 | 4.52 |
| 5 | MINI-0025 | A_amide_carbonate | -2.65 | 0.50 | 1.00 | 4.54 |

**Preference: stability-first（稳定性优先）**

| rank | ID | architecture | logS | release_score | stability | SAscore(true) |
|---:|---|---|---:|---:|---:|---:|
| 1 | MINI-0011 | A_amide_carbonate | -2.22 | 0.50 | 1.00 | 4.38 |
| 2 | MINI-0009 | A_amide_carbonate | -2.54 | 0.50 | 1.00 | 4.38 |
| 3 | MINI-0021 | A_amide_carbonate | -2.53 | 0.50 | 1.00 | 4.52 |
| 4 | MINI-0030 | A_amide_carbonate | -2.60 | 0.50 | 1.00 | 4.62 |
| 5 | MINI-0025 | A_amide_carbonate | -2.65 | 0.50 | 1.00 | 4.54 |

## Interpretation

- MOSAIC-Net outputs a 4-objective profile, not a single logS.
- The Pareto front shows the solubility vs release/stability trade-off:
  E (amide_carbamate) can be solubility-high but release-slow; A (amide_carbonate) is balanced.
- release/stability heads distill rule-based chemistry priors; they are not experimental kinetics.
- The solubility head is trained only on AqSolDB real labels; external benchmark is evaluation-only.
- Candidate ranking uses computed SAscore on the synthesis axis because the SA head's error
  is larger than the between-candidate spread; the SA head is reported as a surrogate only.
