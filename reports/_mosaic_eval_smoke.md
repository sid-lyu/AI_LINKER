# MOSAIC-Net evaluation（多目标评估）

Checkpoint: `models/_smoke_mosaic.pt`

## AqSolDB test（溶解度）

| model | RMSE | MAE | R2 | Spearman |
|---|---:|---:|---:|---:|
| MOSAIC-Net | 1.421 | 1.067 | 0.623 | 0.801 |
| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |

## Benchmark v2（外部基准测试，溶解度头）

| task | model | AUC (95% CI) | pairs |
|---|---|---:|---:|
| combined_primary | clogp | 0.816 [0.55, 1.00] | 49 |
| combined_primary | chemprop | 0.653 [0.29, 0.96] | 49 |
| combined_primary | mosaic | 0.633 [0.29, 0.96] | 49 |
| combined_sens_both | clogp | 0.859 [0.64, 1.00] | 64 |
| combined_sens_both | chemprop | 0.734 [0.45, 0.98] | 64 |
| combined_sens_both | mosaic | 0.547 [0.23, 0.86] | 64 |
| lp_all_binary | clogp | 0.810 [0.50, 1.00] | 42 |
| lp_all_binary | mosaic | 0.643 [0.29, 1.00] | 42 |
| lp_all_binary | chemprop | 0.643 [0.29, 0.93] | 42 |
| lp_water | chemprop | 0.958 [0.75, 1.00] | 24 |
| lp_water | clogp | 0.750 [0.38, 1.00] | 24 |
| lp_water | mosaic | 0.417 [0.00, 0.83] | 24 |

## Virtual hold-out（规则弱标签）

| objective | metric | value |
|---|---|---:|
| release（释放等级） | accuracy | 0.445 |
| release（释放等级） | macro F1 | 0.255 |
| stability（稳定性） | accuracy | 0.602 |
| synthesis（合成可及性） | RMSE | 2.846 |
| synthesis（合成可及性） | MAE | 2.826 |

> release/stability 是**规则弱标签**（ester 快、carbonate 中、carbamate 慢；MSA-2 酯有内酯化风险），
> 不是实验动力学；这一节评估的是模型是否学到化学规则。

## Pareto 候选（preference weights: 0.4 solubility, 0.2 release, 0.2 stability, 0.2 synthesis）

### pilot（n=207, Pareto=141）

| rank | ID | architecture | logS | release_fast | stability | SAscore | Pareto |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | PILOT-0068 | C_amide_ester | -4.77 | 0.41 | 0.53 | 2.04 | True |
| 2 | PILOT-0076 | C_amide_ester | -5.25 | 0.43 | 0.55 | 2.10 | True |
| 3 | PILOT-0070 | C_amide_ester | -4.85 | 0.40 | 0.53 | 2.04 | True |
| 4 | PILOT-0077 | C_amide_ester | -5.22 | 0.43 | 0.55 | 2.11 | True |
| 5 | PILOT-0078 | C_amide_ester | -5.29 | 0.43 | 0.55 | 2.11 | True |
| 6 | PILOT-0162 | E_amide_carbamate | -5.19 | 0.40 | 0.54 | 2.03 | True |
| 7 | PILOT-0197 | F_ester_carbamate | -5.13 | 0.40 | 0.54 | 2.02 | True |
| 8 | PILOT-0072 | C_amide_ester | -4.88 | 0.43 | 0.54 | 2.12 | True |
| 9 | PILOT-0184 | F_ester_carbamate | -4.85 | 0.40 | 0.53 | 2.08 | False |
| 10 | PILOT-0069 | C_amide_ester | -4.70 | 0.40 | 0.53 | 2.09 | True |

### expanded（n=8214, Pareto=1974）

| rank | ID | architecture | logS | release_fast | stability | SAscore | Pareto |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | EXP-02954 | C_amide_ester | -5.32 | 0.42 | 0.56 | 2.14 | True |
| 2 | EXP-02881 | C_amide_ester | -5.34 | 0.43 | 0.55 | 2.12 | True |
| 3 | EXP-03103 | C_amide_ester | -5.34 | 0.42 | 0.56 | 2.14 | True |
| 4 | EXP-03110 | C_amide_ester | -5.26 | 0.43 | 0.55 | 2.14 | True |
| 5 | EXP-02941 | C_amide_ester | -5.40 | 0.42 | 0.56 | 2.14 | True |
| 6 | EXP-02868 | C_amide_ester | -5.42 | 0.43 | 0.56 | 2.12 | True |
| 7 | EXP-02924 | C_amide_ester | -5.42 | 0.43 | 0.56 | 2.12 | True |
| 8 | EXP-03097 | C_amide_ester | -5.37 | 0.43 | 0.55 | 2.13 | True |
| 9 | EXP-02974 | C_amide_ester | -5.37 | 0.42 | 0.56 | 2.17 | True |
| 10 | EXP-03104 | C_amide_ester | -5.42 | 0.42 | 0.56 | 2.14 | True |

### beam（n=2000, Pareto=528）

| rank | ID | architecture | logS | release_fast | stability | SAscore | Pareto |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | BEAM-002482 | B_ester_carbonate | -5.29 | 0.38 | 0.56 | 2.38 | True |
| 2 | BEAM-002483 | B_ester_carbonate | -5.28 | 0.38 | 0.56 | 2.38 | True |
| 3 | BEAM-002476 | B_ester_carbonate | -5.30 | 0.38 | 0.56 | 2.37 | True |
| 4 | BEAM-002477 | B_ester_carbonate | -5.30 | 0.38 | 0.56 | 2.37 | True |
| 5 | BEAM-002549 | B_ester_carbonate | -5.39 | 0.38 | 0.56 | 2.37 | True |
| 6 | BEAM-002548 | B_ester_carbonate | -5.40 | 0.38 | 0.56 | 2.37 | True |
| 7 | BEAM-002481 | B_ester_carbonate | -5.27 | 0.38 | 0.56 | 2.39 | True |
| 8 | BEAM-002475 | B_ester_carbonate | -5.26 | 0.38 | 0.56 | 2.39 | True |
| 9 | BEAM-002775 | B_ester_carbonate | -5.31 | 0.38 | 0.56 | 2.38 | False |
| 10 | BEAM-002774 | B_ester_carbonate | -5.31 | 0.38 | 0.56 | 2.38 | False |

### mini（n=35, Pareto=35）

| rank | ID | architecture | logS | release_fast | stability | SAscore | Pareto |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | MINI-0009 | A_amide_carbonate | -5.44 | 0.40 | 0.55 | 2.21 | True |
| 2 | MINI-0002 | A_amide_carbonate | -5.46 | 0.40 | 0.55 | 2.22 | True |
| 3 | MINI-0016 | A_amide_carbonate | -5.25 | 0.40 | 0.55 | 2.33 | True |
| 4 | MINI-0019 | A_amide_carbonate | -5.38 | 0.39 | 0.56 | 2.37 | True |
| 5 | MINI-0015 | A_amide_carbonate | -5.30 | 0.40 | 0.55 | 2.37 | True |
| 6 | MINI-0026 | A_amide_carbonate | -5.37 | 0.39 | 0.56 | 2.37 | True |
| 7 | MINI-0001 | A_amide_carbonate | -5.53 | 0.40 | 0.55 | 2.25 | True |
| 8 | MINI-0011 | A_amide_carbonate | -5.53 | 0.39 | 0.55 | 2.26 | True |
| 9 | MINI-0008 | A_amide_carbonate | -5.53 | 0.40 | 0.55 | 2.24 | True |
| 10 | MINI-0005 | A_amide_carbonate | -5.54 | 0.40 | 0.55 | 2.22 | True |

## Interpretation

- MOSAIC-Net outputs a 4-objective profile, not a single logS.
- The Pareto front shows the solubility vs release/stability trade-off:
  E (amide_carbamate) can be solubility-high but release-slow; A (amide_carbonate) is balanced.
- release/stability heads distill rule-based chemistry priors; they are not experimental kinetics.
- The solubility head is trained only on AqSolDB real labels; external benchmark is evaluation-only.
