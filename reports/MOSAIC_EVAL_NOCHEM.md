# MOSAIC-Net evaluation（多目标评估）

Checkpoint: `models/mosaic_nochem_seed0.pt`
- drop_chem（化学先验置零消融）: **True**
- virtual hold-out（虚拟留出集）: 2,000 个结构，与 10000 个训练虚拟结构不相交

## AqSolDB test（溶解度）

| model | RMSE | MAE | R2 | Spearman |
|---|---:|---:|---:|---:|
| MOSAIC-Net | 1.175 | 0.804 | 0.742 | 0.874 |
| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |

## Benchmark v2（外部基准测试，溶解度头）

| task | model | AUC (95% CI) | pairs |
|---|---|---:|---:|
| combined_primary | mosaic | 0.857 [0.63, 1.00] | 49 |
| combined_primary | clogp | 0.816 [0.55, 1.00] | 49 |
| combined_primary | chemprop | 0.653 [0.29, 0.96] | 49 |
| combined_sens_both | mosaic | 0.891 [0.69, 1.00] | 64 |
| combined_sens_both | clogp | 0.859 [0.64, 1.00] | 64 |
| combined_sens_both | chemprop | 0.734 [0.45, 0.98] | 64 |
| lp_all_binary | clogp | 0.810 [0.50, 1.00] | 42 |
| lp_all_binary | mosaic | 0.762 [0.43, 1.00] | 42 |
| lp_all_binary | chemprop | 0.643 [0.29, 0.93] | 42 |
| lp_water | mosaic | 1.000 [1.00, 1.00] | 24 |
| lp_water | chemprop | 0.958 [0.75, 1.00] | 24 |
| lp_water | clogp | 0.750 [0.38, 1.00] | 24 |

## Virtual hold-out（规则弱标签）

| objective | metric | value |
|---|---|---:|
| release（释放等级） | accuracy | 1.000 |
| release（释放等级） | macro F1 | 1.000 |
| stability（稳定性） | accuracy | 1.000 |
| synthesis（合成可及性） | RMSE | 1.190 |
| synthesis（合成可及性） | MAE | 1.077 |

> release/stability 是**规则弱标签**（ester 快、carbonate 中、carbamate 慢；MSA-2 酯有内酯化风险），
> 不是实验动力学；这一节评估的是模型是否学到化学规则。

## Pareto 候选（preference weights: 0.4 solubility, 0.2 release, 0.2 stability, 0.2 synthesis）

> 排序中的 synthesis 轴使用 RDKit 精确计算的 SAscore（`sa_true`），不是模型预测值；
> `mosaic_sa` 只作为模型代理精度评估。

## Interpretation

- MOSAIC-Net outputs a 4-objective profile, not a single logS.
- The Pareto front shows the solubility vs release/stability trade-off:
  E (amide_carbamate) can be solubility-high but release-slow; A (amide_carbonate) is balanced.
- release/stability heads distill rule-based chemistry priors; they are not experimental kinetics.
- The solubility head is trained only on AqSolDB real labels; external benchmark is evaluation-only.
- Candidate ranking uses computed SAscore on the synthesis axis because the SA head's error
  is larger than the between-candidate spread; the SA head is reported as a surrogate only.
