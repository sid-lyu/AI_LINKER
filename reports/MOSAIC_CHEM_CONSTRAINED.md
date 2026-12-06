# MOSAIC-Net chemistry-constrained ranking（化学约束排序）

主排序的 stability（稳定性）头只学过 MSA-2 内酯化风险，**没有惩罚 SN38 10-OH 芳基酯水解**。
本敏感性分析把 `sn38_linkage == ester` 的候选稳定性置 0，再按同样的 balanced（平衡）
权重 `[0.4, 0.2, 0.2, 0.2]` 重新排序；模型不重新训练。

| set | n | 排名相关(Spearman) | 主排序 C/D 前 10 | 约束后 C/D 前 10 |
|---|---:|---:|---:|---:|
| pilot | 207 | 0.872 | 1 | 0 |
| expanded | 8214 | 0.870 | 3 | 0 |
| beam | 2000 | 1.000 | 0 | 0 |
| mini | 35 | 0.999 | 0 | 0 |

## pilot: balanced（平衡）化学约束后 top 10

| rank | ID | architecture | logS | release(model) | release(rule) | stability(chem) | SAscore |
|---:|---|---|---:|---:|---:|---:|---:|
| 1 | PILOT-0001 | A_amide_carbonate | -3.35 | 0.50 | 0.50 | 1.00 | 4.15 |
| 2 | PILOT-0164 | E_amide_carbamate | -3.64 | 0.50 | 0.00 | 1.00 | 4.08 |
| 3 | PILOT-0008 | A_amide_carbonate | -3.65 | 0.50 | 0.50 | 1.00 | 4.20 |
| 4 | PILOT-0021 | A_amide_carbonate | -4.21 | 0.50 | 0.50 | 1.00 | 3.99 |
| 5 | PILOT-0022 | A_amide_carbonate | -4.06 | 0.50 | 0.50 | 1.00 | 4.09 |
| 6 | PILOT-0018 | A_amide_carbonate | -4.32 | 0.50 | 0.50 | 1.00 | 4.01 |
| 7 | PILOT-0023 | A_amide_carbonate | -3.94 | 0.50 | 0.50 | 1.00 | 4.19 |
| 8 | PILOT-0017 | A_amide_carbonate | -4.46 | 0.50 | 0.50 | 1.00 | 4.03 |
| 9 | PILOT-0026 | A_amide_carbonate | -3.30 | 0.50 | 0.50 | 1.00 | 4.51 |
| 10 | PILOT-0024 | A_amide_carbonate | -3.87 | 0.50 | 0.50 | 1.00 | 4.30 |

## expanded: balanced（平衡）化学约束后 top 10

| rank | ID | architecture | logS | release(model) | release(rule) | stability(chem) | SAscore |
|---:|---|---|---:|---:|---:|---:|---:|
| 1 | EXP-00266 | A_amide_carbonate | -2.73 | 0.50 | 0.50 | 1.00 | 4.16 |
| 2 | EXP-00225 | A_amide_carbonate | -2.45 | 0.50 | 0.50 | 1.00 | 4.32 |
| 3 | EXP-00265 | A_amide_carbonate | -2.34 | 0.50 | 0.50 | 1.00 | 4.39 |
| 4 | EXP-00259 | A_amide_carbonate | -2.60 | 0.50 | 0.50 | 1.00 | 4.29 |
| 5 | EXP-00264 | A_amide_carbonate | -2.89 | 0.50 | 0.50 | 1.00 | 4.18 |
| 6 | EXP-00267 | A_amide_carbonate | -2.74 | 0.50 | 0.50 | 1.00 | 4.27 |
| 7 | EXP-00270 | A_amide_carbonate | -2.76 | 0.50 | 0.50 | 1.00 | 4.27 |
| 8 | EXP-00171 | A_amide_carbonate | -2.62 | 0.50 | 0.50 | 1.00 | 4.35 |
| 9 | EXP-00524 | A_amide_carbonate | -2.59 | 0.50 | 0.50 | 1.00 | 4.39 |
| 10 | EXP-00258 | A_amide_carbonate | -2.83 | 0.50 | 0.50 | 1.00 | 4.27 |

## 重点候选的位置变化

| ID | set | 主排序 rank | 化学约束 rank | 变化 |
|---|---|---:|---:|---:|
| PILOT-0026 | pilot | 10 | 9 | +1 |
| EXP-00615 | expanded | 58 | 38 | +20 |
| EXP-00608 | expanded | 202 | 122 | +80 |
| PILOT-0172 | pilot | 88 | 67 | +21 |

## 解释

- 主排序把 C（amide_ester）排在前面，是因为现有 stability 标签只惩罚 MSA-2 内酯化，
  SN38 芳基酯被当成稳定；这属于 **objective specification gap（目标定义缺口）**，不是模型 bug。
- 加上文献支持的“SN38 酯不稳定”约束后，C/D 被压下去，A（amide_carbonate）回到前列；
  PILOT-0026 / EXP-00615 / EXP-00608 的排序位置用于和项目 shortlist 对照。
- 这是一项敏感性分析，不是新的实验证据；它说明多目标模型输出取决于目标定义。
- 注意 PILOT-0164（E_amide_carbamate）：模型 release 预测 0.50，但规则应为 0.00（carbamate 慢）；
  这是候选库 OOD 结构上的模型误差。排序时应同时看 release(rule) 列，不能只看总一致率。
