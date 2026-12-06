# MOSAIC-Net vs consensus（多目标排序 vs 共识排序）

比较两条排序在候选库上的一致性；MOSAIC 的 `mosaic_rank` 来自 balanced（平衡）
偏好权重 `[0.4, 0.2, 0.2, 0.2]`。

| set | n | Spearman(consensus vs mosaic) | top-20 overlap | MOSAIC Pareto n |
|---|---:|---:|---:|---:|
| pilot | 207 | 0.247 | 2/20 | 59 |
| expanded | 8214 | 0.467 | 0/20 | 157 |
| beam | 2000 | 0.333 | 0/20 | 86 |
| mini | 35 | 0.361 | 14/20 | 10 |

## 重点候选在 MOSAIC 中的位置

| ID | set | MOSAIC rank | consensus rank | Pareto | logS | release | stability | SAscore |
|---|---|---:|---:|---|---:|---:|---:|---:|
| PILOT-0026 | pilot | 10 | 6 | True | -3.30 | 0.50 | 1.00 | 4.51 |
| EXP-00615 | expanded | 58 | 124 | False | -2.65 | 0.50 | 1.00 | 4.56 |
| EXP-00608 | expanded | 202 | 77 | False | -3.43 | 0.50 | 1.00 | 4.46 |
| PILOT-0172 | pilot | 88 | 1 | True | -4.00 | 0.00 | 1.00 | 4.53 |

> 说明：consensus 只排 solubility（溶解度）；MOSAIC 的 balanced 排序同时考虑
> release/stability/synthesis，因此两者不完全一致是预期的。重点看短名单是否仍在
> MOSAIC 的高分区，以及是否出现“溶解度更高但 release 更慢”的取舍。
