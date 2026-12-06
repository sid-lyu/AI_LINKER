# MolFormer-XL evaluation（评估）

> 术语：RMSE（均方根误差）、MAE（平均绝对误差）、R²（决定系数）、Spearman（秩相关）、
> AUC（排序正确率）、CI（置信区间）。完整对照见 [GLOSSARY.md](GLOSSARY.md)。

Checkpoint（检查点）: `models/molformer_solubility.pt`

## AqSolDB test（测试集）

| model（模型） | RMSE（均方根误差） | MAE（平均绝对误差） | R²（决定系数） | Spearman（秩相关） |
|---|---:|---:|---:|---:|
| MolFormer-XL | 1.13 | 0.798 | 0.763 | 0.883 |
| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |

## Benchmark v2（外部基准测试 v2）

| task（任务） | model（模型） | AUC（排序正确率；95% CI） | pairs（对数） |
|---|---|---:|---:|
| combined_primary | clogp | 0.816 [0.55, 1.00] | 49 |
| combined_primary | molformer | 0.653 [0.33, 0.94] | 49 |
| combined_primary | chemprop | 0.653 [0.29, 0.96] | 49 |
| combined_sens_both | clogp | 0.859 [0.64, 1.00] | 64 |
| combined_sens_both | chemprop | 0.734 [0.45, 0.98] | 64 |
| combined_sens_both | molformer | 0.656 [0.34, 0.91] | 64 |
| lp_all_binary | clogp | 0.810 [0.50, 1.00] | 42 |
| lp_all_binary | chemprop | 0.643 [0.29, 0.93] | 42 |
| lp_all_binary | molformer | 0.619 [0.29, 0.90] | 42 |
| lp_water | chemprop | 0.958 [0.75, 1.00] | 24 |
| lp_water | clogp | 0.750 [0.38, 1.00] | 24 |
| lp_water | molformer | 0.542 [0.17, 0.96] | 24 |
