# Uni-Mol probe（探针）: unimolv1

> 术语：probe（探针/轻量回归头）、conformer（三维构象）、RMSE（均方根误差）、
> MAE（平均绝对误差）、R²（决定系数）、Spearman（秩相关）、AUC（排序正确率）。
> 完整对照见 [GLOSSARY.md](GLOSSARY.md)。

- Failed conformers（失败的三维构象）: train 0/8095, valid 0/935, test 0/950
- Best epoch（最佳轮次）: 21

## AqSolDB test（测试集）

| model（模型） | RMSE（均方根误差） | MAE（平均绝对误差） | R²（决定系数） | Spearman（秩相关） |
|---|---:|---:|---:|---:|
| Uni-Mol (unimolv1) | 1.345 | 0.971 | 0.662 | 0.821 |
| Chemprop ensemble (reference) | 1.006 | 0.698 | 0.811 | 0.903 |

## Benchmark v2（外部基准测试 v2）

| task（任务） | model（模型） | AUC（排序正确率；95% CI） | pairs（对数） |
|---|---|---:|---:|
| combined_primary | clogp | 0.816 [0.55, 1.00] | 49 |
| combined_primary | chemprop | 0.653 [0.29, 0.96] | 49 |
| combined_primary | unimol | 0.449 [0.12, 0.78] | 49 |
| combined_sens_both | clogp | 0.859 [0.64, 1.00] | 64 |
| combined_sens_both | chemprop | 0.734 [0.45, 0.98] | 64 |
| combined_sens_both | unimol | 0.422 [0.12, 0.73] | 64 |
| lp_all_binary | clogp | 0.810 [0.50, 1.00] | 42 |
| lp_all_binary | chemprop | 0.643 [0.29, 0.93] | 42 |
| lp_all_binary | unimol | 0.452 [0.10, 0.79] | 42 |
| lp_water | chemprop | 0.958 [0.75, 1.00] | 24 |
| lp_water | clogp | 0.750 [0.38, 1.00] | 24 |
| lp_water | unimol | 0.417 [0.00, 0.83] | 24 |
