# MOSAIC-Net（多目标结构组装–交互–化学模型）

**MOSAIC-Net** = Multi-Objective Structural Assembly with Interaction and Chemistry（多目标结构组装–交互–化学模型）。

这是一个**从零写的多目标预测模型（multi-objective prediction model）**，不是 Chemprop、Uni-Mol、MolFormer 或 CAMV 的复用或包装。它同时预测四个目标（objective）：

1. **solubility（溶解度）**：logS；
2. **release（释放倾向）**：fast / medium / slow 三分类；
3. **stability（稳定性/内酯化风险）**：stable / risky 二分类；
4. **synthesis（合成可及性）**：SAscore。

输出是**四维目标向量**，不是单一 logS；候选排序用 **Pareto（帕累托）** 和 **preference（偏好）** 权重，而不是一个固定加权分数。

> 术语对照见 [GLOSSARY.md](GLOSSARY.md)。

## 1. 为什么要多目标

单一溶解度排序会选出一批“很溶但释放太慢”的 E（amide_carbamate，酰胺-氨基甲酸酯）候选；反过来，只追求快释放会选到 MSA-2 酯（lactonization risk，内酯化风险）高的候选。真正可做的分子需要：

- 溶解度够；
- release 速度合适；
- stability 可接受；
- 合成不太难。

这是一个 **multi-objective optimization（多目标优化）** 问题，不是单目标回归。

## 2. 目标与标签来源

| 目标（objective） | 标签来源 | 是否实验真值 |
|---|---|---|
| **solubility（溶解度）** | AqSolDB 实验 logS（8,095 train） | 是 |
| **release（释放）** | 虚拟库 linker 化学规则：ester → fast，carbonate → medium，carbamate → slow | **否，rule-informed weak label（规则弱标签）** |
| **stability（稳定性）** | MSA-2 酯 → lactonization risk；酰胺 → stable | **否，结构规则** |
| **synthesis（合成）** | RDKit SAscore（全部分子计算） | 计算值，不是实验 |

**必须如实说明**：release/stability 头学习的是化学规则，不是实验动力学；它们的作用是给 Pareto 排序提供先验，不能当成“预测了真实释放速率”。

## 3. 架构

```
whole-molecule graph ─┐
module graphs (≤4)  ──┼─→ interaction transformer ─→ multi-task heads
chemistry prior     ──┘                              ├─ solubility (mean/logvar)
                                                      ├─ release (3 classes)
                                                      ├─ stability (binary)
                                                      └─ synthesis (SAscore)
```

- **Whole graph encoder（整分子图编码器）**：atom/bond GNN。
- **Module encoder（模块编码器）**：在可裂解键处把 conjugate 切成最多 4 个模块（payload A、payload B、linker、小片段），共享 GNN + module-type embedding（模块类型嵌入）。
- **Chemistry prior encoder（化学先验编码器）**：linker/linkage one-hot、PEG/酯/酰胺/碳酸酯计数、lactonization_risk、MW/cLogP/TPSA/rotatable bonds。
- **Interaction transformer（交互 Transformer）**：把 whole、4 个模块、chemistry 作为 6 个 token，做 self-attention（自注意力），捕捉 payload–linker–payload 交互。
- **Multi-task heads（多任务头）**：四个目标；solubility 输出 mean + log-variance（不确定性）。
- **Pareto ranking（帕累托排序）**：输出四维目标向量，按非支配关系找 Pareto front，再按用户偏好权重排序。

### 排序策略（ranking policy）

- 四个目标统一为“越大越好”：`[solubility, expected release speed, stability, −SAscore]`；
- **Pareto front（帕累托前沿）**：非支配解集合；
- **preference score（偏好分数）**：每个目标先做 **min–max normalization（最小–最大归一化）** 再加权求和；不使用 rank normalization（排名归一化），因为它会把 0.999998 与 1.000000 这种几乎相同的值放大成很大的排名差；
- **synthesis 轴使用 RDKit 精确计算的 SAscore**，不使用模型预测值：SA 头的 MAE 约 0.30，已经与候选库中 SAscore 的真实差距同量级，用预测值排序会引入噪声；SA 头只作为没有 RDKit 时的代理（surrogate）；
- release/stability 轴使用模型预测（这是模型要提供的泛化能力），同时报告候选上模型与规则标签的一致率。

## 4. 训练

- 数据：AqSolDB 8,095 + 虚拟库 10,000（release/stability/SA 弱标签）；虚拟训练池与评估留出集不相交。
- 标签 mask（掩码）：AqSolDB 只有 solubility 标签；虚拟库只有 release/stability/SA 标签；缺失处不计算 loss。
- 损失：solubility NLL + 0.5 × release CE + 0.5 × stability BCE + 0.1 × synthesis MSE。
- 早停：综合验证分数（solubility RMSE + 释放/稳定性错误率 + SA 误差）。
- 实际训练：best epoch 29，early stop epoch 39；验证集 solubility RMSE **1.004**。
- 配置：hidden 128、3 层 GNN、1 层 interaction transformer、batch 64，单 seed（seed 0）。
- 没有使用 Chemprop 软标签，没有使用 Uni-Mol/MolFormer 表示，没有复用 CAMV 的预测头。

## 5. 结果

### 5.1 Solubility（溶解度）

| 模型 | AqSolDB test RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|
| MOSAIC-Net | **1.004** | 0.706 | **0.812** | **0.910** |
| Chemprop ensemble（参考） | 1.006 | **0.698** | 0.811 | 0.903 |

MOSAIC-Net 在域内与最强专用溶解度模型打平（RMSE/R²/Spearman 略好，MAE 略差）。

### 5.2 Benchmark v2（外部基准测试）

| 任务 | MOSAIC AUC (95% CI) | Chemprop | cLogP |
|---|---:|---:|---:|
| LP water | 0.958 [0.75, 1.00] | 0.958 | 0.750 |
| LP all aqueous | 0.810 [0.52, 1.00] | 0.643 | 0.810 |
| Combined primary | **0.878 [0.63, 1.00]** | 0.653 | 0.816 |
| Combined + both | **0.891 [0.69, 1.00]** | 0.734 | 0.859 |

- 这是目前**单模型**在 combined（联合前药任务）上的最好点估计，超过 cLogP 和最终 consensus 的 0.816/0.859；
- 但 n=14–16、49–64 对，置信区间很宽，不能声称“显著超过”；
- benchmark 与 AqSolDB、虚拟库均无 exact SMILES/InChIKey 重叠，只用于评估。

### 5.3 Release / stability / synthesis（规则弱标签）

| 目标 | 指标 | 值 |
|---|---|---:|
| release | accuracy | 1.000 |
| release | macro F1 | 1.000 |
| stability | accuracy | 1.000 |
| synthesis | RMSE | 0.380 |
| synthesis | MAE | 0.305 |

- 留出集 2,000 个结构与 10,000 个训练虚拟结构不相交；
- release/stability 达到 1.000 是因为标签就是规则，模型**复现了注入的化学规则**，不是实验动力学；
- **结构消融（chemistry prior 置零，`models/mosaic_nochem_seed0.pt`）**：

| 指标 | 主模型 | 结构消融 |
|---|---:|---:|
| AqSolDB test RMSE | **1.004** | 1.175 |
| Benchmark LP water AUC | 0.958 | **1.000** |
| Benchmark LP all AUC | **0.810** | 0.762 |
| Benchmark combined primary AUC | **0.878** | 0.857 |
| Benchmark combined + both AUC | **0.891** | 0.891 |
| 虚拟留出 release accuracy | 1.000 | 1.000 |
| 虚拟留出 stability accuracy | 1.000 | 1.000 |
| SA 代理 RMSE | **0.380** | 1.190 |

解读：域内溶解度明显依赖理化/连接子先验（1.004 → 1.175）；但外部 conjugate 排序基本保留，说明图编码器本身已捕获 conjugate 化学；release/stability 规则仅凭结构也能完全学到，不是从 one-hot 抄来的。SA 头严重依赖 MW/重原子数等先验，去掉后误差升到 1.19——这也是排序不使用 SA 预测值的又一个理由。

### 5.4 Pareto 候选与偏好场景

主排序（balanced，权重 0.4/0.2/0.2/0.2）结果：

| set | n | Pareto 数 | release 规则一致率 | stability 规则一致率 | SA 代理 MAE |
|---|---:|---:|---:|---:|---:|
| pilot | 207 | 59 | 0.976 | 0.995 | 0.218 |
| expanded | 8,214 | 157 | 0.981 | 0.969 | 0.237 |
| beam | 2,000 | 86 | 1.000 | 1.000 | 0.352 |
| mini | 35 | 10 | 1.000 | 1.000 | 0.345 |

**Pilot top 5（balanced）**

| rank | ID | architecture | logS | release | stability | SAscore |
|---:|---|---|---:|---:|---:|---:|
| 1 | PILOT-0001 | A_amide_carbonate | -3.35 | 0.50 | 1.00 | 4.15 |
| 2 | PILOT-0164 | E_amide_carbamate | -3.64 | 0.50 | 1.00 | 4.08 |
| 3 | PILOT-0008 | A_amide_carbonate | -3.65 | 0.50 | 1.00 | 4.20 |
| 4 | PILOT-0021 | A_amide_carbonate | -4.21 | 0.50 | 1.00 | 3.99 |
| 5 | PILOT-0022 | A_amide_carbonate | -4.06 | 0.50 | 1.00 | 4.09 |

PILOT-0026 在 pilot 中排 **10/207**（solubility-first 场景排 **2**），Pareto=True。

> 注意：PILOT-0164（E_amide_carbamate）排第 2，但模型给它的 release 是 0.50，规则应为 0.00（carbamate 慢）——这是候选库 OOD 结构上的模型误差；逐分子看 release(rule) 比看总一致率更重要。

**Expanded top 5（balanced）**

| rank | ID | architecture | logS | release | stability | SAscore |
|---:|---|---|---:|---:|---:|---:|
| 1 | EXP-02627 | C_amide_ester | -3.25 | 1.00 | 1.00 | 4.25 |
| 2 | EXP-02626 | C_amide_ester | -3.54 | 1.00 | 1.00 | 4.20 |
| 3 | EXP-00266 | A_amide_carbonate | -2.73 | 0.50 | 1.00 | 4.16 |
| 4 | EXP-00225 | A_amide_carbonate | -2.45 | 0.50 | 1.00 | 4.32 |
| 5 | EXP-00265 | A_amide_carbonate | -2.34 | 0.50 | 1.00 | 4.39 |

**关键发现：objective specification gap（目标定义缺口）**

- 主排序把 **C（amide_ester）** 排在最前，因为现有 stability 标签只惩罚 MSA-2 内酯化，**没有惩罚 SN38 10-OH 芳基酯水解**；
- 做化学约束敏感性分析（`sn38_linkage == ester` 的稳定性置 0，不重新训练）后，C/D 全部退出 top 10，A 重新占满前列：
  - PILOT-0026 10 → **9**/207；
  - EXP-00615 58 → **38**/8,214（top 0.5%）；
  - EXP-00608 202 → **122**/8,214（top 1.5%）；
- 这说明多目标模型的输出取决于目标定义；它把“目标写错”这件事暴露出来，而不是掩盖。报告：`reports/MOSAIC_CHEM_CONSTRAINED.md`。

### 5.5 与 consensus（共识排序）的关系

| set | Spearman(consensus, MOSAIC) | top-20 重合 |
|---|---:|---:|
| pilot | 0.247 | 2/20 |
| expanded | 0.467 | 0/20 |
| beam | 0.333 | 0/20 |

两条排序本来就在回答不同问题：consensus 只排溶解度，MOSAIC 还惩罚慢释放。最典型的是 PILOT-0172（E）：consensus 第 1，MOSAIC 第 88，因为它的 release 预测为 0（慢）。这正是多目标排序的价值——把“最溶但释放慢”的 E 从第一名拉下来。

## 6. 局限

- release/stability 是**规则弱标签**，不是实验动力学；模型学到的是化学先验。留出集 1.000 不代表候选库（OOD 结构）同样可靠：pilot 的 release 规则一致率为 0.976，expanded 为 0.981，stability 为 0.969–0.995。
- **目标定义缺口（objective specification gap）**：默认 stability 标签不惩罚 SN38 芳基酯水解，balanced 排序会把 C（amide_ester）排前；加上化学约束后 A 才回到前列。这说明模型输出取决于目标定义，不能替代化学判断。
- **synthesis 是确定性 RDKit 计算**，不是可学习的性质；排序用精确值，SA 头只是代理（MAE 0.305）。
- solubility 只来自 AqSolDB 小分子，大 conjugate 仍是外推。
- 没有 wet lab（湿实验）；Pareto 排序是优先级，不是证明。
- **chemistry prior 使用枚举元数据**（architecture/linkage/lactonization_risk），对任意新结构不一定可得；结构消融（全部置零）给出“只用结构”的下界：release/stability 仍 1.000，域内溶解度退到 1.175，combined 0.857。
- 模块分解基于固定 SMARTS，可能漏掉新化学。
- 多目标任务的部分标签是异质的（真实/规则/计算），不能简单比较绝对误差。
- 单 seed、单次训练；没有做超参数搜索或多 seed 方差。

## 7. 文件

- `scripts/mosaic_core.py` — MOSAIC-Net 架构、模块分解、Pareto 工具。
- `scripts/51_train_mosaic.py` — 多任务训练（含 `--drop-chem` 结构消融）。
- `scripts/52_evaluate_mosaic.py` — 四目标评估 + Pareto 候选排序。
- `scripts/53_compare_mosaic_consensus.py` — 与 consensus 的一致性比较。
- `scripts/54_mosaic_chemistry_constrained.py` — SN38 酯约束敏感性分析。
- `models/mosaic_seed0.pt` — 训练后的 checkpoint（主模型）。
- `models/mosaic_nochem_seed0.pt` — 结构消融 checkpoint。
- `reports/MOSAIC_EVAL.md` — 主模型评估报告。
- `reports/MOSAIC_EVAL_NOCHEM.md` — 结构消融评估。
- `reports/MOSAIC_CHEM_CONSTRAINED.md` — 化学约束排序。
- `reports/MOSAIC_CONSENSUS_COMPARISON.md` — 与 consensus 的排序一致性。
- `results/predictions/mosaic_*.csv` — 各候选库的 Pareto 排序。
