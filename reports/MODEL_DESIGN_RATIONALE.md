# 模型设计思路（Model Design Rationale）

**Date:** 2026-12-07  
> 术语统一为 **English（中文翻译）**。

---

## 0. 一句话

> 这个项目的模型不是“越大越好”，而是围绕 **label scarcity（标签稀缺）+ conjugate OOD（偶联物域外）+ multi-objective（多目标）** 设计的：先用强基线，再加化学归纳偏置，再做数据融合和多任务，最后用多模型一致性约束结论。

---

## 1. 设计原则

### 原则 1：先强基线，再复杂模型

- **Chemprop（D-MPNN）** 是溶解度任务的强基线；
- **XGBoost + RDKit descriptors** 是独立经典视角；
- **ESOL** 是物理启发式先验；
- 复杂模型（CAMV、MOSAIC）必须证明自己比基线多提供了什么，而不是为了复杂而复杂。

### 原则 2：排序优先，回归其次

- 偶联物是 **out-of-domain（域外）**，absolute logS 不可信；
- 模型输出用于 **ranking（排序）**，不是预测绝对溶解度；
- 用 **LCB（lower confidence bound，置信下界）** 惩罚高不确定性；
- 用 **ensemble std / disagreement** 做保守排序。

### 原则 3：化学归纳偏置（chemistry inductive bias）

- 偶联物不是普通小分子：它由 **payload–linker–payload** 组成；
- 在 **cleavable bond（可裂解键）** 处切分，显式建模 fragment；
- 把 linker/linkage/PEG/lactonization 作为 **chemistry prior（化学先验）**；
- 这些偏置比“换更大的 GNN”更有效。

### 原则 4：数据融合，而不是堆数据

- **AqSolDB** 真实标签；
- **882,073 虚拟 conjugate** 只做 **self-supervised（自监督）** 预训练；
- **30k 虚拟 conjugate** 的 Chemprop 软标签只做 **distillation（蒸馏）**；
- 虚拟结构从不被当作 ground-truth 标签；
- 合并更多真实数据（22,901）反而变差（RMSE 1.207），说明 **label relevance（标签相关性）** 比数量重要。

### 原则 5：多模型必须“真不同”

- Chemprop 和 CAMV+distill 相关 **0.969**，不能算两个独立投票；
- 加入 **KRR（Morgan + 核岭回归）** 作为真正独立的弱模型；
- 报告 **effective views（有效视角数）**，不把“四个模型”包装成“四票独立”。

### 原则 6：确定性目标不要交给模型

- **SAscore** 是 RDKit 确定性计算，不是可学习性质；
- 候选排序使用 **exact SAscore**，模型的 SA 头只作为代理；
- **preference score（偏好分数）** 用 **min–max normalization（最小–最大归一化）**，不用 rank normalization，避免把 0.999998 与 1.000000 放大成大的排名差。

---

## 2. 模型家族与设计动机

```text
                     ┌─ Chemprop（D-MPNN ensemble）— 主溶解度基线
                     ├─ XGBoost（30 descriptors）— 独立经典视角
                     ├─ ESOL — 物理启发式，5% 权重
真实标签 AqSolDB ────┤
                     ├─ CAMV-Net — conjugate-aware 多视图 GNN
                     └─ MOSAIC-Net — 四目标多任务模型

虚拟 conjugate ── SSL pretraining ── CAMV
虚拟 conjugate ── Chemprop soft labels ── distillation ── CAMV
```

### 2.1 Chemprop（D-MPNN ensemble）

**动机：** 先建立强、可复现的溶解度基线。

- 架构：**D-MPNN（directed message-passing neural network）**；
- 318K 参数，hidden 300，depth 3，dropout 0.1；
- 5 个随机种子做 **ensemble（集成）**；
- 输出 mean + ensemble std（未校准）。

**结果：** test RMSE **1.006**，Spearman 0.903。

**设计取舍：**

- 不追求更大模型；CheMeleon 9.3M fine-tune 反而 1.094；
- ensemble 的主要价值是 uncertainty，不是点预测提升。

---

### 2.2 XGBoost + RDKit descriptors

**动机：** 提供与 GNN 不同 **inductive bias（归纳偏置）** 的独立视角。

- 30 个 RDKit 2D descriptors；
- 对缺失值用 train median 填充，按 train 0.1–99.9% clip；
- test RMSE 1.090，Spearman 0.893。

**设计取舍：**

- 树模型对特征尺度不敏感，可解释；
- 与 Chemprop 的分歧用于 **disagreement penalty**。

---

### 2.3 ESOL

**动机：** 物理启发式先验，防止模型完全脱离物化直觉。

- Delaney 线性公式；
- test RMSE ~2.0，明显弱；
- 只给 **5%** 权重；15% 反而让 consensus 变差（1.003 vs 0.975）。

**设计取舍：**

- 弱模型只做“轻微正则”，不做主导；
- 权重由 AqSolDB validation 决定，不是拍脑袋。

---

### 2.4 CAMV-Net（Conjugate-Aware Multi-View Network）

**动机：** 普通 GNN 把偶联物当一个整体，忽略了“payload–linker–payload”结构；CAMV 显式建模可裂解片段。

#### 架构

1. **Whole-molecule graph view（整分子图视图）**：atom/bond GNN；
2. **Cleavable-bond fragment view（可裂解键片段视图）**：
   - 用自定义 SMARTS 找 amide/ester/carbonate/carbamate 键；
   - `FragmentOnBonds` 切成片段；
   - 每个片段过共享 GNN，再做 attention pooling；
3. **Descriptor view（描述符视图）**：38 维理化/PEG 描述符；
4. **Optional Chemprop fingerprint view（可选指纹视图）**：300-d Chemprop fingerprint（hybrid variant）。

#### 融合与输出

- 多视图 **attention fusion（注意力融合）**，学习每个视图的权重；
- 输出 logS mean + logvar（**Gaussian NLL**，高斯负对数似然）；
- 辅助二分类头（可溶/不溶）。

#### 训练策略

1. **Masked-atom SSL pretraining（掩码原子自监督预训练）**：
   - 30k 虚拟 conjugate；
   - 遮住原子/特征，让模型预测；
   - 目的：学习 conjugate 化学表示，不需要标签。
2. **Fine-tune（微调）**：AqSolDB 8,095 真实 logS。
3. **Distillation（蒸馏）**：
   - 用 Chemprop 给 30k 虚拟 conjugate 打软标签；
   - CAMV 同时学真实标签 + 软标签（weight 0.2）；
   - 目的：把 Chemprop 的 conjugate 排序知识迁移到 CAMV。

#### 结果

| 变体 | AqSolDB test RMSE | LP water AUC |
|---|---:|---:|
| whole + desc | 1.086 | 0.542 |
| full + SSL | 1.104 | 0.583 |
| full + SSL + distill | **1.055** | **0.958** |
| + Chemprop-FP hybrid | 1.101 | **1.000** |
| 4-model ensemble | **1.014** | 0.792 |

#### 设计教训

- **SSL 本身没有明显提升**（1.086 → 1.104），但 distillation 把 LP 排序从 0.583 拉到 0.958；
- **数据融合有效，但不是万能**；combined 前药仍难（0.612–0.714 vs cLogP 0.816）；
- hybrid FP 提升 LP，但 combined 下降，说明视图互补不是简单相加。

---

### 2.5 MOSAIC-Net（Multi-Objective Structural Assembly with Interaction and Chemistry）

**动机：** 单目标溶解度会选出“很溶但释放太慢/不稳定”的分子；需要 **multi-objective（多目标）** 决策。

#### 四个目标

1. **solubility（溶解度）**：logS mean + logvar；
2. **release（释放）**：fast / medium / slow 三分类；
3. **stability（稳定性）**：lactonization risk 二分类；
4. **synthesis（合成可及性）**：SAscore 回归。

#### 架构

```text
whole graph ─┐
module graphs (≤4) ─┼─→ interaction transformer ─→ four heads
chemistry prior ─┘
```

- **Whole graph encoder（整分子图编码器）**：atom/bond GNN；
- **Module encoder（模块编码器）**：在可裂解键处切成 ≤4 个模块，共享 GNN + module-type embedding；
- **Chemistry prior encoder（化学先验编码器）**：linkage/architecture one-hot、PEG/酯/酰胺/碳酸酯计数、MW/cLogP/TPSA/RotBonds；
- **Interaction transformer（交互 Transformer）**：whole + 4 modules + chemistry 作为 6 个 token，self-attention；
- **Multi-task heads（多任务头）**：四个目标。

#### 损失

```text
L = solubility NLL
  + 0.5 × release CE
  + 0.5 × stability BCE
  + 0.1 × synthesis MSE
```

- 缺失目标用 mask，不计算 loss；
- 早停综合验证分数。

#### 标签来源与诚实说明

- solubility：AqSolDB 真实标签；
- release/stability：**rule-informed weak labels（规则弱标签）**，不是实验动力学；
- synthesis：RDKit SAscore。

#### 结果

| 指标 | MOSAIC |
|---|---:|
| AqSolDB test RMSE | **1.004** |
| R² / Spearman | 0.812 / 0.910 |
| Benchmark LP water AUC | 0.958 |
| Benchmark combined AUC | **0.878 / 0.891** |
| Release/stability hold-out | 1.000 / 1.000（规则） |
| SA surrogate MAE | 0.305 |

#### 设计教训

1. **多目标模型可以打平单目标基线**，不牺牲溶解度；
2. **objective specification gap（目标定义缺口）**：默认 stability 不惩罚 SN38 芳基酯水解，balanced 排序把 C（amide_ester）排第一；加化学约束后 A 回到前列；
3. **synthesis 是确定性计算**，排序用 exact SAscore，不用模型预测；
4. **preference 用 min–max**，不用 rank，避免数值上几乎相同的值被放大。

---

### 2.6 KRR（Morgan + 核岭回归）

**动机：** 多模型收敛需要一个**真正独立**、不是从 Chemprop 蒸馏的模型。

- Morgan radius 2, 2048 bits；
- RBF kernel，alpha/gamma 在 validation 上选；
- test RMSE **1.545**，Spearman 0.747；
- 很弱，但独立；用于 **stress test**，不作为主排序。

**教训：** 独立模型不一定强；弱独立模型的“不确认”不等于“证伪”，但也不能当支持。

---

## 3. 模型如何协同

### 3.1 Consensus（共识排序）

早期：

```text
consensus = 0.70·z(Chemprop) + 0.25·z(XGBoost) + 0.05·z(ESOL)
```

最终：

```text
consensus = equal-weight rank average(
    Chemprop,
    CAMV + distill,
    −cLogP
)
```

- 不按 benchmark 调权重；
- LP water **1.000**、LP all 0.845、combined 0.816、combined+both 0.859。

### 3.2 LCB（保守排序）

```text
LCB = 0.70·z(Chemprop)
    + 0.25·z(XGBoost)
    + 0.05·z(ESOL)
    − 0.50·disagreement
    − 0.30·uncertainty
    + 0.10·z(AD)
```

- 预测高但不确定的分子，不排前面；
- AD（applicability domain）用 Morgan 相似度。

### 3.3 多模型收敛

- 预注册模型和阈值；
- 百分位排名 + rank average；
- 检查 Spearman 相关，避免“克隆模型投票”；
- 小样本用 top15% 而不是 top1%，并明确写为 small-sample correction。

---

## 4. 设计中最重要的一课

> **模型设计不是“换更大的网络”，而是“把正确的化学约束和正确的评价方式放进流程”。**

具体表现：

- CAMV 的 SSL 没有明显提升，distillation 才有效；
- foundation model（MolFormer/Uni-Mol）没有超过 Chemprop；
- MOSAIC 的多目标价值不在更高 RMSE，而在暴露 **objective specification gap**；
- 多模型收敛失败，往往不是模型太弱，而是 **OOD + 标签缺失 + 模型相关性**；
- 化学约束（20-OH、游离胺、可裂解酯）比模型分数更能决定成败。

---

## 5. 如果继续设计下一代模型

1. **Conjugate-specific foundation model（偶联物专用基础模型）**：
   - 在 882,073 虚拟 conjugate 上做 masked fragment/linkage pretraining；
   - 用 linker–payload benchmark 做外部对齐。
2. **Multi-task with measured release/stability labels（有实验释放/稳定性标签的多任务）**：
   - 当前 release/stability 是规则弱标签；
   - 需要少量真实水解/血浆稳定性数据校准。
3. **Uncertainty calibration（不确定性校准）**：
   - conformal prediction（保形预测）；
   - 当前 Chemprop ensemble std 未校准。
4. **Active learning（主动学习）**：
   - 用模型 disagreement 选择最有信息量的分子去实验；
   - 这是打破 label scarcity 的正道。
5. **Linker-level model（linker 级模型）**：
   - 把 payload 和 linker 分开建模，预测 linker 的 release/stability；
   - 比整分子 logS 更接近化学家的设计问题。

---

## 6. 一句话总结

> **先强基线，再加化学归纳偏置；先排序，再回归；先数据融合，再换大模型；多模型要查相关性；确定性目标用精确计算；多目标要暴露目标定义问题；最后，所有模型都只是 prioritization（优先级排序），不是 proof（证明）。**
