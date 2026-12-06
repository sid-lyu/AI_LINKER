# 下一代模型设计（Next-Generation Models）

**Date:** 2026-12-07  
> 目标：跳出“多视图 GNN / 多任务 GNN / 蒸馏”这些已经被大量文章用过的组合，提出几个**问题驱动**的新模型。它们不是已训练好的结果，而是设计提案；每个都写清楚动机、架构、训练信号、创新点和验证方式。

## Prototype results (2026-12-07)

Two of the proposals were prototyped:

- **CLEAVER**: test solubility RMSE **1.359** (worse than Chemprop 1.006 / MOSAIC 1.004);
  release/stability/cleavage metrics ~1.0 because labels are rules.
  **Negative result** — see `reports/CLEAVER_PROTOTYPE.md`.
- **PIR**: random/scaffold splits saturated at 1.0; architecture-held-out not improved
  by mechanistic features (hurt on C/F). **Negative result** — see `reports/PIR_PROTOTYPE.md`.

Conclusion: the current rule labels are too easy/deterministic to validate either model;
they need real release/stability labels and harder cleavage tasks.

---

## 0. 为什么现有模型不够

现有模型（Chemprop、CAMV、MOSAIC）本质上是：

- 图神经网络；
- 多视图/多任务；
- 自监督/蒸馏；
- 不确定性/集成。

这些组件在文献里都有。它们没有解决三个根本问题：

1. **label scarcity（标签稀缺）**：没有全偶联物实验标签；
2. **OOD（域外）**：小分子训练，偶联物测试；
3. **causal/mechanistic gap（机理缺口）**：模型学的是相关性，不是“酯会不会水解、SN38 会不会释放”。

下一代模型应该直接针对这三点。

---

## 1. CLEAVER：Cleavage-Aware Assembly Model（裂解感知组装模型）

### 动机

偶联物不是普通分子，而是“payload A + linker + payload B”的**组装体**；真正决定前药行为的是**哪根键会断、断后释放什么**。现有 GNN 把分子当一张平面图，没有显式建模“裂解”。

### 架构

```text
Assembly graph（组装图）
  ├─ payload A node
  ├─ linker module nodes (1–4)
  ├─ payload B node
  └─ cleavage-site nodes (amide/ester/carbonate/carbamate)

→ graph transformer over assembly graph
→ cleavage head（哪根键可裂解）
→ release head（fast/medium/slow）
→ solubility head
→ stability head
```

### 训练信号

1. **Cleavage-site contrastive pretraining（裂解位点对比预训练）**：
   - 正样本：真实可裂解键；
   - 负样本：同一分子中不可裂解的键；
   - 目标：让模型区分“可断”和“不可断”。
2. **Fragment-release prediction（片段释放预测）**：
   - 输入组装图，预测断键后释放的 fragment 对；
   - 不需要实验标签，用反应规则生成。
3. **下游微调**：AqSolDB logS + 规则 release/stability。

### 创新点

- 不是“整分子图 + 多视图”，而是**组装图 + 裂解位点**；
- 预训练任务直接对应前药化学，而不是 masked atom；
- 输出可解释：模型能指出“哪根键、释放什么”。

### 验证

- 在 benchmark v2 的 LP/前药任务上比 CAMV/MOSAIC；
- 在已知 linker（CL2A、Val-Cit-PABC、碳酸酯）上检查 cleavage head 是否合理；
- 消融：去掉 cleavage pretraining，看 release/stability 是否下降。

### 风险

- 裂解标签来自规则，不是实验；
- 组装图构建依赖 SMARTS，可能漏新化学。

---

## 2. PIR：Physics-Informed Release Model（物理信息释放模型）

### 动机

溶解度模型已经很多，但**release（释放）** 几乎没有模型。酯/碳酸酯水解是化学问题，不是纯图问题。

### 架构

```text
Graph encoder（分子图）
  +
Mechanistic descriptors（机理描述符）:
  - 酯/碳酸酯/氨基甲酸酯类型
  - 空间位阻（Buried Volume / Sterimol）
  - 电子效应（Hammett σ、pKa）
  - 邻近基团（β/γ-氨基、羟基）
  - 溶剂可及性
→ hybrid model（GNN + physics features）
→ release half-life / class
```

### 训练信号

- 文献水解半衰期（酯、碳酸酯、氨基甲酸酯）；
- 规则弱标签（fast/medium/slow）；
- 可选：量子化学描述符（DFT 过渡态能垒）。

### 创新点

- 把 **physical organic chemistry（物理有机化学）** 放进模型，而不是让 GNN 从 8k logS 里猜；
- 可以预测“这个酯在血浆里多久断”，这是当前模型完全缺失的；
- 可解释：位阻/电子/邻近基团。

### 验证

- 在已知 prodrug 文献数据上做 LOO（leave-one-out）；
- 与规则标签比；
- 用 CAP-0021 等候选做 sanity check。

### 风险

- 文献水解数据异质（pH、温度、酶）；
- 量子化学计算昂贵。

---

## 3. ParetoDiffuser：Generative Branched Linker Design（生成式分支 linker 设计）

### 动机

现在的流程是“枚举 → 排序”，只能从已有组合里选；真正的创新应该是**生成新的分支 linker**。

### 架构

```text
Condition: payload A handle + payload B handle + objectives
  ↓
Graph diffusion / flow matching over branched linker graphs
  ↓
Reaction-template validator（可合成性）
  ↓
Property predictors（solubility/release/stability）
  ↓
Pareto guidance（多目标）
```

### 训练信号

- 在 882,073 虚拟 conjugate 上学习 linker 分布；
- 用 reaction templates（酯化/碳酸酯化/酰胺化）约束生成；
- 用 property models 做 **classifier-free guidance** / Pareto reward。

### 创新点

- 不是“枚举已有 fragment”，而是**生成新的分支拓扑**；
- 生成时直接带合成约束和多目标；
- 可以做 **inverse design**：给定“高溶解度 + 快释放 + 稳定”，生成 linker。

### 验证

- 生成结构的 valid/unique/novel 率；
- 合成可行性（reaction template 覆盖）；
- 多模型打分是否优于枚举库；
- 实验可合成性审查。

### 风险

- 生成化学空间可能不可合成；
- 没有实验标签，reward 仍是代理；
- 训练/评估复杂。

---

## 4. DIME：Disentangled Invariant Model（解耦不变模型）

### 动机

模型在 AqSolDB 小分子上学，在 conjugate 上测试，OOD 严重。我们希望模型学到**payload 不变、linker 可变**的表示。

### 架构

```text
payload encoder（payload A/B）
linker encoder（linker + cleavage）
assembly encoder（连接方式）
  ↓
disentangled latent space
  ↓
adversarial / invariance constraints
  ↓
solubility / release / stability heads
```

### 训练信号

- **Domain-invariant learning（域不变学习）**：不同 payload pair 视为不同 domain；
- **Counterfactual consistency（反事实一致性）**：同一 linker 换 payload，release 表示应保持；
- **Disentanglement loss（解耦损失）**：payload/linker/assembly 的互信息最小化。

### 创新点

- 直接把 OOD 问题写进训练目标；
- 可以做 **counterfactual linker optimization**：固定 payload，换 linker，预测性质变化；
- 比“多视图”更接近因果。

### 验证

- 在未见 payload pair 上测试；
- 与 Chemprop/CAMV 的 OOD 性能比；
- 检查 latent 是否真的解耦（probe 实验）。

### 风险

- 解耦难以评估；
- 数据量不足，可能学不到稳定表示。

---

## 5. CALM：Calibrated Active Learning Model（校准主动学习）

### 动机

标签稀缺时，最有效的不是换模型，而是**选最有信息量的分子去实验**。

### 架构

```text
Deep ensemble（Chemprop/CAMV/MOSAIC/KRR）
  ↓
Calibrated uncertainty（conformal + temperature scaling）
  ↓
Acquisition function:
  - disagreement
  - predicted property
  - diversity
  - synthesis cost
  ↓
Select next batch
```

### 创新点

- 把 **active learning（主动学习）** 和 **conformal prediction（保形预测）** 结合；
- 不是“预测最溶的”，而是“选最能减少不确定性的”；
- 可以直接用于下一轮实验设计。

### 验证

- 模拟 active learning loop：用已有标签做 hold-out；
- 比较 random / top-predicted / disagreement / CALM 的样本效率；
- 目标是“用更少实验达到同样覆盖率”。

### 风险

- 需要实验反馈才能闭环；
- 没有湿实验时只能模拟。

---

## 6. Conjugate Foundation Model（偶联物基础模型）

### 动机

现有 foundation model（MolFormer、Uni-Mol）是在小分子上预训练的，不懂 conjugate。我们需要一个**在 882,073 虚拟 conjugate 上预训练**的模型。

### 架构

- Graph transformer 或 GNN；
- 预训练任务：
  1. masked atom/bond；
  2. masked module（payload/linker）；
  3. cleavage-site prediction；
  4. reaction-product contrastive（同一 linker 不同 payload）。
- 微调：AqSolDB + 规则 release/stability + benchmark。

### 创新点

- 第一个 conjugate-specific foundation model；
- 预训练任务直接对应前药化学；
- 可以迁移到其他 payload pair。

### 验证

- 与 Chemprop/CAMV/MOSAIC 比 in-domain 和 benchmark；
- 检查 OOD 泛化；
- 消融预训练任务。

### 风险

- 计算量大；
- 虚拟数据可能带来 bias；
- 没有实验标签，预训练再好也受限于下游标签。

---

## 7. 推荐优先级

| 模型 | 创新性 | 可行性 | 价值 | 建议 |
|---|---|---|---|---|
| **CLEAVER** | 中高 | 高 | 高：直接建模裂解 | **先做** |
| **PIR** | 高 | 中 | 高：补 release 缺口 | **第二** |
| **CALM** | 中 | 高 | 高：实验设计 | **并行** |
| **DIME** | 高 | 中 | 中高：OOD | 研究型 |
| **ParetoDiffuser** | 很高 | 低 | 高：生成新化学 | 长期 |
| **Conjugate Foundation Model** | 高 | 低（算力） | 中高 | 长期 |

### 如果只做一个

**CLEAVER**：

- 用现有虚拟库 + 规则裂解标签即可训练；
- 不需要新实验数据；
- 能直接输出“哪根键断、释放什么”，比“再多一个 GNN”更有解释力；
- 可以接在现有 MOSAIC 的 module encoder 上，改造成本低。

### 如果做两个

**CLEAVER + PIR**：

- CLEAVER 解决“组装/裂解表示”；
- PIR 解决“释放动力学”；
- 两者合起来，才是真正的 **mechanism-aware prodrug model（机理感知前药模型）**。

---

## 8. 一句话

> **下一代模型不应该再是“多视图 + 多任务 + 蒸馏”的排列组合，而应该直接建模前药的核心问题：哪根键会断、断得多快、断后释放什么、释放后是否还有活性。CLEAVER 和 PIR 是朝这个方向的两个具体设计。**
