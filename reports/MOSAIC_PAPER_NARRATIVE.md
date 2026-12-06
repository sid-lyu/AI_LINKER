# 论文叙事：从单目标溶解度到多目标 Pareto 初筛

**Working title:**  
*MOSAIC-Net: A Multi-Objective Structural Assembly Model for Pareto-Aware Initial Screening of Hydrophilic MSA-2–SN38 Dual Prodrugs*

**中文标题：**  
MOSAIC-Net：面向 MSA-2–SN38 亲水双前药初筛的多目标结构组装模型

> 术语首次出现时写成 **English（中文翻译）**；完整对照见 [GLOSSARY.md](GLOSSARY.md)。

---

## 0. 一句话故事

单目标溶解度模型会告诉我们“谁最溶”，但不会告诉我们“谁最值得做”。我们把问题重新定义成 **multi-objective prediction（多目标预测）**：同时预测 **solubility（溶解度）、release（释放倾向）、stability（稳定性/内酯化风险）、synthesis（合成可及性）**，输出四维目标向量，用 **Pareto（帕累托）** 排序，而不是一个 logS 分数。

---

## 1. 为什么单目标不够

- E（amide_carbamate，酰胺-氨基甲酸酯）通常更溶，但 release（释放）可能太慢；
- B/D/F（MSA-2 ester，MSA-2 酯）释放快，但有 **lactonization risk（内酯化风险）**；
- A（amide_carbonate，酰胺-碳酸酯）在溶解度和释放之间更平衡；
- 只看溶解度，会把 E 排到前面；只看释放，会把不稳定的酯排到前面。

所以需要的是一个**目标向量**，不是单一分数。

---

## 2. 任务定义

给定一个 conjugate（偶联物）结构，预测四个目标：

| 目标（objective） | 输出 | 标签来源 |
|---|---|---|
| **solubility（溶解度）** | logS（mean + uncertainty） | AqSolDB 实验标签 |
| **release（释放）** | fast / medium / slow | linker 化学规则（弱标签） |
| **stability（稳定性）** | stable / risky | MSA-2 酯的内酯化规则（弱标签） |
| **synthesis（合成）** | SAscore | RDKit 计算值 |

**诚实说明**：release/stability 是 **rule-informed weak labels（规则弱标签）**，不是实验动力学；模型学到的是化学先验。它们的价值是让 Pareto 排序同时考虑释放和稳定性，而不是只优化溶解度。

---

## 3. MOSAIC-Net

**MOSAIC-Net = Multi-Objective Structural Assembly with Interaction and Chemistry（多目标结构组装–交互–化学模型）**。

- **Module encoder（模块编码器）**：在可裂解键处把 conjugate 切成 payload A、payload B、linker、小片段；共享 GNN + module-type embedding。
- **Whole graph encoder（整分子图编码器）**：保留全局结构。
- **Chemistry prior encoder（化学先验编码器）**：linker/linkage one-hot、PEG/酯/酰胺/碳酸酯计数、lactonization risk、MW/cLogP/TPSA/RotBonds。
- **Interaction transformer（交互 Transformer）**：6 个 token（whole + 4 modules + chemistry）做 self-attention，学习 payload–linker–payload 交互。
- **Multi-task heads（多任务头）**：四个目标；solubility 输出 mean + log-variance。
- **Pareto ranking（帕累托排序）**：输出四维目标向量；非支配排序 + preference weights（偏好权重）。

这不是 Chemprop/Uni-Mol/MolFormer 的复用；是一个新的多目标架构。

---

## 4. 训练

- AqSolDB 8,095（真实 solubility）+ 虚拟库 10,000（release/stability/SA 弱标签）。
- 标签 mask（掩码）：缺失目标不计算 loss。
- 多任务损失：solubility NLL + release CE + stability BCE + synthesis MSE。
- 没有使用 Chemprop 软标签、没有使用 Uni-Mol/MolFormer 表示、没有复用 CAMV 预测头。

---

## 5. 结果

### 5.1 Solubility（溶解度）

| 模型 | AqSolDB test RMSE | R² | Spearman |
|---|---:|---:|---:|
| MOSAIC-Net | **1.004** | **0.812** | **0.910** |
| Chemprop ensemble（参考） | 1.006 | 0.811 | 0.903 |

一个从零写的多目标模型，在域内溶解度上打平了最强的专用单目标模型。这说明把 release/stability/synthesis 作为辅助任务，并没有牺牲溶解度精度。

### 5.2 外部基准：combined 前药任务的反转

| task | MOSAIC AUC | Chemprop | cLogP | consensus |
|---|---:|---:|---:|---:|
| LP water | 0.958 | 0.958 | 0.750 | 1.000 |
| LP all aqueous | 0.810 | 0.643 | 0.810 | 0.845 |
| Combined primary | **0.878** | 0.653 | 0.816 | 0.816 |
| Combined + both | **0.891** | 0.734 | 0.859 | 0.859 |

在之前所有模型都输给 cLogP 的 combined（联合前药）任务上，MOSAIC-Net 的单模型点估计第一次超过了 cLogP 和 consensus。但样本只有 14–16 个结构、置信区间很宽，这是“值得进一步验证的信号”，不是“显著更好”。

### 5.3 多目标任务（规则弱标签）

| 目标 | 指标 | 值 |
|---|---|---:|
| release | accuracy / macro F1 | 1.000 / 1.000 |
| stability | accuracy | 1.000 |
| synthesis | RMSE / MAE | 0.380 / 0.305 |

这些数字接近满分，是因为标签本身就是化学规则；它证明模型复现了规则，不证明能预测真实释放动力学。结构消融（把 chemistry prior 置零）回答了一个关键质疑：去掉连接子 one-hot 后，release/stability 仍然是 1.000——规则是从结构图学到的，不是从先验抄来的。代价是域内溶解度从 1.004 退到 1.175，说明理化描述符对小型分子的 logS 仍然重要；但外部 conjugate 排序基本保留（combined 0.878 → 0.857，LP all 0.810 → 0.762），说明图编码器本身已经捕获了偶联物化学。

### 5.4 Pareto 排序与一个被模型暴露出来的定义错误

balanced（平衡）排序下：

- pilot 前五：PILOT-0001、PILOT-0164、PILOT-0008、PILOT-0021、PILOT-0022；PILOT-0026 第 10。注意 PILOT-0164 的 release 预测（0.50）与规则（0.00，E 慢）不符，是 OOD 误差；
- expanded 前五：EXP-02627、EXP-02626（C_amide_ester），随后是 EXP-00266、EXP-00225、EXP-00265（A_amide_carbonate）。

C 排第一看起来合理——它 release 快（1.00）、稳定（1.00）、SAscore 也不差。但化学上 A（carbonate）才应该是首选，因为 SN38 10-OH 芳基酯在血浆中容易被酯酶水解。问题不在模型，在**目标定义**：stability 标签只编码了 MSA-2 内酯化风险，没有编码 SN38 酯的稳定性。这是 **objective specification gap（目标定义缺口）**。

做一次不重新训练的敏感性分析：把 `sn38_linkage == ester` 的稳定性置 0，再排序。结果 C/D 全部退出 top 10，A 占满前列；PILOT-0026 从 10 升到 9，EXP-00615 从 58 升到 38（top 0.5%），EXP-00608 从 202 升到 122（top 1.5%）。

这就是多目标模型真正的价值：它不是替化学家做决定，而是把“你到底在优化什么”这个问题变得可见。

### 5.5 与单目标 consensus（共识排序）的分歧

| set | Spearman | top-20 重合 |
|---|---:|---:|
| pilot | 0.247 | 2/20 |
| expanded | 0.467 | 0/20 |

分歧最大的是 E（PILOT-0172）：consensus 第 1，MOSAIC 第 88。原因很简单——它溶解度最好，但 release 预测为 0（慢）。单目标排序会把“最溶但释放慢”的分子推上第一；多目标排序不会。

---

## 6. 候选决策

在 Pareto 排序 + A 架构约束下，原 shortlist 仍然成立，但现在有了多目标排序的定量位置：

- **PILOT-0026**：A + PEG6 + carbonate；pilot balanced **10/207**，solubility-first **2/207**，Pareto=True；
- **EXP-00615**：A + piperazine-PEG + carbonate；化学约束后 **38/8,214**（top 0.5%）；
- **EXP-00608**：A + PEG-amide + carbonate；化学约束后 **122/8,214**（top 1.5%）；
- **E（PILOT-0172）**：consensus 第 1，但 MOSAIC 第 88——溶解度最好、release 慢，只适合作为“溶解度优先”备选。

MOSAIC 还提名了一批排名更靠前的 A 候选：**EXP-00266、EXP-00225、EXP-00265**（expanded，化学约束后前三）。它们不在原 shortlist 中，文献支持弱于 PILOT-0026/EXP-00615/EXP-00608，建议作为**第二轮**候选，先做化学可及性/结构审查，而不是直接替换 shortlist。

---

## 7. 局限

- release/stability 是规则弱标签，不是实验；不能声称“预测了真实释放速率”。
- solubility 只在 AqSolDB 小分子域内可靠；大 conjugate 仍是外推。
- 没有 wet lab（湿实验）；Pareto 排序是优先级，不是证明。
- 模块分解基于固定 SMARTS；新化学可能切不准。
- 多目标标签异质（真实/规则/计算），绝对误差不可直接比较；
- **synthesis（合成可及性）本质是确定性计算（RDKit SAscore），不是需要预测的性质**；候选排序使用精确值，模型的 SA 头只作为没有 RDKit 时的代理。这是多目标任务设计上的一个自我修正；
- release/stability 头在候选库（OOD 结构）上与规则的一致率为 0.969–0.995，低于留出集的 1.000；逐分子核对见 `MOSAIC_CHEM_CONSTRAINED.md` 的 release(rule) 列。

---

## 8. 一句话

> **单目标模型回答“谁最溶”；多目标模型回答“谁最值得做”，并且会暴露你的目标定义是否写对。MOSAIC-Net 的价值不是更高的 logS 精度，而是把 release/stability/synthesis 和溶解度放进同一个 Pareto 决策框架——以及让我们看到：如果不把 SN38 酯水解写进 stability，模型会理直气壮地推荐一个化学上错误的答案。**
