# 论文叙事草案：数据稀缺下的 AI 辅助初筛

**Working title:**  
*When the Labels Run Out: A Fragment-Aware Multi-View Model and a Virtual-to-Real Data-Fusion Strategy for AI-Assisted Initial Screening of a Hydrophilic MSA-2–SN38 Dual Prodrug*

**中文标题：**  
当标签不够时：面向 MSA-2–SN38 亲水双前药初筛的片段感知多视图模型与虚拟—真实数据融合

> 术语首次出现时统一写成 **English（中文翻译）**；完整对照见 [GLOSSARY.md](GLOSSARY.md)。

---

## 0. 一句话故事

我们没有在数据充足时追求一个更高的 SOTA（State-of-the-Art，当前最佳水平），而是在**没有完整双前药（dual prodrug）溶解度标签**的条件下，用 882,073 个虚拟 conjugate（偶联物）做结构自监督（self-supervised）、用 8,095 个真实小分子标签做监督微调（fine-tune）、用 20 个结构可解析的文献 linker–payload（连接子–载荷）/前药（prodrug）做外部检验（external validation），得到一个**可解释、带不确定性、能交给化学家排序**的初筛结果。故事的落点是“优先级排序 + 证据缺口”，不是“AI 发现了一个新药”。

---

## 1. 问题：初筛缺的不是模型，是标签

MSA-2 和 SN38 都是疏水分子；把两者用亲水可裂解 linker（连接子）连成双前药（dual prodrug），核心矛盾是：

- 水溶性（aqueous solubility）要足够高，才能做成可注射制剂；
- linker 要在循环中稳定、在肿瘤/细胞内释放（release）；
- 两个 payload（载荷/毒素）的连接方式（酰胺/酯/碳酸酯/carbamate，即氨基甲酸酯）会改变释放和稳定性（stability）；
- 文献里几乎没有“完整 MSA-2–SN38 双前药”的公开溶解度数据。

我们的文献/专利证据表做到 **200 行**，但真正干净、可定量的只有 **35 条人工整理证据 + 7 条 numeric candidates（数值候选）**；完整 linker–payload（连接子–载荷）的公开水溶解度只有 Matsuda 等 2026 年的 **13 个**。这就是初筛的真实起点：**标签稀缺、结构空间巨大、不能用湿实验（wet lab）兜底**。

因此，论文要回答的不是“能不能预测得更准”，而是：

> 在标签不够的条件下，虚拟枚举（virtual enumeration）+ 真实数据融合（data fusion）能不能把 3.51×10⁹ 的 conjugate（偶联物）空间压成一个可解释、可复现的优先级队列？

---

## 2. 数据：虚拟结构不是标签

### 2.1 真实标签

- AqSolDB：8,095 train / 935 valid / 950 test，scaffold-disjoint（骨架不相交划分）。
- 文献 numeric candidates（数值候选）：7 条，噪声大，不作为主训练集。
- 外部真实案例：v2 benchmark（基准测试）21 行 / 20 个结构：
  - 13 个完整 ADC（抗体偶联药物）linker–payload（连接子–载荷），来自 Matsuda 2026；4 水溶 / 6 水不溶 / 3 acetate-only（仅醋酸盐缓冲液可溶）；
  - 7 个 prodrug（前药）/conjugate（偶联物）（SN38-G 家族、SN38、irinotecan、EZN-2208、DTS-108）；
  - 只做评估（evaluation），不参与训练（training）。

### 2.2 虚拟结构

- 207 个 pilot（试验库）→ 8,214 个 expanded（扩展库）→ **882,073** 个 unique conjugates（唯一偶联物）；
- 另一条线：104 fragments（片段）× 4 positions（连接位点）× 5 linker classes（连接子类别）× 6 architectures（架构）≈ **3.51×10⁹** 非枚举空间，beam width（束宽）500，4,993 个 full conjugate（完整偶联物）。
- 虚拟库提供的是**结构覆盖**，不是标签。我们明确不把 Chemprop（模型名）预测当成 ground truth（真实标签/金标准）；虚拟数据只用于：
  1. **masked-atom（掩码原子）自监督预训练**（主实验）；
  2. **Chemprop 软标签蒸馏（soft-label distillation）**（消融实验，检验伪标签是否真有增益）。

这个区分是论文叙事的关键：**虚拟数据解决“见没见过”，真实数据解决“对不对”。**

---

## 3. 模型：CAMV-Net

CAMV-Net = **Conjugate-Aware Multi-View Network（偶联物感知多视图网络）**，三个视图（view）：

1. **整分子图（whole-molecule graph）**：原子/键特征，4 层 gated message passing（门控消息传递），attention pooling（注意力池化）；
2. **片段图（fragment graph）**：在酯/碳酸酯/酰胺/carbamate（氨基甲酸酯）/二硫键/磷酸酯/磺酰胺键处切开，得到 payload（载荷）/linker（连接子）片段；共享片段 GNN（图神经网络）编码，片段级 attention pooling；
3. **理化描述符（physicochemical descriptors）**：30 个 RDKit 描述符 + 8 个 PEG-aware（PEG 感知）/极性特征（n_PEG_like、n_ether、n_amide、n_ester、n_carboxyl、n_sulfonamide、n_hydroxyl、formal charge）。

融合方式：三个视图 embedding（表示向量）做 learned attention（学习式注意力）加权，输出：

- logS（对数溶解度）均值 + log-variance（对数方差，heteroscedastic uncertainty 异方差不确定性）；
- 可溶/不溶二分类 logit（逻辑值，辅助任务 auxiliary task）；
- 视图权重（可解释性 interpretability）。

### 3.1 为什么是“conjugate-aware”

双前药（dual prodrug）是模块化的：payload A（载荷 A）+ linker（连接子）+ payload B（载荷 B）。整分子 GNN 容易记住“这个分子整体长什么样”；片段视图迫使模型在 OOD（域外，out-of-domain）时关注“**亲水 linker vs 疏水 payload**”的局部贡献。对 CL2A-SN38、PEG8-MMAE 这类“整体很大但 PEG（聚乙二醇）很多”的分子，片段视图理论上比整分子更稳。

### 3.2 自监督预训练

在 30k–100k 虚拟 conjugate（偶联物）上做 **masked-atom modeling（掩码原子建模）**：随机 mask（掩码）15% 原子，预测元素。没有标签，只学化学环境。预训练 encoder（编码器）同时初始化整分子和片段 GNN。

### 3.3 不确定性

- 单模型：Gaussian NLL（高斯负对数似然）的 log-variance（对数方差）；
- 多 seed / 多模型：ensemble variance（集成方差）；
- 排序用 LCB（lower confidence bound，置信下界）= mean（均值）− 1.0×sd（标准差），避免“预测高但不确定”的分子排前面。

### 3.4 可选混合视图：Chemprop fingerprint

纯 CAMV 在 AqSolDB（in-domain，域内）上接近 Chemprop，但在外部 benchmark（基准测试）上会低估 CL2A-SN38 这类大 PEG conjugate（偶联物）。为了检验“表示先验”是否有用，我们额外做了一个**混合变体（hybrid variant）**：

- 用 Chemprop 5-model ensemble（5 模型集成）的 300 维 penultimate fingerprint（倒数第二层指纹/表示向量，5 个模型平均）作为第四个视图；
- 该 fingerprint 是**表示（representation）**，不是标签；不把 Chemprop 预测直接喂给模型；
- 混合变体只作为消融（ablation）/工程版本报告，纯 CAMV 仍是主模型。

这个设计让论文可以回答一个更细的问题：**是架构不够好，还是表示不够好？**

---

## 4. 实验设计

### 4.1 In-domain（域内）：AqSolDB test

对比：

- Mean baseline（均值基线）；
- RandomForest / XGBoost 30 descriptors（30 个描述符的随机森林/梯度提升树）；
- Chemprop 5-model ensemble（5 模型集成）；
- Consensus 0.5 Chemprop + 0.5 XGBoost（等权共识）；
- **CAMV-Net**（whole / whole+desc / full / full+SSL / full+SSL+distill，即整分子 / 整分子+描述符 / 完整模型 / 完整+自监督 / 完整+自监督+蒸馏）。

指标：RMSE（均方根误差）、MAE（平均绝对误差）、R²（决定系数）、Spearman（斯皮尔曼秩相关系数）。

### 4.2 Out-of-domain（域外）：benchmark v2（基准测试 v2）

任务分层：

- **LP water（LP 水任务）**：4 水溶 vs 6 水不溶（24 对）；
- **LP all aqueous（LP 全水相任务）**：7（水/acetate 醋酸盐缓冲液可溶）vs 6 不溶（42 对）；
- **Combined primary（联合主任务）**：7 vs 7（49 对，加入 SN38-G 家族）；
- 敏感性（sensitivity）：+irinotecan（盐型 caveat 注意事项）、+DTS-108（定性 qualitative）。

指标：AUC（ROC 曲线下面积/排序正确率）、pairwise accuracy（成对排序正确率）、bootstrap 95% CI（自助法 95% 置信区间）。对比 Chemprop、XGBoost、ESOL（一个经验溶解度公式）、cLogP（计算亲脂性）、MW（分子量）。

### 4.3 消融（ablation）

- whole graph only（仅整分子图）；
- +descriptors（+描述符）；
- +fragments（+片段）；
- +SSL pretraining（自监督预训练，30k vs 100k）；
- +virtual distillation（虚拟蒸馏，Chemprop 软标签）；
- seed ensemble（多随机种子集成）。

### 4.4 候选排序（candidate ranking）

- PILOT-0026、EXP-00615、EXP-00608、MINI-0011、BEAM-000134；
- CAMV LCB vs Chemprop LCB（置信下界对比）；
- rank correlation / top-k overlap（秩相关 / 前 k 名重合度）；
- 视图权重与片段 attention（注意力）的可解释性案例。

---

## 5. 结果与诚实结论（已填真实数字）

### 5.1 In-domain（域内）：CAMV 接近 Chemprop，blend（混合）略优

| 模型 | AqSolDB test RMSE（均方根误差） | R²（决定系数） | Spearman（秩相关） |
|---|---:|---:|---:|
| Chemprop ensemble（集成） | 1.006 | 0.811 | 0.903 |
| XGBoost 30 descriptors（描述符） | 1.090 | 0.778 | 0.893 |
| CAMV whole+desc（整分子+描述符） | 1.086 | 0.780 | 0.891 |
| CAMV full+SSL（完整+自监督） | 1.104 | 0.773 | 0.885 |
| CAMV full+SSL+distill（+蒸馏） | **1.055** | 0.792 | 0.890 |
| CAMV whole+desc+Chemprop-FP（+Chemprop 指纹） | 1.101 | 0.774 | 0.888 |
| CAMV 4-model ensemble（4 模型集成） | **1.014** | 0.808 | 0.903 |
| Blend 0.40 Chemprop + 0.60 CAMV（加权混合） | **0.990** | 0.817 | 0.907 |
| Consensus 0.5 Chemprop + 0.5 XGBoost（共识） | 0.977 | 0.822 | 0.915 |

**解读**：自研模型在 in-domain（域内）达到 1.014–1.055，接近 Chemprop（1.006）；blend 后 0.990，略优于 Chemprop 单模，但仍不如旧的 Chemprop+XGBoost consensus（0.977）。这不是“新 SOTA（State-of-the-Art，当前最佳）”，而是一个**可复现的、独立的第二视角**。

### 5.2 Out-of-domain（域外）：数据融合真的改变了 LP 排序

| 任务（对数） | Chemprop | cLogP | CAMV full+SSL | CAMV + distill | CAMV + FP | CAMV ensemble | Blend |
|---|---:|---:|---:|---:|---:|---:|---:|
| LP water（LP 水任务, 24） | 0.958 | 0.750 | 0.583 | **0.958** | **1.000** | 0.792 | 0.958 |
| LP all aqueous（LP 全水相, 42） | 0.643 | 0.810 | 0.548 | **0.810** | 0.738 | 0.643 | 0.738 |
| Combined primary（联合主任务, 49） | 0.653 | **0.816** | 0.673 | 0.612 | 0.714 | 0.673 | **0.735** |
| Combined + both（联合+两侧, 64） | 0.734 | **0.859** | 0.703 | 0.703 | 0.781 | 0.734 | **0.797** |

**三个关键结果：**

1. **虚拟蒸馏（virtual distillation）把 LP water AUC 从 0.583 提到 0.958**：30k 虚拟 conjugate（偶联物）+ Chemprop 软标签（soft labels），确实让模型学会了大 PEG（聚乙二醇）conjugate 的溶解规律；这是“虚拟 + 真实数据融合（data fusion）”最直接的证据。
2. **Chemprop fingerprint（指纹/表示向量）视图把 LP water 提到 1.000（24/24 对全对）**，combined 0.714；但这是混合变体（hybrid variant），接近 Chemprop 表示，不能当成纯自研模型的胜利。
3. **combined prodrug（联合前药）任务仍然难**：CAMV 最好 0.714，blend 0.735，cLogP 0.816。糖苷前药（glycoside prodrug）的极性/分子大小超出了模型的可迁移范围（transferability）。

补充：把片段+SSL 也加到 FP 视图上（full+SSL+FP），in-domain 改善到 1.067，但 LP water 掉到 0.750、combined 0.633。这说明 **FP 视图与片段/SSL 视图不是简单叠加**；4-model portfolio（whole+desc、full+SSL、distill、whole+desc+FP）比 5-model 更好。

### 5.3 候选排序与文献先验的分歧

CAMV+distill 在 expanded（扩展）库上的 LCB（lower confidence bound，置信下界）前 10 名大量是 **E（amide_carbamate，酰胺-氨基甲酸酯）** 架构；而项目文献先验（literature prior）认为 E 可能释放太慢。EXP-00615 排第 77、EXP-00608 排第 468（CAMV LCB），与 Chemprop/combined ranking（联合排序）不一致。

这不是模型“错了”，而是它只优化溶解度，不优化释放。**一旦把文献支持的 A 架构作为约束（constraint）**，CAMV 的排序与项目决策高度一致：

- pilot（试验库）A 库：**PILOT-0026 第 1**（PILOT-0025/0024 紧随）；
- expanded（扩展库）A 库：**EXP-00618 第 1、EXP-00221 第 3、EXP-00607 第 4、EXP-00615 第 5**。

所以最终 shortlist（候选清单）仍是 **PILOT-0026（阳性对照 positive control）+ EXP-00615（新化学 novel chemistry）+ EXP-00608（一致性对照 consistency control）**；CAMV 作为“溶解度视角”的补充，不单独拍板。这个“全局 E vs 约束 A”的分歧本身就是论文的一个诚实发现：**溶解度模型不能替代释放/稳定性（release/stability）先验。**

### 5.4 最新基础模型也试了：不是捷径

为了回答“是不是模型不够新”，我们在同一套 8k 标签上测试了两个现代分子基础模型（foundation model）：

| 模型 | 参数（参数量） | AqSolDB test RMSE（均方根误差） | LP water AUC（排序正确率） | Combined AUC（联合任务） |
|---|---:|---:|---:|---:|
| Chemprop ensemble（集成） | 0.3M | 1.006 | 0.958 | 0.653 |
| MolFormer-XL 微调（fine-tune） | 44M | 1.13 | 0.542 | 0.653 |
| Uni-Mol v1 frozen（冻结）+ MLP probe（多层感知机探针） | 512-d | 1.345 | 0.417 | 0.449 |
| Uni-Mol2 84M frozen + MLP probe | 768-d | OOM（out of memory，显存不足；12GB，max_atoms=256） | — | — |
| CAMV 4-model ensemble（4 模型集成） | ~1M | **1.014** | 0.792 | 0.673 |

结论是**否定的**：更大的预训练模型没有自动改善 in-domain（域内）或 OOD（域外）。8,095 条标签 + 20 个外部结构的瓶颈是**标签相关性/化学覆盖**，不是参数量。这个结果和前面“更多数据/更大模型没用”的证据一致，反而是论文最有价值的部分之一。

### 5.5 最终模型：Chemprop + CAMV+distill + cLogP 的 rank consensus（排名共识）

固定的等权 rank average（排名平均；不按 benchmark 调权重）：

1. Chemprop（D-MPNN，定向消息传递神经网络）；
2. CAMV+distill（自研多视图 + 蒸馏）；
3. **−cLogP**（计算亲脂性，物理先验 physics prior）。

| 任务 | consensus（共识） | Chemprop | CAMV+distill | cLogP（计算亲脂性） |
|---|---:|---:|---:|---:|
| LP water（LP 水任务, 24） | **1.000** | 0.958 | 0.958 | 0.750 |
| LP all aqueous（LP 全水相, 42） | **0.845** | 0.643 | 0.810 | 0.810 |
| Combined primary（联合主任务, 49） | **0.816** | 0.653 | 0.612 | 0.816 |
| Combined + both（联合+两侧, 64） | **0.859** | 0.734 | 0.703 | 0.859 |

这个 consensus 在 combined（联合任务）上追平 cLogP（0.816/0.859），同时把 LP water/all 显著拉高（1.000/0.845）。它是本研究里**最好的外部排序（external ranking）**，也是最终初筛用的模型。

在 consensus（共识）排序下加上 A 架构约束：

- pilot（试验库）A 库：**PILOT-0026 第 1**；
- expanded（扩展库）A 库：EXP-00607 第 1、**EXP-00608 第 2、EXP-00615 第 5**。

这与项目的 shortlist（候选清单）一致，也说明 consensus 可以作为最终排序器，但仍需 release/stability（释放/稳定性）先验来排除 E 架构。

### 5.6 论文的诚实落点

> 更复杂的模型没有自动解决标签稀缺问题。真正有价值的不是“CAMV 比 Chemprop 高 0.0x”，而是：我们把虚拟枚举、真实标签、外部真实案例、最新基础模型和物理先验放进同一个可复现的实验框架，量化了**哪些地方模型有用、哪些地方模型不可信**，并给出一个带不确定性的初筛队列。

---

## 6. 初筛决策

- **PILOT-0026**：阳性对照（positive control）/最稳，文献验证最充分；
- **EXP-00615**：最有意思的新化学（novel chemistry；piperazine-PEG + carbonate 碳酸酯）；
- **EXP-00608**：模型一致性对照（consistency control）；
- **MINI-0011**：紧凑 A backup（备份）；
- **BEAM-000134**：双模型最好但 MW（分子量）1,213，第二轮。

架构建议：**A（MSA-2 amide 酰胺 + SN38 carbonate 碳酸酯）+ PEG/piperazine 亲水 linker**；B 有内酯化（lactonization）风险，E 可能释放太慢。

---

## 7. 图表计划

- **Fig. 1** 数据与筛选管线（pipeline）：207 → 8,214 → 882,073 → 3.51×10⁹ → 20 候选；虚拟/真实/外部三层。
- **Fig. 2** CAMV-Net 架构（architecture）：三视图 + attention fusion（注意力融合）+ uncertainty（不确定性）。
- **Fig. 3** AqSolDB parity（预测-真实一致性）/ ablation bar（消融柱状图）。
- **Fig. 4** benchmark v2 task-wise AUC（分任务 AUC）with 95% CI（置信区间）（Chemprop vs CAMV vs cLogP）。
- **Fig. 5** 候选 LCB ranking（置信下界排序）+ 视图权重/片段 attention 案例。
- **Table 1** 数据集与证据层级。
- **Table 2** in-domain（域内）模型对比。
- **Table 3** 消融（ablation；whole/desc/frag/SSL/distill）。
- **Table 4** 外部 benchmark 分任务结果。
- **Table 5** 初筛 shortlist（候选清单）与风险。

---

## 8. 局限与前瞻

- 没有湿实验（wet lab）；所有绝对溶解度仍是外推（extrapolation）；
- 外部 benchmark（基准测试）只有 20 个结构，CI（置信区间）很宽；
- 虚拟库的化学空间偏 A 架构、偏 lipophilic（亲脂性），不能代表所有 conjugate（偶联物）；
- 片段分解基于固定 SMARTS（子结构查询语言），可能漏掉新化学；
- 蒸馏的 teacher（教师模型）是 Chemprop，student（学生模型）可能继承 teacher 的偏差（bias）；
- 真正的验证仍然是 3–5 个湿实验：PILOT-0026 + EXP-00615 + 阴性对照（negative control），测 PBS（磷酸盐缓冲液）溶解度/释放（release）。

---

## 9. 一句话

> **初筛的 AI 不是“发现分子”，而是“在证据不够时，把最值得做的 3–5 个分子排出来，并把不确定性说清楚”。**
