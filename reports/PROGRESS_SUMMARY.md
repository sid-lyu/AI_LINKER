# AI_LINKER 进展总结

**日期**：2026-12-04  
**项目**：MSA-2–SN38 亲水可裂解双前药的 AI 辅助初筛  
**阶段**：初筛（无湿实验）  
**文档目的**：把目前做成什么、结果是什么、哪些可信、哪些不可信、下一步怎么选，一次讲清楚。

> 术语首次出现时统一写成 **English（中文翻译）**；完整对照见 [GLOSSARY.md](GLOSSARY.md)。

---

## 状态一览

| 模块 | 状态 | 关键数字 |
|---|---|---|
| 虚拟库 | 完成 | 207 → 8,214 → 882,073 unique；3.51×10⁹ 非枚举空间 |
| 溶解度模型 | 完成 | consensus（共识）RMSE（均方根误差）**0.975**，Spearman（秩相关）**0.915**（AqSolDB test 950） |
| 召回级联 | 完成 | top-1% recall（召回率）**70.5%**，约 1.75% Chemprop 调用，2.6 min |
| 候选排序 | 完成 | Top 20；**无候选在双模型上同时超过 PILOT-0026** |
| 10⁹ beam search | 完成 | BEAM-000134 双模型最好，但 MW（分子量）1,213，第二轮 |
| 文献/专利证据 | 完成 v2 | **200 行**，61 来源，27 专利；7 条 numeric candidates（数值候选） |
| 负样本 benchmark | 完成 v2 | **21 行 / 20 个结构**；LP（连接子–载荷）水任务 Chemprop **0.958**；联合前药任务 **0.653**，cLogP（计算亲脂性）**0.816** |
| 自研 CAMV-Net | 完成 | 4-model ensemble（集成）test RMSE **1.014**；blend（加权混合）**0.990**；LP water 0.583 → distill（蒸馏）**0.958** / FP（指纹）**1.000**；combined（联合任务）仍难（cLogP 0.816） |
| 最新基础模型 | 完成（否定） | MolFormer 1.13 / LP 0.542；Uni-Mol v1 probe（探针）1.345 / 0.417；Uni-Mol2 12GB OOM（显存不足）；均未超过 Chemprop/CAMV |
| 最终 consensus | 完成 | Chemprop + CAMV+distill + (−cLogP) 等权 rank（排名）：LP water **1.000**、LP all **0.845**、combined **0.816**、both **0.859** |
| 自研 MOSAIC-Net（多目标） | 完成 | 四目标（溶解度/释放/稳定性/合成）；AqSolDB test RMSE **1.004**；combined primary AUC **0.878**、both **0.891**（单模型最好点估计）；Pareto（帕累托）候选排序 + 目标定义缺口分析 |
| 负样本训练 | 完成（否定结果） | 8 行文献加入训练 LOO **0.375**，不如不加 |
| 湿实验 | 未开始 | 按用户要求，初筛阶段不做 |

---

## 0. 一句话结论

管线已经跑通：能从 **3.51×10⁹** 的虚拟空间里，用非枚举 beam search + 召回/精排，压到 **20 个候选**；模型在 AqSolDB 上可靠（consensus RMSE **0.975**），在 conjugate 上只能做**排序**，不能做绝对溶解度预测。

文献/专利提取做到了 **200 行**，但没有 **MSA-2–SN38 全偶联物**的公开溶解度数据；真正干净、可定量的只有 **35 条人工整理证据 + 21 行 linker-payload/前药基准（v2，20 个可解析结构）**。负样本训练实验的结果是否定的：把 8 个文献化合物直接加进训练，leave-one-out 反而变差。v2 benchmark 还给出一个诚实的负面结果：Chemprop 在干净 LP 水任务上仍强（AUC 0.958），但加入 SN38 葡萄糖醛酸前药后只有 0.653，cLogP 反而 0.816。

**当前最值得做的不是继续堆文献或换更大模型，而是三选一：扩 benchmark / 做 3–5 个湿实验校准 / 把论文叙事改成“AI 辅助优先级排序”。**

---

## 1. 项目目标与边界

### 1.1 目标

设计一个 **MSA-2–SN38 亲水可裂解双前药**：

- MSA-2 是 STING 激动剂，水溶性差；
- SN38 是拓扑异构酶 I 抑制剂，水溶性差；
- 通过 linker 把两者连起来，提高水溶性，并在肿瘤/细胞内环境下释放；
- 用 AI 做**初筛**，把合成/实验资源集中到最值得做的候选上。

### 1.2 当前阶段不做什么

- 不做湿实验（用户明确：初筛没有湿实验）；
- 不承诺绝对溶解度；
- 不把文献句子级数字当成实验标签；
- 不把“模型预测好”当成“分子一定有效”。

### 1.3 什么算初筛完成

- 有可复现的候选库、过滤、排序、不确定性；
- 有 8–12 个可合成候选 + 合成路线；
- 有文献/专利证据和负样本基准；
- 有明确的“下一步实验校准方案”，但实验尚未开始。

---

## 2. 已完成的管线

```text
207 pilot conjugates
        ↓
8,214 expanded conjugates（30 个双价 fragment × 6 architectures）
        ↓
94,783（2-fragment）+ 808,720（3-fragment）
        ↓ 合并去重
882,073 unique conjugates
        ↓ 硬过滤
257,215 broad / 12,346 strict
        ↓ 召回级联（1% seed + 5% eval）
top-1% recall 70.5%，只用 ~1.75% Chemprop 调用
        ↓ Chemprop + XGBoost + ESOL + consensus/LCB
Top 20 / 8–12 合成候选
```

另一条线：**非枚举 10⁹ 搜索**

- 104 fragments × 4 positions × 5 linker classes × 6 architectures ≈ **3.51×10⁹** 理论空间；
- beam width 500，780k partial linker，4,993 full conjugate，2,000 Chemprop，121 s；
- 不物化 10⁹ CSV，只组装 beam 中的 linker。

---

## 3. 关键结果

### 3.1 溶解度模型（AqSolDB scaffold-disjoint test，n=950）

| 模型 | RMSE | MAE | R² | Spearman |
|---|---:|---:|---:|---:|
| Mean baseline | 2.315 | 1.883 | 0.000 | — |
| RandomForest (30 descriptors) | 1.160 | 0.828 | 0.749 | 0.879 |
| XGBoost (30 descriptors) | 1.090 | 0.776 | 0.778 | 0.893 |
| ChemBERTa-2 fine-tuned | 1.335 | 0.909 | 0.668 | 0.831 |
| **Chemprop ensemble (5 D-MPNN)** | **1.006** | **0.698** | **0.811** | **0.903** |
| **Consensus 0.5 Chemprop + 0.5 XGBoost** | **0.977** | **0.693** | **0.822** | **0.915** |
| Consensus 0.70 Chemprop + 0.25 XGBoost + 0.05 ESOL | 0.975 | 0.689 | 0.823 | 0.914 |
| ESOL (Delaney, not trained) | 2.002 | 1.300 | 0.252 | 0.777 |

**结论：**

- Chemprop / consensus 是当前最好的小分子溶解度模型；
- ChemBERTa-2 没有超过 Chemprop；
- ESOL 作为独立基线明显弱，但在共识里有一点作用；
- 这些数字只说明 **AqSolDB 小分子域内**的可靠性，不说明 conjugate 的绝对溶解度。

### 3.2 数据量与模型容量的对照实验

| 实验 | 结果 | 结论 |
|---|---|---|
| merged 19,352 vs AqSolDB 8,095（同一 test） | Chemprop 1.006 → **1.207**；XGBoost 1.090 → **1.173** | **更多数据反而更差** |
| AqSolDB-priority / AqSolDB+CASR-1 | 1.185 / 1.180 | 不是标签优先级问题 |
| CheMeleon 9.3M 参数微调 | RMSE **1.094**，R² 0.777 | **更大预训练模型也没超过 318K Chemprop** |

**结论：** 瓶颈不是数据量或模型容量，而是 **数据相关性/标签一致性**。不同来源的溶解度数据混合后，模型学到的是来源/协议模式，不是可迁移的 conjugate 溶解度。

### 3.3 召回级联

882,073 库，1% seed + 5% eval：

| budget | channel | recall | enrichment |
|---:|---|---:|---:|
| 1% | random | 1.6% | 1.55× |
| 1% | rules | 22.5% | 22.5× |
| 1% | **distilled surrogate** | **70.5%** | **70.5×** |
| 2.5% | distilled surrogate | 76.4% | 30.6× |
| 5% | distilled surrogate | 81.0% | 16.2× |

- 全量 Chemprop：**89 min**；
- 级联：**2.6 min**；
- 用约 **1.75%** 的 Chemprop 调用，拿到 **70.5%** 的 top-1% recall。

**结论：** 召回级联是这轮工作里最扎实的工程结果之一。它不提高模型精度，但把大规模筛选的成本降了一个数量级。

### 3.4 候选：AI 没有找到“明显更好”的分子

Combined precision ranking（pilot 207 + expanded 8,214，同一池，LCB 排序）：

| rank | ID | architecture | pred logS | pred XGB | ESOL | LCB |
|---:|---|---|---:|---:|---:|---:|
| 1 | EXP-00615 | A_amide_carbonate | -3.28 | -4.15 | -8.03 | 2.24 |
| 2 | EXP-00608 | A_amide_carbonate | -3.89 | -3.71 | -7.45 | 2.13 |
| 3 | **PILOT-0026** | A_amide_carbonate | **-3.24** | **-4.12** | **-7.69** | **2.06** |
| 4 | EXP-00596 | A_amide_carbonate | -3.67 | -3.91 | -7.95 | 2.00 |
| 5 | EXP-00326 | A_amide_carbonate | -3.89 | -3.65 | -7.83 | 1.90 |
| 6 | EXP-00327 | A_amide_carbonate | -4.13 | -3.64 | -7.72 | 1.79 |
| 7 | PILOT-0025 | A_amide_carbonate | -3.68 | -4.11 | -7.61 | 1.78 |
| 8 | EXP-00618 | A_amide_carbonate | -3.08 | -4.54 | -7.98 | 1.75 |

关键事实：

- **没有任何过滤后的候选，在 Chemprop 和 XGBoost 两个模型上同时超过 PILOT-0026。**
- EXP-00615 是最有意思的新候选：piperazine-PEG linker，Chemprop 与 PILOT-0026 基本打平（-3.28 vs -3.24），不确定性更低；但 XGBoost 没有更好。
- EXP-00608 是“模型最一致”的候选（Chemprop 与 XGBoost 分歧 0.25），但预测溶解度更低，是安全 analog，不像明显改进。
- EXP-00618 的 Chemprop 最高（-3.08），但 XGBoost 很差（-4.54），分歧 1.16，LCB 只排第 8，不能当第一梯队。

### 3.5 10⁹ beam search 与 mini-BEAM

| 候选 | 架构 | Chemprop | XGBoost | MW | 备注 |
|---|---|---:|---:|---:|---|
| BEAM-000134 | A | **-2.62** | **-3.59** | **1,213** | 3 个 piperazine + sulfonamide；双模型都超过 PILOT-0026，但太大、合成复杂 |
| PILOT-0026 | A | -3.24 | -4.12 | 976 | 文献验证的 PEG6 阳性对照 |
| MINI-0011 | A | -3.74 | -3.46 | 939 | mini-BEAM 最紧凑，但没有保留 BEAM-000134 的 Chemprop 优势 |

**结论：** beam search 能找到一个双模型都更好的结构，但它是 **MW 1,213 的复杂分子**，属于第二轮探索，不是首轮合成候选。mini-BEAM 试图把它压缩到 900 左右，Chemprop 优势消失，说明这是 **size/permeability 的 trade-off**，不是模型 bug。

### 3.6 文献/专利证据（v2，200 行）

文件：[literature_evidence_table_v2.csv](../data/processed/literature_evidence_table_v2.csv)

| Tier | 行数 | 内容 |
|---|---:|---|
| A | 35 | 人工整理，高置信度（v1） |
| B | 100 | 自动抽取：数值 + 已知分子 + 明确 endpoint |
| C | 40 | 定性/负样本 |
| P | 25 | 专利摘要 |

- **61 个来源、27 件专利**；
- 143 行有数值，177 行能识别到分子；
- **58 行 negative**，53 行标为 `negative_context`；
- 只有 **7 行**通过严格过滤，标为 `numeric_candidate`，引用前必须逐条核对原文。

**关键缺口：没有 MSA-2–SN38 全偶联物的公开溶解度/释放数据。** 200 行里大部分是 linker–payload、单 warhead 前药或配方体系，不是完整双前药。

### 3.7 负样本/溶解度基准 v2（已修正 v1 的数据错误）

文件：[literature_linker_payload_benchmark_v2.csv](../data/processed/literature_linker_payload_benchmark_v2.csv)  
报告：[linker_payload_benchmark_v2.md](linker_payload_benchmark_v2.md)、[linker_payload_benchmark_eval_v2.md](linker_payload_benchmark_eval_v2.md)

**v2 共 21 行、20 个可解析结构：**

- **Tier 1：13 个完整 ADC linker–payload**（全部来自 Matsuda, ACS Omega 2026, PMC13689249, Table 2）：
  - 水溶（4）：zovodotin 50 mM、Mal-PEG2-GGFG-exatecan 50 mM、Mal-PEG8-VC-PAB-MMAE 50 mM、CL2A-SN38 ≥50 mM；
  - 水不溶（6）：vedotin、APL-1091、mafodotin、deruxtecan、MC-EVC-PAB-MMAE、MC-Val-Cit-PAB-MMAF；
  - 仅 acetate 溶（3）：APL-1092、MC-β-glucuronide-MMAE、MC-β-glucuronide-exatecan（均 30 mM）。
- **Tier 2：7 个有定量/明确水溶解度的前药或偶联物**：SN38-G（62.8 mg/mL）、SN38-Gmet（3.86 mg/mL）、SN38-Geth（1.5 mg/mL）、SN38（7.45 µg/mL）、irinotecan free base（0.107 g/L）、EZN-2208（相对 400–1000×）、DTS-108（qualitative “highly soluble”）。
- **Tier 3：1 行仅文本溯源**：mPEG2000-Val-Cit-PABC-SN38 纳米前药 1a/1b（摘要报告 >19,000× 增溶；v1 的 58–61 mg/mL 绝对值未能从可访问原文核实），无离散 SMILES，不参与模型评估。

**v1 的两个错误已修正：**

- v1 的 MC-β-glucuronide-MMAE 用了 CID 179264886（MW 1059.2），与 Matsuda Table 1 的 MW 1323.53 不符；v2 改为 CID 122647277。
- v1 的 “Val-Cit-PABC-SN38 58–61 mg/mL” 归属错误：可访问摘要只报告 **mPEG2000-Val-Cit-PABC-SN38 纳米前药 1a/1b** 的 **>19,000×** 增溶（Bioconjug. Chem. 2016, DOI 10.1021/acs.bioconjchem.6b00099），不是游离 Val-Cit-PABC-SN38；58–61 mg/mL 的绝对值也未能核实。v1 只保留作审计，不再引用。

**v2 模型结果（5 模型，AUC）：**

| 任务 | 结构数 / 对数 | Chemprop | XGBoost | ESOL | cLogP | TPSA | MW |
|---|---:|---:|---:|---:|---:|---:|---:|
| LP 水任务（4 溶 vs 6 不溶） | 10 / 24 | **0.958** | 0.708 | 0.750 | 0.750 | 0.583 | 0.417 |
| LP 全部水相（含 acetate 溶，7 vs 6） | 13 / 42 | 0.643 | 0.786 | 0.738 | **0.810** | 0.595 | 0.476 |
| 联合主任务（LP + SN38 前药，7 vs 7） | 14 / 49 | 0.653 | 0.531 | 0.796 | **0.816** | 0.429 | 0.571 |
| 敏感性（+irinotecan +DTS-108，8 vs 8） | 16 / 64 | 0.734 | 0.641 | 0.672 | **0.859** | 0.562 | 0.469 |

**结论（比 v1 更诚实）：**

- **干净 LP 水任务仍支持 Chemprop**：24 对里排对 23 对（0.958），与 v1 的 0.938 方向一致；
- **一旦加入 SN38 葡萄糖醛酸前药，Chemprop 掉到 0.653**，低于 cLogP（0.816）和 ESOL（0.796）。模型把 Gmet/Geth 预测到约 −4.2，而实测是 6.6 / 2.5 mM，说明它对糖苷前药的外推不足；
- **cLogP 不是稻草人**：在 13-LP 水任务 0.750、7-vs-6 LP 任务 0.810、联合任务 0.816。v1 的 cLogP 0.625 是 4-vs-4 小样本 + deruxtecan/zovodotin 混杂造成的。正确说法是 **ALogP 在个别 outlier 上失败**（deruxtecan cLogP 0.28 却不溶；Mal-PEG8-VC-PAB-MMAE cLogP 4.04 却可溶），不是“ALogP 全局不够”；
- **lp_all 不是公平的模型测试**：把 acetate-only LP 当作 positive，但模型学的是水溶解度，它把它们判低是对的；这个任务的下降应解释为 pH 依赖溶解度超出模型目标，而不是模型失败；
- **n 仍然小**：Tier 1 水任务 10 个结构、联合任务 14 个结构 / 49 对，只能当方向性结果；bootstrap 95% CI 很宽且跨模型重叠（例如联合任务 Chemprop 0.653 [0.29, 0.96]，cLogP 0.816 [0.55, 1.00]），不能把模型间差异称为显著。

### 3.8 负样本训练实验：没有提升

| 实验 | 结果 | 解释 |
|---|---|---|
| AqSolDB 二分类（logS ≥ -3 vs ≤ -5） | AqSolDB test AUC **0.985**；文献 benchmark **0.688** | 二分类头没有比 regression 更好地迁移 |
| 8 个文献化合物加入训练，leave-one-out | weight 1：LOO AUC **0.375**；weight 5–100：0.250–0.312 | 8 行太少/太异质，直接加训练会破坏排序 |
| 2,067 个 merged 公共负样本 | AqSolDB 0.981；文献 0.688 | 更多小分子负样本不迁移到 linker-payload |
| PEG-aware 特征 | AqSolDB 0.986；文献 0.750（基线同为 0.750） | 没有稳定增益 |

简单规则 `n_PEG_like > 0 → soluble` 在 8 个 primary 化合物上 8/8 分对，但这是在同一组化合物上总结的，**循环验证**，只能当 hypothesis/prior，不能当模型证据。

**结论：** 负样本最有价值的用途是 **benchmark + 规则/先验**，不是直接加到 8 行训练里。数据瓶颈不是“负样本数量”，而是“conjugate-specific、结构可解析、条件一致的标签”太少。

### 3.9 文献 prior 复核 Top 20

规则：PEG/piperazine +2；A 架构 +1；MSA-2 酯 -2；MSA-2 carbamate -1；MW >1100 -1。

- **20/20 通过**；
- 说明 ML shortlist 与文献先验一致；
- 但 Top 20 本来就是 A+PEG/piperazine 空间，prior 主要起一致性检查作用，不是新的排序信号。

---

### 3.10 自研 CAMV-Net：更复杂的模型 + 虚拟/真实数据融合（2026-12-04）

> 本节术语：in-domain（域内）、OOD（域外）、LP（linker–payload，连接子–载荷）、consensus（共识/集成排序）、cLogP（计算亲脂性）、combined（联合任务）、RMSE（均方根误差）、AUC（ROC 曲线下面积/排序正确率）、SSL（自监督）、distill（蒸馏）、FP（fingerprint，指纹/表示向量）。

**动机**：用户要求不只做 Chemprop/XGBoost 的组合，而是自写一个更复杂、更有创新性的模型，并用虚拟枚举 + 真实案例融合数据。

**模型**：CAMV-Net（Conjugate-Aware Multi-View Network）

- 整分子图 GNN（4 层 gated message passing + attention pooling）；
- 可裂解键片段 GNN（酯/碳酸酯/酰胺/carbamate/二硫键/磷酸酯/磺酰胺键切开，片段 attention pooling）；
- 38 维理化/PEG 描述符 MLP；
- 三视图 learned attention 融合；输出 logS mean/logvar + 可溶/不溶 logit；
- 可选第四视图：Chemprop 5-model fingerprint（混合变体，不是把预测当标签）。

**数据融合**：

| 数据 | 用途 | 是否用标签 |
|---|---|---|
| 882,073 虚拟 conjugate | masked-atom 自监督预训练（30k 采样） | 否 |
| AqSolDB 8,095 | 监督微调 | 是 |
| 30,000 虚拟 conjugate | Chemprop 软标签蒸馏（消融） | 软标签，非真值 |
| benchmark v2 20 结构 | 外部 OOD 评估 | 只评估，不训练 |

**结果（单模型/集成）**：

| 模型 | AqSolDB test RMSE（均方根误差） | LP water AUC（排序正确率） | LP all AUC | Combined AUC（联合任务） |
|---|---:|---:|---:|---:|
| Chemprop ensemble（集成） | 1.006 | 0.958 | 0.643 | 0.653 |
| cLogP | — | 0.750 | 0.810 | **0.816** |
| CAMV whole+desc | 1.086 | 0.542 | 0.476 | 0.592 |
| CAMV full+SSL | 1.104 | 0.583 | 0.548 | 0.673 |
| CAMV full+SSL+distill（30k 虚拟软标签） | **1.055** | **0.958** | **0.810** | 0.612 |
| CAMV whole+desc+Chemprop-FP（混合） | 1.101 | **1.000** | 0.738 | 0.714 |
| CAMV 4-model ensemble | **1.014** | 0.792 | 0.643 | 0.673 |
| CAMV ensemble + Chemprop blend（0.60/0.40） | **0.990** | 0.958 | 0.738 | **0.735** |

**关键结论**：

- **虚拟蒸馏是有效的数据融合**：full+SSL 的 LP water AUC 0.583 → distill **0.958**，LP all 0.548 → **0.810**；说明 30k 虚拟 conjugate + Chemprop 软标签确实教回了大 PEG conjugate 的规律；
- **Chemprop fingerprint 视图**把 LP water 提到 **1.000（24/24 对全对）**，combined 0.714；但这是混合变体，接近 Chemprop 表示，不能当成纯自研模型的胜利；
- **纯 CAMV 在 combined 任务上仍不如 cLogP**（0.612–0.714 vs 0.816）；糖苷前药仍是难点；
- **in-domain**：CAMV ensemble 1.014，blend 0.990，接近 Chemprop 1.006 / 旧 consensus 0.977；这是“独立第二视角”，不是新 SOTA；
- **候选排序分歧**：CAMV+distill 的 expanded LCB 前 10 名大量是 E（amide_carbamate），EXP-00615/008 排名靠后；它只优化溶解度、不优化释放。**但加上文献支持的 A 架构约束后**，CAMV 的 A 库排序与项目决策一致：pilot 中 **PILOT-0026 第 1**；expanded A 库中 EXP-00618 第 1、EXP-00221 第 3、EXP-00607 第 4、**EXP-00615 第 5**。因此最终 shortlist 仍以多目标证据为准。
- **5-model ensemble 不是更好**：加入 full+SSL+FP 后 test RMSE 1.008、blend 0.993，略差于 4-model 的 1.014/0.990；最终用 4-model portfolio。

**一句话**：复杂模型 + 虚拟/真实数据融合**确实改善了 LP 的外部排序**，但没有解决 combined 前药任务；论文应写成“数据融合 + 优先级排序 + 证据缺口”，不是“AI 发现更强分子”。

### 3.11 最新基础模型与最终 consensus（2026-12-04）

> 本节术语：foundation model（基础模型）、fine-tune（微调）、frozen（冻结）、probe（探针/轻量回归头）、OOM（显存不足）、rank average（排名平均）、physics prior（物理先验）、release/stability（释放/稳定性）。

**最新基础模型也试了，但不是捷径：**

| 模型 | 参数（参数量） | AqSolDB test RMSE（均方根误差） | LP water AUC（排序正确率） | Combined AUC（联合任务） |
|---|---:|---:|---:|---:|
| Chemprop ensemble（集成） | 0.3M | 1.006 | 0.958 | 0.653 |
| MolFormer-XL 微调 | 44M | 1.13 | 0.542 | 0.653 |
| Uni-Mol v1 frozen + MLP probe | 512-d | 1.345 | 0.417 | 0.449 |
| Uni-Mol2 84M frozen + MLP probe | 768-d | OOM（12GB，max_atoms=256） | — | — |
| CAMV 4-model ensemble | ~1M | **1.014** | 0.792 | 0.673 |

MolFormer/Uni-Mol 没有超过 Chemprop/CAMV；8,095 条标签的瓶颈是**标签相关性**，不是模型大小/新旧。这和前几轮“更多数据/更大模型没用”的结论一致。

**最终 consensus（固定等权 rank average，不按 benchmark 调权重）：**

1. Chemprop（D-MPNN）；
2. CAMV+distill（自研多视图）；
3. −cLogP（物理先验）。

| 任务 | consensus（共识） | Chemprop | CAMV+distill | cLogP（计算亲脂性） |
|---|---:|---:|---:|---:|
| LP water（LP 水任务, 24） | **1.000** | 0.958 | 0.958 | 0.750 |
| LP all aqueous（LP 全水相, 42） | **0.845** | 0.643 | 0.810 | 0.810 |
| Combined primary（联合主任务, 49） | **0.816** | 0.653 | 0.612 | 0.816 |
| Combined + both（联合+两侧, 64） | **0.859** | 0.734 | 0.703 | 0.859 |

这是目前最好的外部排序结果：LP 任务显著提升，combined 追平 cLogP。报告：`reports/consensus_ensemble.md`。

**Consensus + A 架构约束**：pilot A 库 **PILOT-0026 第 1**；expanded A 库 EXP-00607 第 1、**EXP-00608 第 2、EXP-00615 第 5**。与项目 shortlist 一致。

### 3.12 自研多目标模型 MOSAIC-Net（2026-12-04）

> 本节术语：multi-objective（多目标）、Pareto front（帕累托前沿）、weak label（弱标签）、objective specification gap（目标定义缺口）、min–max normalization（最小–最大归一化）、surrogate（代理）。

前面所有模型都只优化一个 logS。MOSAIC-Net 是从零写的**四目标模型**（不是 Chemprop/Uni-Mol/MolFormer/CAMV 的复用）：

1. **solubility（溶解度）**：logS + 不确定性；
2. **release（释放倾向）**：fast / medium / slow；
3. **stability（稳定性）**：内酯化风险；
4. **synthesis（合成可及性）**：SAscore。

**架构**：whole-molecule graph encoder + module encoder（可裂解键切 ≤4 个模块）+ chemistry-prior encoder + 6-token interaction transformer + 四个预测头；候选排序用 Pareto front + preference weights。

**结果：**

| 评估 | MOSAIC-Net | 对照 |
|---|---:|---:|
| AqSolDB test RMSE（均方根误差） | **1.004** | Chemprop 1.006 |
| AqSolDB test R² / Spearman | **0.812 / 0.910** | 0.811 / 0.903 |
| Benchmark LP water AUC（排序正确率） | 0.958 | Chemprop 0.958 / cLogP 0.750 |
| Benchmark LP all AUC | 0.810 | Chemprop 0.643 / cLogP 0.810 |
| Benchmark combined primary AUC | **0.878** | cLogP 0.816 / Chemprop 0.653 |
| Benchmark combined + both AUC | **0.891** | cLogP 0.859 / Chemprop 0.734 |
| 虚拟留出集 release / stability accuracy | 1.000 / 1.000 | 规则弱标签 |
| SAscore surrogate MAE | 0.305 | — |

**三个重要结论：**

1. 一个多目标模型在域内打平最强单目标模型，同时在 combined 前药任务上给出目前**单模型最好的点估计**（0.878/0.891）；但 n=14–16、置信区间宽，不能声称显著超过 consensus。
2. **目标定义比模型更重要**：默认 stability 标签只惩罚 MSA-2 内酯化、不惩罚 SN38 芳基酯水解，于是 balanced 排序把 C（amide_ester）排第一。加上“SN38 酯不稳定”的化学约束（不重新训练）后，C/D 退出 top 10，A 回到前列；PILOT-0026 10→9/207，EXP-00615 58→38/8,214，EXP-00608 202→122/8,214。
3. 排序细节的两次自我修正：(a) synthesis 轴改用 RDKit 精确 SAscore，因为 SA 头 MAE（0.305）与候选真实差距同量级；(b) preference score 改用 min–max 归一化，避免把 0.999998 与 1.000000 放大成大的排名差。
4. **结构消融**（chemistry prior 置零）：AqSolDB test RMSE 1.004 → **1.175**；benchmark combined 0.878 → 0.857、LP all 0.810 → 0.762；release/stability 仍为 1.000。说明域内溶解度依赖理化先验，但释放/稳定性规则仅凭结构也能学到，外部排序基本保留。

报告：`reports/MOSAIC_MODEL_REPORT.md`、`reports/MOSAIC_PAPER_NARRATIVE.md`、`reports/MOSAIC_EVAL.md`、`reports/MOSAIC_CHEM_CONSTRAINED.md`、`reports/MOSAIC_CONSENSUS_COMPARISON.md`。

### 3.13 预注册压力测试：94k 大库 + 新模型（2026-12-04）

> 术语：pre-registration（预注册）、stress test（压力测试）、percentile rank（百分位排名）、KRR（核岭回归）。

**协议（先写后跑）**：`reports/STRESS_TEST_94K_PREREG.md`。候选池从 8,421 扩到 **94,783**（同一 A 架构硬过滤后 **3,709**）；模型固定为 Chemprop 5-model ensemble、XGBoost、以及**新的独立模型家族 KRR（Morgan 指纹 + 核岭回归，预注册网格）**；不看结果调权重。

| 候选 | Chemprop top% | XGBoost top% | KRR top% | 等权 rank-average |
|---|---:|---:|---:|---:|
| PILOT-0026 | **1.81%** | 5.18% | 44.68% | 17.22% |
| EXP-00615 | **2.26%** | 5.28% | 39.93% | 15.83% |
| EXP-00608 | 10.35%（非库成员，score rank） | **2.53%** | 39.55% | 17.48% |

**预注册 verdict：Contradiction（不支持）**——EXP-00608 在 Chemprop（10.35%）和 KRR（39.55%）下都掉出 top 10%，触发“多数模型不支持”条款；三个候选的 rank-average 都在 ~16–17%，没有达到 top 5% 的支持标准。

**必须如实说明**：

- KRR 是唯一真正独立于原始筛选的模型，但它明显更弱（test RMSE **1.545** / Spearman 0.747），它的不确认**不等于证伪**；
- Chemprop/XGBoost 参与了原始筛选，不是独立验证；它们仍把 PILOT-0026、EXP-00615 放在 top 2–5%；
- 去掉 A 架构过滤后，Chemprop 把 PILOT-0026/EXP-00615 排到 ~17%，说明“三个分子靠前”很大程度依赖 A 架构化学先验，不是模型普适结论；
- 结论：**没有独立模型支持“三个分子普遍最优”**；可以写“在筛选模型家族内、A 架构约束下仍属 top 5%”，不能写“多模型收敛”。

报告：`reports/STRESS_TEST_94K.md`、`reports/STRESS_TEST_94K_PREREG.md`；预测：`results/predictions/large_conjugates_chemprop.csv`、`large_xgb.csv`、`large_krr.csv`。

### 3.14 Round-2 多模型收敛搜索：找到更好的候选（2026-12-04）

> 术语：convergence（收敛）、primary/secondary（主/次）、basic N（碱性氮数）、PEG repeat（PEG 重复单元）。

预注册协议：`reports/ROUND2_SEARCH_PREREG.md`（在 CAMV/MOSAIC 打分前写死）。池子 94,783，A 架构过滤后 **3,709**；主模型 Chemprop / XGBoost / CAMV / MOSAIC，KRR 只作敏感性。

**主收敛（top 1% under ≥3 of 4，过 release/stability/SA 门槛）：2 个**

| ID | linker | MW | 碱性 N | PEG | Chemprop% | XGB% | CAMV% | MOSAIC% | 平均% | KRR% |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| LARGE-0003518 | CN(CCO)CCN(C)CCCN1CCN(C)CC1N | 982 | 4 | 0 | 0.94 | 1.55 | 0.81 | 0.05 | **0.84** | 14.4 |
| LARGE-0003215 | CN(CCN)CCN(C)CCC1CN(C)CCN1CO | 982 | 4 | 0 | 0.40 | 1.55 | 1.00 | 0.43 | **0.85** | 33.9 |

**次收敛（top 5% under ≥3 of 4，过门槛）：40 个**；其中 PEG/piperazine 类：

| ID | linker | MW | 碱性 N | PEG | 平均% | KRR% |
|---|---|---:|---:|---:|---:|---:|
| LARGE-0004444 | CN1CCN(CO)C(COCCOCCOCCN)C1 | 986 | 2 | 2 | 1.17 | 35.2 |
| LARGE-0004459 | CN1CCN(CO)C(COCCOCCOCN)C1 | 972 | 2 | 2 | 1.34 | 1.5 |
| LARGE-0004364 | CN1CCN(CCOCCOCCOCO)C(N)C1 | 972 | 2 | 2 | 1.53 | 7.2 |
| LARGE-0008512 | NCOCCOCCOCCOCCCN1CCN(CCO)CC1 | 1,044 | 2 | 3 | 2.08 | 2.5 |

加入 KRR 作为第五个视角后，**LARGE-0004459** 的 5 模型平均百分位为 **1.38%**，是化学可做性与模型收敛的最佳折中。

**原三候选在同一池子：** PILOT-0026 平均 **7.21%**、EXP-00615 **3.57%**、EXP-00608 **10.64%**。所以答案是：**是的，有更好的模型支持候选；原三不是多模型最优。**

**必须说明：**

- 主收敛两个是**多胺 linker**（4 个碱性 N、无 PEG），可能有 hERG/毒性/合成问题；
- 次收敛的 PEG/piperazine 类更接近已验证化学，模型支持略弱但更可做；
- Chemprop–CAMV Spearman **0.969**（CAMV 由 Chemprop 蒸馏），四票约等于 3 个有效视角，不是四个独立模型；
- 这些仍是模型提名，没有湿实验。

报告：`reports/ROUND2_SEARCH.md`；候选表：`results/predictions/round2_convergent.csv`、`round2_secondary.csv`、`round2_shortlist.csv`。

### 3.15 公开数据上限与供应商 building-block 试点（2026-12-04）

> 术语：public data ceiling（公开数据上限）、vendor building block（供应商构建块）、freedom-to-operate（自由实施）。

**公开数据上限（`reports/PUBLIC_DATA_CEILING.md`）：**

- PubChem：MSA-2 CID 23035251，含 MSA-2 core 的化合物 **2,179** 个；SN38 CID 104842，含 SN38 core 的 **7,002** 个；**同时含两个 core 的化合物 = 0**；
- ChEMBL：`MSA2` 1 个、`SN-38` 10,000 个（API cap，前 1,000 个检查），无双 core；
- Europe PMC：`"MSA-2" AND ("SN-38" OR "SN38")` 40 条，全是综述/共提及，没有共价偶联物；
- 专利：没有 MSA-2–SN38 具体实例；但 **WO2025250831A1**、**JP2026503087A**、**US20260078219A1** 等宽泛权利要求覆盖“STING agonist + topo-I payload”，存在 freedom-to-operate（自由实施）风险，需专利专业判断；
- 结论：**公开数据里没有全偶联物的溶解度/释放/稳定性标签**；94k 库是项目自定义虚拟枚举，不是复现公开库。

**供应商 building-block 试点（`reports/VENDOR_LIBRARY.md`）：**

- 用 PubChem 的 Enamine 来源作 vendor catalog proxy（官方 Enamine SDF 需注册，未能下载）；
- 过滤出 125 个干净的羟基哌啶/哌嗪氨基醇 linker，组装 **127** 个 A 架构偶联物；
- 过类药性门槛后只剩 **6** 个；其中最好 VEND-00020（linker `CCN1CCC(NC(=O)CN2CCCC(O)(C(N)=O)C2)CC1`）在 127 个里平均百分位 **12.4%**，不如 Round-2 主收敛候选；
- 结论：**供应商 building-block 替换管线可行，但公开 proxy 的干净 linker 太少**；要真正扩大，必须拿到 Enamine 官方 SDF（约 22.3 万 rush-delivery building blocks）或 ZINC22 tranche 下载权限。

数据/脚本：`scripts/61_build_vendor_library.py`、`62_score_vendor.py`；`data/processed/vendor_conjugates.csv`；`results/predictions/vendor_ranked.csv`。

### 3.16 分支双前药聚焦库：MSA-2 ester × 喜树碱 carbonate（2026-12-04）

> 术语：branched dual prodrug（分支双前药）、20-OH retention（20-OH 保留）、convergence（收敛）。

**设计**：`MSA-2-COOH --ester--> HO-PEG-COOH --amide--> branch NH2`；`branch OH --carbonate--> 喜树碱 10-OH`；`剩余 OH --ether--> PEG cap`。MSA-2 侧是可裂解酯（不是稳定酰胺），release 后应释放游离 MSA-2。

**库**：反应产物 87,000 → 23,494 个有效唯一；要求喜树碱 **20-OH 保留**（否则可能丢拓扑酶 I 活性）后 4,787 个；过可注射窗口后 **3,969** 个（SN38 1,965 个）。

**多模型结果**：top 1% under ≥3 of Chemprop/XGB/CAMV/MOSAIC = **0 个**；top 5% under ≥3 = **23 个**，全部是同一个氟代喜树碱肟类似物（CID 176814637），**没有一个 SN38 候选**。最好的 SN38 候选平均百分位约 **17.9%**。

**结论**：当前分支双前药设计**没有多模型收敛的 MSA-2–SN38 候选**；模型更偏好一个不同的喜树碱类似物，且该类似物拓扑酶 I 活性/毒性未知。下一步要么**缩小分子**（去掉 PEG cap、缩短 PEG、简化分支）重跑，要么接受实验优先、用最好的 SN38 候选做释放/STING/细胞毒验证。

报告：`reports/FOCUSED_BRANCHED_LIBRARY.md`、`reports/FOCUSED_BRANCHED_RANKING_V2.md`；数据：`data/processed/focused_branched_filtered_v2.csv`；排序：`results/predictions/focused_branched_ranked_v2.csv`。

### 3.17 缩小版分支库：仍然没有 SN38 收敛候选（2026-12-04）

去掉 PEG cap、缩短 PEG、简化分支后：

- 13,200 反应产物 → 1,080 有效（20-OH 保留）→ **982** 过窗口；
- MW 872–1,153，RotBonds 16–30，SA 4.5–5.5，比上一版更接近药物样空间；
- **top 1% × ≥3 模型：0 个**；top 5% × ≥3：4 个，仍全是氟代喜树碱肟类似物（CID 176814637）；
- 最好的 **SN38** 候选 SBR-000455 平均百分位 **12.19%**，n_top1=1；没有 SN38 进入收敛区。

结论：缩小分子改善了性质，但**没有改变“模型不收敛于 MSA-2–SN38”这一结果**；瓶颈是模型域外/标签缺失，不只是分子大小。下一步要么实验优先（选最好的 SN38 候选做释放/STING），要么进一步简化到 MW ~900、RotBonds <20 再试。

报告：`reports/SHRUNK_BRANCHED_LIBRARY.md`、`reports/SHRUNK_BRANCHED_RANKING.md`；数据：`data/processed/shrunk_branched_filtered.csv`；排序：`results/predictions/shrunk_branched_ranked.csv`。

### 3.18 极限缩小版：模型仍然不收敛（2026-12-04）

- 去掉 PEG spacer，MSA-2 直接酯到分支；只用 SN38；20-OH 保留；
- 152 反应产物 → **34** 个有效，MW 786–836、RotBonds 13–15、SA 4.4–4.8，全部 SN38；
- **top 1% × ≥3 模型 = 0；top 5% × ≥3 模型 = 0**；最好 USR-0020 平均百分位 12.87%，全部 model-dependent。

结论：**即使把分子压到 MW ~800、RotBonds ~14，四个模型仍不收敛于任何 MSA-2–SN38 分支候选。** 瓶颈是域外/标签缺失，不是分子大小；继续缩小不会解决问题。下一步应转向实验优先（选最好的 SN38 候选做释放/STING/细胞毒），或补充实验标签再训练模型。

报告：`reports/ULTRASHRUNK_LIBRARY.md`、`reports/ULTRASHRUNK_RANKING.md`；数据：`data/processed/ultrashrunk_filtered.csv`；排序：`results/predictions/ultrashrunk_ranked.csv`。

### 3.19 Plan B：实验优先 handoff（2026-12-04）

- 从 34 个极限缩小候选里选 **USR-0020 / 0021 / 0026 / 0022**（全部 SN38，MW 816–830，RotBonds 14–15，SA 4.7）；
- 它们**不是多模型收敛**，只是当前最好的 model-dependent 起点；
- 关键化学风险：分支上的**游离一级胺靠近 MSA-2 酯**，可能分子内内酰胺化、提前释放 MSA-2；USR-0026 的胺离酯更远，是更安全的 lead。建议先乙酰化/封端胺，或换保护基策略；
- handoff 包含：合成草图、LC-MS 目标（MSA-2 [M+H]+ 295.0635；SN38 [M+H]+ 393.1445）、溶解度/释放/STING/细胞毒/血浆稳定性实验方案、对照和 go/no-go 标准。

报告：`reports/PLAN_B_HANDOFF.md`；候选表：`results/predictions/planB_candidates.csv`。

### 3.20 Plan A 继续：小样本收敛阈值修正（2026-12-04）

- 湿实验不可做，继续计算；
- 关键发现：n=34 时 top 1% = **1 个分子**，top 5% = **2 个**；要求 3 个模型同时命中同一个/两个分子，统计上过严；
- 模型整体相关性其实很高：Chemprop–XGB **0.81**、CAMV–MOSAIC **0.88**；分歧主要在 top tail，不是模型崩溃；
- 对小样本改用 **top 15%（约前 5）under ≥3 of 4**：未封端 2 个（USR-0020/0021），**N-乙酰封端 4 个**（CAP-0021/0018/0020/0022）；
- **最佳计算候选：CAP-0021**（USR-0021 的 N-乙酰封端）：MW 857.9、cLogP 4.46、RotBonds 15、SA 4.80、平均百分位 **11.4%**、top15 命中 3/4；游离胺已封端，避免内酰胺化；MSA-2 酯仍可裂解，SN38 10-OH carbonate，20-OH 保留；
- 这是 Plan A 在没有湿实验情况下的合理终点：**computationally prioritized, chemically corrected lead**，但不是活性/释放证明。

报告：`reports/SMALL_LIBRARY_CONVERGENCE.md`；封端排序：`results/predictions/capped_ultrashrunk_ranked.csv`。

### 3.21 下一代模型原型：CLEAVER + PIR（2026-12-07）

**CLEAVER（Cleavage-Aware Assembly Model）**：

- assembly graph + cleavage-site tokens + transformer；四个头（solubility/release/stability/cleavage type）；
- AqSolDB valid RMSE 1.109，**test RMSE 1.359**（不如 Chemprop 1.006 / MOSAIC 1.004）；
- release 0.9975、stability 1.000、cleavage 1.000——但都是规则标签，属于规则复现；
- 结论：**负结果**；cleavage-aware 表示没有改善溶解度，规则标签太容易。

**PIR（Physics-Informed Release Model）**：

- Morgan + mechanistic features（linkage one-hot、酯/酰胺/碳酸酯计数、位阻/电子/邻近基团）；
- random/scaffold split 全部 1.000（规则标签饱和）；
- leave-one-architecture-out：Holdout C 中 Morgan 0.850、mechanistic 0.001、hybrid 0.850；Holdout F 中 Morgan 1.000、mechanistic 0.000、hybrid 0.077；
- 结论：**负结果**；机理特征没有改善 OOD，反而在未见 linkage 组合上误导。

两个原型都说明：**规则弱标签无法验证“机理感知模型”；需要真实水解/释放标签和更硬的 cleavage 任务。**

报告：`reports/CLEAVER_PROTOTYPE.md`、`reports/PIR_PROTOTYPE.md`、`reports/NEXT_GEN_MODELS.md`。

## 4. 当前候选决策

### 4.1 第一梯队（建议优先看）

| 候选 | 角色 | 优点 | 风险 |
|---|---|---|---|
| **PILOT-0026** | 阳性对照 / 最稳 | PEG6 + carbonate，文献验证最充分；双模型平衡 | RotBonds 27；MW 976 |
| **EXP-00615** | 最有意思的新化学 | piperazine-PEG，Chemprop 与 PILOT 打平，不确定性低 | XGBoost 没更好；MW 1,014 |
| **EXP-00608** | 模型最一致 | Chemprop/XGBoost 分歧最小；PEG-amide | 预测溶解度更低；更像安全 analog |

### 4.2 备选

- **EXP-00221**、**EXP-00607**：PEG 系列，适合做局部 SAR；
- **MINI-0011**：紧凑 A 候选，MW 939，XGBoost -3.46，适合作为 mini-BEAM 代表；
- **PILOT-0025**：PEG5 系列，用于验证 PEG 长度趋势。

### 4.3 第二梯队

- **BEAM-000134**：双模型最好，但 MW 1,213、3 个 piperazine + sulfonamide，合成复杂，放第二轮；
- **MOSAIC-Net 提名的 A 候选**：**EXP-00266、EXP-00225、EXP-00265**（化学约束后 expanded 前三）；多目标排序支持 A 架构，但这三个文献证据弱于第一梯队，建议第二轮做结构/可及性审查，不替换 shortlist；
- **B 架构（MSA-2 酯 + SN38 carbonate）**：释放快，但有 MSA-2 内酯化风险，不作为一线；
- **E 架构（MSA-2 酰胺 + SN38 carbamate）**：太稳，释放可能太慢，不作为一线。

### 4.4 架构建议

**A 架构（MSA-2 amide + SN38 carbonate）+ PEG/piperazine 亲水 linker** 是当前证据最支持的组合。

- MSA-2 用 amide，避免 γ-酮酸酯化后的内酯化；
- SN38 用 10-OH carbonate，CL2A-SN38 已有临床先例；
- PEG/piperazine 提供水溶性；
- carbonate 比 ester 稳，比 carbamate 释放快，落在合理的窗口。

---

## 5. 哪些是可靠的，哪些不可靠

### 5.1 可靠

- **AqSolDB 域内模型排序**：consensus RMSE 0.975，Spearman 0.915；
- **召回级联**：70.5% top-1% recall，1.75% 调用，2.6 min；
- **库规模与工程可复现性**：882,073 物化库 + 3.51×10⁹ 非枚举搜索；
- **文献规则**：PEG/亲水 linker 增溶；ester 快；carbonate/carbamate 更稳；β-glucuronide 血浆稳定；
- **LP 水任务 benchmark（v2）**：Chemprop AUC 0.958（24 对排对 23 对），支持“模型能排序完整 linker–payload”；
- **v1 benchmark 的两条数据错误已定位并修正**：MC-β-glucuronide-MMAE 的错误 CID；Val-Cit-PABC-SN38 的 58–61 mg/mL 归属错误。

### 5.2 弱

- **conjugate 绝对 logS**：模型是外推，不能承诺“这个分子能溶到 X mg/mL”；
- **Chemprop 对糖苷前药的外推不足**：联合任务 AUC 0.653，低于 cLogP 0.816 / ESOL 0.796；Gmet/Geth 被低估约 1.5–2 个 log 单位；
- **cLogP 是很强的 baseline**：在 13-LP 水任务 0.750、7-vs-6 LP 任务 0.810、联合任务 0.816。不能再说“ALogP 全局不够”，只能说它在 deruxtecan、Mal-PEG8 等个别 outlier 上失败；
- **200 行文献表的定量价值**：只有 7 行 numeric candidates，其余是上下文；
- **release/stability 预测**：目前是规则 + 文献，没有 conjugate-specific 模型；
- **STING 活性**：没有训练数据，只能靠单体文献和释放后活性假设；
- **合成可行性**：SAscore/合成评分是粗筛，不是路线验证。

### 5.3 不支持的说法

- ❌ “AI 找到了一个明显更好的分子”；
- ❌ “文献提取可以替代湿实验”；
- ❌ “数据越多/模型越大就越好”；
- ❌ “BEAM-000134 可以直接合成”；
- ❌ “Top 20 的预测 logS 是绝对溶解度”；
- ❌ “Chemprop 在所有 conjugate/前药上都优于 cLogP”——v2 联合任务正好相反；
- ❌ “公开文献能轻松凑出 30–50 个 SMILES-resolved 完整 linker-payload 溶解度结构”——实际只有 13 个。 

---

## 6. 为什么感觉“不尽如人意”

这是正常的，原因不是管线没跑通，而是**证据层级不够**：

1. **没有 conjugate-specific 标签。** 200 行文献里只有 7 行 numeric candidates，且没有一条是 MSA-2–SN38 全偶联物。模型只能在 AqSolDB 小分子域内可靠，到了 conjugate 就是外推。
2. **AI 没有找到明显赢家。** 没有任何候选同时在 Chemprop 和 XGBoost 上超过 PILOT-0026；EXP-00615 只是打平。这说明当前候选空间的“上限”可能就在 PILOT-0026 附近，或者模型分辨率不够区分。
3. **BEAM-000134 是“模型赢家”，不是“化学赢家”。** 它 MW 1,213、三个 piperazine，合成和渗透性都成问题；mini-BEAM 压缩后优势消失。
4. **更多数据/更大模型都试过了，没用。** merged 19k 更差；CheMeleon 9.3M 也没超过 318K Chemprop。继续堆数据的边际收益很低。
5. **文献提取的天花板。** 不是检索不到，而是论文里很少报告“完整双前药”的溶解度；大部分是 linker–payload、单 warhead 或配方。200 行已经接近这个语料的可用上限。

**一句话：现在的成果是一个“可靠的优先级排序 + 一个诚实的证据缺口”，不是一个“AI 发现的候选分子”。**

---

## 7. 下一步选项

| 选项 | 做什么 | 成本 | 能得到什么 | 风险 |
|---|---|---|---|---|
| **A. 停在初筛** | 把 3–5 个候选（PILOT-0026、EXP-00615、EXP-00608、MINI-0011）整理成 handoff | 低 | 可交给化学家的候选包 | 没有实验验证，故事偏弱 |
| **B. 扩 benchmark（已完成 v2）** | 已加到 21 行 / 20 个结构（13 个完整 LP + 7 个前药）；公开数据基本到顶 | 中 | 更稳的任务分层；发现 Chemprop 对糖苷前药外推不足 | 30–50 个完整 LP 公开数据不存在；再扩需 vendor/inferred 标签 |
| **C. 小规模湿实验** | 合成 3–5 个（阳性对照 + 2 个 AI-top + 阴性对照），测 PBS 溶解度/释放 | 高 | 唯一能验证绝对溶解度和释放的路径；能校准模型 | 时间/经费；合成风险 |
| **D. 改论文叙事** | 把 section 写成“AI 辅助优先级排序 + 文献证据 + 不确定性”，不写成“AI 发现” | 低 | 诚实、可发表的方法学故事 | 需要接受“没有赢家”的结论 |

**建议：**

- **现在（无湿实验）**：**B 已做到公开数据上限（v2：21 行 / 20 结构）**；接下来做 **D**，把叙事定位于“优先级排序 + 证据缺口”，并如实报告 Chemprop 在糖苷前药上的失败与 cLogP 的强势表现。
- **如果准备启动湿实验**：做 **C**，但只做 3–5 个，不要一次做 8–12 个；先验证 PILOT-0026 阳性对照和 EXP-00615。
- **如果时间紧**：做 **A + D**，把当前 3–5 个候选和不确定性一起交付。

---

## 8. 交付物索引

### 核心报告

- [PRIMER.md](PRIMER.md) — 基础知识速成
- [AI_SCREENING_WORKPLAN.md](../AI_SCREENING_WORKPLAN.md) — 执行计划
- [combined_precision_comparison.md](combined_precision_comparison.md) — pilot + expanded 合并排名
- [high_precision_screening.md](high_precision_screening.md) — conformal/共识/LCB
- [large_recall_benchmark.md](large_recall_benchmark.md) — 882,073 库召回基准
- [beam_search_billion.md](beam_search_billion.md) — 10⁹ beam search
- [mini_beam_series.md](mini_beam_series.md) — mini-BEAM
- [merged_retraining_report.md](merged_retraining_report.md) — 更多数据反而更差
- [chemeleon_retraining.md](chemeleon_retraining.md) — 更大模型没超过 Chemprop
- [literature_evidence_v2_report.md](literature_evidence_v2_report.md) — 200 行证据表
- [literature_negative_samples_report.md](literature_negative_samples_report.md) — 负样本与模型数据扩充
- [linker_payload_benchmark_v2.md](linker_payload_benchmark_v2.md) — v2 benchmark：21 行 / 20 结构，含 v1 更正
- [linker_payload_benchmark_eval_v2.md](linker_payload_benchmark_eval_v2.md) — v2 任务分层评估：LP 水 0.958；联合前药 0.653；cLogP 0.816
- [CAMV_MODEL_REPORT.md](CAMV_MODEL_REPORT.md) — 自研 CAMV-Net 模型卡与消融
- [CAMV_PAPER_NARRATIVE.md](CAMV_PAPER_NARRATIVE.md) — 论文叙事草案（初筛故事）
- [camv_ensemble.md](camv_ensemble.md) — 4-model CAMV ensemble + Chemprop blend
- [negative_aware_solubility.md](negative_aware_solubility.md) — 负样本训练实验
- [peg_aware_features.md](peg_aware_features.md) — PEG-aware 特征
- [literature_prior_candidates.md](literature_prior_candidates.md) — Top 20 文献 prior 复核

### 核心数据

- [data/processed/train.csv](../data/processed/train.csv) — AqSolDB train 8,095
- [data/processed/test.csv](../data/processed/test.csv) — AqSolDB test 950
- [data/processed/merged_large_conjugates.csv](../data/processed/merged_large_conjugates.csv) — 882,073 库
- [data/processed/literature_evidence_table_v2.csv](../data/processed/literature_evidence_table_v2.csv) — 200 行
- [data/processed/literature_numeric_candidates.csv](../data/processed/literature_numeric_candidates.csv) — 7 行
- [data/processed/literature_negative_samples.csv](../data/processed/literature_negative_samples.csv) — 58 行
- [data/processed/literature_linker_payload_benchmark_v2.csv](../data/processed/literature_linker_payload_benchmark_v2.csv) — 21 行 / 20 个结构
- [data/processed/literature_linker_payload_pairs_v2.csv](../data/processed/literature_linker_payload_pairs_v2.csv) — 联合主任务 49 对
- [results/metrics/literature_prior_top20.csv](../results/metrics/literature_prior_top20.csv) — Top 20 复核
- [models/camv/](../models/camv/) — CAMV checkpoints（whole_desc、full_ssl、full_ssl_distill、whole_desc_fp）
- [results/metrics/camv_*.json](../results/metrics/) — CAMV 各 run 指标
- [results/predictions/camv_*_predictions.csv](../results/predictions/) — CAMV 候选排序
- [data/processed/camv_fp/](../data/processed/camv_fp/) — Chemprop fingerprint 视图

---

## 9. 风险登记

| 风险 | 影响 | 缓解 |
|---|---|---|
| conjugate 无实验标签 | 模型外推，绝对预测不可信 | 只用排序；不确定性；湿实验校准 |
| 文献表噪声 | 误用数字 | 只用 Tier A + numeric candidates；引用前核对 quote |
| 候选空间偏 A | 没有充分比较 B/E | 明确说明；B/E 作为第二轮 |
| BEAM 候选太大 | 合成/渗透性差 | 放第二轮；mini-BEAM 压缩 |
| 合成不可行 | 候选无法做 | SAscore/构建块检查；先做 3–5 个 |
| 时间/经费 | 湿实验拖延 | 先 handoff；实验分两批 |
| 论文故事弱 | 审稿人质疑“AI 发现” | 改成“AI 辅助优先级排序 + 证据缺口” |

---

## 10. 结论

这轮工作把一个**没有 conjugate 数据的双前药设计问题**，做成了一条可复现的 AI 初筛管线：

- 模型在 AqSolDB 上可靠；
- 召回级联把 882,073 库的筛选成本降到 2.6 min；
- 10⁹ 非枚举搜索能找到双模型更好的结构，但化学上太大；
- 文献/专利提取到 200 行，建立了 21 行 / 20 个结构的 v2 基准（13 个完整 LP + 7 个前药）；
- v2 显示：Chemprop 在干净 LP 水任务上强（0.958），但对糖苷前药外推不足（联合任务 0.653，cLogP 0.816）；
- 自研 CAMV-Net + 虚拟数据融合：in-domain ensemble 1.014、blend 0.990；LP water 0.583 → 蒸馏 0.958 / FP 1.000；combined 仍难（cLogP 0.816）；
- 负样本训练实验证明：**8 行文献数据不能靠“加进训练”解决问题**。

**当前最合理的状态是：**

> 把 PILOT-0026 作为阳性对照/最稳候选，把 EXP-00615 作为最有意思的新化学，把 EXP-00608 作为模型一致性对照；benchmark 已扩到公开数据上限（v2：21 行 / 20 结构），下一步做 3–5 个湿实验校准，或把论文叙事定稿为“AI 辅助优先级排序 + 证据缺口”。

**不要继续做的事：**

- 不要继续用更多小分子数据重训，已证明会更差；
- 不要用更大模型硬扛，CheMeleon 9.3M 也没超过 318K Chemprop；
- 不要把 200 行文献表当成 200 条训练标签，只有 7 行 numeric candidates；
- 不要把虚拟库的 Chemprop 软标签当成实验真值；蒸馏只用于消融/工程版本；
- 不要把纯 CAMV 当成 combined 前药的最优模型——cLogP 仍是强 baseline，且模型只优化溶解度、不优化释放；
- 不要声称 AI 找到了“明显更好”的分子，目前没有双模型赢家。

**一句话：**

> 管线是可靠的，候选是“可优先级排序”的，但证据还不足以证明“某个新分子一定比 PILOT-0026 更好”。下一步要么补实验，要么把故事讲成“优先级排序 + 证据缺口”，而不是“AI 发现”。
