# 从 10^6 到 10^2：双药偶联物的召回–精排筛选

**文献调研 + 方法设计 + 原型验证**  
日期：2026-12-01

> **后续更新（precision-first）**：如果目标是“湿实验前尽量保证候选正确”，请看 `reports/high_precision_screening.md`。那里把目标从 recall 改成 precision + calibrated confidence，加入了 conformal prediction、多模型共识、保守 LCB 和校准批次。

---

## 0. 一句话结论

> **在 conjugate / linker 这个领域，实验数据普遍只有 10^1–10^3 条，不是我们一家数据少；**
> **真正大规模的工作（10^8–10^11）靠的是“廉价召回 + 昂贵精排 + 小规模湿实验验证”的级联，而不是一个端到端大模型。**
> **我们提出的 ConjRec 原型已经在 8,214 个 conjugate 上验证：用 1%–5% 的 oracle 标签做蒸馏，可以在 1% 预算下召回 35%–45% 的 oracle top-1%，在 10% 预算下召回 73%–82%。**

---

## 1. 文献调研：别人怎么做、数据量多大

### 1.1 偶联物 / linker / ADC 领域

| 工作 | 任务 | 数据量 | 方法 | 对我们的启示 |
|---|---|---|---|---|
| **MolT5-Linker**（J. Chem. Inf. Model. 2026） | ADC linker 生成 | **749 条 ADC 记录**；501 个唯一 antibody–payload 对；198 个抗体、128 个 payload、181 个 linker | MolT5 + GAT 连接位点注意力；4× SMILES 随机化增强 | 这个领域“很大”的数据集也不到 1,000 条；靠预训练 + 增强 |
| **ADCNet**（Brief. Bioinform. 2025） | ADC 活性预测 | **435 个 ADC**；154 个抗体、82 个 linker、71 个 payload | GNN/MLP 融合抗体、linker、payload 特征 | 公共 ADC 数据是“几百”，不是“几百万” |
| **PROTAC-TS**（JACS Au 2026） | PROTAC linker 生成 | **43 个 Caco-2 渗透性化合物**；2,749 个 linker | ChemTSv2 + TabPFN 渗透性预测 + 适用域过滤 | 43 个标签也能训出局部有用的模型，但要加适用域 |
| **PROTAC permeability challenge**（arXiv 2026） | 渗透性预测 | 43 → **87 个化合物** | Ridge / TabPFN；LLM + OCR 从文献提取 | 域内 R²=0.67，域外 ρ=0.12；**数据组成比数据量更重要** |
| **PayloadGenX**（Comput. Biol. Chem. 2025） | ADC payload 设计 | 9 亿虚拟分子 → 9,000 万（RO5）→ 1,000 docking → **5 个实验验证** | 多级虚拟筛选级联 | 大库 + 级联 + 小规模验证，是可行范式 |
| **Debiopharm × NetTargets**（2025–2026） | 双 payload ADC 配对 | “millions of compound combinations” | 深度神经网络 + 多组学 + digital twin | 工业界用海量虚拟组合 + 专有数据 |
| **双 payload ADC 临床**（2025–2026） | KH815、IBI3020 | 各 1 个 Phase I | 双 linker / 双 payload | 领域很新，尚无获批双 payload ADC |

**关键发现 1：数据量小是常态。**  
MolT5-Linker 749 条、ADCNet 435 条、PROTAC-TS 43 条。我们的 207 个 pilot conjugate、8,214 个扩展库，在这个领域里**不算少**；我们的 22,901 个小分子溶解度数据，反而算“多”，只是**不在 conjugate 的化学空间里**。

**关键发现 2：数据来源主要是“公共库 + 文献/专利 + 小规模湿实验”。**  
- 公共库：ADCdb（6,572 个 ADC）、PROTAC-DB 3.0（2,753 个 linker）、ChEMBL、BindingDB。
- 文献/专利：人工或 LLM + OCR 提取结构、溶解度、释放、活性。
- 湿实验：只做 5–50 个关键化合物，用来校准/验证，而不是从头训练。
- 增强：SMILES 随机化、类似物枚举、多任务/迁移学习。
- 主动学习：选信息量最大的下一批，减少实验次数。

**关键发现 3：数据相关性 > 数据量。**  
PROTAC 渗透性模型在 PROTAC-DB 3.0 内部 R²=0.67，换到新化学空间后 Spearman 只有 0.12。我们的 conjugate 与 AqSolDB 训练集 **0% 的 Tanimoto > 0.3**，这解释了 ChemBERTa-2 为什么输给 Chemprop：不是模型不够深，而是**训练域不对**。

---

### 1.2 超大规模虚拟筛选：召回 + 精排已经是成熟范式

| 工作 | 规模 | 召回/结果 | 成本 |
|---|---|---|---|
| **Deep Docking**（ACS Cent. Sci. 2020；Nat. Protoc. 2022） | 13.6 亿 ZINC15 | 最高 **100×** 数据缩减；用户可设 recall 阈值 | 1–2 周 HPC |
| **HASTEN**（J. Chem. Inf. Model. 2023） | 15.6 亿 Enamine REAL | 只 docking **1%**，召回 **90%** 的 true top-1,000 | docking 成本降 99% |
| **RAD**（J. Chem. Inf. Model. 2024；bioRxiv 2025） | 13 亿 | 只打分 **1%**，召回 **84%** 的 top-0.01%；1 亿规模下 10% 预算召回 95% | HNSW + Morgan；Chemprop 代理比 docking 快 ~200× |
| **SpaceHASTEN**（J. Chem. Inf. Model. 2025） | 480 亿（非枚举） | 只 docking ~300 万，PYRD 找到 38,149 个 hit（随机预期 ~6 个） | 相似性搜索 + Chemprop |
| **V-SYNTHES2**（npj Drug Discovery 2026） | 360 亿 / 1,730 亿 | 实际 docking 380 万；CACHE 命中率 8% vs 领域平均 2.3% | ~$380/次 |
| **PayloadGenX**（2025） | 9 亿 | 5 个实验验证的微管抑制剂 | 多级过滤 + docking + ADMET |

**关键发现 4：大规模筛选的核心指标是 Recall@K，不是 RMSE。**  
这些工作不追求“预测得多准”，而是追求“**在只算一小部分的情况下，把真正靠前的分子捞回来**”。常用指标：
- **Recall@K**：oracle top-K 中被召回的比例。
- **EF@K**：Recall@K / 随机期望。
- **成本**：实际调用昂贵模型的比例。

**关键发现 5：最有效的召回模型，是在 oracle 分数上蒸馏出来的。**  
Deep Docking / HASTEN / RAD 都是：先在库的一个小随机子集上跑昂贵模型 → 用这些分数训练一个廉价代理 → 用代理召回全库 → 只对召回部分跑昂贵模型。  
这比“用一个小分子溶解度模型直接预测 conjugate”靠谱得多，因为代理学的是**当前库、当前 oracle 的排序**，而不是另一个化学空间。

---

### 1.3 溶解度小数据：我们的 ChemBERTa 结果并不意外

| 工作 | 数据量 | 结论 |
|---|---|---|
| **ESOL**（Delaney 2004） | 1,128 | 经典小基准 |
| **AqSolDB**（Sci. Data 2019） | 9,982 | 标准基准；多来源、条件不一致 |
| **CASR-1**（Adv. Sci. 2025） | 19,942 | 目前最大的 curated drug-like 水溶解度集 |
| **BigSolDB 2.1**（2024） | 112,465 条测量 / 1,525 个化合物 | 绝大多数是有机溶剂；水相室温只有 ~716 个 |
| **Low-data benchmark**（2026） | ESOL 1,128 | scaffold split 下，描述符 + MLP 优于 GCN；低数据时“归纳偏置”比“表示学习”重要 |
| **Goldilocks**（Commun. Chem. 2024） | 不同规模 | <50 个用 few-shot；50–240 个用 transformer；>240 个 classical ML 更稳 |
| **Chemprop transfer**（2026） | 821 内部 / 117 公共 | 预训练 + 全量微调 + 多任务有效；冻结 encoder 反而差 |
| **我们的 ChemBERTa-2** | 8,095 train | test RMSE **1.335** vs Chemprop **1.022**；和文献一致：小数据下 transformer 不占优 |

**关键发现 6：不是“模型越大越好”，而是“数据域 + 归纳偏置 + 迁移策略”决定上限。**  
我们的 Chemprop（318K 参数）比 ChemBERTa-2（3.4M 参数）好，不是偶然；在这个数据规模下，D-MPNN 的化学归纳偏置更合适。

---

## 2. 对我们项目的启示：数据到底缺什么

### 2.1 我们的数据位置

| 数据 | 规模 | 与 conjugate 的关系 |
|---|---:|---|
| AqSolDB | 9,980 | 小分子；MW 中位数 222 |
| 合并溶解度数据 | 22,901 unique | 仍以 MW 274 为主；p95 551 |
| Pilot conjugate 库 | 207 | MW 726–977；**0% Tanimoto > 0.3** 到 AqSolDB |
| 扩展 conjugate 库（本次） | **8,214** | MW 768–1,021；6 种 architecture |
| 实验 conjugate 溶解度 | **0** | 这是真正的缺口 |

### 2.2 该补什么数据

优先级从高到低：

1. **20–50 个 conjugate 的实验溶解度/释放**（PBS pH 7.4，同一终点）。
   - 用途：校准、验证 rank correlation、给主动学习提供标签。
   - 不需要 10^5；20–50 个就能看出趋势。
2. **文献/专利中的 conjugate / linker-payload 数据**（50–200 条）。
   - 用途：域内预训练/校准，不是从头训练大模型。
   - 来源：ADCdb、PROTAC-DB、MSA-2 前药、SN38 偶联物、ADC linker 论文。
3. **公共小分子溶解度**（22,901）。
   - 用途：预训练表示、作为先验；对 conjugate 只做排序参考。
4. **弱标签/伪标签**。
   - 用途：release 规则、合成可行性、PAINS/反应性过滤；不需要实验。
5. **主动学习**。
   - 用途：每一轮选“不确定性高 + 多样性好”的 5–10 个，最大化每次实验的信息量。

### 2.3 需要多少标签？

| 目的 | 标签量 | 依据 |
|---|---:|---|
| 校准/排序验证 | **20–50** | 小数据 rank correlation；不需要拟合复杂模型 |
| Oracle 蒸馏 | **库的 1%–5%**（8k 库 = 82–411 个） | 本次原型：1% seed 已能召回 35% top-1% |
| Transformer 微调 | 50–240 | Goldilocks 区间 |
| Classical ML / 描述符 | >240 | 更稳 |
| 从头训练 deep model | 不现实 | 没有公开 conjugate 数据集 |

---

## 3. 方法设计：ConjRec（Conjugate Recall–Rank）

### 3.1 问题定义

给定一个组合 conjugate 库 \(\mathcal{L}=\{c_i\}_{i=1}^{N}\)，\(N\) 可以是 \(10^6\)–\(10^9\)。  
每个 conjugate 由 **warhead A（MSA-2）+ linker + warhead B（SN38）+ 连接化学**组成。

我们有一个昂贵的 oracle：
\[
O(c) = [\text{solubility}(c), \text{release}(c), \text{activity}(c), \text{synthesizability}(c)]
\]
以及一个多目标效用 \(U(O(c))\)。

目标：选一个子集 \(S\subset\mathcal{L}\)，\(|S|=M\ll N\)，使得
\[
\text{Recall@K} = \frac{|S \cap \text{TopK}_U(\mathcal{L})|}{K}
\]
尽可能高，同时 \(M\) 尽可能小。

### 3.2 总体架构

```
Stage 0  组合枚举
         warheads × linker × attachment × architecture
         10^6 – 10^9 虚拟 conjugate
                    │
                    ▼
Stage 1  召回（cheap, high recall）
         ┌──────────────┬──────────────┬──────────────┬──────────────┐
         │ 可行性/硬过滤 │ 规则/物化性质 │ 相似性召回   │ 蒸馏代理召回 │
         │ reaction SMARTS│ TPSA/release │ pilot/lit    │ XGBoost/RF   │
         └──────────────┴──────────────┴──────────────┴──────────────┘
                    │  多通道融合（RRF / 学习权重 / 多样性）
                    ▼
         10^4 – 10^5 shortlist
                    │
                    ▼
Stage 2  精排（expensive, high precision）
         Chemprop ensemble + release + synth + uncertainty
         Pareto / desirability / pairwise LTR
                    ▼
         10^2 ranked candidates
                    │
                    ▼
Stage 3  重排（business rules）
         合成路线、构建块可购、专利/文献新颖性、成本、阳性对照
                    ▼
         10–20 合成候选
                    │
                    ▼
Stage 4  湿实验反馈
         20–50 个测溶解度/释放/STING/细胞毒
         → 校准 → 主动学习 → 下一轮
```

### 3.3 Stage 0：组合枚举

- **模块化**：warhead A、warhead B、linker、连接位点、architecture。
- **反应 SMARTS**：酰胺、酯、碳酸酯、氨基甲酸酯、点击、二硫键、β-葡萄糖醛酸等。
- **硬约束**：
  - 产物价态合法、单片段、core 保留。
  - SN38 20-OH 内酯不被破坏。
  - MSA-2 噻吩 core 保留；γ-酮酸酯的 lactonization 风险标记。
  - MW 600–1,500；RotBonds ≤ 30；HBD/HBA 合理。
  - 构建块可购/可合成。
- **输出**：每个分子带 `warhead_A`、`linker`、`warhead_B`、`architecture`、`attachment` 元数据，供模块级召回使用。

### 3.4 Stage 1：多通道召回

#### R1 可行性/硬过滤
反应可行性 + 化学稳定性 + 物化窗口。目标是去掉“明显做不出来/明显不合格”的分子，不追求精确排序。

#### R2 规则/物化性质通道
用可解释的 cheap score：
\[
S_{\text{rules}} = w_1 z(\text{TPSA}) + w_2 z(\text{synth}) + w_3 z(\text{release}) + w_4 z(-\text{cLogP})
\]
本次原型权重：0.40 / 0.30 / 0.20 / 0.10。  
这个通道在冷启动时最强，因为它直接编码了“亲水、可释放、可合成”的先验。

#### R3 相似性召回
- **whole-molecule**：Morgan fingerprint 到已知 conjugate（pilot/文献/专利）。
- **module-level**：linker-only fingerprint、warhead-only fingerprint。
- **为什么模块级重要**：所有 conjugate 共享同一个 MSA-2/SN38，whole-molecule 相似性会被 warhead 主导；linker 才是变量。
- **注意**：本次原型显示，相似性召回对 oracle top-K 很弱（0–21%），因为“好”的 conjugate 不一定靠近 pilot。它更适合做**新颖性/多样性**，不适合做唯一召回通道。

#### R4 蒸馏代理召回（核心）
这是 Deep Docking / HASTEN / RAD 的做法，也是本次原型最有效的方法：

1. 从库里随机抽 **1%–5%** 作为 seed。
2. 只对 seed 跑昂贵 oracle（Chemprop ensemble）。
3. 用 seed 的 `(cheap descriptors → oracle score)` 训练 XGBoost/RF。
4. 用代理给剩余 95%–99% 打分，取 top-K。
5. 只对 top-K 跑昂贵 oracle 精排。

**关键**：代理学的是**当前库、当前 oracle 的排序**，不是另一个化学空间。  
本次原型：1% seed（82 个 oracle 标签）→ top-1% recall **34.8%**；5% seed（411 个）→ **45.4%**；20% seed（1,643 个）→ **66.7%**。  
如果库是 10^6，1% seed = 10^4 个 oracle 标签，代理会更强；按 1,643 个标签的趋势，top-1% recall 有望到 60%–70%。

#### R5 多样性召回
按 linker scaffold / architecture / 化学型分组，每组取 top。  
作用：防止 top-K 全部落在同一个 linker family；保证 B（ester+carbonate）、E（amide+carbamate）等不同 release 机制都有代表。  
本次原型：diversity 通道的 top-K recall 较低（14.6%–28.3%），但它是**组合多样性**通道，不是 top-K 最大化通道。

#### 融合策略
- **RRF**：\(\text{RRF}(c)=\sum_j w_j/(60+\text{rank}_j(c))\)。
- **Union**：每个通道取 top-K/4，合并后按 hybrid score 排序。
- **学习权重**：有湿实验标签后，用 LambdaMART / pairwise LTR 学习通道权重。
- **本次原型的教训**：固定权重的 RRF/union 在冷启动时**不如最好的单通道（rules）**；通道之间相关性高、弱通道会拖后腿。  
  → 正式方法应该用**验证集学习权重**，或者以蒸馏代理为主、规则为辅。

### 3.5 Stage 2：精排

输入：召回后的 10^4–10^5。

| 目标 | 模型/规则 | 输出 |
|---|---|---|
| 溶解度 | Chemprop 5-model ensemble | mean logS + std |
| 释放 | linker 类型 + 自消除 spacer + 位阻规则 | 0–1 score |
| STING 活性 | MSA-2 core 保留 + 已知 SAR | 通过/不通过 |
| SN38 活性 | SN38 core/内酯保留 | 通过/不通过 |
| 合成 | SAscore + AiZynthFinder + 构建块 | 0–1 |
| 新颖性 | 专利/文献 substructure search | Tanimoto/flag |
| 适用域 | 最近邻 Tanimoto + ensemble std | in/out-of-domain |

**排序**：
- **Pareto**：最大化 logS、release、synth；最小化 cLogP、uncertainty。
- **Desirability**：把多目标转成 0–1 效用，便于和化学家沟通。
- **Pairwise LTR**：有湿实验后，用“A 比 B 好”的成对标签训练 ranker；20–50 个化合物可以产生 200–1,000 个 pair，比绝对回归更省标签。

### 3.6 Stage 3：重排

- 合成路线：AiZynthFinder / 文献路线 / 构建块可购。
- 专利/文献新颖性：Tanimoto < 0.3 到已知 conjugate。
- 成本：构建块价格、步骤数、纯化难度。
- 阳性对照：必须包含 2–3 个已知“好/差”对照（如短 linker、PEG 系列）。
- 最终 3–5 个首轮合成，20–50 个总验证。

### 3.7 Stage 4：湿实验反馈

- 测：PBS pH 7.4 溶解度（同一终点）、释放半衰期、STING 报告基因、SN38 细胞毒。
- 分析：Spearman(预测, 实测)、top-K 命中率、校准曲线。
- 更新：把实测标签加入训练/校准；主动学习选下一批（不确定性 + 多样性）。
- 迭代 2–3 轮。

### 3.8 评估协议

| 指标 | 定义 | 用途 |
|---|---|---|
| **Recall@K** | oracle top-K 中被召回的比例 | 召回阶段的核心指标 |
| **EF@K** | Recall@K / 随机期望 | 富集倍数 |
| **Cost** | 实际调用昂贵模型的比例 | 级联效率 |
| **Diversity** | top-K 中 architecture/linker family 数 | 组合覆盖 |
| **Prospective hit rate** | 合成化合物中达到目标的比例 | 最终验证 |
| **Spearman** | 预测 vs 实测 | 校准/排序质量 |

**Baselines**：random、rules-only、global surrogate（小分子训练）、no-distillation、full oracle。  
**Ablation**：去掉蒸馏、去掉规则、去掉多样性、whole vs module similarity。

### 3.9 与现有方法相比，创新点在哪

诚实地说：**“召回+精排”不是新的**，RAD/HASTEN/Deep Docking/PayloadGenX 已经证明。  
我们的创新点是：

1. **Linker-centric / module-aware recall**：把 conjugate 拆成 warhead A、linker、warhead B，用 linker 指纹和连接化学做召回，而不是 whole-molecule 相似性。
2. **冷启动 + 蒸馏的组合**：没有 conjugate 标签时用规则；有 1%–5% oracle 标签后用蒸馏代理；两者互补。
3. **不确定性感知的多目标精排**：把 ensemble std、适用域、release 规则、合成可行性一起放进 Pareto/LTR。
4. **双药偶联物的前瞻性验证**：据当前检索，尚无公开的“dual-drug conjugate + recall–rank + 湿实验”论文；若我们完成前瞻性验证，可主张首个。
5. **可复现的 benchmark**：8,214 个 conjugate 库 + 代码 + 指标，可作为后续工作的基线。

---

## 4. 原型验证：8,214 个 conjugate

### 4.1 设置

- **库**：8,214 个 MSA-2–linker–SN38 conjugate，6 种 architecture，30 个双价 spacer fragment 组合。
- **Oracle**：5-model Chemprop ensemble（AqSolDB 训练）+ 多目标 composite（溶解度 30%、release 25%、TPSA 15%、低 cLogP 10%、synth 10%、低 uncertainty 10%）。
- **硬过滤**：MW ≤ 1100、cLogP ≤ 8.5、TPSA ≥ 150、HBD ≤ 8、HBA ≤ 25、RotBonds ≤ 30、synth ≥ 0.25；通过率 **93.3%**；oracle top-K 100% 通过。
- **预算**：K = 82（1%）、205（2.5%）、411（5%）、821（10%）。

### 4.2 冷启动召回（无任何 conjugate 标签）

| 通道 | K=82 (1%) | K=205 (2.5%) | K=411 (5%) | K=821 (10%) |
|---|---:|---:|---:|---:|
| random | 3.7% | 2.0% | 5.8% | 10.5% |
| rules（TPSA/release/synth/cLogP） | **18.3%** | **34.1%** | **46.5%** | **56.9%** |
| global surrogate（XGBoost, AqSolDB） | 1.2% | 14.6% | 30.2% | 37.9% |
| hybrid（surrogate + rules） | 17.1% | 27.3% | 40.9% | 57.6% |
| similarity_pilot | 0.0% | 5.4% | 8.8% | 21.2% |
| similarity_linker | 0.0% | 4.4% | 10.0% | 18.6% |
| RRF（rules+surrogate+similarity） | 3.7% | 13.2% | 27.5% | 45.3% |
| union | 4.9% | 18.0% | 31.1% | 50.1% |
| diversity | 14.6% | 21.5% | 25.1% | 28.3% |

**解读**：
- **冷启动时，规则通道最强**：1% 预算就能召回 18.3% 的 oracle top-1%（随机 3.7%，约 5× 富集）；10% 预算召回 56.9%。
- **全局小分子代理很弱**：1% 预算只有 1.2%；因为它在 AqSolDB 上训练，和 conjugate 的化学空间不匹配。
- **相似性召回几乎失败**：oracle top-K 不靠近 pilot 库；这说明“相似 = 好”的假设在 conjugate 空间不成立。
- **固定权重融合会伤害表现**：RRF/union 不如 rules 单通道；弱通道拖了后腿。
- **多样性通道**牺牲 top-K 召回，但保证 architecture 覆盖。

**补充：冷启动权重敏感性。**  
把 hybrid 简化为 `w × z(pred_xgb) + (1−w) × z(rules)`，扫描 `w`：

| surrogate 权重 w | K=82 | K=205 | K=411 | K=821 |
|---|---:|---:|---:|---:|
| 0.0（纯 rules） | **18.3%** | 34.1% | 46.5% | 56.9% |
| 0.2 | 17.1% | 36.1% | **47.0%** | 58.2% |
| 0.4 | 15.9% | **39.0%** | 44.3% | **59.7%** |
| 0.6 | 13.4% | 27.3% | 41.1% | 56.4% |
| 0.8 | 7.3% | 22.0% | 33.1% | 50.4% |
| 1.0（纯 surrogate） | 1.2% | 14.6% | 30.2% | 37.9% |

**结论**：1% 预算时 rules 最好；2.5%–10% 预算时 **40% surrogate + 60% rules** 更好（K=205 从 34.1% 提到 39.0%，K=821 从 56.9% 提到 59.7%）。  
→ 固定权重不是最优；正式方法应**按预算/验证集学习权重**，或直接用蒸馏代理。

### 4.3 Oracle 蒸馏（用小 seed 学 oracle 排序）

这是级联的核心。只在 seed 上跑 Chemprop，用 XGBoost 学 `descriptors → oracle score`，再召回剩余库。

| Seed 比例（oracle 标签数） | 预算 1% | 预算 2.5% | 预算 5% | 预算 10% |
|---|---:|---:|---:|---:|
| 1%（82） | **34.8%** | **53.5%** | **63.5%** | **72.9%** |
| 2.5%（205） | 43.5% | 61.8% | 68.7% | 79.1% |
| 5%（411） | 45.4% | 64.3% | 71.4% | 82.1% |
| 10%（821） | 59.2% | 71.4% | 74.4% | 83.8% |
| 20%（1,643） | 66.7% | 73.4% | 76.4% | 85.7% |

**解读**：
- **1% seed（82 个 oracle 标签）就把 1% 预算的召回从 3.7% 提到 34.8%**（约 9× 随机）。
- 5% seed（411 个）→ 45.4%/64.3%/71.4%/82.1%。
- 20% seed（1,643 个）→ 66.7%/73.4%/76.4%/85.7%。
- 对 10^6 的库，1% seed = 10^4 个 oracle 标签；按 1,643 个标签的趋势，top-1% recall 有望到 **60%–70%**，足以把 10^6 降到 10^4 再精排。
- **这证明：不需要 10^5 个实验标签；只需要一个小的 in-domain seed（甚至是模型生成的 oracle 标签）来蒸馏。**

### 4.4 架构组成

在 K=205 时：
- **Oracle top-K**：B（ester+carbonate）**35.1%**，E（amide+carbamate）**30.2%**，A 19.5%，F 7.8%，C 3.9%，D 3.4%。
- **Hybrid top-K**：E **36.6%**，A 19.5%，F 17.6%，B **15.1%**，D 7.8%，C 3.4%。
- **RRF top-K**：E **51.7%**，B 17.1%，F 13.7%，A 9.3%，D 4.4%，C 3.9%。

**解读**：cheap 通道偏好 E（高 TPSA、低 uncertainty），但 oracle 也重视 B 的 release（0.9）。  
Hybrid 把 B 的占比从 35.1% 压到 15.1%，RRF 更明显（E 占 51.7%）。  
→ 正式方法需要**多样性约束**，确保 B/D 等 release 机制不被 E 淹没。

### 4.5 原型证明了什么、没证明什么

**证明**：
- 召回–精排级联在 8,214 个 conjugate 上可运行、可量化。
- 冷启动规则通道有真实富集（1% 预算 18.3% vs 3.7% random）。
- Oracle 蒸馏在 1% seed 下显著优于全局小分子代理（34.8% vs 1.2%）。
- 固定权重融合可能伤害表现；需要学习权重/多样性约束。

**没证明**：
- 没有实验溶解度/释放数据；oracle 是 Chemprop，不是 truth。
- 库只有 8,214，不是 10^6–10^9；更大规模需要 HNSW/非枚举召回。
- Release score 是规则，不是实测。
- 没有 prospective validation。

---

## 5. 下一步：把方法做成论文的一章

### 5.1 扩展到 10^5–10^6

- 增加 fragment / 反应类型 / 连接位点；或接入 Enamine BB 做 synthon-based 枚举。
- 用 HNSW（Morgan/embedding）做相似性召回，支持百万级。
- 如果到 10^8–10^9，采用 RAD/SpaceHASTEN 的非枚举策略：不显式枚举，直接在 synthon 空间检索。

### 5.2 实现完整级联

1. `10_build_expanded_library.py`：枚举 + 硬过滤 + 描述符。
2. `11_recall_rank_cascade.py`：多通道召回 + 冷启动评估。
3. `12_distill_recall.py`：oracle 蒸馏 + seed 曲线。
4. 新增 `13_rank_shortlist.py`：Chemprop 精排 + Pareto + 不确定性。
5. 新增 `14_active_learning.py`：选下一批湿实验。
6. 新增 `15_prospective_analysis.py`：实测 vs 预测的 rank correlation。

### 5.3 数据获取

| 来源 | 数量 | 用途 |
|---|---:|---|
| 文献/专利 conjugate 溶解度/释放 | 50–200 | 域内校准 |
| 公共 ADCdb / PROTAC-DB | 6,572 / 2,753 | 结构先验、linker 规则 |
| 自建湿实验 | 20–50 | 校准 + 验证 |
| AqSolDB/CASR-1/Biogen/ASAP | 22,901 | 预训练/先验 |
| 弱标签 | 无上限 | release/synth/PAINS 规则 |

### 5.4 湿实验设计

- **首轮 3–5 个**：1 个阳性对照（短 linker，预期差）+ 2–3 个 AI-top + 1 个 PEG 系列对照。
- **终点**：PBS pH 7.4、25°C、24 h、0.22 µm 过滤、HPLC；DMSO ≤1%。
- **附加**：释放半衰期（血浆/PBS）、STING 报告基因、SN38 细胞毒。
- **分析**：Spearman(预测 logS, 实测 logS)、top-K 命中率、校准曲线。
- **第二轮**：根据结果选 5–10 个，更新模型。

### 5.5 论文框架

**Title 候选**：
- “A data-efficient recall–rank cascade for the discovery of hydrophilic dual-drug conjugates”
- “From millions to a handful: linker-centric recall and ranking of MSA-2–SN38 conjugates”

**Figures**：
1. 方法流程图（library → recall → rank → wet lab）。
2. 数据审计：conjugate vs AqSolDB 的化学空间距离。
3. 召回曲线：Recall@K vs budget；rules vs surrogate vs distilled。
4. 蒸馏 seed 曲线：1%–20% seed 的 recall。
5. Pareto / 多目标排序。
6. Top 候选结构与合成路线。
7. 实测 vs 预测（溶解度/释放）。
8. 架构组成/多样性。

**Claims**：
- 据当前检索，尚无公开的 dual-drug conjugate recall–rank 级联；若完成前瞻性验证，可主张首个。
- 在 8k 库上，1% seed（82 个 oracle 标签）召回 34.8% 的 top-1%；20% seed（1,643 个）召回 66.7%。
- 对 10^6 库，1% seed = 10^4 个 oracle 标签；按 1,643 个标签的趋势外推，top-1% recall 预计 60%–70%（**外推，需实测**）。
- 冷启动规则通道提供可解释的先验；蒸馏代理提供 in-domain 排序。
- 湿实验验证 top 候选的溶解度和释放。

**不要 claim**：
- 不是通用溶解度预测器。
- 不是“AI 替代湿实验”。
- 不是“零样本预测 conjugate 溶解度”。
- 不是“比 RAD/HASTEN 更快的通用召回”（不同任务）。

---

## 6. 诚实的边界

1. **Silver oracle ≠ truth**：Chemprop 在 conjugate 上是外推；recall 衡量的是“和 Chemprop 一致”，不是“和实验一致”。
2. **域外问题仍在**：22,901 个小分子不能变成 conjugate 数据；蒸馏只能学 oracle 的排序，不能修正 oracle 的偏差。
3. **Release 是规则**：没有实测水解/血浆稳定性；carbamate/ester 的 release 排序可能错。
4. **相似性召回失败是重要发现**：不要用“像 pilot”作为主要召回依据。
5. **固定融合会伤害**：需要学习权重或多样性约束；本次原型的 RRF 就是反例。
6. **湿实验是 ground truth**：20–50 个实测数据是整个方法可信度的锚点。

---

## 7. 主要来源

### 偶联物 / linker / ADC
- MolT5-Linker, *J. Chem. Inf. Model.* 2026: <https://pubs.acs.org/doi/10.1021/acs.jcim.6c01342>
- ADCNet, *Brief. Bioinform.* 2025: <https://academic.oup.com/bib/article/26/3/bbaf228/8151285>
- PROTAC-TS, *JACS Au* 2026: <https://pubs.acs.org/doi/10.1021/jacsau.6c00033>；代码 <https://github.com/ycu-iil/PROTAC-TS>
- PROTAC permeability challenge, arXiv 2026: <https://arxiv.org/abs/2610.07998>；代码 <https://github.com/xhudec2/protac-permeability>
- PayloadGenX, *Comput. Biol. Chem.* 2025: <https://www.sciencedirect.com/science/article/abs/pii/S1476927125000994>
- Debiopharm × NetTargets: <https://www.debiopharm.com/drug-development/press-releases/debiopharm-forges-ai-powered-alliance-with-nettargets-to-pioneer-dual-payload-adcs-against-drug-resistant-cancers/>
- ADC engineering review, *Signal Transduct. Target. Ther.* 2026: <https://www.nature.com/articles/s41392-026-03057-w>
- AI in ADC development, *npj Precis. Oncol.* 2025: <https://www.nature.com/articles/s41698-025-01159-2>
- Dual-payload ADC clinical pharmacology, *Clin. Transl. Sci.* 2026: <https://ascpt.onlinelibrary.wiley.com/doi/10.1111/cts.70569>

### 超大规模虚拟筛选
- Deep Docking, *ACS Cent. Sci.* 2020: <https://pubs.acs.org/doi/10.1021/acscentsci.0c00229>
- Deep Docking protocol, *Nat. Protoc.* 2022: <https://doi.org/10.1038/s41596-021-00659-2>
- HASTEN, *J. Chem. Inf. Model.* 2023: <https://pubs.acs.org/doi/10.1021/acs.jcim.3c01239>
- RAD, *J. Chem. Inf. Model.* 2024: <https://pubs.acs.org/doi/10.1021/acs.jcim.4c00683>；PMC: <https://pmc.ncbi.nlm.nih.gov/articles/PMC11480973/>
- RAD billion-scale preprint: <https://www.biorxiv.org/content/10.1101/2025.02.25.639879v1>
- SpaceHASTEN, *J. Chem. Inf. Model.* 2025: <https://pubs.acs.org/doi/10.1021/acs.jcim.4c01790>；代码 <https://github.com/TuomoKalliokoski/SpaceHASTEN>
- V-SYNTHES2, *npj Drug Discovery* 2026: <https://www.nature.com/articles/s44386-026-00053-6>；代码 <https://github.com/katritchlab/V-SYNTHES2>
- V-SYNTHES scale-up, *npj Drug Discovery* 2026: <https://www.nature.com/articles/s44386-026-00067-0>

### 溶解度 / 小数据
- AqSolDB: <https://doi.org/10.7910/DVN/OVHAW8>
- AqSolDB paper: <https://doi.org/10.1038/s41597-019-0151-1>
- CASR-1: <https://doi.org/10.1002/advs.202511667>
- Biogen ADME: <https://huggingface.co/datasets/scikit-fingerprints/Biogen_ADME_Solubility>
- ASAP/OpenADMET KSOL: <https://huggingface.co/datasets/scikit-fingerprints/ASAP_OpenADMET_KSOL>
- BigSolDB 2.1: <https://huggingface.co/datasets/levakrasnov/BigSolDBv2.1>
- Low-data solubility benchmark: <https://www.scilit.com/publications/2c63b5a3a8c1eaf2ece3f21f311c0622>
- Goldilocks paradigm, *Commun. Chem.* 2024: <https://www.nature.com/articles/s42004-024-01220-4>
- Few-shot molecular property prediction survey, arXiv 2025: <https://arxiv.org/abs/2510.08900>
- Recommender-style compound space condensation, *Brief. Bioinform.* 2025: <https://academic.oup.com/bib/article/26/1/bbaf024/7978670>

---

## 8. 本地产出

| 文件 | 内容 |
|---|---|
| `scripts/10_build_expanded_library.py` | 8,214 个扩展 conjugate 库 |
| `data/processed/expanded_conjugates.csv` | 库结构 + 描述符 |
| `results/predictions/expanded_conjugates_ensemble.csv` | Chemprop ensemble 预测 |
| `scripts/11_recall_rank_cascade.py` | 冷启动多通道召回评估 |
| `results/metrics/recall_cascade_metrics.csv` | Recall@K 表 |
| `results/figures/recall_vs_budget.png` | 召回曲线 |
| `results/figures/recall_bar_k200.png` | K=205 柱状图 |
| `results/figures/recall_architecture_composition.png` | 架构组成 |
| `scripts/12_distill_recall.py` | Oracle 蒸馏实验 |
| `results/metrics/distill_recall_summary.csv` | Seed–recall 表 |
| `results/figures/distill_recall.png` | 蒸馏召回曲线 |
| `reports/recall_rank_prototype.md` | 冷启动原型报告 |
| `reports/distill_recall_report.md` | 蒸馏实验报告 |
