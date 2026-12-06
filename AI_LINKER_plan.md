# AI_LINKER 项目总结 v2

**项目**：MSA-2–SN38 亲水双前药的 AI 辅助 linker 设计与实验验证  
**日期**：2026-11-30  
**定位**：期刊论文中的一个 Results 小节（不是学位论文的一章）  
**第一原则**：真实科研优先——AI 是**初筛/排序**，湿实验是**校准与验证**；只有完整偶联物在目标介质中达到可用浓度、且释放后两端药效保留，才算成功。

---

## 0. 一句话（更新）

> AI 用统一的水溶终点，对**完整 agonist–linker–drug 偶联物**做初筛排序；湿实验用同一终点校准并验证排序；最终以“完整偶联物在目标介质中达到可用浓度 + 释放后两端药效保留”作为核心判断标准。

---

## 1. 项目定位与核心判断标准

- 这是期刊论文的 **Results 小节**：AI 负责初筛，湿实验负责兜底与验证。
- AI 的输出是**优先级列表**，不是“哪个一定成功”。
- 三个概念必须分开：

| 概念 | 含义 | 怎么测 |
|---|---|---|
| **亲水性** | 分子极性/电离倾向（logP、logD、TPSA、HBD/HBA） | 计算 + 预测，作为设计先验 |
| **分子溶解度** | 在指定介质中真正溶解的浓度 | PBS pH 7.4、指定温度/时间、过滤后 HPLC 定量 |
| **纳米分散性** | 是否形成纳米颗粒/胶体分散 | DLS、浊度、未过滤样浓度 |

> “亲水单体 + 疏水单体”只是设计起点；亲水性、分子溶解度、纳米分散性必须分别验证。

**核心判断标准：**

> 完整偶联物在目标介质（PBS pH 7.4）中达到可用浓度，并且在释放后 MSA-2 与 SN38 都保留药效。

---

## 2. 必须纠正的前提

| 分子 | 真实性质 | 对本项目的含义 |
|---|---|---|
| **MSA-2** | CAS 129425-81-6；MW 294.3；C14H14O5S；4-(5,6-二甲氧基苯并[b]噻吩-2-基)-4-氧代丁酸；含游离 COOH，但**水不溶**；弱酸性；活性形式为非共价二聚体（供应商数据二聚体 LogP ≈ 5.6）；hSTING-WT EC50 ≈ 8.3 μM | **不是亲水 STING 激动剂**；COOH 是连接位点；γ-酮酸，酯化易内酯化 |
| **SN38** | 疏水；水溶性极低；10-OH 是成熟连接位点；20-OH 内酯不可动 | **疏水抗癌药**；10-OH 碳酸酯/酯可释放 |
| **Conjugate** | 两个 warhead 都偏疏水；直接相连通常更疏水、易聚集 | 项目本质是**亲水双前药**，不是“亲水 STING 激动剂 + 疏水药” |

**SMILES（MSA-2）**：`COC1=C(OC)C=C2C=C(SC2=C1)C(=O)CCC(O)=O`

**关键约束：**

- STING 位于内质网，SN38 也需入胞；亲水大 conjugate 难跨膜 → linker 必须可裂解，释放两个母药。
- 连接可能消耗可电离基团（MSA-2 COOH、SN38 10-OH），改变 pKa/logD/溶解度。
- 释放后的 MSA-2 需要能二聚化并激活 STING；SN38 需要保持内酯形式。

---

## 3. 筛选标准落地（v2 新增，重点）

### 3.1 “水溶”的实验终点 SOP

| 参数 | 设置 | 说明 |
|---|---|---|
| 主介质 | **PBS，pH 7.4** | 不用纯水代替；记录缓冲液组成 |
| 次介质 | 纯水；PBS + ≤1% DMSO；pH 5.0（肿瘤/溶酶体） | **分别记录**，不要混在一起报告 |
| 温度 | 25°C（标准）；37°C（生物相关） | 分别记录 |
| 目标浓度 | 0.5–2 mg/mL；起始可 10 mg/mL 再稀释 | 报告目标浓度与实际浓度 |
| 时间 | 24 h（动力学溶解度）；48–72 h（如可行，热力学） | 记录时间 |
| 方法 | 振荡 → 离心（如 20,000×g, 30 min）和/或 0.22 µm 过滤 → HPLC-UV/ELSD/MS 定量 | 未过滤样同时测浊度/DLS |
| 重复 | n ≥ 3 | 报告 mean ± SD |
| 质量平衡 | 总量、滤液、沉淀 | 防止吸附/损失导致假阴性 |
| 判定 | **分子溶解**：滤液 ≥ 目标且 DLS 无聚集；**分散**：未过滤 ≥ 目标但有颗粒；**不溶**：两者均低 | 三者分别报告 |

**关键区分：**

- **DMSO 母液会高估溶解度**：尽量用直接称量/溶解；若必须用 DMSO，控制在 ≤1%，并记录。
- **“看起来澄清”不等于分子溶解**：可能是纳米分散；必须过滤 + DLS。
- **完整偶联物**是主对象；游离药、naive conjugate、物理混合作为对照。

### 3.2 活性单体集合

| 端点 | 需要记录 | 证据要求 |
|---|---|---|
| **STING 激动剂** | 人源 STING 激活（THP-1 ISG、HEK-Blue IFN-β、PBMC 等）、EC50、机制、连接位点 SAR、可修饰 handle、采购信息 | 原始研究/专利；不要只用 vendor 声明；保留人源证据 |
| **抗癌药** | 活性/机制、免疫细胞毒性（PBMC/淋巴细胞）、可修饰位点、采购信息 | 原始研究；SN38 用 10-OH，保留 20-OH 内酯 |

**做法：**

- 以 MSA-2 和 SN38 为锚点；记录 SMILES、CAS、来源、纯度、assay 条件。
- 如果引入替代单体，必须同样有**人源 STING** 或**免疫细胞毒性**数据，否则只能做附录比较。
- 单体集合不是越大越好；关键是**证据可核验、handle 明确、可采购**。

### 3.3 生成完整的“激动剂—连接臂—抗癌药”结构

- 枚举完整偶联物，不要用片段性质代替整体。
- 每个候选检查：
  1. **连接是否消耗可电离基团？**（MSA-2 COOH → 酯/酰胺；SN38 10-OH → 碳酸酯）
  2. **pKa/logD 如何变化？** 连接后是否还有 pH 7.4 可电离基团？
  3. **能否释放母药？** 酯/碳酸酯/二硫键/β-葡萄糖醛酸/酶触发。
  4. **合成可行性**：构建块可购、步数、纯化难度。
- 计算完整偶联物的 MW、logP、logD₇.₄、TPSA、HBD/HBA、可旋转键、净电荷。
- 硬过滤：MW、反应性基团、PAINS、合成步数、构建块可购性。
- 规模：**10³–10⁴** 个可合成候选，不追求 10⁶。

### 3.4 AI 打分 + 实验校准（核心方法）

**Step 1：先验模型**

- 用 AqSolDB 等公开数据训练 logS 模型（Chemprop/RF/GBM）。
- 用 MolGpKa 等估计 pKa，计算 logD₇.₄。
- 预测聚集倾向（Aggregation Advisor）、释放（linker 规则 + QSAR）、合成可行性（AiZynthFinder）。
- 输出：每个候选的 predicted logS、logD、聚集概率、释放评分、合成评分；附 ensemble 不确定性。

**Step 2：排序**

- 多目标 Pareto / desirability；输出 8–12 个候选。
- Baselines：随机、PEG-only、单目标（只看 logS）。
- 明确：这是**初筛排序**，不是绝对溶解度预测。

**Step 3：实验校准**

- 合成 8–12 个（阳性对照 + AI-top + 对照）。
- 用 **3.1 的同一终点**测溶解度。
- 拟合校准：`measured_logS = f(predicted_score) + ε`（线性/等渗/高斯过程）。
- 报告：predicted vs measured 散点、Spearman rank correlation、hit rate（达到 Go 标准的比例）。
- **样本量警告**：n=3–5 只能做描述性；n=8–12 才能做简单校准；n 太小不要拟合复杂模型。

**Step 4：迭代**

- 用新数据微调/迁移学习；更新先验。
- 下一轮只合成模型不确定性最高/最接近阈值的候选（主动学习）。
- 可参考 Tang 等（Chem. Sci. 2023）的主动学习流程。

### 3.5 核心判断标准（一句话）

> **完整偶联物在 PBS pH 7.4 中达到可用浓度（分子溶解，而非仅分散），并且在肿瘤相关条件下释放后，MSA-2 仍能激活人源 STING、SN38 仍保持 nM 级细胞毒。**

---

## 4. 研究问题与假设

### 研究问题

> 在可合成的 linker 空间中，AI 能否优先选出这样的 MSA-2–SN38 偶联物：  
> ① 完整产物在 PBS pH 7.4 中达到可用浓度；② 血浆稳定；③ 肿瘤相关条件下释放两个母药；④ 释放后两端药效保留？

### 假设

- **H1**：极性/可电离 linker 可以把“系统亲水性”和“细胞内递送”解耦——循环中亲水，肿瘤内裂解释放疏水药物。
- **H2**：AI 多目标排序优于随机/PEG-only/单目标启发式，能提高合成命中率。
- **H3**：AI 的预测排序与湿实验排序显著相关（rank correlation）。
- **H0（必须认真对待）**：AI 排序与实验不相关；或化学本身不释放。此时诚实报告，转向实验驱动的设计规则。

---

## 5. Go / No-Go 标准

| 指标 | 目标 |
|---|---|
| 分子溶解度（PBS pH 7.4, 24 h） | ≥ 1 mg/mL 滤液浓度，或比 naive conjugate 提高 ≥ 10 倍 |
| 分散性 | DLS 无显著聚集；若为纳米分散，单独报告 |
| 血浆稳定性 | t₁/₂ ≥ 24 h（至少 ≥ 8 h） |
| 肿瘤释放 | 24–48 h 释放 ≥ 60–80% |
| STING | 释放后 MSA-2 活性与游离 MSA-2 相当（EC50 在 2–5 倍以内，人源 STING） |
| SN38 | IC50 在 nM 级，与游离 SN38 相当 |
| 协同 | CI < 1 |
| 合成 | 可合成、可纯化、构建块可购 |
| 体内（如果做） | 可耐受，抑瘤优于单药/对照 |

---

## 6. 设计原则

1. **极性解耦**：把极性/可电离基团放在 linker 上，不改造 warhead，保留活性。
2. **释放解耦**：用可裂解 trigger 把“亲水载体态”和“活性疏水药物态”分开。
3. **完整产物优先**：只评估完整偶联物，不用片段/单体代替。
4. **可合成约束**：只枚举有文献先例、构建块可购、步数可控的化学。
5. **平衡优先**：最优 linker 不是最亲水的，而是溶解度、稳定性、释放三者平衡最好的。
6. **实验校准**：AI 给先验排序，湿实验给标签；两者用同一终点。

---

## 7. 技术路线（更新）

```
Stage −1（不占湿实验）
  定义水溶终点 SOP + 活性单体集合 + 文献/专利证据表
        ↓
Stage 0（回顾性验证）
  用已知 MSA-2 前药 / SN38 linker 校准 AI 先验
        ↓
Stage 1（完整偶联物虚拟库）
  agonist–linker–drug 枚举；检查电离基团、释放、合成可行性
        ↓
Stage 2（AI 初筛排序）
  logS/logD/聚集/释放/合成 + 不确定性 → Pareto → 8–12 个候选
        ↓
Stage 3（湿实验校准）
  合成 8–12 个 → 同一水溶终点 → predicted vs measured / rank correlation
        ↓
Stage 4（药效验证）
  释放后 STING / SN38 细胞毒 / 协同；可选体内
        ↓
Stage 5（迭代）
  用实验数据更新模型 → 下一轮 3–6 个
        ↺
```

### Stage −1：定义终点 + 建单体集合 + 文献 de-risking

- 按 3.1 写 SOP；按 3.2 建单体集合；按 3.3 限定 linker 化学。
- 只保留有释放先例的 linker 类型（MSA-2 酯/氨基甲酸酯/γ-丁内酯；SN38 10-OH 碳酸酯）。
- 文献/专利只能 **de-risk**，不能 **validate**；论文写 “based on literature precedent”。

### Stage 0：回顾性验证

- 测试集：已知 MSA-2 前药（γ-丁内酯、氨基酸酯、Pt(IV) 偶联物）+ 已知 SN38 linker（CL2A/CL2E）。
- 评估：模型能否把“更溶解/更稳定/更易释放”的已知分子排在前面。
- 如果排不对，先修模型；不要直接做前瞻。

### Stage 1：完整偶联物虚拟库

- 10³–10⁴ 个可合成候选；不追求 10⁶。
- 枚举 + 硬过滤；每个候选保留完整结构、连接位点、释放 trigger、合成路线。

### Stage 2：AI 初筛排序

- 预测 + 多目标 + 不确定性；输出 8–12 个候选。
- 明确 AI 是初筛，不是最终判决。

### Stage 3：湿实验校准

- 合成阳性对照 + AI-top + 对照；测同一水溶终点。
- 计算 rank correlation / hit rate；必要时拟合简单校准。

### Stage 4：药效验证

- 释放后的 MSA-2：人源 STING 报告基因。
- 释放后的 SN38：细胞毒 + 协同。
- 可选体内。

### Stage 5：迭代

- 用实验数据更新模型；下一轮优先选不确定性高的候选。

---

## 8. AI 部分的具体设计

| 任务 | 方法 | 备注 |
|---|---|---|
| 溶解度 | Chemprop / ADMET-AI / AqSolDB 预训练 | 完整偶联物可能超出适用域，只做相对排序 |
| logD₇.₄ | MolGpKa + logP 模型 | 必须 pH 校正；连接可能消耗电离基团 |
| 聚集 | Aggregation Advisor / DLS | 亲水 ≠ 不聚集 |
| 释放 | linker 类型规则 + 水解 QSAR | 数据少，用“规则 + 实验校准” |
| STING 活性 | QSAR / 对接 STING 二聚体 | 前药策略下，重点是释放而非偶联物本身结合 |
| 合成可行性 | AiZynthFinder + 构建块可购性 | 直接决定能否落地 |
| 毒性 | ADMET-AI / hERG / 肝毒 | 作为硬过滤 |
| 多目标排序 | Pareto / desirability | 必须实验验证 |

**严谨性要求：**

- Baseline：随机、PEG-only、单目标。
- Ablation：去掉溶解度/释放/合成模块。
- 不确定性：ensemble variance + applicability domain。
- 可解释性：SHAP/特征重要性，提炼设计规则。
- 实验验证：rank correlation + hit rate。

**诚实局限：**

- 预测是相对排序，不是绝对溶解度。
- 训练数据以单分子为主，完整偶联物是外推。
- linker 稳定性数据少，释放主要靠规则。
- 单药对结论不能直接外推。

> 不要为了“AI”而 AI。若模型只是描述符 + 规则，就诚实叫 “computational screening” 或 “ML-assisted prioritization”。

---

## 9. Linker 化学与虚拟库

**亲水 spacer：** PEG2–PEG4、Gly-Ser/Gly-Gly、Glu/Asp、β-葡萄糖醛酸、磺酸甜菜碱、磷酸胆碱。

**可裂解 trigger：** 低 pH 碳酸酯、β-葡萄糖醛酸苷、二硫键、MMP-2/9 肽、酯酶敏感酯。

**避免：** 未经验证的全新 linker 化学；非可购构建块的多步合成；SN38 20-OH 内酯连接；只追求“最亲水”而牺牲释放。

---

## 10. 实验方案（有限湿实验版）

### 化合物选择

| 编号 | 类型 | 作用 |
|---|---|---|
| C1 | 阳性对照：最简单的、文献验证过的 linker（如 MSA-2–PEG–SN38 碳酸酯） | 证明化学/平台可行 |
| C2–C4 | AI-top 候选（2–3 个） | 验证 AI 排序 |
| C5 | naive / PEG-only 对照（如果可能） | 证明“连接方式”本身的价值 |

**最低配置**：C1 + 2 个 AI-top = 3 个化合物。  
**理想配置**：8–12 个（含对照 + 备选），可计算 rank correlation。

### 必做实验（优先级从高到低）

1. **释放实验**（最重要；没有释放，其他都没意义）
2. **分子溶解度（PBS pH 7.4，同一终点）**
3. **STING 报告基因**（释放后的 MSA-2）
4. **SN38 细胞毒**
5. 血浆稳定性
6. DLS / logD

### 实验矩阵

| 目标 | 实验 | 关键对照 |
|---|---|---|
| 分子溶解度 | PBS pH 7.4, 24 h, 过滤 + HPLC | 游离药、naive conjugate |
| 分散性 | DLS / 浊度 | — |
| logD | 摇瓶法 | — |
| 血浆稳定 | LC-MS/MS | — |
| 释放 | PBS pH 7.4/5.0、血浆、肿瘤匀浆、酶/GSH | 游离药 |
| STING | THP-1 ISG / HEK-Blue IFN-β | MSA-2 |
| 细胞毒 | CT26 / 4T1 / B16 | SN38 |
| 协同 | CI | 游离组合 |
| 体内 | 同种移植瘤 | 游离组合/单药 |

### 核心科学产出

- predicted vs measured 的 **rank correlation**。
- **hit rate**：AI-top 中达到 Go 标准的比例 vs 对照。
- 一条从实验数据中提炼的设计规则。

---

## 11. 6 篇关键文献与可借鉴点

> 以下按你提供的信息整理；投稿前请核对原文的准确标题、作者、年份和 DOI。

| # | 文献 | 终点 | 可借鉴 | 不能直接搬 |
|---|---|---|---|---|
| 1 | Bilodeau et al., *Reaction Chemistry & Engineering*, 2022 — “Generating molecules with optimized aqueous solubility using iterative graph translation” | 分子水溶性优化（graph translation）；实测 3 个起始 + 4 个生成分子 | **水溶终点的定义与测量/验证设计**；“固定药效团 + 可变区域”的思路；预测—实测闭环 | 未证明改造后活性保留；不是偶联物 |
| 2 | Reker et al., *Nature Nanotechnology*, 2021 — “Computationally guided high-throughput design of self-assembling drug nanoparticles” | 药物–辅料自组装纳米粒；约 210 万组合 → 100 个 | 组合表示、成功/失败标签、前瞻验证、数据/代码公开 | 非共价自组装；不能直接用作共价偶联物水溶性模型 |
| 3 | Zhang et al., *Advanced Science*, 2025 — “Machine Learning-Driven Prediction, Preparation, and Evaluation of Functional Nanomedicines Via Drug–Drug Self-Assembly” | 药物–药物自组装（87 个组合） | 药物对特征构建、分类标签、制剂验证流程 | 样本小；非共价；不是“连接后真正溶于水” |
| 4 | Meron Azagury et al., *Journal of Controlled Release*, 2023 — “Prediction of cancer nanomedicines self-assembled from meta-synergistic drug pairs” | 药物对自组装 + 抗癌协同（77 药；1,985 对） | **物化可行性 + 药效协同**的多目标思路；文献挖掘 | IR783 稳定体系；迁移到新体系需重新验证 |
| 5 | Boobier et al., *Nature Communications*, 2020 — “Machine learning with physicochemical relationships: solubility prediction in organic solvents and water” | 水/有机溶剂溶解度预测 | 描述符选择、外部验证、误差分析；**MW > 504 被排除**的警告 | 完整偶联物可能超出适用域，不能直接采用其预测结论 |
| 6 | Tang et al., *Chemical Science*, 2023 — “Data-driven discovery of innate immunomodulators via machine learning-guided high throughput screening” | 免疫调节剂；约 14 万 → 4 轮 2,880 个 | **主动学习/贝叶斯优化**的“实验→训练→再实验”闭环 | 终点是 cGAMP 诱导 IFN-β，不是水溶性；不能直接套用 |

**怎么用这 6 篇：**

- **第 1 篇**：借“水溶终点 + 实测校准”，不是借“改造 MSA-2/SN38”。你的可变区域是 **linker**，warhead 固定——这正是“固定药效团 + 可变 linker”的类比。
- **第 3、4 篇**：借“药物对”的特征和标签定义；但它们是**非共价自组装**，你的终点是**共价偶联物的分子溶解度**，不能混淆。
- **第 5 篇**：借描述符和外部验证；它的 MW 截断提醒你：完整偶联物是外推，必须带不确定性。
- **第 6 篇**：借主动学习闭环；你的标签更少，尤其适合“先做一小批→校准→再选”。
- **第 2 篇**：借大规模组合筛选的组织方式；但不要把它当成共价偶联物的直接先例。

---

## 12. 风险与 fallback

| 风险 | 后果 | 对策 |
|---|---|---|
| MSA-2 γ-酮酸酯内酯化/太稳定 | 不释放 MSA-2，STING 失活 | 只选文献验证的酯/氨基甲酸酯/γ-丁内酯化学；阳性对照 |
| SN38 10-OH 碳酸酯太稳定 | 肿瘤释放不足 | 选 CL2A 类碳酸酯；测肿瘤匀浆释放 |
| 完整偶联物聚集 | “亲水”假象 | DLS；过滤 vs 未过滤分开报告；两性离子/糖 linker |
| 偶联物不入胞 | 活性低 | 依赖胞外/肿瘤微环境释放；测释放后母药活性 |
| AI 排序不相关 | AI 部分弱 | 诚实报告；转向实验驱动设计规则；AI 降级为虚拟库枚举 |
| 阳性对照失败 | 化学/平台问题 | 先修化学，不要继续合成 AI-top |
| DMSO 母液高估溶解度 | 假阳性 | 控制 ≤1% DMSO；直接溶解；记录介质 |

### 三种真实结局

1. **排序大致正确，top1 不是最优**：仍有价值；报告 rank correlation，提炼规则。
2. **排序不相关**：说明模型不适用；诚实报告，转向实验驱动设计。
3. **top1 完全失败**：分析原因（释放不足？聚集？活性丢失？），这本身就是科学发现。

---

## 13. 论文 section 写作策略

### 定位

- Results 开头、合成之前：解释“为什么选这些 linker”。
- 篇幅：**1 个主图 + 1 个表 + 3–4 段正文**；方法、全库、模型细节放 SI。
- 语气：面向药学/生物医学读者；少讲算法，多讲决策和验证。
- AI 是“初筛引擎”；主角是被 AI 选中、又被实验校准的偶联物。

### 正文三拍

1. **问题**：两个疏水药，直接相连更疏水；合成资源有限，必须选对 linker。
2. **AI 初筛**：完整偶联物虚拟库 → 多目标排序 → 8–12 个候选；PEG 不是最优，平衡才是关键。
3. **实验校准**：同一水溶终点测合成候选；rank correlation/hit rate；释放后活性验证；提炼设计规则。

### 主图设计

**Figure X. AI-assisted initial screening and experimental calibration.**

- **a**：悖论——MSA-2、SN38、naive conjugate、AI conjugate 的溶解度/logD。
- **b**：流程——完整偶联物库 → 预测/排序 → 候选。
- **c**：Pareto 图——top 候选高亮；PEG 对照标出。
- **d**：predicted vs measured 散点 / rank correlation。
- **e**：top 候选结构 + 预测性质。

### 表格

**Table X. Top candidates.** 只放 top 5：linker 结构、预测 logD₇.₄、预测 logS、预测释放、合成可行性、排名。全表放 SI。

### 放 SI 的内容

- SOP 细节（介质、温度、时间、过滤、DLS）
- 虚拟库枚举
- 模型架构/训练/验证
- baseline/ablation
- 全候选表
- 合成路线
- 额外表征

### 写作口径（真实第一）

- 写 “AI-assisted initial screening / prioritization”，不写 “AI discovered a drug”。
- 写 “the ranking was calibrated and validated experimentally”，不写 “AI accurately predicts solubility”。
- 写 “literature precedent supported feasibility”，不写 “literature validated chemistry”。
- 报告失败候选、模型局限、适用域、DMSO 影响。

### 标题/摘要/Highlight

**Section title：**
- “AI-assisted initial screening of a hydrophilic MSA-2–SN38 conjugate”
- 或：“AI-guided linker prioritization and experimental calibration for a hydrophilic dual prodrug”

**Abstract 1–2 句：**
> “An AI-assisted screen of a synthesizable agonist–linker–drug library prioritized linkers by predicted complete-conjugate solubility, release, and synthetic accessibility; experimental calibration using a defined PBS pH 7.4 endpoint confirmed the ranking and identified a hydrophilic dual prodrug.”

**Highlights：**
- AI prioritized a synthesizable MSA-2–SN38 conjugate library.
- Solubility was evaluated on the complete conjugate, not the fragments.
- Experimental calibration confirmed the AI ranking.
- Released MSA-2 and SN38 retained their activities.

### 不要做

- 不要写成“AI 方法论文”。
- 不要在主文讲模型架构、损失函数、训练细节。
- 不要列 20 个候选；top 3–5 足够。
- 不要宣称“AI 发现了新药”。
- 不要让 AI 节比生物学节还长。
- 不要把“亲水性”“分子溶解度”“纳米分散性”混为一谈。

---

## 14. 最小可信方案 vs 理想方案

### 最小可信方案（湿实验非常有限）

- Stage −1：SOP + 单体集合 + 文献证据表。
- Stage 0：回顾性验证（公开数据，不占湿实验）。
- Stage 1–2：AI 排序，输出 3–5 个候选。
- Stage 3：合成 **1 个阳性对照 + 2 个 AI-top**。
- 测：分子溶解度（同一终点）、释放、STING/细胞毒。
- 结论：回答“化学能否释放”和“AI 是否选对”两个问题；不做复杂回归。

### 理想方案（有条件时）

- 合成 8–12 个（AI-top + 对照 + 备选）。
- 全测同一水溶终点 + DLS + 血浆稳定性 + 肿瘤匀浆释放。
- 计算 rank correlation + hit rate；简单校准。
- top 2–3 做 STING/细胞毒/协同。
- top 1 做体内。
- 用实验数据更新模型，可选第二轮。

---

## 15. 执行清单

- [ ] 写“水溶终点 SOP”（PBS pH 7.4、温度、浓度、时间、过滤、DLS、DMSO 记录）
- [ ] 建活性单体集合（人源 STING；抗癌活性/免疫毒性/handle/采购）
- [ ] 建 linker 文献/专利证据表
- [ ] 生成完整 agonist–linker–drug 虚拟库（10³–10⁴）
- [ ] 检查电离基团消耗、释放、合成可行性
- [ ] 训练/验证 AI 先验（logS/logD/聚集/释放/合成）
- [ ] Pareto 排序，输出 8–12 个候选
- [ ] 设计阳性对照 + AI-top + naive 对照
- [ ] 合成（先做阳性对照 + 1–2 个 AI-top）
- [ ] **先测释放**
- [ ] 测分子溶解度（同一终点）、STING、细胞毒
- [ ] 计算 predicted vs measured rank correlation
- [ ] 写 section（1 图 + 1 表 + 3–4 段）
- [ ] 方法/SOP/全库/baseline 放 SI

---

## 16. 待定事项

1. **目标期刊**：决定 section 篇幅、图数、是否需要体内。
2. **可合成化合物数量**：3 个？5 个？8–12 个？
3. **STING 报告基因条件**：THP-1 ISG / HEK-Blue IFN-β / ELISA/qPCR？
4. **动物实验条件**：有无同种移植瘤模型？
5. **阳性对照选择**：MSA-2–PEG–SN38 碳酸酯，还是其他文献验证 linker？
6. **DMSO 耐受**：你的溶解度 SOP 允许多少 DMSO？这会影响与文献数据的可比性。
7. **是否引入 MSA-2 极性类似物**：可以作为对照，但会增加合成负担；主线仍是 linker 优化。

---

## 17. 参考文献

**MSA-2 / SN38 / linker 证据：**

- [MSA-2 产品信息（CAS、MW、溶解性）](https://www.peptidedb.com/products/MSA-2.html)
- [γ-Butyrolactone Derivatives of MSA-2 are STING Prodrugs](https://chemistry-europe.onlinelibrary.wiley.com/doi/pdf/10.1002/cmdc.202400416)
- [CN119219600A：MSA-2 水溶性前药](https://eureka.patsnap.com/patent/CN119219600A)
- [Albumin-targeted oxaliplatin(IV) prodrugs bearing STING agonists](https://pubs.rsc.org/co/content/articlehtml/2025/qi/d5qi00433k)
- [FAP-targeted Pt(IV)-esterified STING agonist conjugates](https://pubs.acs.org/doi/pdf/10.1021/jacsau.6c00442)
- [FDA：sacituzumab govitecan CL2A 化学审评](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2020/761115Orig1s000ChemR.pdf)
- [Sacituzumab govitecan 的释放与组织穿透](https://pmc.ncbi.nlm.nih.gov/articles/mid/NIHMS1841286/pdf/nihms-1841286.pdf)
- [STING 激动剂临床与设计综述](https://www.cell.com/the-innovation/fulltext/S2666-6758(25)00277-2)

**AI / 溶解度 / 组合筛选（按你提供的信息；投稿前核对原文）：**

1. Bilodeau et al., *Reaction Chemistry & Engineering*, 2022 — Generating molecules with optimized aqueous solubility using iterative graph translation.
2. Reker et al., *Nature Nanotechnology*, 2021 — Computationally guided high-throughput design of self-assembling drug nanoparticles.
3. Zhang et al., *Advanced Science*, 2025 — Machine Learning-Driven Prediction, Preparation, and Evaluation of Functional Nanomedicines Via Drug–Drug Self-Assembly.
4. Meron Azagury et al., *Journal of Controlled Release*, 2023 — Prediction of cancer nanomedicines self-assembled from meta-synergistic drug pairs.
5. Boobier et al., *Nature Communications*, 2020 — Machine learning with physicochemical relationships: solubility prediction in organic solvents and water.
6. Tang et al., *Chemical Science*, 2023 — Data-driven discovery of innate immunomodulators via machine learning-guided high throughput screening.

---

## 18. 最后一句话（更新）

> **AI 用统一的水溶终点对完整偶联物做初筛；湿实验用同一终点校准并验证排序；只有“完整偶联物达到可用浓度 + 释放后两端药效保留”才算成功。**  
> 这一节最硬的科学内容，不是“我们用了 AI”，而是“AI 的排序被同一终点的实验校准/证伪，并由此得到可复现的设计规则”。
