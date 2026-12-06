# 结果质疑与 AI 角色说明

**Date:** 2026-12-07

## Part 1. 这个结果会被哪些质疑，以及合理回应

### Q1. “没有湿实验，凭什么说这个分子有效？”

**回应：我们没有说它有效。**

- CAP-0021 是 **computational lead（计算先导化合物）**，不是已验证药物；
- 模型只做 **solubility/release/stability 代理排序**，不预测 STING 活性、拓扑酶 I 活性、细胞毒、PK/PD；
- 报告里明确写“没有 wet lab（湿实验）”“不是 proof（证明）”。

**可以承认的边界：** 释放、STING、细胞毒、血浆稳定性全部未知；CAP-0021 可能实验失败。

---

### Q2. “模型训练在 AqSolDB 小分子上，偶联物是 out-of-domain（域外），排序可信吗？”

**回应：不可信到“绝对溶解度”，只可用于相对排序。**

- AqSolDB 中位 MW ~221；偶联物 MW ~800–1,300，Tanimoto 到训练集很低；
- 我们从头到尾只声称 **ranking（排序）**，不声称 absolute logS；
- benchmark v2 只用于外部评估，且报告了宽 CI；
- 模型在域内的 RMSE ~1.0，但域外误差未知。

**可以承认的边界：** OOD 是根本限制；模型分数不能当实验值。

---

### Q3. “多模型收敛不是独立验证，Chemprop 和 CAMV 相关 0.969。”

**回应：对，我们主动报告了这一点。**

- CAMV 用 Chemprop 软标签做过 distillation（蒸馏），所以两者高度相关；
- 报告里明确写“四票约等于 3 个有效视角”；
- 压力测试（stress test）专门加入 KRR 作为独立弱模型，结果并不支持原三候选；
- 我们没有把“多模型”包装成“独立验证”。

**可以承认的边界：** 真正独立的模型只有 KRR，而 KRR 很弱（RMSE 1.545），既不能确认也不能证伪。

---

### Q4. “小样本 top15% 阈值是事后改的，是不是在凑结果？”

**回应：是事后修正，但原因是统计，不是 candidate-driven（候选驱动）。**

- n=34 时 top 1% = **1 个分子**，top 5% = **2 个**；
- 要求 3 个模型同时命中同一个/两个分子，几乎不可能；
- 模型整体 Spearman 0.56–0.88，分歧在 top tail；
- 改用 top15%（前 5）under ≥3 是 **small-sample correction（小样本修正）**，在报告 `SMALL_LIBRARY_CONVERGENCE.md` 里写明；
- 即使如此，CAP-0021 也只是“best available”，不是“top1% 收敛”。

**可以承认的边界：** 这不是预注册的原始标准；如果审稿人要求严格 top1%，结果是“0 个收敛”，我们照实报告。

---

### Q5. “枚举库是虚拟的，CAP-0021 根本买不到，也未必合成得出来。”

**回应：对，它是 virtual molecule（虚拟分子），不是 real compound（真实化合物）。**

- 组成它的 building blocks 是真实的：MSA-2、SN38、3-amino-1,2,4-butanetriol；
- 完整结构在 PubChem exact match = 0；
- 反应是酯化 + 碳酸酯化 + N-乙酰化，化学上合理，但**选择性保护未验证**；
- 合成可行性是 chemistry judgment（化学判断），不是模型预测。

**可以承认的边界：** 没有合成路线验证、没有产率、没有纯化数据；CAP-0021 可能做不出来。

---

### Q6. “MSA-2 酯不会内酯化吗？SN38 碳酸酯能释放吗？”

**回应：这是真实风险，我们做了化学约束，但不能消除。**

- MSA-2 用可裂解酯，而不是稳定酰胺；但 MSA-2 的 γ-酮酸酯有 lactonization risk（内酯化风险）；
- CAP-0021 的分支酯位阻较大，可能降低内酯化，但不能保证；
- SN38 10-OH carbonate 有 CL2A-SN38 临床先例，但释放速率未知；
- 20-OH 必须保留，我们已用 SMARTS 过滤；
- 这些都必须用 **release assay（释放测定）** 验证。

**可以承认的边界：** 没有释放数据；酯/碳酸酯的实际稳定性未知。

---

### Q7. “N-乙酰封端会不会影响 STING 活性？”

**回应：封端在 linker 的分支胺上，不在 MSA-2 药效团上。**

- MSA-2 的苯并噻吩-二甲氧基-酮羰基骨架保持不变；
- 封端目的是防止游离胺对 MSA-2 酯的内酰胺化；
- 但封端会改变溶解度、电荷、透膜，可能影响细胞摄取；
- 最终活性仍取决于释放出的游离 MSA-2。

**可以承认的边界：** 封端类似物的活性没有实验数据。

---

### Q8. “benchmark 只有 20 个结构，AUC 0.878 可信吗？”

**回应：点估计好看，但 CI 很宽，不能声称显著。**

- combined primary n=14、49 对；combined+both n=16、64 对；
- 95% CI 很宽（如 0.63–1.00）；
- 我们明确写“best point estimate（最佳点估计），not significant（不显著）”；
- benchmark 不参与训练，但参与模型选择，存在 selection bias（选择偏差）。

**可以承认的边界：** 20 个结构不足以证明泛化；需要更大外部 benchmark。

---

### Q9. “AI 会不会编数据/写错代码？”

**回应：会，而且我们确实发现并修正了多处错误。**

已发现并修正：

- benchmark v1 的 MC-β-glucuronide-MMAE CID 错误；
- Val-Cit-PABC-SN38 溶解度归属错误；
- large library 的 SAscore 全 NaN、synth_score 恒为 0.5；
- 分支库的 20-OH 被误修饰；
- 游离胺内酰胺化风险；
- 小样本阈值不合理。

这些都在报告里记录；代码和中间文件可复现。但 **AI 输出必须人工核验**，不能盲信。

---

### Q10. “专利 FTO 怎么办？”

**回应：真实风险，未解决。**

- WO2025250831A1、JP2026503087A、US20260078219A1 等宽泛权利要求覆盖“STING agonist + topo-I payload”；
- 没有具体 MSA-2–SN38 实例，但 genus claim（属权利要求）可能覆盖；
- 这不是法律意见，需要专利律师做 FTO（freedom-to-operate，自由实施）检索。

**可以承认的边界：** 科学上新颖 ≠ 法律上可实施。

---

## Part 2. AI 扮演的角色与具体工作

这里要区分两种“AI”：

1. **AI as predictive models（作为预测模型的 AI）**：Chemprop、XGBoost、CAMV、MOSAIC；
2. **AI as agent（作为智能体的 AI）**：我，负责检索、写代码、训练、评估、写报告。

### 2.1 AI 预测模型做了什么

| 模型 | 输入 | 输出 | 作用 | 局限 |
|---|---|---|---|---|
| Chemprop（D-MPNN） | 分子图 | logS | 主溶解度排序 | 小分子训练，OOD |
| XGBoost | 30 RDKit 描述符 | logS | 独立经典视角 | 同样 OOD |
| ESOL | cLogP/MW/RotBonds | logS | 物理启发式，5% 权重 | 很弱 |
| CAMV-Net | 整分子图 + 片段图 + 描述符 | logS + uncertainty | 偶联物多视图 | 蒸馏自 Chemprop，相关性高 |
| MOSAIC-Net | 整分子 + 模块 + 化学先验 | solubility / release / stability / SA | 多目标 | release/stability 是规则弱标签 |
| KRR | Morgan 指纹 | logS | 独立弱模型 | RMSE 1.545，仅敏感性 |

**它们不做的事：**

- 不预测合成可行性；
- 不预测 STING 活性、拓扑酶 I 活性、细胞毒；
- 不预测 PK/PD、毒性、FTO；
- 不证明任何分子“有效”。

### 2.2 AI 智能体（我）做了什么

| 阶段 | 具体工作 |
|---|---|
| **Literature / public data** | PubChem/ChEMBL/Europe PMC/专利检索；MSA-2/SN38 core 双交集；公开数据上限报告 |
| **Data curation** | AqSolDB 清洗、scaffold split、描述符、benchmark v2 构建与纠错 |
| **Library design** | 反应 SMARTS 枚举、fragment 组合、MW/core/反应性过滤；vendor building-block pilot |
| **Model training** | Chemprop ensemble、XGBoost、CAMV SSL/distill、MOSAIC 四目标、foundation model probes |
| **Screening** | LCB、consensus、多模型收敛、Pareto、stress test、pre-registration |
| **Chemistry reasoning** | 20-OH 保留、游离胺封端、酯/碳酸酯选择、内酰胺化风险 |
| **Error finding** | benchmark CID 错误、SAscore 缺陷、20-OH 误修饰、小样本阈值问题 |
| **Documentation** | 报告、模型卡、复现脚本、limitations |

### 2.3 AI 没有做什么

- 没有做湿实验；
- 没有合成任何分子；
- 没有测释放、STING、细胞毒；
- 没有做 FTO 法律判断；
- 没有证明 CAP-0021 是药。

### 2.4 AI 工作的三个特点

1. **AI 是 hypothesis generator（假设生成器）**：把 10⁹ 空间压到几个候选；
2. **AI 是 consistency checker（一致性检查器）**：多模型、多任务、压力测试、负结果；
3. **AI 不是 oracle（神谕）**：模型 OOD、标签稀缺、相关性高，输出必须实验验证。

---

## Part 3. 一句话总结

> **这个结果是一个透明的 computational prioritization package（计算优先级包）：它把设计空间压到 CAP-0021 等少数候选，并如实报告了 OOD、模型相关性、小样本阈值、合成与 FTO 风险；它没有、也不能证明这些分子有效。AI 的角色是“生成 + 排序 + 自查”，不是“证明”。**
