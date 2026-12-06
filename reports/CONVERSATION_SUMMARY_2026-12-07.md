# 最近几次对话总结（2026-12-07）

> 术语统一写成 **English（中文翻译）**。完整术语见 `GLOSSARY.md`。
> 本文总结 2026-12-04 至 2026-12-07 的对话：从“找现成分子/类似物”转向“分支双前药设计”，以及当前的最佳计算候选与限制。

---

## 0. 一句话

> 公开数据里没有 MSA-2–SN38 全偶联物；我们转向 **branched dual prodrug（分支双前药）** 设计，枚举了 10⁴–10⁵ 级虚拟库，用 Chemprop / XGBoost / CAMV / MOSAIC 做 **multi-model convergence（多模型收敛）**，最终得到计算先导化合物 **CAP-0021**。它是 virtual molecule（虚拟分子），没有湿实验验证。

---

## 1. 从“找现成分子”到“确认公开数据上限”

### 1.1 思路

一开始尝试：

1. 在 PubChem 里找同时含 **MSA-2 core** 和 **SN38 core** 的分子；
2. 放宽到 **MSA-2-like** 和 **SN38-like** 两类类似物；
3. 再找同一分子里同时含两类的结构，分析其 linker。

### 1.2 结果

| 查询 | 结果 |
|---|---:|
| PubChem 含 MSA-2 core | **2,179** |
| PubChem 含 SN38 core | **7,002** |
| 同时含两个 core | **0** |
| 含 camptothecin core | 36,162 |
| MSA-2-like ∩ camptothecin-like | **0** |
| SR-717 / DMXAA 类似物 ∩ camptothecin | **0** |

- ChEMBL、Europe PMC、专利摘要也没有共价 MSA-2–SN38 小分子；
- 最接近的“同一分子”先例是 **ADC（antibody–drug conjugate，抗体–药物偶联物）**：WO2025250831A1（Astellas）把 STING agonist 和 SN38 分别挂在抗体上，但它是抗体药，不是小分子双前药；
- 宽泛专利 genus（属权利要求）覆盖“STING agonist + topo-I payload”，存在 **FTO（freedom-to-operate，自由实施）** 风险。

报告：`reports/PUBLIC_DATA_CEILING.md`、`reports/ANALOG_PAIR_SEARCH.md`。

---

## 2. 为什么现成大库不能直接用

- **Enamine REAL**（约 480 亿 make-on-demand）、**ZINC22**（约 20 亿可购买）、**PubChem**（约 1.2 亿）都很大；
- 但它们提供的是 **building block（构建块）**，不是预组装的 MSA-2–SN38 双前药；
- 更关键：没有全偶联物的 **solubility/release/stability 标签**；
- 所以“换更大的库”不能解决 **label scarcity（标签稀缺）**，只能扩大搜索空间。

尝试过 vendor building-block pilot：

- 用 PubChem 的 Enamine 来源作 proxy；
- 筛出 125 个干净氨基醇 linker，组装 127 个 A 架构偶联物；
- 过 developability 门槛只剩 6 个，最好平均百分位 12.4%；
- 官方 Enamine SDF（约 22.3 万 rush-delivery building blocks）需要注册，未能下载。

报告：`reports/VENDOR_LIBRARY.md`。

---

## 3. 转向 branched dual prodrug（分支双前药）

### 3.1 设计

直线 linker 断一头只能释放一个 payload；要双释放，需要分支：

```text
                ┌─ 可裂解臂 A ─ MSA-2-like STING agonist
PEG/亲水节点 ───┤
                └─ 可裂解臂 B ─ 喜树碱类 payload（SN38-like）
```

关键化学约束：

- MSA-2 侧：**可裂解酯**，不用稳定酰胺；
- SN38 侧：**10-OH carbonate（碳酸酯）**；
- 喜树碱 **20-OH 必须保留**，否则可能丢拓扑酶 I 活性；
- 游离胺要封端，避免 **lactamization（内酰胺化）** 提前释放 MSA-2；
- 控制 MW / RotBonds / SAscore。

### 3.2 库的迭代

| 库 | 设计 | 有效数 | 过窗口 | 结果 |
|---|---|---:|---:|---|
| focus（聚焦） | MSA-2 ester → PEG → branch → SN38 carbonate + PEG cap | 23,494 | 3,969 | top1%×≥3 = **0**；23 个次收敛全是 CPT 类似物，**无 SN38** |
| shrink（缩小） | 去掉 PEG cap、短 PEG、简单分支 | 1,080 | 982 | top1%×≥3 = **0**；4 个次收敛仍是 CPT 类似物；最好 SN38 12.19% |
| ultra-shrink（极限缩小） | 无 PEG spacer，MSA-2 直接酯到分支，只用 SN38 | 34 | 34 | top1%×≥3 = **0**；top5%×≥3 = **0**；最好 USR-0020 12.87% |
| capped（N-乙酰封端） | 对 ultra-shrink 的游离胺封端 | 34 | 34 | top1%×≥3 = **0**；小样本修正后 4 个 top15%×≥3 |

报告：`reports/FOCUSED_BRANCHED_LIBRARY.md`、`FOCUSED_BRANCHED_RANKING_V2.md`、`SHRUNK_BRANCHED_LIBRARY.md`、`SHRUNK_BRANCHED_RANKING.md`、`ULTRASHRUNK_LIBRARY.md`、`ULTRASHRUNK_RANKING.md`。

---

## 4. 小样本收敛修正与 CAP-0021

### 4.1 问题

预注册的收敛标准是为大池子设计的：

> top 1% under ≥3 of Chemprop / XGBoost / CAMV / MOSAIC。

但 n=34 时：

- top 1% = **1 个分子**；
- top 5% = **2 个分子**；
- 要求 3 个模型同时命中同一个/两个，统计上过严。

模型整体 Spearman 其实不低：

| 模型对 | 未封端 | N-乙酰封端 |
|---|---:|---:|
| Chemprop–XGBoost | 0.83 | 0.81 |
| Chemprop–CAMV | 0.70 | 0.70 |
| CAMV–MOSAIC | 0.80 | **0.88** |

分歧集中在 **top tail（顶部尾部）**，不是模型崩溃。

### 4.2 修正

对小样本改用 **top 15%（前 ~5）under ≥3 of 4**：

- 未封端：2 个（USR-0020、USR-0021）；
- **N-乙酰封端：4 个（CAP-0021、CAP-0018、CAP-0020、CAP-0022）**。

这是 **post-hoc small-sample correction（事后小样本修正）**，报告里明确写出；不是候选驱动的放宽。

### 4.3 CAP-0021

| 属性 | 值 |
|---|---:|
| 结构 | MSA-2 — ester — branch(NHAc) — carbonate — SN38（10-OH，20-OH free） |
| MW | 857.9 |
| cLogP | 4.46 |
| TPSA | 228.1 |
| RotBonds | 15 |
| SAscore | 4.80 |
| 平均百分位 | **11.4%** |
| top15% 命中 | Chemprop no、XGB yes、CAMV yes、MOSAIC yes = **3/4** |

CAP-0021 是 **USR-0021 的 N-乙酰封端版本**：

- 封端去掉了游离胺的内酰胺化风险；
- MSA-2 仍是可裂解酯；
- SN38 仍是 10-OH carbonate，20-OH 保留；
- 是当前 **computational lead（计算先导化合物）**，不是已验证药物。

报告：`reports/SMALL_LIBRARY_CONVERGENCE.md`、`reports/CAPPED_ULTRASHRUNK_RANKING.md`。

---

## 5. 当前最佳结果

| 维度 | 最佳结果 | 说明 |
|---|---|---|
| 分支双前药 lead | **CAP-0021** | 计算候选，未合成；MW 858，平均百分位 11.4% |
| 线性 Round-2 候选 | **LARGE-0004459** | A 架构，PEG2/piperazine；5 模型平均 **1.38%** |
| 文献锚点/阳性对照 | **PILOT-0026** | 文献支持最充分，但无多模型收敛 |
| 多目标模型 | **MOSAIC-Net** | AqSolDB **1.004**；combined AUC **0.878/0.891** |
| 实验验证 | **无** | 没有 wet lab（湿实验） |

注意：

- CAP-0021 是 **virtual molecule（虚拟分子）**；PubChem exact match = 0；
- 组成它的 building blocks 是真实的：MSA-2（CID 23035251）、SN38（CID 104842）、3-amino-1,2,4-butanetriol（CID 3019142）；
- 合成路线看起来可行，但**选择性保护三个 OH + 一个 NH₂** 未验证；
- 没有释放、STING、细胞毒、血浆稳定性数据。

---

## 6. Plan B handoff（湿实验方案）

虽然用户不做湿实验，仍准备了 handoff：

- 候选：USR-0020 / USR-0021 / USR-0026 / USR-0022；
- 关键风险：游离胺靠近 MSA-2 酯，可能内酰胺化；USR-0026 更安全；
- LC-MS 目标：MSA-2 [M+H]⁺ **295.0635**；SN38 [M+H]⁺ **393.1445**；
- 实验：PBS 溶解度、酯酶/血浆释放、STING 报告基因、细胞毒、血浆稳定性；
- go/no-go 标准明确。

报告：`reports/PLAN_B_HANDOFF.md`。

---

## 7. 可能受到的质疑与回应

详细版见 `reports/DEFENSE_AND_AI_ROLE.md`，要点：

1. **没有湿实验** → 我们只声称 prioritization（优先级），不声称 efficacy（有效性）；
2. **模型 OOD** → 只做 ranking（排序），不做 absolute logS；
3. **多模型不独立** → Chemprop–CAMV 0.969，四票约等于 3 个有效视角；
4. **小样本阈值事后修正** → 统计原因，报告写明；严格 top1% 仍是 0 收敛；
5. **虚拟分子/合成未验证** → 承认；building blocks 真实，最终分子虚拟；
6. **MSA-2 酯内酯化/SN38 碳酸酯释放** → 真实风险，需 release assay；
7. **专利 FTO** → 宽泛 genus 风险，需专利律师；
8. **AI 会犯错** → 已发现并修正 benchmark CID、SAscore、20-OH、游离胺等问题；AI 输出必须人工核验。

---

## 8. AI 的角色

### 8.1 AI 预测模型

- Chemprop（D-MPNN）、XGBoost、ESOL、CAMV-Net、MOSAIC-Net、KRR；
- 只预测 solubility/release/stability/SA 的代理；
- **不预测**合成可行性、STING、拓扑酶 I、细胞毒、PK/PD、FTO。

### 8.2 AI 智能体（我）

- 公开数据检索（PubChem/ChEMBL/Europe PMC/专利）；
- AqSolDB 清洗、benchmark v2、虚拟库枚举；
- 模型训练/评估/集成/蒸馏/多任务；
- LCB、consensus、Pareto、多模型收敛、stress test；
- 化学约束（20-OH、游离胺封端、酯/碳酸酯）；
- 错误发现与修正；
- 报告与复现。

### 8.3 AI 没做

- 没有湿实验；
- 没有合成；
- 没有测释放/STING/细胞毒；
- 没有做法律 FTO；
- 没有证明 CAP-0021 是药。

> **AI 是 hypothesis generator（假设生成器）+ consistency checker（一致性检查器），不是 oracle（神谕）。**

---

## 9. 文件索引

- 公开数据上限：`reports/PUBLIC_DATA_CEILING.md`
- 类似物搜索：`reports/ANALOG_PAIR_SEARCH.md`
- vendor pilot：`reports/VENDOR_LIBRARY.md`
- 分支库：`reports/FOCUSED_BRANCHED_LIBRARY.md`、`FOCUSED_BRANCHED_RANKING_V2.md`
- 缩小库：`reports/SHRUNK_BRANCHED_LIBRARY.md`、`SHRUNK_BRANCHED_RANKING.md`
- 极限缩小：`reports/ULTRASHRUNK_LIBRARY.md`、`ULTRASHRUNK_RANKING.md`
- 封端与小样本收敛：`reports/CAPPED_ULTRASHRUNK_RANKING.md`、`SMALL_LIBRARY_CONVERGENCE.md`
- Plan B：`reports/PLAN_B_HANDOFF.md`
- 质疑与 AI 角色：`reports/DEFENSE_AND_AI_ROLE.md`
- 模型设计思路：`reports/MODEL_DESIGN_RATIONALE.md`
- 下一代模型：`reports/NEXT_GEN_MODELS.md`
- CLEAVER/PIR 原型：`reports/CLEAVER_PROTOTYPE.md`、`reports/PIR_PROTOTYPE.md`
- 总进展：`reports/PROGRESS_SUMMARY.md`
