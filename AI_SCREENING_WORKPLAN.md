# AI 筛选工作执行计划（AI Screening Workplan）

**项目**：MSA-2–SN38 亲水双前药的 AI 初筛  
**日期**：2026-11-30  
**目标**：完成 AI 初筛，输出一份**可合成、可验证的候选清单（8–12 个）**，附不确定性、合成路线和实验校准方案。  
**不包含**：论文写作；湿实验本身；对绝对溶解度的过度承诺。

> 术语首次出现时统一写成 **English（中文翻译）**；完整对照见 [reports/GLOSSARY.md](reports/GLOSSARY.md)。

---

## 0. 什么算“AI 筛选完成”

### 0.1 初筛完成（v1，不依赖新湿实验）

必须交付：

1. **数据包**：AqSolDB + STING 数据 + 已知 MSA-2 前药/SN38 linker 证据表；含来源、清洗、标准化。
2. **虚拟库**：10³–10⁴ 个完整 `MSA-2–linker–SN38` 结构；含 linker 类型、trigger、连接位点、构建块、合成路线。
3. **模型包**：溶解度 / logD / 聚集 / 释放 / 合成可行性；含训练、验证、适用域、不确定性、baseline、ablation。
4. **排序结果**：Top 20–50 表；Top 8–12 合成候选；含预测性质、不确定性、化学多样性、合成路线。
5. **报告**：方法、结果、限制、下一步；可复现代码与环境。
6. **实验校准方案**：阳性对照、naive/PEG 对照、同一水溶终点、rank correlation 分析计划。

### 0.2 闭环完成（v2，需要湿实验）

- 合成 Top 8–12（或最低 3 个：阳性对照 + 2 个 AI-top）。
- 用同一水溶终点测溶解度；测释放、STING、细胞毒。
- 拟合校准 / 计算 rank correlation；更新模型；可选第二轮。

### 0.3 验收标准

- 回顾性验证：模型能把已知“更溶解/更易释放”的前药排在前面（定性或 Spearman > 0.5，视数据量）。
- 每个 Top 候选通过硬过滤，且有可执行的合成路线。
- 每个候选都有不确定性/适用域标记。
- Baseline 对比显示 AI 排序有增量价值；如果没有，诚实报告。
- 交付包可以直接交给化学家合成。

---

## 1. 当前状态（2026-11-30）

| 项目 | 状态 | 说明 |
|---|---|---|
| Python | 3.11.18 | conda env `ailinker`，位于 `/root/miniforge3/envs/ailinker` |
| RDKit | 2026.09.2 | 已安装并通过反应烟雾测试 |
| numpy/pandas/sklearn | 2.4.6 / 3.1.1 / 1.9.1 | 已安装 |
| PyTorch | 2.15.0+cu132 | CUDA available = True |
| Chemprop | 2.3.1 | 已安装 |
| pymoo / Optuna / SHAP | 0.6.2 / 5.1.0 / 0.51.0 | 已安装 |
| xgboost / lightgbm / umap | 3.2.0 / 4.7.0 / 0.6.0 | 已安装 |
| GPU | RTX 3080 Ti, 12 GB | CUDA runtime 13.2 |
| 磁盘 | 242 GB 可用（/downloads） | 足够 |
| 数据/虚拟库 | AqSolDB 已下载并整理；scaffold split 完成 | train 8,095 / valid 935 / test 950；STING 数据与证据表待做 |
| 模型 | Chemprop + 5-model ensemble + RF/XGBoost 已训练 | Ensemble test RMSE 1.006, R² 0.811；单模型 1.022；不确定性未校准 |
| 虚拟库/排序 | Pilot 207 conjugates 已构建并排序 | Top 12 diverse；报告 `reports/pilot_library_report.md` |
| 深度模型 | ChemBERTa-2 微调完成 | Test RMSE 1.335 vs Chemprop 1.022；未超过基线；MolFormer 保留 |
| 数据审计/扩展 | AqSolDB 审计 + CASR-1/Biogen/BigSolDB/ASAP 合并 | 22,901 unique；conjugate 0% Tanimoto > 0.3；报告 `reports/data_audit_report.md`、`reports/merged_dataset_report.md` |
| 召回–精排 | 8,214 个扩展 conjugate 库 + 冷启动/蒸馏原型 | rules 1% 预算召回 18.3%；蒸馏 1% seed 召回 34.8%；报告 `reports/recall_rank_method_review.md` |
| 高精度筛选 | conformal + 多模型共识 + 保守 LCB + 校准批次 | 90% conformal 区间 ±1.61 log；cp+xb 共识 test RMSE 0.977；校准批次 7 个（含阳性/阴性对照）；报告 `reports/high_precision_screening.md` |
| 合并排名 | pilot 207 + expanded 8,214 同池比较 | EXP-00615 #1、EXP-00608 #2、PILOT-0026 #3；无候选同时超过 PILOT-0026 的两个模型；报告 `reports/combined_precision_comparison.md` |
| 测试集/验证 | AqSolDB scaffold split n=950；Chemprop RMSE 1.006 / R² 0.811 / Spearman 0.903；consensus 0.975 / 0.823 / 0.914 | 报告 `reports/test_set_performance.md`；前瞻性方案 `reports/prospective_validation_plan.md` |
| 主动学习 | expected improvement 选第二批 | EI top：EXP-00221 / EXP-00607 / EXP-00596；报告 `reports/active_learning_batch.md` |
| 大规模库/召回 | 882,073 unique（94,783 2-frag + 808,720 3-frag，去重）；broad filter 257,215 | 1% seed 蒸馏：top-1% recall 70.5%，Spearman 0.973；全量 Chemprop 89 min vs 级联 2.6 min；报告 `reports/merged_large_library_scaleup.md`、`reports/large_recall_benchmark.md` |
| 10^9 非枚举搜索 | 3.51×10^9 理论空间；780k partial linker，4,993 full conjugate，2,000 Chemprop，121 s | **BEAM-000134**：Chemprop −2.62 / XGBoost −3.59，超过 PILOT-0026（−3.24 / −4.12），但 MW 1,213，第二轮；报告 `reports/beam_search_billion.md`、`reports/beam_search_billion_analysis.md` |
| Mini-BEAM 系列 | 35 个 linkers → 35 个 conjugate；最佳 Chemprop −3.74 / XGBoost −3.46 | 未保留 BEAM-000134 的 Chemprop 优势；是 size/permeability trade-off；报告 `reports/mini_beam_series.md` |
| 重训对比 | merged strict 19,352 vs AqSolDB 8,095；同一 test 950 | Chemprop 1.006→1.207；XGBoost 1.090→1.173；Aq-priority/CASR-1 也差；**更多数据反而更差**；报告 `reports/merged_retraining_report.md` |
| CheMeleon | 9.3M D-MPNN 基础模型，AqSolDB 同 split 微调 | test RMSE **1.094** / R² 0.777 / Spearman 0.889；**未超过 318K Chemprop（1.006）**；模型容量/预训练不是主要杠杆；报告 `reports/chemeleon_retraining.md` |
| 文献/专利证据 v1 | Europe PMC 全文/摘要 + patent snippets | **35 rows / 18 sources**；7 条规则；**无 MSA-2–SN38 全偶联物溶解度公开数据**；支持 A+PEG/piperazine+carbonate；报告 `reports/literature_evidence_report.md` |
| 文献/专利证据 v2 | Europe PMC 47 个查询 + OA 全文 + 摘要；`SRC:PAT` | **200 rows**（Tier A 35 / B 100 / C 40 / P 25；7 numeric candidates；53 negative context）；61 sources、27 patents；报告 `reports/literature_evidence_v2_report.md` |
| 负样本基准 v2 | Matsuda 13 linker-payload + PubChem SMILES + SN38 前药 | **21 行 / 20 个结构**（13 完整 LP + 7 前药 + 1 行纯文本）；LP 水任务 Chemprop **0.958**；联合前药任务 Chemprop **0.653**，cLogP **0.816**；报告 `reports/linker_payload_benchmark_eval_v2.md` |
| 负样本训练实验 | AqSolDB 二分类 + 文献 LOO + merged negatives + PEG-aware 特征 | AqSolDB test AUC 0.985；文献 benchmark 0.688；LOO 加权 **0.375**；merged 2,067 negatives 0.688；**naive augmentation 不提升**；报告 `reports/negative_aware_solubility.md`、`reports/peg_aware_features.md` |
| 自研 CAMV-Net（偶联物感知多视图网络） | 整分子 GNN（图神经网络）+ 片段 GNN + 描述符；30k 虚拟 SSL（自监督）+ 软标签蒸馏；可选 Chemprop-FP（指纹） | AqSolDB test（测试集）**1.014**（4-model ensemble 集成）/ **0.990**（blend 混合）；LP（连接子–载荷）water 0.583 → distill（蒸馏）**0.958** / FP **1.000**；combined（联合任务）仍难（cLogP 计算亲脂性 0.816）；报告 `reports/CAMV_MODEL_REPORT.md`、`reports/CAMV_PAPER_NARRATIVE.md` |
| 基础模型对比 | MolFormer-XL 微调（fine-tune）；Uni-Mol v1/v2 frozen（冻结）+ MLP probe（探针） | MolFormer test 1.13 / LP water 0.542；Uni-Mol v1 probe 1.345 / 0.417；**都未超过 Chemprop/CAMV**；报告 `reports/molformer_eval.md`、`reports/unimol_unimolv1_probe.md` |
| 最终 consensus（共识） | Chemprop + CAMV+distill + (−cLogP) 等权 rank average（排名平均） | LP water **1.000**、LP all **0.845**、combined **0.816**、both **0.859**；报告 `reports/consensus_ensemble.md` |
| 自研 MOSAIC-Net（多目标） | 四目标：溶解度 + 释放 + 稳定性 + 合成；whole/module/chemistry 三视图 + interaction transformer（交互 Transformer）；规则弱标签 + AqSolDB | AqSolDB test RMSE **1.004**；LP water 0.958、combined **0.878**、both **0.891**（单模型最好点估计，CI 宽）；Pareto（帕累托）排序；目标定义缺口分析；报告 `reports/MOSAIC_MODEL_REPORT.md`、`reports/MOSAIC_PAPER_NARRATIVE.md` |
| 文献 prior 复核 | Top 20 候选 + PEG/piperazine/architecture 规则 | **20/20 通过**；combined 排序前三 EXP-00618、PILOT-0026、EXP-00615；报告 `reports/literature_prior_candidates.md` |
| 代码仓库 | 已有 `.git`，remote 指向 `sid-lyu/AI_LINKER` | 尚未提交 |

**结论**：Chemprop 仍是当前最佳溶解度模型（test RMSE 1.022；ensemble 1.006）；ChemBERTa-2 微调后为 1.335，未超过基线；MolFormer 保留。数据审计显示 conjugate 与 AqSolDB 化学空间距离很远（0% Tanimoto > 0.3），公共数据合并后约 22,901 个唯一小分子，仍不能替代 conjugate 实验数据。下一步是复核 Top 12、合成 3–5 个并进行实验校准。ADMET-AI、AiZynthFinder、MolGpKa 作为可选独立环境，按需安装（见 `env/README.md`）。

---

## 2. 需要什么（输入清单）

### 2.1 科学/实验输入（需要你拍板）

| 项目 | 需要确认 | 默认建议 |
|---|---|---|
| 水溶终点 | 介质、pH、温度、目标浓度、时间、过滤方式、DMSO 上限 | PBS pH 7.4；25°C（主）/37°C（次）；0.5–2 mg/mL；24 h；0.22 µm 过滤 + HPLC；DMSO ≤1% |
| 单体 | MSA-2/SN38 是否固定；是否加类似物 | 固定；不加大规模类似物，主线是 linker |
| 合成能力 | 能合成几个；能做哪些反应 | 最低 3 个；理想 8–12 个；酯/酰胺/碳酸酯/点击 |
| 阳性对照 | 选哪个文献验证 linker | MSA-2–PEG–SN38 碳酸酯（最简单、先例最强） |
| 构建块 | 用哪家供应商 | Enamine / ZINC；优先可购、便宜、纯度明确 |
| 库范围 | 只做文献验证化学，还是探索新化学 | 只做文献验证化学；降低失败风险 |
| 评分权重 | 溶解度/释放/稳定/合成/毒性 | 先用 Pareto，不做单一权重；必要时 AHP |
| 湿实验时间 | 何时能开始合成/测试 | 决定闭环迭代节奏 |

### 2.2 数据输入

| 数据 | 用途 | 来源 |
|---|---|---|
| AqSolDB（logS） | 训练溶解度先验模型 | Harvard Dataverse, DOI: 10.7910/DVN/OVHAW8 |
| ChEMBL / BindingDB / PubChem | STING 活性、人源数据 | 公开数据库 |
| MSA-2 前药文献/专利 | 回顾性验证、linker 证据 | ChemMedChem 2024；CN119219600；Pt(IV) 文献 |
| SN38 linker / ADC 文献 | 释放/稳定性证据 | CL2A/CL2E、FDA 文档、sacituzumab govitecan 文献 |
| 构建块 | 虚拟库枚举 | Enamine BB、ZINC、Mcule |
| 反应模板 | 枚举 | 自己定义 SMARTS；用已知反应验证 |

### 2.3 软件/算力

- **环境**：conda/miniforge，Python 3.10 或 3.11；RDKit（conda-forge）。
- **建模**：Chemprop、scikit-learn、ADMET-AI、MolGpKa、AiZynthFinder。
- **多目标**：pymoo 或自写 Pareto；可选 Optuna。
- **可视化**：matplotlib/seaborn；RDKit 画结构。
- **GPU**：PyTorch + CUDA（RTX 3080 Ti）；Chemprop 可用 GPU。
- **可复现**：Git、`environment.yml` / `requirements.txt`、固定随机种子、数据版本。
- **存储**：242 GB 足够；建议 `data/raw`、`data/processed`、`library/`、`models/`、`results/`。

---

## 3. 工作分解（WBS）

### Phase 0：范围与终点（2–3 天）

- [ ] 写 `solubility_SOP.md`：介质、pH、温度、浓度、时间、过滤、DLS、DMSO 记录。
- [ ] 确认单体集合：MSA-2/SN38 固定；人源 STING 证据；免疫细胞毒性。
- [ ] 确认库范围：只做文献验证的 linker 化学。
- [ ] 确认合成能力与候选数量。
- [ ] 确认硬过滤与评分策略。
- **输出**：`00_scope.md`、`solubility_SOP.md`、`decisions.md`。

### Phase 1：数据整理（1 周）

- [x] 下载 AqSolDB；标准化 SMILES；去重；保留 logS、pH、温度、来源。
- [x] 生成 aqsoldb_clean.csv + data card + scaffold split（seed 735；train 8,095 / valid 935 / test 950）。
- [ ] 查询 ChEMBL/BindingDB/PubChem 的 STING 数据；筛选人源 assay；建单体表。
- [x] 提取 MSA-2 前药（γ-丁内酯、氨基酸酯、Pt(IV)）的结构/溶解度/释放（v1）。
- [x] 提取 SN38 linker（CL2A/CL2E 等）的稳定性/释放（v1）。
- [x] 建 `literature_evidence_table.csv`：35 rows / 18 sources；linker 类型、证据、条件、结果、置信度。
- [x] 扩展至 200 行（`literature_evidence_table_v2.csv`；Tier A/B/C；含 negative samples）。
- [x] 建 SMILES-resolved linker-payload 负样本基准 v2（21 行 / 20 个结构；LP 水任务 Chemprop 0.958；联合前药任务 0.653 vs cLogP 0.816）。
- [ ] 审计 7 条 numeric candidates；把确认的数值行提升为 Tier B。
- [x] 尝试扩展 benchmark 至 30–50 个结构：公开数据只支持 **13 个完整 LP + 7 个前药**；30–50 需要 vendor/inferred 标签，已明确不做。
- **输出**：`data/processed/aqsoldb.csv`、`monomer_table.csv`、`evidence_table.csv`。

### Phase 2：虚拟库构建（1 周）

- [ ] 定义反应 SMARTS：酯、酰胺、碳酸酯、氨基甲酸酯、二硫键、β-葡萄糖醛酸、PEG、短肽。
- [ ] 准备构建块清单（胺、醇、酸、硫醇、糖）；过滤反应性/不可购。
- [ ] 枚举完整 `MSA-2–linker–SN38`；硬过滤；去重。
- [ ] 计算描述符：MW、logP、logD₇.₄、TPSA、HBD/HBA、可旋转键、净电荷。
- [x] 先做 pilot（207 个）；检查结构合理性；再扩到 10³–10⁴。
- [x] 扩展库 v1：**8,214 个 conjugate**（30 个双价 fragment × 6 architectures；`scripts/10_build_expanded_library.py`）。
- [ ] 扩展到 10^5–10^6；必要时用 synthon-based 非枚举召回。
- **输出**：`data/processed/expanded_conjugates.csv`、`data/processed/expanded_library_summary.json`。

### Phase 3：模型开发与验证（1–2 周）

- [x] 基线模型：logP/TPSA + RF；Chemprop（test RMSE 1.022, R² 0.805）。
- [x] 溶解度模型：AqSolDB 训练；scaffold split；单模型；报告 RMSE/MAE/R²。
- [x] Chemprop 5-model ensemble（test RMSE 1.006, R² 0.811）。
- [x] ChemBERTa-2 微调（test RMSE 1.335；未超过 Chemprop）。
- [ ] MolFormer 微调（保留）。
- [ ] 不确定性校准（conformal / 实验校准）。
- [ ] logD：MolGpKa + Crippen；用已知 logD 数据验证（如有）。
- [ ] 聚集：规则/Aggregation Advisor；先做粗筛。
- [ ] 释放：linker 类型规则 + 已知半衰期；必要时 QSAR。
- [ ] 合成可行性：SAscore + AiZynthFinder + 构建块可购性。
- [ ] 不确定性：ensemble variance；适用域（与训练集相似度）。
- [ ] Baseline：随机、PEG-only、logP-only、单目标。
- [ ] Ablation：去掉溶解度/释放/合成模块。
- [ ] 回顾性验证：MSA-2 前药、SN38 linker。
- **输出**：`models/`、`validation_report.md`、`model_cards.md`。

### Phase 4：排序与候选选择（3–5 天）

- [x] Pilot 207 conjugates ranked; top 12 diverse selected (`reports/pilot_library_report.md`).
- [x] 召回–精排原型：8,214 库；rules / global surrogate / similarity / oracle 蒸馏；报告 `reports/recall_rank_method_review.md`、`reports/recall_rank_prototype.md`、`reports/distill_recall_report.md`。
- [x] 高精度筛选：split-conformal + Chemprop/XGBoost/ESOL 共识 + 保守 LCB；校准批次 `results/metrics/calibration_batch.csv`；报告 `reports/high_precision_screening.md`。
- [x] 主动学习：expected improvement 选第二批；`results/metrics/active_learning_candidates.csv`；报告 `reports/active_learning_batch.md`。
- [ ] 完整级联：HNSW 相似性召回 + 蒸馏代理 + 多目标精排 + 多样性约束（10^5–10^6 库）。
- [ ] 硬过滤：MW、logP、TPSA、PAINS、反应性基团、合成步数、构建块可购。
- [ ] 软评分：predicted logS、logD、聚集、释放、合成、毒性。
- [ ] Pareto / desirability；敏感性分析（权重变化是否改变 Top 10）。
- [ ] 多样性选择：按 linker 类型/骨架聚类，每类取 top。
- [ ] Top 20–50 表；Top 8–12 合成候选。
- [ ] 合成路线检查（AiZynthFinder/SAscore）；标记风险。
- **输出**：`results/ranked_candidates.csv`、`results/top_candidates.sdf`、`screening_report.md`。

### Phase 5：交接与实验校准方案（2–3 天）

- [ ] 选阳性对照、AI-top、naive/PEG 对照。
- [ ] 写实验矩阵：溶解度（同一终点）、释放、STING、细胞毒、协同。
- [ ] 写 rank correlation / calibration 分析计划（n 小则描述性）。
- [ ] 写合成交接包：结构、路线、构建块、预期性质。
- **输出**：`experimental_plan.md`、`candidate_table.xlsx`、`handoff/`。

### Phase 6：湿实验校准（合成后）

- [ ] 合成 3–12 个候选。
- [ ] 测溶解度和释放。
- [ ] 测 STING/细胞毒。
- [ ] 计算 rank correlation；更新模型；下一轮（可选）。
- **输出**：`calibration_report.md`、`updated_model/`。

---

## 4. 关键路径与依赖

```
环境搭建
   ↓
终点 SOP + 单体集合（Phase 0）
   ↓
数据整理（Phase 1）──→ 模型先验（Phase 3）
   ↓                        ↑
虚拟库（Phase 2）──────────┘
   ↓
排序（Phase 4）
   ↓
交接（Phase 5）──→ 湿实验（Phase 6）──→ 校准/迭代
```

**阻塞项：**

- 终点 SOP 未定 → 模型目标不清。
- 数据未整理 → 模型无法训练。
- 虚拟库未建 → 无法排序。
- 构建块不可购 → 候选不可合成。
- 湿实验未开始 → 无法校准（但不阻塞初筛）。

---

## 5. 数据与模型设计（具体）

### 5.1 数据整理

**AqSolDB：**

- 约 1 万条 logS 数据；保留 SMILES、logS、pH、温度、来源。
- 标准化：去盐、质子化、去重；保留原始 SMILES 以便追溯。
- 划分：scaffold split；报告 train/valid/test。
- 外部验证：如有独立数据集，单独测试。

**STING 数据：**

- 只保留人源 STING assay（THP-1、HEK-Blue、PBMC、binding）。
- 记录 EC50/IC50、assay 类型、细胞系、参考文献。
- 数据量小，不强行训练 STING 模型；用于单体筛选和释放后活性验证。

**前药/ linker 数据：**

- MSA-2：γ-丁内酯、氨基酸酯、Pt(IV) 偶联物；记录溶解度/释放。
- SN38：CL2A/CL2E、PEG-SN38、葡萄糖醛酸-SN38；记录稳定性/释放。
- 用于回顾性验证和规则校准，不直接混入 AqSolDB 训练集（除非结构相近）。

### 5.2 模型

| 任务 | 首选 | 备选 | 评价 |
|---|---|---|---|
| 溶解度 | Chemprop (AqSolDB) | RF + 描述符 | RMSE/MAE/R²；scaffold split |
| logD₇.₄ | MolGpKa + Crippen logP | 经验规则 | 与已知 logD 比较 |
| 聚集 | 规则/Aggregation Advisor | DLS 校准 | 粗筛，不追求精确 |
| 释放 | linker 类型规则 + 文献半衰期 | QSAR（如有数据） | 分类/排序 |
| 合成 | SAscore + AiZynthFinder | 构建块可购性 | 通过/不通过 |
| 毒性 | ADMET-AI | 规则 | 硬过滤 |
| 多目标 | Pareto | desirability | Top 候选稳定性 |

**不确定性：**

- Ensemble（5–10 个模型）方差。
- 适用域：与训练集最近邻 Tanimoto；低于阈值标记“out-of-domain”。
- 对 out-of-domain 候选，只做排序，不做绝对预测。

**Baseline / Ablation：**

- Random、PEG-only、logP-only、单目标（只看 logS）。
- 去掉溶解度/释放/合成模块，观察 Top 10 变化。
- 如果 AI 排序不比 baseline 好，诚实报告。

### 5.3 评分与排序

- **硬过滤**：MW ≤ 1500（可讨论）、logP ≤ 6、TPSA、PAINS、反应性基团、合成步数 ≤ 8、构建块可购。
- **软评分**：predicted logS、logD₇.₄、聚集概率、释放评分、合成评分、毒性。
- **Pareto**：先不设权重；让化学家看到 trade-off。
- **复合分**（可选）：`Score = w1*logS + w2*logD + w3*release + w4*synth + w5*(1-aggregation) - w6*tox`；做敏感性分析。
- **多样性**：按 linker 类型/骨架聚类，每类至少 1 个。
- **输出**：Top 20–50；Top 8–12 合成候选。

---

## 6. 实验校准方案（与初筛衔接）

| 组别 | 数量 | 作用 |
|---|---|---|
| 阳性对照：文献验证 linker | 1 | 证明化学/平台可行 |
| AI-top | 3–4 | 验证 AI 排序 |
| naive / PEG-only 对照 | 1–2 | 证明“连接方式”的价值 |

**必测（优先级从高到低）：**

1. 释放（PBS pH 7.4/5.0、血浆、肿瘤匀浆、酶/GSH）
2. 分子溶解度（PBS pH 7.4、同一终点、过滤 + HPLC）
3. STING 报告基因（释放后 MSA-2）
4. SN38 细胞毒
5. 血浆稳定性
6. DLS / logD

**分析：**

- n = 3–5：描述性比较 + 排序；
- n = 8–12：Spearman rank correlation + 简单校准；
- 报告 predicted vs measured 散点；不要过度拟合。

---

## 7. 交付物与目录结构

```
AI_LINKER/
  README.md
  AI_LINKER_plan.md
  AI_SCREENING_WORKPLAN.md
  decisions.md
  solubility_SOP.md
  data/
    raw/
    processed/
  library/
    pilot.sdf
    full.sdf
    library_properties.csv
  models/
    solubility/
    logd/
    release/
  results/
    ranked_candidates.csv
    top_candidates.sdf
    figures/
  reports/
    validation_report.md
    screening_report.md
    model_cards.md
  experimental_plan.md
  notebooks/
  scripts/
  env/
    environment.yml
    requirements.txt
```

---

## 8. 时间表（建议）

| 周 | 任务 | 里程碑 |
|---|---|---|
| 1 | Phase 0 + 环境 + 数据下载 | SOP、decisions、环境可用 |
| 2 | Phase 1 + Phase 2 开始 | 数据包、pilot 库 |
| 3 | Phase 2 + Phase 3 开始 | 完整库、基线模型 |
| 4 | Phase 3 | 模型验证、不确定性 |
| 5 | Phase 4 + Phase 5 | Top 8–12、交接包 |
| 6 | 报告 + 复核 | 初筛完成 |
| 7+ | 湿实验校准 | 闭环开始 |

> 全职约 5–6 周；兼职/有其他任务约 8–12 周。先做 pilot，再决定是否扩库。

---

## 9. 需要你拍板的事项

1. **水溶终点**：目标浓度、温度、时间、DMSO 上限。
2. **单体**：MSA-2/SN38 是否固定？是否加类似物？
3. **合成数量**：3 个？5 个？8–12 个？
4. **阳性对照**：MSA-2–PEG–SN38 碳酸酯，还是其他？
5. **构建块供应商**：Enamine / ZINC / Mcule？
6. **库范围**：只做文献验证化学，还是允许探索？
7. **评分策略**：先用 Pareto，还是设权重？
8. **环境安装**：是否允许安装 conda 包 / PyTorch / Chemprop？
9. **湿实验时间**：何时能开始合成/测试？

---

## 10. 风险与缓解

| 风险 | 影响 | 缓解 |
|---|---|---|
| 没有 conjugate 溶解度数据 | 模型外推，绝对预测不可信 | 只用排序；不确定性；实验校准 |
| STING 人源数据少 | 不能训练可靠 STING 模型 | 用单体表 + 释放后活性验证；不强行建模 |
| 构建块不可购 | 候选无法合成 | 枚举时限制构建块；AiZynthFinder 复核 |
| 数据质量/去重问题 | 模型偏差 | 标准化、来源标记、人工抽查 |
| 模型过拟合 | 排序不可靠 | scaffold split、外部验证、baseline |
| 只追求溶解度 | 忽略释放/活性 | 多目标；释放优先；阳性对照 |
| 时间不足 | 交付延迟 | 先做 1,000 pilot；Top 50 后再扩 |
| 化学不释放 | 全盘失败 | 只选文献验证 linker；阳性对照先行 |

---

## 11. 未来 7 天行动清单

- [ ] 确认第 9 节的 1–6 项。
- [ ] 建 conda 环境：Python 3.10/3.11 + RDKit + numpy/pandas/sklearn + PyTorch + Chemprop。
- [ ] 写 `solubility_SOP.md`。
- [x] 下载 AqSolDB；做标准化与去重。
- [ ] 提取 MSA-2 前药 + SN38 linker 证据表。
- [ ] 定义 3 个反应 SMARTS（酯、碳酸酯、PEG-酰胺）和 20–50 个构建块。
- [ ] 建 1,000 个 pilot conjugate。
- [x] 训练 baseline 溶解度模型（Chemprop + RF/XGBoost）。
- [x] 构建 pilot virtual library（207 conjugates）并用 ensemble 排序。
- [ ] 人工检查 Top 50 的结构与合成可行性。
- [ ] 决定是否扩到 10³–10⁴。

---

## 12. 工具与数据源

| 工具/数据 | 用途 | 链接 |
|---|---|---|
| RDKit | 化学信息学 | https://www.rdkit.org/ |
| Chemprop | 溶解度/性质预测 | https://github.com/chemprop/chemprop |
| ADMET-AI | ADMET 预测 | https://github.com/swansonk14/admet_ai |
| MolGpKa | pKa 预测 | https://github.com/Xundrug/MolGpKa |
| AiZynthFinder | 逆合成 | https://github.com/MolecularAI/aizynthfinder |
| AqSolDB | 溶解度数据 | https://doi.org/10.7910/DVN/OVHAW8 |
| ChEMBL | 生物活性 | https://www.ebi.ac.uk/chembl/ |
| BindingDB | 生物活性 | https://www.bindingdb.org/ |
| PubChem | 化合物/assay | https://pubchem.ncbi.nlm.nih.gov/ |
| ZINC | 构建块 | https://zinc.docking.org/ |
| Enamine | 构建块 | https://enamine.net/ |
| pymoo | 多目标优化 | https://pymoo.org/ |
| Aggregation Advisor | 聚集预测 | Shoichet lab 工具（按需查找） |

---

## 13. 一句话

> **先完成“可复现的初筛管线 + 可合成候选清单 + 不确定性报告”，再谈湿实验校准。**  
> AI 筛选的完成标准是“能交给化学家去合成”，不是“预测得准”。
