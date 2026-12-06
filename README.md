# AI_LINKER

MSA-2–SN38 亲水双前药的 AI 辅助 linker 设计与实验验证。

> 术语首次出现时统一写成 **English（中文翻译）**；完整对照见 [reports/GLOSSARY.md](reports/GLOSSARY.md)。

## 术语速查

| 术语 | 中文 | 一句话解释 |
|---|---|---|
| **in-domain** | 域内 | 训练/测试属于同一类化学空间 |
| **out-of-domain (OOD)** | 域外 | 测试分子与训练分布不同（如小分子 → 大 conjugate） |
| **LP (linker–payload)** | 连接子–载荷 | ADC 中“连接子 + 毒素”的完整药物-连接子 |
| **consensus** | 共识/集成排序 | 多个模型排名取平均 |
| **cLogP** | 计算亲脂性 | 越亲脂通常越难溶于水；排序时用 −cLogP |
| **combined** | 联合任务 | 本项目把 13 个 LP + 7 个前药放在一起排序 |
| **benchmark** | 基准测试 | 固定结构/标签的可重复评估集 |
| **AUC** | ROC 曲线下面积 | 排序正确率；1.0 完美，0.5 随机 |
| **RMSE** | 均方根误差 | 预测误差；越低越好 |
| **LCB** | 置信下界 | 预测值 − 不确定性，用于保守排序 |

## 当前阶段

- [x] 研究方案与 AI 筛选工作流
- [x] 环境搭建（完成，2026-11-30）
- [x] AqSolDB 数据整理与 scaffold split（完成，2026-12-01）
- [x] 数据审计 + 公共数据合并（22,901 unique；2026-12-01）
- [ ] STING 数据与证据表
- [x] Pilot conjugate 库（207 个）与排序（2026-12-01）
- [x] 溶解度模型训练与评估（Chemprop + 5-model ensemble + RF/XGBoost，2026-12-01）
- [x] ChemBERTa-2 微调与对比（未超过 Chemprop；2026-12-01）
- [x] 召回–精排方法调研 + 8,214 个扩展 conjugate 库原型（2026-12-01）
- [x] 高精度筛选：conformal + 多模型共识 + 保守 LCB + 校准批次（2026-12-01）
- [x] 主动学习批次：expected improvement（2026-12-01）
- [x] 大规模库 v1：**94,783** 个 conjugate（2-fragment，104 fragments；2026-12-04）
- [x] 大规模库 v2：**808,720** 个 conjugate（3-fragment，45 fragments）
- [x] 合并去重：**882,073** 个唯一 conjugate（107× 原 8,214）
- [x] 规模化召回基准：1% seed + 5% eval；top-1% recall **70.5%**，Spearman 0.973（2026-12-04）
- [x] 10^9 空间设计：104 fragments × 4 positions → **~1.04×10^9** 估计有效唯一结构；不物化，用非枚举搜索
- [x] 10^9 非枚举 beam search：3.51×10^9 空间，780k partial linker，4,993 full conjugate，2,000 Chemprop，121 s
- [x] 新 A 候选：**BEAM-000134**（Chemprop −2.62 / XGBoost −3.59）超过 PILOT-0026（−3.24 / −4.12），但 MW 1,213，属第二轮
- [x] Mini-BEAM 系列：35 个 linkers → 35 个 conjugate；最佳 Chemprop −3.74 / XGBoost −3.46；**未保留 BEAM-000134 的 Chemprop 优势**，是 size/permeability trade-off
- [x] 重训对比：merged 19k vs AqSolDB 8k；**更多数据反而更差**（Chemprop 1.006→1.207；XGBoost 1.090→1.173）
- [x] CheMeleon 微调：9.3M 参数，test RMSE **1.094** / R² 0.777 / Spearman 0.889；**未超过 318K Chemprop（1.006）**
- [x] 文献/专利证据 v2：**200 rows**（Tier A 35 / B 100 / C 40 / P 25；7 numeric candidates；53 negative context）；61 sources、27 patents；无 MSA-2–SN38 全偶联物公开溶解度数据（2026-12-04）
- [x] Linker-payload 基准 v2：**21 行 / 20 个结构**（13 个完整 LP + 7 个前药）；LP 水任务 Chemprop **0.958**；联合前药任务 **0.653**，cLogP **0.816**（2026-12-04，修正 v1 的 CID/引用错误）
- [x] 负样本训练实验：AqSolDB 二分类、文献 LOO、merged negatives、PEG-aware 特征；**naive augmentation 不提升**，文献行更适合做 benchmark/规则
- [ ] 首轮湿实验校准

## 文档

- `reports/PRIMER.md` —— **基础知识速成**：化学/药学、数据、ML、筛选流程、湿实验验证
- `reports/merged_large_library_scaleup.md` —— 882,073 库的过滤漏斗与全量/召回成本
- `reports/large_recall_benchmark.md` —— 882,073 库的召回基准（1% seed → 70.5% top-1% recall）
- `reports/billion_space_design.md` —— 10^9 空间设计、存储/算力边界、非枚举搜索方案
- `reports/beam_search_billion.md` —— 10^9 beam search 运行结果
- `reports/beam_search_billion_analysis.md` —— 新 A/B 候选与 PILOT-0026 的对比
- `reports/mini_beam_series.md` —— 紧凑极性 mini-BEAM 系列（35 个）的打分与结论
- `reports/merged_retraining_report.md` —— merged 19k 重训对比：更多数据反而更差
- `reports/chemeleon_retraining.md` —— CheMeleon 9.3M 微调：未超过 Chemprop
- `reports/literature_evidence_report.md` —— 文献/专利证据表 v1：35 行、18 来源、7 条规则、候选映射
- `reports/literature_evidence_v2_report.md` —— v2：200 行、Tier A/B/C、numeric candidates、negative context
- `reports/literature_negative_samples_report.md` —— 负样本与模型数据扩充总结
- `reports/linker_payload_benchmark_v2.md` —— v2 基准：21 行 / 20 个结构，含 v1 更正与证据分级
- `reports/linker_payload_benchmark_eval_v2.md` —— v2 任务分层评估：LP 水 0.958；联合前药 0.653；cLogP 0.816
- `reports/linker_payload_benchmark.md`、`linker_payload_benchmark_eval.md` —— v1，已被 v2 取代，仅作审计
- `reports/negative_aware_solubility.md` —— 二分类 / LOO / merged negatives 实验
- `reports/peg_aware_features.md` —— PEG-aware 特征与简单 PEG 规则
- `reports/literature_prior_candidates.md` —— 文献 prior 复核 Top 20：20/20 通过
- `AI_LINKER_plan.md` —— 研究思路、科学前提、实验与论文策略
- `AI_SCREENING_WORKPLAN.md` —— AI 筛选任务的执行计划、WBS、交付物
- `reports/recall_rank_method_review.md` —— 文献调研 + ConjRec 召回–精排方法设计
- `reports/recall_rank_prototype.md` —— 8,214 库冷启动召回结果
- `reports/distill_recall_report.md` —— Oracle 蒸馏的 seed–recall 结果
- `reports/high_precision_screening.md` —— 高精度筛选：conformal、共识、保守 LCB、校准批次
- `reports/combined_precision_comparison.md` —— pilot + expanded 合并排名：EXP-00615 #1，PILOT-0026 #3
- `reports/test_set_performance.md` —— AqSolDB scaffold-disjoint 测试集指标与 parity 图
- `reports/prospective_validation_plan.md` —— 第一次湿实验的前瞻性验证方案
- `reports/active_learning_batch.md` —— 主动学习：expected improvement 选第二批
- `env/setup_env.sh` —— 可复现环境搭建脚本
- `scripts/env_check.py` —— 环境自检与 RDKit 烟雾测试

## 大规模库（2026-12-04）

- `scripts/17_build_large_library.py` —— 2/3-fragment 并行枚举（RDKit reaction SMARTS）
- `scripts/18_large_library_scaleup.py` —— 库规模、过滤漏斗、全量 vs 召回成本
- `scripts/19_merge_libraries.py` —— 合并 2-fragment + 3-fragment 库并去重
- `scripts/21_billion_space_design.py` —— 10^9 空间大小与硬件边界
- `scripts/22_beam_search_billion.py` —— 10^9 非枚举 beam search 原型
- 输出：`data/processed/large_conjugates.csv`（94,783）、`data/processed/ultralarge_conjugates.csv`、`data/processed/merged_large_conjugates.csv`（882,073）
- 报告：`reports/large_library_scaleup.md`

## 文献/专利证据（2026-12-04）

- v1：`scripts/29_build_literature_evidence.py` → 35 行 × 18 来源、7 条规则
- v2：`scripts/30_collect_literature_corpus.py`（Europe PMC 检索 + OA 全文）、`scripts/33_build_evidence_v2.py`（200 行）
- 输出：
  - `data/processed/literature_evidence_table_v2.csv`（200 行：Tier A 35 / B 100 / C 40 / P 25）
  - `data/processed/literature_numeric_candidates.csv`（7 行，数值候选，需审计）
  - `data/processed/literature_negative_samples.csv`（negative/mixed）
  - `data/processed/literature_corpus_index.csv`（1,151 条记录索引）
- 基准 v2：`scripts/37_build_linker_payload_benchmark_v2.py` → `data/processed/literature_linker_payload_benchmark_v2.csv`（21 行 / 20 个结构：13 个完整 LP + 7 个前药 + 1 行纯文本）
- 评估 v2：`scripts/38_evaluate_linker_payload_benchmark_v2.py` → `results/metrics/linker_payload_benchmark_v2_tasks.csv`（6 个任务分层）
- v1 基准（已取代，仅审计）：`data/processed/literature_linker_payload_benchmark.csv`
- 关键结论：PEG/piperazine 等亲水基团提高溶解度；酯键释放快；carbonate/carbamate 更稳；**无 MSA-2–SN38 全偶联物溶解度公开数据**
- 对初筛的意义：文献先验支持 **A 架构 + PEG/piperazine + carbonate**（PILOT-0026、EXP-00615、MINI-0011）；B/E 作为一线化学证据较弱

## 自研模型：CAMV-Net（2026-12-04）

- **CAMV-Net（偶联物感知多视图网络）**：整分子 GNN（图神经网络）+ 可裂解键片段 GNN + 38 维理化/PEG（聚乙二醇）描述符，三视图 attention（注意力）融合；Gaussian NLL（高斯负对数似然）不确定性 + 二分类辅助头；可选 Chemprop fingerprint（指纹/表示向量）第四视图（混合变体 hybrid variant）。
- **数据融合（data fusion）**：882,073 虚拟 conjugate（偶联物）只做 masked-atom（掩码原子）自监督（30k 预训练）；AqSolDB 8,095 真实标签做微调（fine-tune）；30k 虚拟 conjugate 的 Chemprop 软标签（soft label）只做蒸馏（distillation）消融；benchmark v2 只做外部评估（external evaluation）。
- **结果（纯 CAMV）**：AqSolDB test RMSE（均方根误差）whole_desc 1.086；full_ssl 1.104；**full_ssl+distill 1.055**；4-model ensemble（集成）**1.014**；CAMV+Chemprop 0.60/0.40 blend（混合）**0.990**（Chemprop 1.006；旧 consensus 0.977）。
- **外部 benchmark（基准测试）**：纯 CAMV full+SSL LP（连接子–载荷）water AUC（排序正确率）0.583；**虚拟蒸馏 0.958**；Chemprop-FP 混合 **1.000**；4-model ensemble 0.792；blend 0.958。Combined（联合任务）：cLogP（计算亲脂性）**0.816**，CAMV-FP 0.714，blend **0.735**。**复杂模型没有全面碾压，但数据融合确实把 LP 排序从 0.583 拉到 0.958/1.000**；combined 前药（prodrug）仍是难点。
- **最新基础模型（foundation model）也试了**：MolFormer-XL（44M）test 1.13 / LP water 0.542；Uni-Mol v1 frozen（冻结）probe（探针）test 1.345 / LP water 0.417；**都没有超过 Chemprop/CAMV**，说明 8k 标签下瓶颈是标签相关性，不是模型新旧。
- **最终 consensus（共识/集成排序）**：Chemprop + CAMV+distill + (−cLogP) 等权 rank average（排名平均）→ LP water **1.000**、LP all **0.845**、combined **0.816**、combined+both **0.859**；报告 `reports/consensus_ensemble.md`。
- 代码：`scripts/camv_core.py`、`40_pretrain_camv.py`、`41_train_camv.py`、`42_evaluate_camv.py`、`43_make_camv_distill.py`、`44_ensemble_camv.py`、`45_make_camv_fingerprints.py`
- 报告：`reports/CAMV_MODEL_REPORT.md`、`reports/CAMV_PAPER_NARRATIVE.md`、`reports/camv_ensemble.md`

## 自研多目标模型：MOSAIC-Net（2026-12-04）

- **MOSAIC-Net（多目标结构组装–交互–化学模型）**：从零写的四目标模型，**不是 Chemprop/Uni-Mol/MolFormer/CAMV 的复用**。whole-molecule GNN（图神经网络）+ module encoder（可裂解键切 ≤4 个模块）+ chemistry-prior encoder（化学先验）+ 6-token interaction transformer（交互 Transformer）+ 四个头：solubility（溶解度，mean/logvar）、release（释放等级）、stability（稳定性/内酯化）、synthesis（SAscore）。
- **训练**：AqSolDB 8,095 真实标签 + 10,000 虚拟 conjugate 的规则弱标签（weak label）；缺失目标 mask（掩码）；多任务损失。
- **结果**：AqSolDB test RMSE（均方根误差）**1.004**（Chemprop 1.006）；benchmark LP（连接子–载荷）water 0.958、LP all 0.810、combined（联合任务）**0.878**、combined+both **0.891**——combined 上是目前单模型最好的点估计（但 n=14–16、CI 宽）。
- **候选排序**：Pareto front（帕累托前沿）+ preference weights（偏好权重）；synthesis 轴用 RDKit 精确 SAscore（不用模型预测，SA 头 MAE 0.305），preference 用 min–max 归一化。
- **关键发现（objective specification gap，目标定义缺口）**：默认 stability 标签不惩罚 SN38 芳基酯水解，balanced 排序把 C（amide_ester）排第一；加上“SN38 酯不稳定”化学约束后（不重新训练），C/D 退出 top 10，A 回到前列，PILOT-0026 10→9/207、EXP-00615 58→38/8,214、EXP-00608 202→122/8,214。
- **结构消融**（chemistry prior 置零）：AqSolDB test RMSE 1.004 → **1.175**；benchmark combined 0.878 → 0.857、LP all 0.810 → 0.762；release/stability 仍为 1.000——规则可从结构图学到，域内溶解度则明显依赖理化先验。
- 代码：`scripts/mosaic_core.py`、`51_train_mosaic.py`、`52_evaluate_mosaic.py`、`53_compare_mosaic_consensus.py`、`54_mosaic_chemistry_constrained.py`
- 报告：`reports/MOSAIC_MODEL_REPORT.md`、`reports/MOSAIC_PAPER_NARRATIVE.md`、`reports/MOSAIC_EVAL.md`、`reports/MOSAIC_CHEM_CONSTRAINED.md`、`reports/MOSAIC_CONSENSUS_COMPARISON.md`

## 预注册压力测试：94k 大库 + 新模型（2026-12-04）

- 协议先写后跑：`reports/STRESS_TEST_94K_PREREG.md`；候选池 8,421 → **94,783**（A 架构过滤后 3,709）。
- 模型：Chemprop 5-model ensemble、XGBoost、新独立模型 **KRR（Morgan 指纹 + 核岭回归，test RMSE 1.545）**。
- 结果（过滤后 top%）：PILOT-0026 **1.81 / 5.18 / 44.68%**；EXP-00615 **2.26 / 5.28 / 39.93%**；EXP-00608 10.35 / **2.53** / 39.55%（非库成员，score rank）。
- 预注册 verdict：**Contradiction（不支持）**——rank-average 都在 ~16–17%，未达 top 5%；EXP-00608 在 Chemprop + KRR 下掉出 top 10%。
- 诚实结论：没有独立模型支持“三个分子普遍最优”；只能说“在筛选模型家族内、A 架构约束下仍属 top 5%”。报告 `reports/STRESS_TEST_94K.md`。

## Round-2 多模型收敛搜索（2026-12-04）

- 预注册：`reports/ROUND2_SEARCH_PREREG.md`；池子 94,783 → A 架构过滤后 **3,709**；主模型 Chemprop / XGBoost / CAMV / MOSAIC，KRR 仅敏感性。
- **主收敛 2 个**：LARGE-0003518、LARGE-0003215（平均百分位 **0.84 / 0.85%**），但都是多胺 linker（4 个碱性 N、无 PEG），有 hERG/合成风险。
- **次收敛 40 个**，其中 PEG/piperazine 类更接近已验证化学：LARGE-0004444（1.17%）、LARGE-0004459（1.34%，加入 KRR 后 5 模型平均 **1.38%**，最佳折中）、LARGE-0004364（1.53%）、LARGE-0008512（2.08%）。
- 原三候选在同一池子：PILOT-0026 **7.21%**、EXP-00615 **3.57%**、EXP-00608 **10.64%**。**有更好的模型支持候选；原三不是多模型最优。**
- 相关性 caveat：Chemprop–CAMV Spearman 0.969（蒸馏导致），四票约等于 3 个有效视角。
- 报告 `reports/ROUND2_SEARCH.md`；候选表 `results/predictions/round2_*.csv`。

## 公开数据上限 + 供应商 building-block 试点（2026-12-04）

- **公开数据上限**：PubChem 中含 MSA-2 core 的 2,179 个、含 SN-38 core 的 7,002 个化合物，**同时含两个 core 的 = 0**；ChEMBL/Europe PMC 也无共价 MSA-2–SN38 偶联物；专利只有宽泛 genus 权利要求（WO2025250831A1 等），无具体实例。报告 `reports/PUBLIC_DATA_CEILING.md`。
- **供应商 building-block 试点**：用 PubChem 的 Enamine 来源作 proxy，筛出 125 个干净氨基醇 linker，组装 127 个 A 架构偶联物；过门槛仅 6 个，最好平均百分位 12.4%。官方 Enamine SDF 需注册，未能下载。报告 `reports/VENDOR_LIBRARY.md`。
- 结论：公开库没有现成双前药数据；供应商替换管线可行但公开 proxy 的干净 linker 太少，要扩大必须拿到 Enamine 官方 SDF 或 ZINC22 tranche。

## 分支双前药聚焦库（2026-12-04）

- 设计：MSA-2 可裂解酯 → PEG → 分支 → SN38 carbonate；要求喜树碱 20-OH 保留。
- 库：87,000 反应产物 → 23,494 有效；20-OH 保留 4,787；可注射窗口 3,969（SN38 1,965）。
- 多模型：top 1% × ≥3 模型 = **0 个**；top 5% × ≥3 = 23 个，全是氟代喜树碱肟类似物（CID 176814637），**没有 SN38 收敛候选**；最好的 SN38 平均百分位 ~17.9%。
- 结论：当前分支设计没有多模型收敛的 MSA-2–SN38 候选；下一步缩小分子或实验优先。报告 `reports/FOCUSED_BRANCHED_RANKING_V2.md`。

### 缩小版（2026-12-04）

- 去掉 PEG cap、缩短 PEG、简化分支：13,200 反应产物 → 1,080 有效 → **982** 过窗口；MW 872–1,153、RotBonds 16–30、SA 4.5–5.5。
- top 1% × ≥3 模型仍为 **0**；top 5% × ≥3 为 4 个，全是氟代喜树碱肟类似物；最好 SN38 候选 SBR-000455 平均百分位 **12.19%**，没有 SN38 收敛。
- 结论：缩小分子改善性质，但没有改变“模型不收敛于 MSA-2–SN38”；瓶颈是域外/标签缺失。报告 `reports/SHRUNK_BRANCHED_RANKING.md`。

### 极限缩小版（2026-12-04）

- 去掉 PEG spacer，MSA-2 直接酯到分支；只用 SN38；34 个有效，MW 786–836、RotBonds 13–15、SA 4.4–4.8。
- top 1% × ≥3 模型 = **0**；top 5% × ≥3 模型 = **0**；最好 USR-0020 平均百分位 12.87%。
- 结论：即使 MW ~800、RotBonds ~14，四模型仍不收敛；瓶颈是域外/标签缺失，不是分子大小。下一步转实验优先。报告 `reports/ULTRASHRUNK_RANKING.md`。
- **Plan B handoff**：选 USR-0020/0021/0026/0022 做首批实验；含合成草图、LC-MS 目标、释放/STING/细胞毒/血浆稳定性方案。关键风险：游离胺靠近 MSA-2 酯可能内酰胺化。报告 `reports/PLAN_B_HANDOFF.md`。
- **Plan A 继续（小样本阈值修正）**：n=34 时 top1% 只有 1 个分子，统计上过严；模型整体 Spearman 0.56–0.88，分歧在 top tail。改用 top15% × ≥3 模型：未封端 2 个、N-乙酰封端 4 个。最佳计算候选 **CAP-0021**（MW 858、RotBonds 15、SA 4.80、平均百分位 11.4%、3/4 模型命中），游离胺已封端，避免内酰胺化。报告 `reports/SMALL_LIBRARY_CONVERGENCE.md`。

## 环境

- Conda base：`/root/miniforge3`
- 环境名：`ailinker`（Python 3.11）
- 说明：项目目录在 `/downloads/...`（Windows mount）；conda 环境放在 Linux 文件系统（`/root`）以获得更好的 I/O 和包兼容性。

### 已验证（2026-11-30）

- RDKit 2026.09.2
- PyTorch 2.15.0+cu132；CUDA 13.2；RTX 3080 Ti 12GB
- Chemprop 2.3.1；pymoo 0.6.2；Optuna 5.1.0；SHAP 0.51.0
- Jupyter kernel：`ailinker`

### 激活

```bash
source /root/miniforge3/etc/profile.d/conda.sh
conda activate ailinker
```

### 重建

```bash
bash env/setup_env.sh
```

### 自检

```bash
python scripts/env_check.py
```

如果 `torch.cuda.is_available()` 为 `False`，按 PyTorch 官方页面选择匹配 CUDA 的 wheel 重装（例如 cu124/cu126/cu128）。

## 目录

```
AI_LINKER/
  data/raw/            原始数据（不提交）
  data/processed/      清洗后数据
  library/             虚拟偶联物库
  models/              模型与检查点
  results/             排序结果与图
  reports/             验证报告、筛选报告、模型卡
  notebooks/           探索性分析
  scripts/             可复用脚本
  env/                 环境配置
  handoff/             交给化学合成的候选包
```

## 下一步

1. 确认水溶终点、单体集合、合成能力
2. 整理 STING 数据与 MSA-2/SN38 证据表（AqSolDB 已完成）
3. Pilot 207 + 扩展 8,214 conjugates 已完成；下一步扩到 10^5–10^6
4. 召回–精排原型完成：规则召回 + oracle 蒸馏；下一步实现完整级联
5. 文献/专利证据 v2 已完成（200 行；35 条 curated + 7 条 numeric candidates）；下一步审计 numeric candidates、把 PEG/piperazine 规则作为初筛先验
6. 负样本 benchmark 已完成；下一步扩到 30–50 个 SMILES-resolved 化合物
7. 选 3–5 个合成，测 PBS pH 7.4 溶解度/释放并校准（湿实验阶段再启动）
