# 文献/专利负样本与模型数据扩充

> **Benchmark 已升级到 v2**：见 [`linker_payload_benchmark_v2.md`](linker_payload_benchmark_v2.md)
> 与 [`linker_payload_benchmark_eval_v2.md`](linker_payload_benchmark_eval_v2.md)。
> 本页第 3 节的 12 结构 / Chemprop 0.938 是 v1 数字，且 v1 有一条 CID 错误和一条
> Val-Cit-PABC-SN38 归属错误；引用时请用 v2。

## 1. 200 行证据表

- `data/processed/literature_evidence_table_v2.csv`
- Tier A：**35 行**人工整理（v1，高置信度）
- Tier B：**100 行**数值 + 已知分子 + 明确 endpoint 的自动抽取行
- Tier C：**40 行**定性/负样本自动抽取行
- Tier P：**25 行**专利摘要（定性/上下文）
- 来源：**61 个**、**27 件专利**；`use_for`：rule 35、numeric_candidate 7、negative_context 53、context 105
- `data/processed/literature_negative_samples.csv`：negative / mixed 行

> 自动抽取行保留 `evidence_quote`。Tier B/C 是**句子级上下文**，不是干净的训练集；
> `numeric_candidate` 只有 7 行，引用数值前必须逐条核对原文和 assay。
> 真正干净、可定量的数据是 35 条 Tier A + v2 的 21 行 / 20 个结构 benchmark。

## 2. 为什么拿不到全文

不是单纯的网络问题，主要是覆盖与访问权限：

1. **Europe PMC `fullTextXML` 只覆盖 OA 子集**。订阅文章只有摘要；部分 OA 文章只有 PDF，没有 JATS XML。
2. **专利在 Europe PMC 只有摘要**（`SRC:PAT`），没有全文。
3. **Google Patents / FreePatentsOnline 在当前环境被 SSL EOF 阻断**；出版社 PDF（如 Wiley）返回 403/Cloudflare。
4. 搜索/全文接口会间歇超时，已加入重试。

因此策略是：OA 全文优先；拿不到全文时用摘要；专利用 Europe PMC 摘要；所有行保留 source 和 quote。

本次语料：**1,151 条记录**（MED 1000 / PAT 123 / PPR 19 / PMC 9）；其中 **730 条 OA PMC** 可尝试全文。按标题相关性取前 80 条抓取，最终成功 **31 条** JATS XML；其余用摘要。这个比例说明：即使检索到很多论文，真正能拿到全文的仍是少数。

## 3. 负样本基准（v1 — 已由 v2 取代）

- v2：`data/processed/literature_linker_payload_benchmark_v2.csv`（21 行 / 20 个结构；
  LP 水任务 Chemprop 0.958；联合前药任务 0.653，cLogP 0.816）
- v1（下面这组数字，仅审计）：`data/processed/literature_linker_payload_benchmark.csv`
- Matsuda ACS Omega (PMC13689249)：v1 只取了 4 soluble + 4 insoluble primary；v2 补齐 13 个 LP
- 结构通过 PubChem 解析为 SMILES

v1 结果：

| model | AUC | pairwise accuracy |
|---|---:|---:|
| Chemprop ensemble | 0.938 | 0.938 |
| XGBoost | 0.688 | 0.688 |
| ESOL | 0.688 | 0.688 |
| TPSA | 0.688 | 0.688 |
| cLogP | 0.625 | 0.625 |
| MW | 0.375 | 0.375 |

代表性负样本：

| 化合物 | 结果 | 来源 |
|---|---|---|
| vedotin (MC-VC-PAB-MMAE) | insoluble | Matsuda, PMC13689249 |
| APL-1091 (MC-EXO-EEVC-MMAE) | insoluble | Matsuda |
| mafodotin (MC-MMAF) | insoluble | Matsuda |
| deruxtecan (MC-GGFG-DXd) | insoluble | Matsuda |
| MC-β-glucuronide-MMAE | water/PBS insoluble; acetate soluble | Matsuda |
| CL2A-SN38（正对照） | ≥50 mM | Matsuda |

解释：

- Chemprop 已经把 15/16 个 soluble–insoluble 对排对；小分子预训练模型并非完全外推失败。
- cLogP 只有 0.625，支持“ALogP 单独不够”。
- n=8，方向性结果，不是精确估计。

## 4. 用负样本训练模型

尝试了四种方式：

1. **AqSolDB 二分类**（soluble logS ≥ -3；insoluble logS ≤ -5）：
   - AqSolDB test AUC 0.985
   - literature benchmark AUC 0.688（与 regression 相同）
2. **把 8 个文献化合物加入训练（leave-one-out）**：
   - weight 1：LOO AUC 0.375
   - weight 5–100：0.250–0.312
   - 结论：8 行太少/太异质，直接加训练会破坏排序
3. **加入 2,067 个 merged 公共负样本**：
   - AqSolDB test AUC 0.981
   - literature AUC 0.688
   - 结论：更多小分子负样本不迁移到 linker-payload
4. **PEG-aware 特征**（n_PEG_like, n_ether, n_amide, n_sulfonamide, n_carboxyl, n_hydroxyl, n_quatN）：
   - AqSolDB test AUC 0.986，literature AUC 0.750（基线同为 0.750）
   - 结论：没有稳定增益

简单规则：

- `n_PEG_like > 0` → soluble；在 8 个 primary 化合物上 8/8。
- 但这是在同一 8 个化合物上总结的规则，**循环验证**，只能作为 hypothesis/prior。

## 5. 文献 prior 复核 Top 20

- 规则：PEG/piperazine +2；A 架构 +1；MSA-2 酯 -2；MSA-2 carbamate -1；MW >1100 -1
- 结果：**20/20 通过**；combined 排序前三：EXP-00618、PILOT-0026、EXP-00615
- 说明：Top 20 已经是 A+PEG/piperazine 空间，prior 主要起一致性检查作用，不是新的排序信号。
- 报告：`reports/literature_prior_candidates.md`

## 6. 结论

- 负样本最有价值的用途是 **benchmark + 规则/先验**，不是直接加入 8 行训练。
- Chemprop 现有模型已经能捕捉 PEG/亲水 linker 的信号；数据量不是唯一瓶颈。
- 文献先验支持 **A 架构 + PEG/piperazine + carbonate**；B（MSA-2 酯）有内酯化风险，E（carbamate）可能太慢。
- 初筛仍然不需要湿实验；下一步是把 benchmark 扩到 30–50 个 SMILES-resolved 化合物，并把 PEG/piperazine 规则作为排序 tie-breaker。

## 7. 文件

- `data/processed/literature_evidence_table_v2.csv`
- `data/processed/literature_numeric_candidates.csv`
- `data/processed/literature_negative_samples.csv`
- `data/processed/literature_linker_payload_benchmark.csv`
- `results/metrics/linker_payload_benchmark_metrics.csv`
- `results/metrics/negative_aware_metrics.csv`
- `results/metrics/negative_aware_loo.csv`
- `results/metrics/peg_aware_metrics.csv`
- `results/metrics/peg_rule_benchmark.csv`
- `reports/literature_evidence_v2_report.md`
- `reports/linker_payload_benchmark_eval.md`
- `reports/negative_aware_solubility.md`
- `reports/peg_aware_features.md`
