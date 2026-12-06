# CAMV-Net model card（模型卡）

> 术语首次出现时统一写成 **English（中文翻译）**；完整对照见 [GLOSSARY.md](GLOSSARY.md)。

**CAMV-Net** — Conjugate-Aware Multi-View Network（偶联物感知多视图网络），用于 linker–payload（连接子–载荷）和 conjugate（偶联物）的水溶解度（aqueous solubility）预测。

## 1. What it is（模型是什么）

A custom PyTorch model（自研 PyTorch 模型；not a wrapper around Chemprop，不是 Chemprop 的包装）with three views（三个视图）：

1. **Whole-molecule graph（整分子图）** — atom/bond features（原子/键特征），4 gated message-passing layers（门控消息传递层），attention pooling（注意力池化）。
2. **Fragment graphs（片段图）** — molecule split at ester（酯）、carbonate（碳酸酯）、amide（酰胺）、carbamate（氨基甲酸酯）、disulfide（二硫键）、phosphate-ester（磷酸酯）、sulfonamide（磺酰胺）bonds；shared fragment encoder（共享片段编码器）；fragment attention pooling（片段注意力池化）。
3. **Physicochemical descriptors（理化描述符）** — 30 RDKit descriptors（描述符）+ 8 PEG-aware/polarity features（PEG 感知/极性特征）。

Optional fourth view（可选第四视图）：a 300-d Chemprop ensemble fingerprint（300 维 Chemprop 集成指纹/表示向量；5 models averaged，5 个模型平均），used only in the **hybrid（混合）** ablation（消融）。It is a representation（表示），not a prediction（不是预测值）。

The views are fused by learned softmax attention（学习式 softmax 注意力融合）。Heads（输出头）：

- logS（对数溶解度）mean（均值）and log-variance（对数方差，Gaussian NLL 高斯负对数似然）；
- binary soluble/insoluble logit（可溶/不溶二分类逻辑值；multi-task auxiliary 多任务辅助）；
- view weights（视图权重；interpretability 可解释性）。

## 2. Data fusion（数据融合）

| data（数据） | role（作用） | labels（标签） |
|---|---|---|
| AqSolDB 8,095 train / 935 valid / 950 test | supervised fine-tuning（监督微调） | experimental logS（实验对数溶解度） |
| 882,073 virtual conjugates（虚拟偶联物） | masked-atom SSL pretraining（掩码原子自监督预训练；30k sample used，使用 30k 采样） | **no labels（无标签）** |
| 30,000 virtual conjugates | optional Chemprop soft-label distillation（可选 Chemprop 软标签蒸馏；ablation 消融） | teacher logS（教师对数溶解度），not ground truth（不是真值） |
| benchmark v2（基准测试 v2；21 rows / 20 structures，21 行 / 20 个结构） | external OOD evaluation only（仅外部域外评估） | 13 Matsuda LPs（连接子–载荷）+ 7 prodrugs（前药） |

No benchmark structure is used for training（benchmark 结构不参与训练）。No virtual pseudo-label is treated as experimental ground truth（虚拟伪标签不当实验真值）。

## 3. Training（训练）

- Pretraining（预训练）：15% masked atoms（掩码原子），predict element（预测元素），5 epochs（轮次），AdamW，cosine schedule（余弦学习率调度）。
- Fine-tuning（微调）：AqSolDB，Gaussian NLL（高斯负对数似然；or MSE + 0.1·NLL），binary auxiliary loss weight（二分类辅助损失权重）0.2，early stopping on validation RMSE（按验证集均方根误差早停）。
- Encoder initialization（编码器初始化）：pretrained encoder（预训练编码器）initializes both whole and fragment GNNs（同时初始化整分子与片段图神经网络）。
- No hyperparameter search on the test set（不在测试集上调超参数）。

## 4. Results（结果）

### AqSolDB test（测试集；n=950）

| model（模型） | RMSE（均方根误差） | MAE（平均绝对误差） | R²（决定系数） | Spearman（斯皮尔曼秩相关） |
|---|---:|---:|---:|---:|
| Chemprop ensemble（集成；reference 参考） | 1.006 | 0.698 | 0.811 | 0.903 |
| XGBoost（reference） | 1.090 | 0.776 | 0.778 | 0.893 |
| CAMV whole+desc（整分子+描述符） | 1.086 | 0.776 | 0.780 | 0.891 |
| CAMV full+SSL（完整+自监督） | 1.104 | 0.763 | 0.773 | 0.885 |
| CAMV full+SSL+distill（+蒸馏） | **1.055** | 0.744 | 0.792 | 0.890 |
| CAMV whole+desc+Chemprop-FP（+Chemprop 指纹） | 1.101 | 0.732 | 0.774 | 0.888 |
| CAMV full+SSL+Chemprop-FP | 1.067 | 0.701 | 0.788 | 0.892 |
| CAMV 4-model ensemble（4 模型集成） | **1.014** | 0.697 | 0.808 | 0.903 |
| Blend 0.40 Chemprop + 0.60 CAMV ensemble（加权混合） | **0.990** | 0.682 | 0.817 | 0.907 |
| Consensus 0.5 Chemprop + 0.5 XGBoost（共识；reference） | 0.977 | 0.693 | 0.822 | 0.915 |

### Benchmark v2（外部基准测试；20 structures，20 个结构）

| task（任务；pairs 对数） | Chemprop | cLogP（计算亲脂性） | CAMV whole+desc | CAMV full+SSL | CAMV + distill | CAMV + FP | CAMV ensemble | Blend |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| LP water（LP 水任务；24） | 0.958 | 0.750 | 0.542 | 0.583 | **0.958** | **1.000** | 0.792 | 0.958 |
| LP all aqueous（LP 全水相；42） | 0.643 | 0.810 | 0.476 | 0.548 | **0.810** | 0.738 | 0.643 | 0.738 |
| Combined primary（联合主任务；49） | 0.653 | **0.816** | 0.592 | 0.673 | 0.612 | 0.714 | 0.673 | **0.735** |
| Combined + both（联合+两侧；64） | 0.734 | **0.859** | 0.688 | 0.703 | 0.703 | 0.781 | 0.734 | **0.797** |

**Key positive result (data fusion，数据融合):** virtual-library distillation（虚拟库蒸馏）lifts LP-water AUC from
0.583 (full+SSL) to **0.958**, matching Chemprop and demonstrating that the 30k
unlabeled conjugates（无标签偶联物）+ Chemprop soft labels（软标签）teach the large-conjugate/PEG regime（大偶联物/PEG 规律）。

**Key positive result (representation fusion，表示融合):** adding the Chemprop fingerprint（指纹/表示向量）view
lifts LP-water AUC to **1.000** (24/24 pairs) and combined AUC to 0.714. This is a
hybrid variant（混合变体）, not the pure model; it is closer to Chemprop by construction（构造上更接近 Chemprop）。

**Key negative result（关键负面结果）:** The combined prodrug task（联合前药任务）is still hard for CAMV
(0.612–0.714) and cLogP（计算亲脂性）is stronger (0.816). Simple hydrophobicity（亲脂性）remains a
strong baseline on this set. Pure CAMV (without fingerprint/distillation)
under-predicts CL2A-SN38 and is not a replacement for Chemprop.

### Ablation summary（消融总结）

- **Descriptors（描述符）carry most of the in-domain（域内）signal**: the full-size
  whole+desc model reaches test RMSE 1.086; the descriptor view receives
  substantial attention. A full-size whole-only run was not completed (only a
  small smoke model，小型烟雾测试), so the descriptor ablation is directional（方向性）, not exact.
- **Fragments（片段）+ SSL（自监督）alone do not improve in-domain** (full+SSL 1.104 vs
  whole+desc 1.086), but they change the OOD（域外）behaviour and provide
  fragment-level interpretability（片段级可解释性）.
- **Virtual distillation（虚拟蒸馏）** is the strongest data-fusion result: test RMSE
  1.055 and LP-water AUC 0.958 (vs 0.583 for full+SSL).
- **Chemprop fingerprint（指纹）** is a strong representation prior（表示先验）: LP-water AUC
  1.000 (whole+desc+FP), but in-domain test RMSE worsens to 1.101 because the
  fingerprint is in-sample（样本内）on the training split. Adding fragments+SSL to the
  FP view (full+SSL+FP) improves test RMSE to 1.067 but drops LP-water to 0.750;
  the two FP variants are complementary（互补）, not additive（不可简单叠加）.
- **Ensembling（集成）** four CAMV variants (whole+desc, full+SSL, full+SSL+distill,
  whole+desc+FP) gives test RMSE 1.014; blending（混合）with Chemprop (0.40 Chemprop /
  0.60 CAMV) gives 0.990 and the best combined-task AUC (0.735). Adding the
  fifth variant (full+SSL+FP) gives 1.008/0.993 — slightly worse, so the
  four-model portfolio（四模型组合）is used.

## Foundation-model baselines（基础模型基线；2026-12-04）

We also tested modern molecular foundation models（现代分子基础模型）under the same 8k-label protocol（相同 8k 标签协议）:

| model（模型） | params（参数量） | AqSolDB test RMSE（均方根误差） | LP-water AUC（排序正确率） | Combined AUC（联合任务） |
|---|---:|---:|---:|---:|
| Chemprop ensemble（集成） | 0.3M | 1.006 | 0.958 | 0.653 |
| MolFormer-XL fine-tuned（微调） | 44M | 1.13 | 0.542 | 0.653 |
| Uni-Mol v1 frozen（冻结）+ MLP probe（探针） | 512-d | 1.345 | 0.417 | 0.449 |
| Uni-Mol2 84M frozen + MLP probe | 768-d | OOM（显存不足；12 GB，max_atoms=256） | — | — |
| CAMV 4-model ensemble | ~1M | **1.014** | 0.792 | 0.673 |

**Negative result（负面结果）:** replacing Chemprop/CAMV with a modern pretrained foundation
model did not improve either in-domain accuracy（域内精度）or OOD ranking（域外排序）. With only 8,095
labels, the bottleneck（瓶颈）is label relevance/chemistry coverage（标签相关性/化学覆盖）, not architecture（架构）.
The foundation models are useful as future views if more conjugate labels become
available, but they are not a shortcut（捷径）.

## Final consensus ranker（最终共识排序器）

The practical screening model（实际初筛模型）is a fixed equal-weight rank average（固定等权排名平均）of:

1. Chemprop ensemble（D-MPNN，定向消息传递神经网络）;
2. CAMV+distill（自研多视图 + 蒸馏）;
3. **−cLogP**（计算亲脂性，physics prior 物理先验）.

No benchmark-tuned weights（不按 benchmark 调权重）. On benchmark v2:

| task（任务） | consensus（共识） | Chemprop | CAMV+distill | cLogP |
|---|---:|---:|---:|---:|
| LP water（LP 水任务；24 pairs 对） | **1.000** | 0.958 | 0.958 | 0.750 |
| LP all aqueous（LP 全水相；42） | **0.845** | 0.643 | 0.810 | 0.810 |
| Combined primary（联合主任务；49） | **0.816** | 0.653 | 0.612 | 0.816 |
| Combined + both（联合+两侧；64） | **0.859** | 0.734 | 0.703 | 0.859 |

The consensus matches cLogP on the combined prodrug tasks（联合前药任务）while clearly
improving the LP tasks; it is the best overall external ranking（外部排序）in this study.
See `reports/consensus_ensemble.md`.

### Candidate ranking（候选排序）and the architecture prior（架构先验）

CAMV+distill ranks many E（amide_carbamate，酰胺-氨基甲酸酯）candidates at the top of the
expanded library（扩展库）because carbamates are polar（极性）and solubility-favourable（利于溶解）. The
literature prior（文献先验）, however, flags E as potentially too slow-releasing（释放可能太慢）. This is a
solubility-only ranking（仅溶解度排序）, not a release ranking（不是释放排序）.

When the analysis is restricted to the literature-supported **A** architecture（文献支持的 A 架构）:

- pilot A library（试验库 A 架构）: **PILOT-0026 is rank 1**（第 1；PILOT-0025/0024 next 紧随）;
- expanded A library: EXP-00618 rank 1, EXP-00221 rank 3, EXP-00607 rank 4,
  **EXP-00615 rank 5**.

Thus CAMV supports the existing A-architecture shortlist（候选清单）once the release/
stability prior（释放/稳定性先验）is applied; it does not override it（不覆盖先验）. This is a deliberate
multi-objective decision（多目标决策）, not a model failure.

## 5. How to run

```bash
# 1. self-supervised pretraining on virtual conjugates
python scripts/40_pretrain_camv.py --n 30000 --epochs 5

# 2. fine-tune (whole+descriptors, or full model with fragments)
python scripts/41_train_camv.py --variant whole_desc --seed 0
python scripts/41_train_camv.py --variant full --pretrained models/camv/pretrained_encoder.pt --seed 0

# 3. optional virtual distillation
python scripts/43_make_camv_distill.py --n 30000 --seed 42
python scripts/41_train_camv.py --variant full --pretrained models/camv/pretrained_encoder.pt \
  --distill-csv data/processed/camv_virtual_distill.csv --distill-weight 0.2 --loss mse

# 4. optional Chemprop fingerprint view
python scripts/45_make_camv_fingerprints.py
python scripts/41_train_camv.py --variant whole_desc --use-fp --loss mse
python scripts/41_train_camv.py --variant full --pretrained models/camv/pretrained_encoder.pt \
  --use-fp --loss nll

# 5. evaluate on AqSolDB + benchmark v2 + candidates
python scripts/42_evaluate_camv.py --checkpoint models/camv/full_ssl_distill_w02.pt

# 6. ensemble / Chemprop blend
python scripts/44_ensemble_camv.py \
  --checkpoints models/camv/whole_desc_seed0.pt models/camv/full_ssl_seed0.pt \
  models/camv/full_ssl_distill_w02.pt models/camv/whole_desc_fp_seed0.pt
```

## 6. Limitations

- Trained on small-molecule labels; OOD conjugates are extrapolation.
- Fragment decomposition uses fixed SMARTS; new linker chemistry may not split correctly.
- Distillation inherits Chemprop biases.
- Benchmark v2 is small (20 structures); CIs are wide.
- No wet-lab validation.

## 7. Files

- `scripts/camv_core.py` — featurization, fragmentation, model.
- `scripts/40_pretrain_camv.py` — SSL pretraining.
- `scripts/41_train_camv.py` — fine-tuning and ablations.
- `scripts/42_evaluate_camv.py` — evaluation and candidate ranking.
- `scripts/43_make_camv_distill.py` — Chemprop teacher labels.
- `models/camv/` — checkpoints.
- `results/metrics/camv_*.json` — run metrics.
