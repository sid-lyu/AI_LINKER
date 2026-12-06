# 术语表（Glossary）

本项目报告和论文叙事中，术语首次出现时统一写成 **English（中文翻译）**。完整对照如下。

## 数据与任务

| 术语 | 中文翻译 | 在本项目中的含义 |
|---|---|---|
| **in-domain** | 域内 | 训练和测试属于同一类化学空间/数据分布，例如 AqSolDB 小分子测试集 |
| **out-of-domain (OOD)** | 域外 | 测试分子与训练分布不同，例如用 AqSolDB 小分子训练的模型去测大 conjugate |
| **benchmark** | 基准测试 | 固定结构、固定标签、可重复评估的数据集；本项目指 benchmark v2（21 行 / 20 个结构） |
| **LP (linker–payload)** | 连接子–载荷 | ADC 中“连接子 + 毒素”的完整药物-连接子分子，尚未接到抗体上 |
| **ADC (antibody–drug conjugate)** | 抗体偶联药物 | 抗体通过连接子携带毒素的药物形式 |
| **payload** | 载荷/毒素 | ADC 中起杀伤作用的分子，如 SN38、MMAE、exatecan |
| **linker** | 连接子 | 连接 payload 与抗体（或连接两个 payload）的化学结构 |
| **prodrug** | 前药 | 在体内转化为活性药物的衍生物，如 SN38-G、irinotecan |
| **conjugate** | 偶联物 | 两个或多个分子通过化学键连接后的产物 |
| **dual prodrug** | 双前药 | 两个 payload 通过一个 linker 连接的前药；本项目为 MSA-2–SN38 |
| **shortlist** | 候选清单 | 初筛后交给化学家重点关注的 3–5 个候选 |
| **pilot / expanded / beam** | 候选库名 | 207 个 pilot、8,214 个 expanded、10⁹ 空间 beam search 的候选库 |

## 溶解度与理化性质

| 术语 | 中文翻译 | 在本项目中的含义 |
|---|---|---|
| **solubility** | 溶解度 | 物质在溶剂中溶解的能力；本项目关注水/缓冲液 |
| **logS** | 对数摩尔溶解度 | log10(摩尔溶解度)，模型预测目标 |
| **cLogP** | 计算亲脂性 | 油水分配系数（octanol–water partition coefficient）的计算值；越高越亲脂，通常越难溶于水 |
| **logP / logD** | 脂水分配系数 / 分布系数 | 亲脂性指标；logD 考虑电离 |
| **TPSA** | 拓扑极性表面积 | 分子极性表面积的描述符 |
| **HBD / HBA** | 氢键供体 / 氢键受体 | 氢键能力的描述符 |
| **RotBonds** | 可旋转键数 | 分子柔性描述符 |
| **MW** | 分子量 | Molecular Weight |
| **PEG** | 聚乙二醇 | 常用的亲水 linker 组分 |
| **SAscore** | 合成可及性评分 | 估计分子合成难度的启发式分数 |
| **mM / µM / mg/mL** | 毫摩尔 / 微摩尔 / 毫克每毫升 | 浓度单位；1 mM = 1 mmol/L |
| **PBS** | 磷酸盐缓冲液 | 常用的生理 pH 缓冲液 |
| **pH** | 酸碱度 | 溶液酸碱程度 |

## 模型与评估

| 术语 | 中文翻译 | 在本项目中的含义 |
|---|---|---|
| **GNN** | 图神经网络 | 把分子当作原子-键图进行学习的模型 |
| **D-MPNN** | 定向消息传递神经网络 | Chemprop 使用的图神经网络架构 |
| **Chemprop** | —（模型名，保留英文） | 本项目最强的基线溶解度模型 |
| **CAMV-Net** | —（模型名，保留英文） | 本项目自研的 Conjugate-Aware Multi-View Network（偶联物感知多视图网络） |
| **foundation model** | 基础模型 | 在大规模无标签/多任务数据上预训练的通用模型，如 MolFormer、Uni-Mol |
| **pretrain** | 预训练 | 先在大规模数据上学习通用表示 |
| **fine-tune** | 微调 | 在预训练模型上用目标任务标签继续训练 |
| **self-supervised** | 自监督 | 不需要人工标签，用数据自身构造学习任务（如掩码原子预测） |
| **distillation** | 蒸馏 | 用一个大模型/教师模型的输出作为软标签训练小模型 |
| **frozen** | 冻结 | 固定预训练模型参数，只训练后面的轻量头 |
| **probe** | 探针 / 轻量回归头 | 在冻结表示上训练的小型回归器 |
| **fingerprint** | 指纹 / 表示向量 | 模型学到的分子向量表示 |
| **conformer** | 三维构象 | 分子的三维原子坐标；Uni-Mol 使用 |
| **SMILES** | 分子线性表达式 | 用字符串表示分子结构 |
| **ensemble** | 集成 | 多个模型预测的平均/组合 |
| **consensus** | 共识 / 集成排序 | 本项目特指 Chemprop + CAMV+distill + (−cLogP) 的等权排名平均 |
| **rank average** | 排名平均 | 先把各模型预测转成排名，再取平均，避免量纲不一致 |
| **in-domain** | 域内 | 见“数据与任务” |
| **out-of-domain (OOD)** | 域外 | 见“数据与任务” |
| **RMSE** | 均方根误差 | 预测值与真实值误差的平方均值开根号；越低越好 |
| **MAE** | 平均绝对误差 | 预测误差绝对值的平均；越低越好 |
| **R²** | 决定系数 | 模型解释方差的比例；越接近 1 越好 |
| **Spearman** | 斯皮尔曼秩相关系数 | 衡量预测排序与真实排序的一致性；越接近 1 越好 |
| **AUC** | ROC 曲线下面积 | 排序指标：随机取一个可溶和一个不溶，模型把可溶排前面的概率；1.0 完美，0.5 随机 |
| **bootstrap 95% CI** | 自助法 95% 置信区间 | 通过重复重采样估计指标的不确定性范围 |
| **LCB (lower confidence bound)** | 置信下界 | 排序分数 = 预测值 − 不确定性；避免“预测高但不确定”的分子排前面 |
| **scaffold split** | 骨架划分 | 按分子骨架分组划分训练/测试，避免相似分子泄漏 |
| **pairwise accuracy** | 成对排序正确率 | 所有“可溶 vs 不溶”配对中排对的 proportion；与二分类 AUC 在本项目中等价 |

## 模型与流程补充

| 术语 | 中文翻译 | 在本项目中的含义 |
|---|---|---|
| **SOTA (State-of-the-Art)** | 当前最佳水平 | 某个任务上公开报告的最好结果 |
| **MLP (multi-layer perceptron)** | 多层感知机 | 最基础的全连接神经网络 |
| **OOM (out of memory)** | 显存不足 | GPU 内存不够，训练/推理失败 |
| **SMARTS** | 子结构查询语言 | 用模式字符串描述分子子结构，用于片段切割 |
| **teacher / student** | 教师模型 / 学生模型 | 蒸馏中提供软标签的模型 / 被训练的模型 |
| **positive control** | 阳性对照 | 已知有效的参照物，用来验证实验/模型 |
| **negative control** | 阴性对照 | 已知无效/不溶的参照物 |
| **consistency control** | 一致性对照 | 用来检查不同模型/方法是否给出相似结论的候选 |
| **novel chemistry** | 新化学 | 与现有文献/候选不同的化学结构 |
| **data fusion** | 数据融合 | 把虚拟结构、真实标签、外部案例等不同来源放在一个框架里 |
| **virtual enumeration** | 虚拟枚举 | 用反应规则组合构建块，生成大量候选结构 |
| **hybrid variant** | 混合变体 | 在自研模型上增加一个外部表示视图的版本 |
| **in-sample** | 样本内 | 训练时见过的数据；样本内指标通常偏乐观 |
| **transferability** | 可迁移性 | 模型从一类数据迁移到另一类数据的能力 |
| **interpretability** | 可解释性 | 能说明模型为什么这样预测 |
| **uncertainty** | 不确定性 | 模型对预测的置信程度 |
| **calibration** | 校准 | 预测的不确定性与实际误差是否匹配 |
| **conformal prediction** | 保形预测 | 用校准集给出有覆盖保证的预测区间 |
| **active learning** | 主动学习 | 优先挑选最有信息量的样本去标注/实验 |
| **recall** | 召回率 | 真正相关的样本中被找出来的比例 |
| **enrichment** | 富集倍数 | 筛选后命中率相对随机的提升倍数 |
| **Pareto** | 帕累托 | 多目标优化中“不能在不牺牲一个目标的情况下改进另一个”的状态 |
| **composite score** | 综合评分 | 多个指标加权后的排序分数 |
| **handoff** | 交接包 | 交给化学家/实验人员的候选资料包 |

## 多目标模型（MOSAIC-Net）补充

| 术语 | 中文翻译 | 在本项目中的含义 |
|---|---|---|
| **multi-objective** | 多目标 | 同时优化/预测多个目标，而不是单一 logS |
| **objective** | 目标 | 一个需要预测或优化的量，如 solubility、release、stability、synthesis |
| **Pareto** | 帕累托 | 多目标中“不能在不牺牲一个目标的情况下改进另一个”的状态 |
| **Pareto front** | 帕累托前沿 | 所有非支配解的集合 |
| **preference weights** | 偏好权重 | 决策者对不同目标的相对重视程度 |
| **multi-task** | 多任务 | 一个模型同时训练多个输出头 |
| **weak label** | 弱标签 | 由规则/启发式/间接来源得到的标签，不是实验真值 |
| **rule-informed** | 规则驱动 | 用化学规则构造标签或先验 |
| **release** | 释放 | linker 在特定条件下断裂并释放 payload 的倾向 |
| **stability** | 稳定性 | 分子在储存/血浆/缓冲液中的化学稳定性 |
| **synthesis** | 合成 | 分子是否容易合成；本项目用 SAscore 表示 |
| **SAscore** | 合成可及性评分 | 估计合成难度的计算分数，越低越容易 |
| **module encoder** | 模块编码器 | 把 conjugate 切成 payload/linker 模块后分别编码 |
| **interaction transformer** | 交互 Transformer | 用 self-attention 建模模块之间的相互作用 |
| **expected release speed** | 期望释放速度 | 三类释放概率的加权期望，0=慢，1=快 |
| **lactonization risk** | 内酯化风险 | MSA-2 酯结构可能关环形成内酯，影响活性 |
| **objective specification gap** | 目标定义缺口 | 模型优化的目标定义漏掉了关键化学约束（如 SN38 芳基酯水解），导致排序与化学判断不一致 |
| **chemistry-constrained ranking** | 化学约束排序 | 在模型排序上叠加文献支持的化学规则，再做敏感性分析 |
| **stress test** | 压力测试 | 在更大候选池/新模型下复测预先固定的候选，检验排序是否稳健 |
| **pre-registration** | 预注册 | 在看到结果之前固定模型、权重、过滤条件和指标，防止事后挑结果 |
| **percentile rank** | 百分位排名 | 排名 ÷ 池子大小；越小越靠前 |

## 实验与验证

| 术语 | 中文翻译 | 在本项目中的含义 |
|---|---|---|
| **wet lab** | 湿实验 | 实际合成/测试实验；本项目初筛阶段不做 |
| **assay** | 检测 / 测定 | 实验测量方法，如 HPLC 溶解度测定 |
| **HPLC** | 高效液相色谱 | 常用的定量分析方法 |
| **UV–Vis** | 紫外–可见光谱 | 通过吸光度定量浓度 |
| **release** | 释放 | linker 在特定条件下断裂并释放 payload |
| **stability** | 稳定性 | 分子在储存/血浆/缓冲液中的化学稳定性 |
| **lactonization** | 内酯化 | MSA-2 的 γ-酮酸酯结构可能关环形成内酯，影响活性 |
| **carbonate / carbamate / ester / amide** | 碳酸酯 / 氨基甲酸酯 / 酯 / 酰胺 | 常见的 linker 连接化学键 |
| **β-glucuronide** | β-葡萄糖醛酸苷 | 一种糖苷前药/连接子，可被 β-葡萄糖醛酸酶切割 |
