# AI4Chem

AI4Chem 小组的课题是“科学智能体在化学中的应用探索”。我们以酰胺偶联为主要研究案例，将底物结构判断、公开反应数据检索和产率预测连接起来，评价智能体对候选配方的产率估计与条件推荐。

## 当前成果

**课题结题报告已完成。** 常规推荐采用化学角色检索与反应位点融合，按预测产率取前三。最后一轮在 53 对此前未计分的组合上重新请求 GPT-6.2 Astra，27 对芳胺中，芳胺专用策略相对原排序的平均收益为 −0.76 个产率百分点，95% 区间 [−2.84, +0.45]。[结题报告](reports/final/README.md) · [可编辑 Word](reports/final/AI4Chem-final.docx) · [PDF](reports/final/AI4Chem-final.pdf) · [最后一轮的实验记录](reports/amide-aryl-validation/README.md)

已完成 **9 个 GPT 型号**的验证集对照。39 对底物的正式测试中，GPT-6.3 Astra 从直接推理的 **54.01 分**提高至完整融合的 **64.29 分**，GPT-6.2 Astra 同口径复测从 **52.13 分**提高至 **63.82 分**。融合版分差为 +0.46 分，配对 95% 区间为 [−0.05, +1.00]。[两代 Astra 的五种方法与复算](reports/astra-63/README.md) · [小组阶段总结](reports/amide-progress/README.md) · [运行 Skill](skills/amide_coupling/SKILL.md)

新配方默认按化学角色检索历史实验。同时留出底物和活化剂家族后，三次推荐距已测最优产率的平均差距从 **13.93** 降至 **11.42** 个百分点。在已经分析过的独立工业实验板上，两版选到的最佳色谱百分位均为 **78.15**。[方法、逐条先例与复现](reports/amide-role-retrieval/README.md)

操作条件与立体目标的专项已完成真实 API 配对测试。五组文献条件上，分离产率预测误差由 21.83 降至 19.67 个百分点。95% 立体目标下，非对映体对照中三轮有两轮选中达标条件，对映体对照中三轮均放弃推荐。[专项结果、正式复测与复算方法](reports/amide-process-stereo/README.md)

已纳入 **7 个国产型号**的逐条验证预测。39 对底物的正式测试中，位点融合版的 GLM-5.4、DeepSeek V4.1 Flash 和豆包 Seed 2.1 Pro 分别为 **64.54、63.96、61.94 分**，同划分 GPT-6.2 Astra 复测为 **63.82 分**。千问 Qwen4-Max 的验证集成绩从直接推理 28.20 提高到校准检索 46.45。[国产模型成绩、图表与位点对照](reports/amide-domestic-models/README.md) · [跨模型复测指南](benchmark/external-models/README.md)

同时推荐三个条件时，利用训练实验中不同配方的产率互补性，Astra 在 39 对测试底物上选到的平均最佳产率从 **50.34% 提高到 52.70%**。配对增益的 95% 区间为 [−0.87, +8.00] 个百分点，验证组与补充交叉配对的平均增益均为负。当前常规推荐继续按预测产率排序。[三条件推荐、跨模型结果和使用方法](reports/amide-condition-selection/README.md)

## 快速开始

在 GitHub 上可以直接阅读各目录的说明。本地复现需要 Git 和 Python 3。

```bash
git clone https://github.com/Zwitterionic/AI4Chem.git
cd AI4Chem
python3 data/download.py
python3 -m benchmark prepare
python3 -m benchmark baseline
```

脚本会把固定版本的 CSV 下载到 `data/raw/all_HTE_with_condition.csv` 并校验文件。AIChemEco 数据包含 47,015 条实测产率记录，覆盖 632 种底物配对和 95 种反应条件。[ORD 数据页](https://open-reaction-database.org/datasets/ord_dataset-47eaacc46c3a4487bbdf99adb1a15e41) · [原论文](https://doi.org/10.1039/D5SC03364K)

## 目录与分工

| 目录 | 放什么 |
| --- | --- |
| [data/](data/README.md) | 数据来源、下载脚本、字段说明和后续清洗脚本 |
| [skills/](skills/README.md) | Skill 的指令、相似实验检索和模型接口 |
| [benchmark/](benchmark/README.md) | 数据划分、基线、评测脚本和按实验版本保存的结果 |
| [test_data/](test_data/README.md) | 测试样本清单、划分版本和用于验证接口的小样例 |
| [figures/](figures/README.md) | 绘图脚本和报告使用的图表 |
| [reports/](reports/README.md) | 报告提纲、草稿和参考文献 |

## 首版评测

`amide-v1` 已提供固定划分、无标签测试输入、提交模板和自动评分。主测试包含 **39 种训练时未见的底物配对、3,033 个底物对与条件组合**。羧酸和胺均按结构留出，Skill 在评测时只检索训练集。

总分为 **100 分**，其中产率预测占 60 分，条件推荐占 40 分。训练集条件中位数是 50 分基线。组员可以把模型的预测填入提交模板，用同一个评分器比较直接预测和调用 Skill 后的表现。[评分规则与运行命令](benchmark/README.md)

## 怎么协作

1. 在组里或 GitHub Issues 同步负责的工作，按上面的目录提交。数据处理和测试划分确定后，Skill 与 benchmark 可以并行开发。
2. 在个人分支完成改动后发起 Pull Request。组员也可以 fork 仓库后发起 Pull Request。
3. 提交评测结果或图表时，附上数据版本、划分版本、模型和运行命令，方便组员复跑。原始 CSV 由脚本下载到本地，仓库保存下载和处理代码。
