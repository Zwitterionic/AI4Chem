# 酰胺偶联的时间外文献验证

项目使用的 47,015 行实验 CSV 最迟在 **2025 年 4 月 11 日**已经公开。为避开原论文发布和数据库收录之间的时间差，本次选取 **2025 年 7 月 30 日之后首次公开**的独立研究。我们在一份工业高通量数据上复核了冻结 Skill 的条件排名，又在两篇论文的 16 条分离产率上回放了逐次推荐。全部观测都来自论文作者已做的实验。[原始 CSV 提交](https://github.com/aichemeco/amide_coupling/commit/533cc279abbddb4a72ad3e284ae501158416e069) · [ORD 合入记录](https://github.com/open-reaction-database/ord-data/pull/229)

## 数据库截止到哪一天

| 日期 | 能够从来源核实的事件 |
| --- | --- |
| 2024-08-16 | Zhang 等在 ChemRxiv 公开这项研究的预印本。[预印本](https://doi.org/10.26434/chemrxiv-2024-tzsnq) |
| 2025-04-11 | 上游 Git 历史中，当前完整 CSV 的同一文件对象首次出现。独立下载这次提交和项目所用快照中的 CSV，两份文件的 SHA-256 均为 `5085e1ae50ee26173bd170a4b10a99c4e3101a46b706d115e425aff17c091b41`。2025 年 1 月的同名文件使用另一个文件对象。[CSV 历史](https://github.com/aichemeco/amide_coupling/commits/main/data/all_HTE_with_condition.csv) |
| 2025-06-05 | 数据论文在 *Chemical Science* 首次在线发表。[期刊原文](https://pubs.rsc.org/en/content/articlehtml/2025/sc/d5sc03364k) |
| 2025-06-30 / 2025-07-30 | 逐条读取 ORD 提交中的 47,015 条记录：全部 `record_created` 都在 6 月 30 日，全部 `experiment_start` 均为空。7 月 30 日数据合入 ORD。最后一次实际实验的日历日期未披露。[ORD 原始数据文件](https://github.com/open-reaction-database/ord-data/blob/968511475ddf4b2cea9e160c7c27b7d1b304c124/data/47/ord_dataset-47eaacc46c3a4487bbdf99adb1a15e41.pb.gz) |
| 2026-10-10 | 项目下载脚本锁定的上游提交更新了模板，完整实验 CSV 与 2025 年 4 月的内容相同。[锁定提交](https://github.com/aichemeco/amide_coupling/commit/fa29d551e732c22186a158b536d0579cf40cc03a) · [项目下载脚本](../../../data/download.py) |

文献筛选以可追溯的公开日期为准。它约束的是项目的实验数据库。模型训练语料的时间范围未知，已经公开的论文也可能进入过模型训练。整理者核对过论文和部分数值，模型调用只接收无标签输入，以及相应轨迹已选条件的实测值。下列结果属于回顾性的时间外验证。

## 冻结 Skill 在工业实验板上的条件排名

Stevens 等（Bristol Myers Squibb）于 **2026-08-17** 在线发表独立的酰胺偶联研究，8 月 18 日公开了可下载的 Excel。实查 3,120 个井、36 个筛选编号、34 对底物。`Yield` 列全部为空，3,003 个井有产物相对内标的色谱峰面积比 `RelYield_PDT`。这适合比较同一块板上选到了多好的条件，无法换算成分离产率或用于计算产率 MAE。论文包含企业历史实验，发表日期也不能充当每个反应的操作日期。[论文](https://doi.org/10.1021/acsorginorgau.6c00051) · [原始工作簿及许可证](https://doi.org/10.1021/acsorginorgau.6c00051.s001)

用标准 InChIKey 与 AIChemEco 全部 632 对底物核对。34 对组合都未出现过，30 对的胺和酸也均未出现过。每对取编号最小的筛选板，同一活化剂／碱／溶剂组合取编号最小的真实实验井，规则先于评分确定。原始井号、当量和浓度均有保留。128 个不同的三组分配方只有 4 个能检索到原训练集中成分完全匹配的条件。对其余配方，冻结 Skill 的数值模型参考组分最接近的训练配方。初始模型没有接收外部井的当量、浓度和色谱结果。[事先锁定的方案](protocol.json) · [井号与无标签输入](bms-results.zip)

GPT-6.2 Astra 使用原项目的 Skill、训练集和 27 个关闭工具的 API 请求，对 2,796 个候选给出初始预测，预测在计算排名前归档。2,679 个候选有可核对的面积比。同一底物内将最低响应记作第 0 百分位、最高记作第 100 百分位，重复值取平均名次。指标是预算内所选条件的**最佳百分位**，最后对底物对等权。随机值来自不放回抽取的精确期望。另设一个只使用原训练集的简单对照，用成分最相近的原配方产率中位数评分。[预测锁定提交](https://github.com/Zwitterionic/AI4Chem/commit/f17bc30) · [冻结预测](astra-predictions.csv.gz)

| 每对预算 | 可评底物对 | 随机的平均最佳百分位 | 仅训练配方成分 | 冻结 Astra Skill | Skill 减随机的百分位点差 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 34 | 50.00 | 53.65 | 57.49 | +7.49 |
| **3** | **33** | **75.75** | **78.33** | **78.15** | **+2.40** |
| 5 | 33 | 84.34 | 80.62 | 82.66 | −1.68 |

三次预算的配对差为 **+2.40 个百分位点**，95% 区间 **[−17.20, +14.69]**。在胺和酸都未出现在原库的 29 对可评底物上，Skill 为 79.64，随机为 75.71，差值 +3.93，区间 [−16.61, +15.82]。区间按胺与酸分别重抽样 10,000 次。三次预算的平均收益还不足以证明对外部底物存在稳定优势。[逐对结果、逐步选择与区间](bms-results.zip)

对可评分的排名，候选集限于有实测响应的井。`KAT197` 按事先规则保留的 96 个井中只有 1 个有内标面积比，只进入一次预算（单井记中间名次 50）。在其余 33 块板上，若直接取全候选的 Astra 前三名，99 个建议中有 1 个缺少面积比。这个井的结果保留为缺失。面积比与原 GP 所需的百分数产率量纲不同，所以这组数据只评估固定排名。[完整候选和响应覆盖率](bms-results.zip)

## 用真实分离产率回放三次选择

另两篇独立论文提供了百分数形式的分离产率。Galli 等的预印本发表于 **2026-07-30**，期刊版发表于 **2026-10-20**。表 2 和表 4 各有六个定量条件，同用 6-溴己酸。Martõnov 等的文章于 **2026-11-30** 在线发表，其在线发表和附件公开均晚于项目锁定的 2026 年 10 月快照。表 1 的底物 1a 有四个可量化条件，方法 B、C、E、F 的分离产率分别为 47%、67%、80%、65%。方法 A 为未检出，D 为痕量，两个条目均保留其文献含义，进入定量比较的候选数为四。去盐并按结构核对后，这三个底物对及其单个底物均未在 AIChemEco 数据中发现。[Galli 预印本](https://doi.org/10.3762/bxiv.2026.26.v1) · [Galli 论文表 2、4](https://www.beilstein-journals.org/bjoc/articles/22/118) · [Martõnov 论文表 1](https://doi.org/10.1021/acsomega.6c13244) · [Martõnov 实验附件](https://doi.org/10.1021/acsomega.6c13244.s001)

Galli 的候选条件还改变搅拌方式、超声、温度和时间，这些变量超出了原 Skill 的输入。本次小规模对照使用 **GPT-6.2 Astra 直接推理**。每对底物独立提交底物结构、操作条件和打乱表序的匿名编号。模型先给全部候选估计分离产率。固定组依次取初始前三名，反馈组与它共用首选，每次只揭晓所选条件的一个实测值，再预测剩余候选。共发出 9 个关闭工具的请求。以下数字都是三次机会内找到的最高**分离产率**。[无标签输入](../../../test_data/amide-temporal-yields/inputs.json) · [实验出处与数值](../../../test_data/amide-temporal-yields/measured.csv) · [回放规则](../../../test_data/amide-temporal-yields/protocol.json)

| 文献底物与候选数 | 随机三次的期望 | Astra 固定排名 | Astra 逐次反馈 | 文献候选最高 | 初始预测 MAE（百分点） |
| --- | ---: | ---: | ---: | ---: | ---: |
| 来那度胺 + 6-溴己酸，6 条 | 61.75% | 66% | 66% | 66% | 20.00 |
| VH032-Me 盐酸盐 + 6-溴己酸，6 条 | 64.45% | 39% | 39% | 78% | 37.17 |
| Fmoc-L-Asp(OtBu)-OH + 3,5-双(三氟甲基)苯胺，4 条 | 76.75% | 80% | 80% | 80% | 16.00 |

VH032-Me 这对底物最能说明局限。模型首选表 4 第 4 项，实测 38%，第二次选第 1 项，实测 39%。最后一次，反馈把第 3 项改为第 2 项，得到 35%。两个策略都错过第 6 项搅拌 30 分钟的 78%。另两对底物的首选已经命中最高值。三个体系中反馈均未提高三次内的最佳分离产率。Martõnov 的几种方法还产生不同程度的消旋，表中的终点只计分离产率，推荐最适合合成的配方还需看对映体比例。[逐步预测与已揭晓历史](isolated-responses.json.gz) · [各体系结果](isolated-summary.json)

## 组员复现

在成果分支的仓库根目录运行。首次下载原始 CSV 和 BMS 工作簿需要网络，评分与归档回放无需 API 密钥。两个研究的表格可分别下载。[BMS 结果包](bms-results.zip) · [分离产率数据](../../../test_data/amide-temporal-yields)

```bash
python3 -m pip install -r skills/amide_coupling/requirements.txt openpyxl==3.1.5
python3 data/download.py
python3 -m benchmark prepare
python3 -m benchmark.temporal_literature prepare
python3 -m benchmark.temporal_literature verify-predictions
python3 -m benchmark.temporal_literature score
python3 -m benchmark.temporal_isolated
python3 -m unittest discover -s benchmark/tests
```

BMS 工作簿按 SHA-256 校验，准备程序输出不含答案的 `inputs.csv`、井号映射和训练成分基线。评分时验证输入、井号、基线和发布预测的指纹。`verify-predictions` 从归档响应重新计算全部 2,796 条预测。本次最大数值差小于 0.00000001 个百分点。另用原始井号、独立的平均名次和随机分布计算复核了三次预算的总体结果。[预测指纹](prediction-lock.json) · [模型响应](astra-responses.json.gz) · [准备与评分代码](../../../benchmark/temporal_literature.py)

工业实验表来自 Stevens 等的 ACS Figshare 附件（CC BY-NC 4.0），本项目据此选井、转换结构标识并计算名次。Galli 等和 Martõnov 等的分离产率按原论文表号和条目逐条标注（CC BY 4.0）。[Stevens 数据与许可](https://doi.org/10.1021/acsorginorgau.6c00051.s001) · [Galli 原文与许可](https://www.beilstein-journals.org/bjoc/articles/22/118) · [Martõnov 原文与许可](https://doi.org/10.1021/acsomega.6c13244)
