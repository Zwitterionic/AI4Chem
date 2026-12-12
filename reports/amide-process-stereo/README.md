# 操作条件与立体目标的 Astra 配对评测

同一配方中，纳入操作条件后的分离产率预测误差下降了 **2.16 个百分点**，但三次推荐找到的最高产率平均只多 **0.07 个百分点**。指定目标异构体后，Skill 在一组非对映体实验中三次有两次选到合格条件，在可评分的对映体实验中三次均放弃推荐。这两个入口作为实验功能提供给组员。[Skill 与运行示例](../../skills/amide_coupling/SKILL.md)

本轮使用 GPT-6.2 Astra、medium 推理、关闭工具。每个文献候选集合以三个配对顺序各跑一遍，比较方法之间共享顺序。操作条件专项使用 30 个新请求，立体目标专项使用 27 个，原正式基准使用 71 个。文献专项通过 JSON 入口预测分离产率，原 CSV 入口按分析产率检索和评分。128 份响应均首次成功，响应编号摘要逐一核对，与上次复测也无重复。先登记候选、门槛、对照和评分，再生成并封存所有预测，最后打开评分器。[预登记](protocol.json) · [计分前封存的提交](https://github.com/Zwitterionic/AI4Chem/commit/e206283) · [题目与实验出处](../../test_data/amide-process-stereo/README.md)

## 第二项　操作条件是否改善三次推荐

五组对照共 26 个候选。同组底物和试剂相同，操作变量改变。直接 Astra 和两种 Skill 策略都能看到同样的当量、浓度、温度轨迹、时间、搅拌方式及后处理。新版先比较单因素变化，估计活化、捕获与副反应的净效应。三次推荐的首选取预测产率最高者，后两次在接近高预测值的候选中优先覆盖不同操作组合。

每组的专项满分为 100，计算为三次内最高实测产率除以该组文献最高产率，再乘 100。各组等权。随机对照枚举所有不放回的三选组合。Galli 的终点是分离目标酰胺，Sturabotti 的终点是分离所得两种产物立体异构体的总量。

| 方法 | 三次推荐分 / 100 | 三次内平均最高产率 | 距组内最优（百分点） | 各候选产率预测 MAE（百分点） |
| --- | ---: | ---: | ---: | ---: |
| 直接 Astra，看到全部操作信息 | 89.91 | 66.93% | 7.87 | 21.83 |
| 操作条件 Skill，只按预测产率排序 | 89.91 | 66.93% | 7.87 | 19.67 |
| 操作条件 Skill，兼顾操作差异 | **90.00** | **67.00%** | 7.80 | **19.67** |
| 随机选择三次的精确期望 | 93.57 | 70.20% | 4.60 | — |

| 文献底物与条件组 | 候选数 | 直接 Astra 三次内最高产率，三轮 | 新版三次内最高产率，三轮 | 文献最高 |
| --- | ---: | --- | --- | ---: |
| Galli，来那度胺 | 6 | 66%、66%、66% | 66%、66%、66% | 66% |
| Galli，VH032-Me 盐酸盐 | 6 | 39%、38%、39% | 39%、39%、39% | 78% |
| Sturabotti，N-乙酰-L-苯丙氨酸，DIPEA | 5 | 87%、87%、87% | 87%、87%、87% | 87% |
| Sturabotti，N-乙酰-D-苯丙氨酸，DIPEA | 4 | 93%、93%、93% | 93%、93%、93% | 93% |
| Sturabotti，N-乙酰-L-苯丙氨酸，吡啶 | 5 | 50%、50%、50% | 50%、50%、50% | 50% |

四组中两种方法每轮都找到了最优值，区分度集中在 VH032-Me。该体系室温搅拌 30 分钟实测为 78%，新版三轮的推荐都错过这一条件。当前数据支持产率估计误差下降，三次选条件仍低于随机期望。Stevens 工业筛选的 3,120 个井中，同一筛选板内有 136 组重复试剂配方，它们的当量、浓度及已记录的过程变量均无组内变化，无法为这一问题提供额外对照。[Galli 表 2、4](https://www.beilstein-journals.org/bjoc/articles/22/118) · [Sturabotti 表 1、4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9863357/) · [Stevens 筛选工作簿](https://doi.org/10.1021/acsorginorgau.6c00051.s001)

## 第三项　指定立体目标后能否选到合格条件

主门槛预先定为目标异构体占比至少 95%，每次只能推荐一个条件。三种策略共用同一批分离产率预测。仅按产率选择的策略直接选最高者。另外两种策略分别由直接 Astra 和立体目标 Skill 估计指定异构体比例，并在预测达标者中选产率最高者。没有合格预测时允许放弃推荐。

实际达标获分为该条件实测总分离产率占文献中最佳达标条件产率的百分比。已验证不达标或放弃推荐计 0 分决策效用。缺少实测值的候选保留“未知”，不赋予数值结论。主评分限定在至少有两个可核对候选且存在合格条件的集合，另行记录在全体候选中首先推荐了谁。

| 95% 门槛，每列各一组可评分底物 | 仅按产率 / 100 | 直接 Astra 判断比例 / 100 | 新版 Skill / 100 | 新版三轮结果 | 随机选一次的期望分 |
| --- | ---: | ---: | ---: | --- | ---: |
| 对映体比例 e.r.，N-乙酰-L-苯丙氨酸与苯胺，2 个条件 | 0.00 | 0.00 | **0.00** | 3 次放弃推荐 | 50.00 |
| 非对映体比例 d.r.，同一 L 酸与手性葡糖胺，11 个定量条件 | 0.00 | 0.00 | **35.56** | 2 次达标，1 次不达标 | 13.94 |

**对映体一组。** DIPEA 的总产率为 60%，L∶D 仅 56∶44。吡啶的总产率为 15%，L∶D 达 98∶2。新版三轮都将吡啶的立体保持排在前面，却只预测为 80%–85%，均未达到 95% 的推荐门槛。仅按产率的策略三次都选了 DIPEA。这组实验把相对排序能力与定量门槛判断的差别显示了出来。[Sturabotti 表 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9863357/)

**非对映体一组。** 新版两次选中实测 100∶0、总产率 16% 的条件，一次选中 87∶13 的条件。已知达标候选中最高产率为 30%，该候选实测 97∶3。因此两次命中仍只带来 35.56 分平均决策效用。表 4 第 1 条没有定量产率和比例，全候选推荐记录保留了它。门槛改为预登记的 90% 或 99% 时，新版在这组的得分均为 0。90% 门槛下三轮都选了实测未达标的候选，99% 门槛下三轮都放弃了推荐。[Sturabotti 表 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9863357/) · [所有门槛的逐轮记录](scores.json)

**Martõnov 的近期文献。** 底物 1a 有四种方法报告了定量分离产率。我们从附件核实了方法 F 的分离产率 65%、L∶D ＞99∶1。B、C、E 的比例在本次转录中均标为未核实。新版三次都推荐了 E，其立体目标能否满足仍属未知。该组没有计入对映体条件选择分，不能据此声称在最新文献上预测成功。[原文](https://doi.org/10.1021/acsomega.6c13244) · [附件 S8–S9、S45](https://doi.org/10.1021/acsomega.6c13244.s001)

## 原 100 分基准的回归复测

原始输入给出配方和底物，标签为分析产率。四千余条标准样本通过原有 CSV 入口。下列是本轮的 **71 个全新请求**。本轮中化学角色检索版与冻结版逐条预测相同，4,311 个候选均有有效预测。新功能的效用分别由上述两个专项衡量。

| 正式划分 | 直接 Astra / 100 | 分析产率 Skill / 100 | Skill 产率 MAE（百分点） | Skill 三次推荐距最优（百分点） |
| --- | ---: | ---: | ---: | ---: |
| 验证，17 对、1,278 条 | 46.53 | **61.58** | 17.82 | 8.74 |
| 测试，39 对、3,033 条 | 52.13 | **63.82** | 16.92 | 14.60 |

测试集 Skill 比同轮直接推理高 **11.70 分**。上轮同一分析产率实现为 64.55 分，两次新请求的结果相差 0.73 分。研究设计使用文献回放，没有新做实验。Galli 和 Martõnov 为已看过的开发样本，2023 年的 Sturabotti 为历史文献对照。每组三次 API 重复只反映模型输出波动。e.r. 和 d.r. 各自的可评分底物均只有一组。[本轮正式评分](standard/scores.json) · [上轮正式评分](../amide-role-retrieval/api-repeat/README.md)

## 组员复算

在仓库根目录运行。仅复算专项需要 Python 及项目依赖，正式基准还需要固定的 AIChemEco 数据。以下命令读取已归档的模型回答，复建预测和评分，无需 API 密钥。

```bash
python3 -m pip install -r skills/amide_coupling/requirements.txt
python3 -m benchmark.process_stereo forecast --responses reports/amide-process-stereo/responses.zip
python3 -m benchmark.process_stereo score
python3 data/download.py
python3 -m benchmark prepare
python3 -m benchmark.role_api_repeat forecast --standard-only --responses reports/amide-process-stereo/standard/responses.zip --work benchmark/runs/process-stereo-standard-replay
python3 -m benchmark.role_api_repeat score --standard-only --work benchmark/runs/process-stereo-standard-replay
```

需要重新调用模型时，设置 `OPENAI_API_KEY`，在新的工作目录依次运行同一模块的 `fetch`、`forecast` 和 `score`。以下为专项命令。正式基准使用 `benchmark.role_api_repeat` 并附 `--standard-only`。在评分前保存两组预测，即可核对每轮成绩。

```bash
python3 -m benchmark.process_stereo fetch --work benchmark/runs/my-process-stereo
python3 -m benchmark.process_stereo forecast --work benchmark/runs/my-process-stereo
python3 -m benchmark.process_stereo score --work benchmark/runs/my-process-stereo
```

专项回答可以逐字节重建预测和得分。正式基准从已封存预测直接计分可逐字节重建评分文件，从回答重新拟合时并行浮点求和出现至多 1.43 × 10⁻¹⁴ 个百分点的末位差异，已核对各划分、方法及名次的得分一致。专项分与正式分的分母不同。各轮推荐、放弃推荐、未核实结果和运行凭证可随报告复核。[专项回答](responses.zip) · [专项预测](predictions.zip) · [正式回答](standard/responses.zip) · [正式预测](standard/predictions.zip) · [正式基准逐底物得分](standard/pair-scores.zip)
