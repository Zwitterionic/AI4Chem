# GPT-6.3 Astra 酰胺偶联评测

2026 年 12 月 12 日，GPT-6.3 Astra 完成了与 6.2 相同的两组测试。正式测试覆盖 39 对底物、3,033 种底物与配方组合。**直接推理得 54.01 分，接入完整技能后得 64.29 分**，提高 10.27 分，配对 95% 区间为 [+2.52, +19.61]。分差按舍入前的得分计算。

## 同一批底物上的两代 Astra

| 划分 | 模型 | 直接推理 | 先例检索 | 检索后保序校准 | 单独位点回归 | 完整融合 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 验证集 | GPT-6.2 Astra | 46.53 | 52.80 | 52.84 | 60.37 | 61.58 |
| 验证集 | GPT-6.3 Astra | 45.93 | 59.47 | 59.52 | 56.44 | 59.52 |
| 测试集 | GPT-6.2 Astra | 52.13 | 63.93 | 64.66 | 63.72 | 63.82 |
| 测试集 | GPT-6.3 Astra | 54.01 | 63.23 | 63.65 | 63.83 | 64.29 |

6.3 在验证集上的保序校准与完整融合分别为 59.5167 和 59.5219 分。正式测试中，6.3 完整融合较 6.2 高 0.46 分，配对 95% 区间为 [−0.05, +1.00]。直接推理时两者相差 +1.88 分，区间为 [−1.11, +4.96]。两个区间均跨过零。各型号在不同划分上的优先顺序也有变化，因此保留原定技能和参数。

### 6.3 的 10.27 分增量来自哪里

| 测试集指标 | 直接推理 | 完整融合 | 分数增量 |
| --- | ---: | ---: | ---: |
| 产率平均绝对误差 / 百分点 | 24.79 | 16.63 | +9.10 / 60 |
| 三项推荐的平均差距 / 百分点 | 15.47 | 14.48 | +1.17 / 40 |

产率误差在 31 对底物上减小，在 8 对上增大。三项推荐中的最佳产率在 17 对上提高、12 对持平、10 对降低。两项同时改善的有 12 对。前三项的平均最佳产率由 49.46% 提高至 50.45%。

[逐阶段得分及误差](scores.csv) · [配对分差与区间](comparisons.csv) · [逐对推荐清单与产率](pair-scores.zip) · [五个模型逐对比较图](../../figures/amide-paired-outcomes.png)

### GPT 组的九型号三模式比较

沿用[八个型号的首次验证成绩](../amide-progress/validation-scores.csv)，追加 6.3 在直接推理、先例检索及保序校准三种模式下的成绩。6.3 的检索和校准得分在本组中最高。上表另用 6.2 在 12 月 7 日复测的同轮响应重建五种预测，因而 6.2 两张表的数字有别。

[九型号对照表](../amide-progress/README.md) · [九个型号、27 组验证结果与预测指纹](gpt-validation.csv)

## 对照设计与计分前归档

固定 amide-v1 的 216 对训练底物、17 对验证底物和 39 对测试底物。沿用 [12 月 7 日的 GPT-6.2 Astra 标准评测](../amide-process-stereo/README.md)的输入、提示、分批、模型推理强度（medium）和评分器，仅更换模型标识。两代模型均关闭搜索及其他工具。主比较为同一模型在测试集上接入完整技能相对于直接推理的得分变化。另以相同方法比较两代模型，并列出检索、保序校准、单独位点回归的结果。所有方法均使用原定参数。

验证集与测试集共 4,311 个候选。两套预测分别由 29 批直接推理、29 批先例检索和 13 批位点判断生成，两个划分共享 7 批训练底物位点判断。每代共 71 个不同请求。标准评测中的每种配方都在训练集中出现过，按化学角色补充先例的分支与原配方融合分支给出相同预测。

产率误差占 60 分，推荐差距占 40 分。每对底物等权。两种方法使用相同的随机抽样权重，对胺、羧酸分别进行 10,000 次配对重抽样（种子 42），在每次抽样中对固定的中位数基线重新加权计分，报告分差的第 2.5 和第 97.5 百分位数。区间反映底物抽样差异。每个型号各取一轮响应。

[6.3 响应与请求指纹](responses.zip) · [6.3 逐项预测](predictions.zip) · [6.2 原响应](../amide-process-stereo/standard/responses.zip) · [6.2 同轮各阶段预测](dec07/predictions.zip)

本次 71 个新请求首次均成功，返回型号均为 `gpt-6.3-astra`。接口记录输入 559,817 个、输出 66,542 个 token。响应编号以摘要保存，与 6.2 对照的 71 个编号均无重复。两代的输入及响应格式均按原程序重新生成并核对请求指纹。[计分前封存提交](https://github.com/Zwitterionic/AI4Chem/commit/e4d654fca2598d3e1885411b866a990a8d163401)

## 离线复算

在仓库根目录执行以下命令。归档后的评分无需 API 密钥。

```bash
python3 -m pip install -r skills/amide_coupling/requirements.txt
python3 data/download.py
python3 reports/amide-progress/verify.py
python3 reports/astra-63/analyze.py
```

结果写入 `benchmark/runs/astra-comparison/`。脚本核对 6.2 归档的直接推理与融合预测，按同一评分器计算各阶段总分和配对区间。再次拟合树模型时，并行求和可能造成浮点数末位差异。本轮重建的 6.2 融合预测与原始文件最多相差 1.43 × 10⁻¹⁴ 个百分点，表中这两列按原始文件计分。

如需从两代模型的响应重新生成全部阶段的预测，完成上面的安装与数据下载后运行以下命令。

```bash
python3 -m benchmark prepare
work=benchmark/runs/astra-replay
python3 -m benchmark.role_api_repeat forecast --standard-only --include-stages --model gpt-6.2-astra --responses reports/amide-process-stereo/standard/responses.zip --work "$work/dec07"
cp reports/astra-63/responses.zip "$work/"
python3 -m benchmark.role_api_repeat forecast --standard-only --include-stages --model gpt-6.3-astra --work "$work"
python3 reports/astra-63/analyze.py --work "$work" --out "$work/results"
```

另做一轮真实推理时，设置 `OPENAI_API_KEY`，使用新的工作目录运行 `python3 -m benchmark.role_api_repeat fetch --model gpt-6.3-astra --standard-only --work benchmark/runs/astra-new`，再以该目录运行上述预测和评分命令。保留对照用的 `dec07/predictions.zip`，无需重新调用 6.2。
