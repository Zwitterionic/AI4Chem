# Benchmark 制作

`amide-v1` 评估模型能否预测新底物在给定条件下的产率，并从已测候选中推荐高产率条件。准备数据和评分只使用 Python 标准库，可在本地运行。

组员用 DeepSeek 或其他模型复测时，可领取验证集提示包，或直接调用官方 API 生成和评分全部预测。[跨模型复测指南](external-models/README.md)

要比较实验员只有 1、3 或 5 次机会时能找到的最高产率，下载数据后运行 `python3 -m benchmark closed-loop`。回放在同一验证集上比较随机选择、按冻结排名依次试和根据实测反馈重排，保存每一步的选择以及实际揭晓的产率。[闭环结果、轨迹和复现方法](../reports/amide-closed-loop/README.md)

安装 NumPy 后，`python3 -m benchmark closed-loop-study` 可复算三组底物上高斯过程与期望改进的对照。给一对新底物推荐下一组条件时，用 `python3 -m benchmark closed-loop-next --candidates candidates.csv` 起步，已有实测值时加 `--observations observations.csv`。默认按冻结排名推荐。[文献比较、数据格式及完整命令](../reports/amide-closed-loop/literature/README.md)

## 跑通评测

在仓库根目录执行下列命令。最后一条会生成并评分训练集条件中位数基线。

```bash
python3 data/download.py
python3 -m benchmark prepare
python3 -m benchmark baseline
```

`prepare` 在 `benchmark/runs/amide-v1/` 下生成以下文件。

| 文件 | 用途 |
| --- | --- |
| `train.csv` | 带实测产率与源实验编号，用于训练和检索 |
| `validation_inputs.csv`、`test_inputs.csv` | 无标签的底物和条件输入。可按 `pair_id` 批量提交给模型 |
| `validation_submission.csv`、`test_submission.csv` | 含全部 `case_id` 的空白提交模板 |
| `split_manifest.csv`、`split_summary.json` | 记录样本所属划分、关联的源实验和各组规模 |

用模型结果填写对应模板的 `predicted_yield_pct`，保留 `case_id`。例如 35.2% 写作 `35.2`。每个底物对的条件排名由这同一份预测产率生成。

要比较同一批预测下的不同三条件推荐清单，可用 `python3 -m benchmark.condition_selection lock` 封存选择，再运行 `python3 -m benchmark.condition_selection score --locked benchmark/runs/amide-v1/static-three`。这个专项报告三次中的最佳实测产率、与已测最优的差距及配对区间。[方法、数值依赖与公开清单](../reports/amide-condition-selection/README.md)

```bash
python3 -m benchmark score predictions.csv --name with-skill
python3 -m benchmark score validation_predictions.csv --split validation --name with-skill
```

`score` 默认评测测试集，可用 `--output-dir` 指定结果位置。默认结果保存在 `benchmark/runs/amide-v1/scores/` 下按划分和提交文件生成的目录。`report.json` 给出总分、分项、基线与覆盖率。`case_scores.csv` 和 `pair_scores.csv` 分别记录逐样本误差和每对底物的推荐结果，可用于[图表制作](../figures/README.md)。基线还会保存 `predictions.csv`，可以用同一评分命令复查。

## 数据划分

数据版本、验证和测试底物由 [amide-v1 清单](../test_data/amide-v1.json) 固定。源 CSV 的胺与羧酸结构已核对，按源 SMILES 分组。训练、验证和测试三组之间的底物结构互不重叠。两个底物跨组的实验保留在划分清单的 `excluded` 部分。同一底物对和条件的复测合并，标签取实测产率中位数，保留源 `idx` 供追溯。

| 划分 | 底物对 | 合并复测后的样本数 |
| --- | ---: | ---: |
| 训练 | 216 | 15,549 |
| 验证 | 17 | 1,278 |
| 测试 | 39 | 3,033 |
| 跨组排除 | 360 | 26,352 |

模型选择和调参在验证集进行。比较同一个模型直接预测和调用 Skill 时使用相同的无标签输入，Skill 的检索库用 `train.csv` 构建。

## 百分制评分

| 评分项 | 满分 | 误差定义 |
| --- | ---: | --- |
| 产率预测 | 60 | 每对底物先算各条件的平均绝对误差（MAE），再对底物对平均 |
| 条件推荐 | 40 | 按预测值取前三个候选条件，计算其中最高实测产率与该对底物实测最优产率的差距，再对底物对平均 |

两项误差均以百分点表示，每对底物权重相同。候选条件少于三个时取实际数量，预测并列时按 `condition_id` 排序。重复或不属于所选划分的 `case_id` 会报错。缺失、非数字或超出 0–100 的预测按 100 个百分点计入该样本的误差。有效预测不足推荐数量的底物对，其推荐差距按 100 个百分点计。

每个分项的得分为 `满分 × max(0, 1 − 本次误差 ÷ (2 × 基线误差))`，两项相加得到总分。基线从训练集取同条件的产率中位数，遇到训练集中缺少的条件时取全局中位数。条件中位数基线为 50 分，两项误差均为零时为 100 分，分项误差达到基线两倍时该项为零分。基线误差为零时，该项以零误差取得满分。

## 实测统计基线

| 测试集方法 | 总分 | 产率 MAE（百分点） | Top-3 差距（百分点） |
| --- | ---: | ---: | ---: |
| 训练集全局中位数 | 33.22 | 28.53 | 29.50 |
| 训练集条件中位数 | 50.00 | 26.88 | 16.89 |

用 `python3 -m benchmark baseline --method global-median` 可复跑全局中位数，用 `--split validation` 可切换到验证集。提交结果时一起记录模型版本、运行配置和所用划分。

修改划分或评分代码后，运行 `python3 -m unittest discover -s benchmark/tests` 验证评分规则和异常输入处理。
