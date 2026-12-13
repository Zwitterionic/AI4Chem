---
name: amide-coupling-astra
description: 用 GPT-6.2 Astra 与训练实验预测目标酰胺分析产率，按相同配方或化学角色检索历史先例并推荐前三个条件。支持按操作条件预测分离产率，以及按目标立体异构体比例筛选配方。
---

# 酰胺偶联产率与条件推荐

给定一个羧酸、一种胺和一组候选配方，输出每个候选的预计分析产率（0–100%）。对同一底物对按预测产率降序排列，取前三种条件，并列时使用 `condition_id` 升序。新输入默认按化学角色为训练中未见的配方寻找先例。公开的 v2 实验使用冻结版复算。[新配方评测与适用范围](../../reports/amide-role-retrieval/README.md)

冻结版采用前期三轮电子结构与机理特征实验后保留的参数。[逐轮实验与复算方法](../../reports/astra-mechanism-series/README.md)

结题版本在常规任务中按预测产率取前三。最后一轮用 35 个新 Astra 请求检验芳胺专用互补选择，在 27 对此前未计分的芳胺组合上相对原排序的平均最佳实测产率变化为 −0.76 个百分点。[采用依据与离线复算](../../reports/amide-aryl-validation/README.md)

## 输入与输出

- 查询 CSV 包含 `case_id`、`pair_id`、`amine_smiles`、`acid_smiles`、`condition_id` 和 `condition_smiles`。同一个条件编号对应同一配方，同一个底物对的各条件共享 `pair_id`。
- 训练 CSV 另含 `yield_pct` 和 `source_indices`。评测时传入基准生成的 `train.csv`，待预测底物来自该基准的无标签输入。
- 输出 CSV 包含 `case_id` 和 `predicted_yield_pct`，可直接交给评分器。加上 `--evidence 文件名.json` 可记录每个候选条件所引用的训练底物对和原始实验编号。

## 从已有预测一次选三个配方

当三项实验需同时确定时，可以将任一模型的完整产率预测交给 `recommend`。常规使用 `--strategy ranked`，按预计产率选前三名。下例复用已归档的 Astra 预测来运行候选规则 `complementary`。先按下文准备 `amide-v1` 数据。

```bash
python3 -m zipfile -e reports/amide-process-stereo/standard/predictions.zip benchmark/runs/static-three-forecasts
python3 -m skills.amide_coupling.recommend \
  --train benchmark/runs/amide-v1/train.csv \
  --inputs benchmark/runs/amide-v1/test_inputs.csv \
  --predictions benchmark/runs/static-three-forecasts/test/role.csv \
  --strategy complementary --output benchmark/runs/astra-three-conditions.csv
```

`complementary` 保留预测第一名，再根据历史底物上各配方一起升降的程度，选择较能补足前面条件的第二、第三名。另一种候选规则 `paired_third` 保留前两名，只在结构相近的训练底物有成套实测对照时考虑更换第三名。两者都排除与查询共享胺或酸的训练记录。候选中有配方不足 8 对合格历史底物时，整组使用原排序。

输出列 `rank` 给出推荐次序，`condition_smiles` 给出实际配方，`predicted_yield_pct` 保留输入预测，`min_history_pairs` 给出该组各配方中最少的合格历史底物数，`strategy_used` 可见所用方法及是否回退。组分相同的配方只占一个名额。在 39 对测试底物上，互补规则让 Astra 三项中的平均最佳实测产率提高 2.37 个百分点，95% 区间为 [−0.87, +8.00]，另外两组 Astra 底物均未观察到平均提升。[跨模型复算及适用范围](../../reports/amide-condition-selection/README.md)

## 按操作条件或立体目标推荐

同一配方要比较不同当量、时间、温度或搅拌方式时，给每个实际方案独立的候选编号，使用下面的 JSON 入口。每组写明底物、共用操作及产率终点。`isolated_amide` 表示分离得到的目标酰胺，`combined_isolated_amides` 表示分离所得立体异构体的总产率。每个候选填入配方和操作。浓度字段以胺的 mol/L 为基准，时间用分钟，温度用 °C。允许省略未知字段，室温可直接用 `ambient` 表示。[可运行的输入示例](../../test_data/amide-process-stereo/inputs.json)

```bash
python3 -m skills.amide_coupling.panels --inputs test_data/amide-process-stereo/inputs.json \
  --output benchmark/runs/panel-recommendations.json --budget 3
```

- **比较操作条件。** Astra 先按相同底物和试剂寻找单因素对照，再评估反应速率、副反应和后处理对分离产率的影响。首选为预测产率最高的方案。其余名额在离当前最佳预测值 10 个百分点以内的候选中尽量覆盖不同操作组合。输出中保留每个候选的预测产率和推荐次序。
- **指定立体目标。** 在 `goal` 中填入 `kind`（`er` 或 `dr`）、所需构型 `target` 以及目标异构体的最低百分比 `minimum_target_pct`。例如要求目标与另一对映体之比至少 95∶5 时，最低百分比填 95。程序从预计满足门槛的候选中选预测分离产率最高者。`abstain` 表示本轮没有可推荐候选，无法估计的异构体比例记为 `null`。所报比例是模型预测值，实验室需用与目标相符的测量方法确认。[两项评分与适用范围](../../reports/amide-process-stereo/README.md)

## 复算已评测版本

以下命令在仓库根目录运行。实验环境为 Python 3.12。先安装数值计算依赖，再准备项目固定的数据版本。

```bash
python3 -m pip install -r skills/amide_coupling/requirements.txt
python3 data/download.py
python3 -m benchmark prepare
python3 -m skills.amide_coupling.predict --replay test --output benchmark/runs/astra-test.csv
python3 -m benchmark score benchmark/runs/astra-test.csv --split test --name astra-v2-replay
```

`--replay` 读取本次真实 API 返回的结构特征和检索预测，校验输入指纹，并重新拟合训练模型、计算产率。复算无需 API 密钥。验证集使用 `--replay validation`，评分时也选 `--split validation`。只核对评分时可以直接使用已保存的提交文件。[实验记录与提交文件](../../reports/astra-amide-v2/README.md)

## 预测新输入

通过环境变量 `OPENAI_API_KEY` 提供可调用 `gpt-6.2-astra` 的密钥。将下例的输入路径替换为要预测的候选条件表。

```bash
python3 -m skills.amide_coupling.predict \
  --train benchmark/runs/amide-v1/train.csv \
  --inputs candidate_conditions.csv \
  --output benchmark/runs/astra-predictions.csv \
  --evidence benchmark/runs/astra-evidence.json \
  --role-evidence benchmark/runs/role-evidence.json
```

1. Astra 根据底物 SMILES，分别估计胺和酸反应位点的六项性质，例如胺的亲核性和羧基附近的位阻。它们是模型给出的结构判断。训练和查询使用同一套问题。[结构问题](site_properties.json)
2. 用训练实验拟合两种核回归模型。模型结合反应位点、整分子结构和上述性质，估计新底物在各条件下的产率。两份估计取均值。
3. 对每种候选条件，检索相同配方下最相似的三个训练底物对。Astra 根据结构与实测先例给出另一份预测，再用训练集拟合的 ExtraTrees 做保序校准。API 设置为 `medium` 推理，工具关闭，成功响应按请求内容缓存。[检索提示词](retrieval.txt)
4. 位点模型与校准后的检索预测按 75% 和 25% 合并。这两个权重由训练折外预测选出。两项评分共用同一列最终产率。[冻结参数](policy.json)

### 训练中未见的配方

`--inputs` 默认启用 `--retrieval role`。组件顺序不同、编号不同但结构相同的配方会与训练配方对齐。对于新配方，先比较活化剂、转移基团或添加剂、碱和溶剂，再按酸胺整体结构、亲核性、亲电性和位阻选择最多三对不同训练底物。查询与先例共享任一底物时剔除该先例。按相似度加权的实测产率修正原位点模型的新配方估计。组分无法识别、活化剂有歧义或没有可用先例时使用原估计。可显式指定 `--retrieval exact` 运行冻结版。

`--role-evidence` 按输入的 `case_id` 保存候选和引用配方各自的活化家族、转移基团、碱和溶剂，以及先例的酸胺结构、源实验编号、实测值、位点差异和检索相似度。查看 `status` 可区分使用同配方、使用相近先例和缺少可用证据的情况。`profile_weight_from_precedents` 表示先例对位点估计的权重。`--evidence` 仍导出原格式的同配方实验编号。[实现](role_retrieval.py)
