---
name: amide-coupling-astra
description: 用 GPT-6.2 Astra 与训练集中的酰胺偶联高通量实验，预测指定羧酸、胺及候选条件下的目标酰胺分析产率，并推荐前三个条件。
---

# 酰胺偶联产率与条件推荐

给定一个羧酸、一种胺和已知配方的候选条件，运行冻结的 `astra-amide-v2` 模型。输出每个候选的预计分析产率（0–100%）。对同一底物对按预测产率降序排列，取前三种条件，预测并列时使用 `condition_id` 升序。这里评估的是高通量实验的分析产率。

三轮电子结构与机理特征实验后，小组评测继续采用此版本。候选算法、验证曲线和额外配对上的命中率已归档。[逐轮实验与复算方法](../../reports/astra-mechanism-series/README.md)

## 输入与输出

- 查询 CSV 包含 `case_id`、`pair_id`、`amine_smiles`、`acid_smiles`、`condition_id` 和 `condition_smiles`。同一个条件编号对应同一配方，同一个底物对的各条件共享 `pair_id`。
- 训练 CSV 另含 `yield_pct` 和 `source_indices`。评测时传入基准生成的 `train.csv`，待预测底物来自该基准的无标签输入。
- 输出 CSV 包含 `case_id` 和 `predicted_yield_pct`，可直接交给评分器。加上 `--evidence 文件名.json` 可记录每个候选条件所引用的训练底物对和原始实验编号。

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
  --evidence benchmark/runs/astra-evidence.json
```

1. Astra 根据底物 SMILES，分别估计胺和酸反应位点的六项性质，例如胺的亲核性和羧基附近的位阻。它们是模型给出的结构判断。训练和查询使用同一套问题。[结构问题](site_properties.json)
2. 用训练实验拟合两种核回归模型。模型结合反应位点、整分子结构和上述性质，估计新底物在各条件下的产率。两份估计取均值。
3. 对每种候选条件，检索相同配方下最相似的三个训练底物对。Astra 根据结构与实测先例给出另一份预测，再用训练集拟合的 ExtraTrees 做保序校准。API 设置为 `medium` 推理，工具关闭，成功响应按请求内容缓存。[检索提示词](retrieval.txt)
4. 位点模型与校准后的检索预测按 75% 和 25% 合并。这两个权重由训练折外预测选出。两项评分共用同一列最终产率。[冻结参数](policy.json)
