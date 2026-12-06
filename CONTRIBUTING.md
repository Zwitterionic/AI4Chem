# 酰胺偶联研究任务认领

给定一对胺和羧酸，如果实验员只能先试三组条件，智能体能否帮忙选出高产条件？下面三项工作共同回答这个问题。每项工作有一条 GitHub Issue，认领、进展和交付都记录在对应的讨论里。

| 认领入口 | 先做什么 | 交付什么 |
| --- | --- | --- |
| [#2 诊断底物的条件推荐误差](https://github.com/Zwitterionic/AI4Chem/issues/2) | 复算 39 对已测底物的新旧预测，找出推荐改善、持平和变差的配对。可直接使用归档结果 | 逐对误差 CSV、分组图、有实验编号的化学案例 |
| [#3 区分实验检索与位点信息的贡献](https://github.com/Zwitterionic/AI4Chem/issues/3) | 固定一个模型，比较直接推理、同条件随机先例和最近邻先例，再成对比较加入与移除位点性质的结果 | 逐条预测、对照配置、产率误差与前三推荐差距表 |
| [#4 建立有限预算的闭环评测](https://github.com/Zwitterionic/AI4Chem/issues/4) | 在历史实验中每次选一个条件，只揭晓这一次的产率，再选下一次 | 可复跑的回放程序、逐步轨迹、三种策略在 1、3、5 次实验预算下的结果和曲线 |

第一、二项可以并行。第三项可以先用冻结预测搭建回放程序，随后用相同的实验预算评估第二项形成的候选策略。

## 从认领到交付

1. **认领。** 打开对应 Issue，查看已有留言和负责人。在评论中写「我认领这项任务，第一步准备做……」。最先明确认领且仍在跟进的组员担任主责。想共同参与时写「我协助……」，说明负责的部分。有仓库权限的组员可将主责同步到 Assignees。
2. **更新。** 在同一条 Issue 贴第一份可检查的产出，例如 39 对底物的核对表、对照配置或一条模拟轨迹。遇到阻塞时说明卡在哪一步。需要交接时，把已完成的文件、分支或 PR 留在原讨论，接手人在下面确认。
3. **提交。** 在个人分支或 fork 完成工作，开一个成果 PR，在说明中写 `Refs #2`、`Refs #3` 或 `Refs #4`。附上对应 Issue 要求的文件、数据划分和复现命令。图放在 `figures/`，结论和结果表放在 `reports/`，评测或回放代码放在 `benchmark/`，修改 Skill 的代码放在 `skills/`。
4. **验收。** 对照 Issue 末尾的清单逐项核对，便于另一位组员按相同命令复算。成果合入后，在原讨论贴上 PR 和结果入口，由有权限的组员关闭 Issue。

## 取得实验起点

三项任务共用已发布的成果快照 `36ca6e8`。首次使用可执行以下命令。将 `study/my-task` 换成自己的分支名。[成果快照](https://github.com/Zwitterionic/AI4Chem/tree/36ca6e8e059cca8840706d9ebe292ece93d3da37)

```bash
git clone https://github.com/Zwitterionic/AI4Chem.git
cd AI4Chem
git switch -c study/my-task 36ca6e8e059cca8840706d9ebe292ece93d3da37
python3 data/download.py
python3 -m benchmark prepare
```

仅复算已有提交的分数时，Python 标准库即可。需要运行 Skill 或计算结构相似度时，使用 Python 3.12 并运行 `python3 -m pip install -r skills/amide_coupling/requirements.txt`。成果 PR 的目标分支选包含该快照的上游分支，目前是 `results/amide-skill-benchmark`，快照并入默认分支后可选 `main`。[Skill 使用说明](https://github.com/Zwitterionic/AI4Chem/blob/36ca6e8e059cca8840706d9ebe292ece93d3da37/skills/amide_coupling/SKILL.md)

第一项用已公布的 39 对测试底物做回顾性诊断。第二、三项先在 17 对验证底物上开发和比较，检索先例与拟合数据只取训练集。闭环评测中的每一步只向策略返回该底物已选条件的产率。各项记录所用划分、版本、运行命令，以及适用的模型设置或随机种子。[已有结果](https://github.com/Zwitterionic/AI4Chem/blob/36ca6e8e059cca8840706d9ebe292ece93d3da37/reports/astra-amide-v2/README.md) · [划分与评分公式](benchmark/README.md)
