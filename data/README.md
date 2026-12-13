# 数据文件

本项目使用 AIChemEco 的酰胺偶联高通量实验数据。在项目根目录运行 `python3 data/download.py`，脚本会从作者仓库的固定提交下载原始 CSV，并以 SHA-256 校验。[作者的 CSV](https://raw.githubusercontent.com/aichemeco/amide_coupling/fa29d551e732c22186a158b536d0579cf40cc03a/data/all_HTE_with_condition.csv) · [原论文](https://doi.org/10.1039/D5SC03364K)

当前 CSV 的同一文件对象可追溯到 2025 年 4 月 11 日，ORD 于 2025 年 7 月 30 日合入这批记录。实验日期字段为空。本项目从 ORD 合入日之后筛选独立发表的实验，用于时间外回放。[版本时间线、外部文献和验证结果](../reports/amide-closed-loop/temporal/README.md)

| 原始字段 | 用途 |
| --- | --- |
| `idx` | 追溯源实验记录 |
| `sub_1_smiles`、`sub_2_smiles` | 胺与羧酸的结构 |
| `condition_id`、`condition_SMILES` | 跟踪及表示反应条件 |
| `product_smiles` | 标记实验所记录的目标酰胺 |
| `yield` | 实测分析产率，以 0 到 1 表示，评测时乘 100 转成百分数 |

将数据清洗脚本和字段定义放在本目录。清洗时保留源记录标识，把缺失标签与低产率分开处理。评分标签取 `yield`，预测输入取底物和条件字段。原始 CSV 的 `train_or_test` 中训练和测试部分共享底物配对，评测采用 [benchmark 的留出方案](../benchmark/README.md)。

原始文件下载到 `raw/`，这个路径由 Git 忽略。公开发布基于 ORD 的衍生数据时，按 ORD 的 CC BY-SA 4.0 许可注明来源与许可。[ORD 数据许可](https://github.com/open-reaction-database/ord-data#license)
