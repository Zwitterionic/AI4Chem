# 图表制作

将绘图脚本和报告使用的图表放在本目录。绘图脚本读取 [benchmark](../benchmark/README.md) 生成的 `report.json`、`case_scores.csv` 或 `pair_scores.csv`，图注注明模型、测试划分和指标单位。

首版图表可包括各方法的产率 MAE 对比，以及推荐前三个条件与实测最优值的差距。预测值与实测值的散点图可以帮助定位误差较大的底物配对。
