# 图表制作

结题用图列出芳胺专用规则在新核验组与各历史组的配对产率变化和 95% 区间。[核验图](amide-aryl-validation.png) · [数据与复算](../reports/amide-aryl-validation/README.md)

GPT-6.2 Astra 的迭代曲线标出了每轮候选的验证分、保留版本和替换门槛。[验证曲线](astra-mechanism-trajectory.png) · [对应实验报告](../reports/astra-mechanism-series/README.md)

国产模型测试图并列显示三种国产型号与 Astra 的直接及融合得分，并给出三个国产型号融合相对位点单独的配对区间。[模型对照图](amide-domestic-models.png) · [数据与解释](../reports/amide-domestic-models/README.md)

一次推荐三个条件的图按模型与底物组展示两种选法相对原排序的平均最佳产率增益及 95% 区间。[配对增益图](amide-condition-selection.png) · [数据与解释](../reports/amide-condition-selection/README.md)

将绘图脚本和报告使用的图表放在本目录。绘图脚本读取 [benchmark](../benchmark/README.md) 生成的 `report.json`、`case_scores.csv` 或 `pair_scores.csv`，图注注明模型、测试划分和指标单位。

首版图表可包括各方法的产率 MAE 对比，以及推荐前三个条件与实测最优值的差距。预测值与实测值的散点图可以帮助定位误差较大的底物配对。
