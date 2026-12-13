# 图表制作

结题报告的两幅图共用[正文的字体和字号](../reports/final/typography.py)。重绘前安装 `matplotlib>=3.8` 和 `fonttools>=4.50`，首次使用会下载并校验字体。两幅图按正文栏宽 16.3 cm、分辨率 480 dpi 输出。将图片替换进 Word 时保持原栏宽，或[重新导出报告](../reports/README.md)。

结题报告图1按底物对比较五个模型接入技能前后的产率误差和前三推荐差距。下载固定数据后，在仓库根目录运行 `python3 figures/paired_outcomes.py`，脚本会读取两代 Astra 及三种国产模型的归档预测并调用基准评分器。黑框标出正文示例 p0039。[逐对比较图](amide-paired-outcomes.png) · [两代 Astra 对照](../reports/astra-63/README.md) · [国产模型预测](../reports/amide-domestic-models/README.md)

结题报告图2列出芳胺专用规则在新核验组与各历史组的配对产率变化和 95% 区间。在仓库根目录运行 `python3 figures/aryl_validation.py` 即可重绘。[核验图](amide-aryl-validation.png) · [数据与复算](../reports/amide-aryl-validation/README.md)

GPT-6.2 Astra 的迭代曲线标出了每轮候选的验证分、保留版本和替换门槛。[验证曲线](astra-mechanism-trajectory.png) · [对应实验报告](../reports/astra-mechanism-series/README.md)

国产模型测试图并列显示三种国产型号与 Astra 的直接及融合得分，并给出三个国产型号融合相对位点单独的配对区间。[模型对照图](amide-domestic-models.png) · [数据与解释](../reports/amide-domestic-models/README.md)

一次推荐三个条件的图按模型与底物组展示两种选法相对原排序的平均最佳产率增益及 95% 区间。[配对增益图](amide-condition-selection.png) · [数据与解释](../reports/amide-condition-selection/README.md)

将绘图脚本和报告使用的图表放在本目录。绘图脚本读取 [benchmark](../benchmark/README.md) 生成的 `report.json`、`case_scores.csv` 或 `pair_scores.csv`，图注注明模型、测试划分和指标单位。

首版图表可包括各方法的产率 MAE 对比，以及推荐前三个条件与实测最优值的差距。预测值与实测值的散点图可以帮助定位误差较大的底物配对。
