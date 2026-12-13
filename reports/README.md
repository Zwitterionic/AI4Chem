# 报告制作

结题报告《科学智能体在化学中的应用探索》从材料筛选和合成路线规划讲起，再以本组的酰胺偶联研究说明怎样构建预测技能、比较模型表现并评价条件推荐。[在线阅读](final/README.md) · [可编辑 Word](final/AI4Chem-final.docx) · [PDF](final/AI4Chem-final.pdf)

结题报告采用《大学化学》中文稿式，正文保存在 `final/README.md`。Word 中的中西文间距由原稿空格控制。正文和两幅图的中文均用 10.5 磅 Noto Serif SC，西文用 Tinos，标题中文用 Noto Sans SC。Word 内嵌文中用到的字形。若阅读器不支持嵌入字体，或需要在不同设备上保持相同分页，可直接打开 PDF。

重新排版需安装 Pandoc 和 LibreOffice Writer，使 `pandoc`、`soffice` 可在命令行调用。在仓库根目录运行以下命令可用已有图表导出 Word 和 PDF。

```bash
python3 -m pip install "python-docx>=1.1" "fonttools>=4.50"
python3 reports/final/export.py
```

首次生成时，[排版脚本](final/typography.py) 从 Google Fonts 下载并校验固定版本的 [Noto Serif SC](https://fonts.google.com/noto/specimen/Noto+Serif+SC)、[Noto Sans SC](https://fonts.google.com/noto/specimen/Noto+Sans+SC) 和 [Tinos](https://fonts.google.com/specimen/Tinos)，均按 SIL Open Font License 1.1 授权。字体缓存在 `$XDG_CACHE_HOME/ai4chem/fonts`，默认目录为 `~/.cache/ai4chem/fonts`。若修改图中文字，先按[图表制作说明](../figures/README.md)重绘对应图片，再导出报告。

芳胺专项记录了 35 个新 API 请求、原训练池的底物剔除、53 个新核验配对、采用判据及逐对最佳实测产率。[最终核验与复算](amide-aryl-validation/README.md)

GPT-6.3 Astra 在正式测试中从直接推理的 54.01 分提高至完整融合的 64.29 分，与 6.2 同方法的配对分差为 +0.46 分。[两代 Astra 的五种方法、逐项推荐与复算](astra-63/README.md)

小组阶段总报告汇总了 Skill 的实现、四代 Sol 的三模式测试、九个 GPT 型号的对照和保留的 Astra 版本。[酰胺偶联 Skill 与模型测试阶段总结](amide-progress/README.md)

GPT-6.2 Astra 新版酰胺偶联 Skill 的验证集与独立测试集结果、消融对照和逐条预测已归档。[Astra 酰胺偶联 Skill 评测](astra-amide-v2/README.md)

后续三轮比较了配方活化机理、反应位点电子结构和底物对的机理适配程度，并用 52 对此前排除的交叉配对核验。[机理迭代与平台判定](astra-mechanism-series/README.md)

有限预算闭环评测比较了 17 对验证底物在 1、3、5 次实验机会下找到的最高产率，并保存了每次选择和揭晓的实测值。[三种策略的结果与逐步轨迹](amide-closed-loop/README.md)

后续加入按预测不确定性选择条件的对照，在验证、原测试和交叉配对三组分别估计了收益与区间。[与文献的比较、研究结果和逐次推荐命令](amide-closed-loop/literature/README.md)

三篇独立发表的研究提供了时间外验证数据。工业实验板用于复核冻结 Skill 的条件排名，两篇论文的分离产率用于回放三次实验选择。[数据库时间线、实测实例与外部验证](amide-closed-loop/temporal/README.md)

根据工业数据中同配方先例不足的现象，项目新增了按化学角色检索的预测入口，并用底物和活化家族双留出对照检验三次推荐。[新配方检索报告](amide-role-retrieval/README.md)

操作条件与立体目标的两项专项报告汇总了 128 个新 API 请求，附三次预算的分离产率推荐、e.r./d.r. 达标决策及正式测试集回归分。[两项优化与评分](amide-process-stereo/README.md)

国产模型评测已加入 7 个型号。报告给出同一次提交的检索与位点消融、和 Astra 的配对分差，以及使用固定位点数值时的结构模型对照。[国产模型评测与归档](amide-domestic-models/README.md)

一次确定三种配方的研究比较了按产率排序、历史条件互补、只换第三名和更换活化剂家族。报告列出 Astra 和三种国产模型的实测产率收益、不同底物上的不确定性及外部配方的覆盖率。[三条件推荐评测](amide-condition-selection/README.md)

将报告提纲、协作草稿和参考文献放在本目录。首版报告可以按以下内容组织。

1. 研究问题与选题依据。
2. 实验数据、清洗方式和测试划分。
3. Skill 设计、模型和评测对照。
4. 产率预测与条件推荐的结果、误差分析和应用范围。

从 [figures/](../figures/README.md) 引用图表，并在图注中标明对应的评测设置。数据来源见 [data/](../data/README.md)。
