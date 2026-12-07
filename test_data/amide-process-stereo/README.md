# 操作条件与立体目标的文献样本

[inputs.json](inputs.json) 包含八组可直接送给 Skill 的候选，只给底物、配方、共用条件、操作和指定目标。[measured.csv](measured.csv) 用同一候选编号连接实验结果，每行附论文 DOI 和条目位置。多个组可以复用同一文献条目进行不同任务，重复 API 调用也会复用这些实验。

| 文献与条目 | 本项目采用的数据 | 用途 |
| --- | --- | --- |
| Galli 等，表 2、表 4 | 两个底物体系，各 6 个分离产率 | 同配方下按浓度、时间、温度、当量及搅拌方式选择三个条件 |
| Sturabotti 等，表 1、表 4 | 表 1 的 L 酸 5 条、D 酸 4 条。另取表 4 全部 5 个吡啶条件 | 同配方下按过程条件推荐。终点为两种产物非对映体的合计分离产率 |
| Sturabotti 等，表 5 | 同一 L 酸和苯胺，2 个条件，均有总产率和手性 HPLC 测得的 L∶D 比例 | 对映体目标。表 5 另两条的酸分别是 D 型和外消旋体 |
| Sturabotti 等，表 4 | 全部 12 条，11 条有总产率和按异头氢 NMR 积分得到的 L∶D 产物比例，1 条保留为空 | 非对映体目标。保留 D-葡糖胺的构型，目标为苯丙氨酸位点的 L 构型 |
| Martõnov 等，表 1 底物 1a | B、C、E、F 四个定量分离产率。F 的目标对映体比例可由附件核对。A 未检出，D 仅痕量 | 观察未经验证的立体推荐。只有 F 的比例进入已核实集合 |

`target_fraction` 是指定产物异构体在所比两种异构体中的百分比。例如 56∶44 对应 56，＞99∶1 原样保留为下界 `>99`。`ratio_kind` 明确区分 `er` 和 `dr`。空值表示该项未获得可核对的定量值。输入中的 `ambient` 沿用原文室温，`ambient_to_endpoint` 表示反应中由室温升到所列终温。

Martõnov 附件 S8 给出 3a 的产率与 e.r.，S9 给出两峰的 L/D 归属，S45 为手性色谱。三种其余方法的 e.r. 留空。Galli 与 Martõnov 是已讨论过的开发文献。Sturabotti 发表于 2023 年，用作历史对照。[Galli 表 2、4](https://www.beilstein-journals.org/bjoc/articles/22/118) · [Sturabotti 表 1、4、5 及实验部分](https://pmc.ncbi.nlm.nih.gov/articles/PMC9863357/) · [Martõnov 正文](https://doi.org/10.1021/acsomega.6c13244) · [Martõnov 实验附件](https://doi.org/10.1021/acsomega.6c13244.s001)
