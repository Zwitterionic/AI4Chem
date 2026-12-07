# 测试数据

本目录保存发布的评测划分清单。[amide-v1.json](amide-v1.json) 固定源 CSV 的 SHA-256，并用源实验的 `idx` 指定验证和测试分别留出的胺与羧酸。对同一个 `idx`，胺和羧酸指向原始表里的不同字段。

在仓库根目录运行 `python3 -m benchmark prepare`，可在 `benchmark/runs/amide-v1/` 获取验证和测试的无标签输入、提交模板以及完整的样本清单。评测样本由 `case_id` 标识，多个源 `idx` 对应同一条件的复测时会合并成一个样本。

模型接收无标签的输入表，Skill 从同一划分的 `train.csv` 检索。评分程序从固定的源数据读取实测值。[数据与字段](../data/README.md) · [评测与评分](../benchmark/README.md)

操作条件与立体异构体目标使用独立的文献测试数据包。无标签候选和实测值可按候选编号连接，并核对原论文表号。[文献样本、字段与适用范围](amide-process-stereo/README.md)
