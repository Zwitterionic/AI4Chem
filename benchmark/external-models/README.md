# 组员如何用其他模型复测酰胺偶联

这轮想回答两个问题。同一个模型看到相似实验后，产率预测和条件推荐各有什么变化？如果再让它判断反应位点性质，之前在 GPT-6.2 Astra 上看到的收益还能否复现？

截至 2026 年 12 月 8 日，小组已交回 7 个国产型号的可复核验证结果，其中 3 个型号完成正式测试及位点消融。随附逐条预测、同次运行的配对增益和千问结果已归档。[国产模型评分报告](../../reports/amide-domestic-models/README.md)

## 首轮认领

建议两位组员各认领一行，都用 DeepSeek 官方 API、`high` 思考强度。每人跑完自己型号的所有模式，以便比较同一个模型使用 Skill 前后的变化。

| 认领型号 | 请求使用的模型 ID | 2026 年 12 月 4 日官网列出的版本 |
| --- | --- | --- |
| DeepSeek Flash | `deepseek-flash` | DeepSeek-V4.1-Flash-1017 |
| DeepSeek Pro | `deepseek-v4-pro` | DeepSeek-V4-Pro-0813 |

旧 ID `deepseek-v4-flash` 也指向表中的 Flash。运行时保留接口实际返回的标识和日期。想研究思考模式时，可以在同一型号上加做一组 `--effort none`，单列比较。此前 GPT 使用 `medium`，各供应商对推理档位的定义不同，跨模型解读时以各自相对直接推理的分差为主。[DeepSeek 官方型号表](https://api-docs.deepseek.com/zh-cn/quick_start/pricing/) · [思考模式](https://api-docs.deepseek.com/zh-cn/guides/thinking_mode/) · [Responses API](https://api-docs.deepseek.com/zh-cn/guides/responses_api/)

## 每个人测什么

首轮只用 `amide-v1` 验证集，共 **17 对底物、1,278 个底物与条件组合**。三种模式使用相同输入结构、候选条件和百分制评分器。每个 API 批次独立，关闭搜索、工具和历史对话。组员先记录模型和设置，交回全部预测，再一起看评分。

| 模式 | 模型能看到什么，或怎样得到结果 | 验证集新增 API 批次 |
| --- | --- | ---: |
| `direct` 直接推理 | 待预测的胺、羧酸及候选反应条件 | 9 |
| `retrieval` 相似实验检索 | 在上面的输入中加入同一条件下至多三个相似训练底物对的实测产率 | 9 |
| `calibrated` 检索后校准 | 复用检索预测，按冻结的 25% 回归权重做保序校准 | 0 |
| `site_fusion` 位点融合（选做） | 由本次认领的模型判断训练和验证底物的位阻、亲核性等性质。位点模型和校准后的检索预测按 75% 和 25% 融合 | 9 |

前三种每人共 **18 批**。选做位点融合共 **27 批**，其中额外 7 批是训练底物、2 批是验证底物。网络错误或格式无效可能产生额外请求。冻结要进最终比较的模型、思考档位和 Skill 版本后，再统一加 `--split test`，一次评估 39 对底物的 3,033 个组合。[同模式 GPT 参照表](../../reports/amide-progress/README.md) · [评分规则](../README.md)

## 有 DeepSeek API Key 的组员

首次使用按以下方式取得带有评测脚本的分支。建议使用 Python 3.12 和虚拟环境。已有该分支的组员先同步最新提交，再从安装依赖开始。

```bash
git clone --branch results/amide-skill-benchmark https://github.com/Zwitterionic/AI4Chem.git
cd AI4Chem
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r skills/amide_coupling/requirements.txt
python3 data/download.py
python3 -m benchmark prepare
```

在自己的 Bash 终端输入 DeepSeek API Key。输入时终端会隐藏字符。

```bash
read -rsp 'DeepSeek API Key: ' DEEPSEEK_API_KEY
export DEEPSEEK_API_KEY
```

只执行认领型号对应的命令。每份成功响应会保存在本地，中断后用同一参数继续即可。

```bash
python3 -m benchmark.partner_models run --model deepseek-flash --effort high
```

```bash
python3 -m benchmark.partner_models run --model deepseek-v4-pro --effort high
```

选做位点融合时，在原命令末尾加 `--site-skill`。在同一工作区和相同设置下会复用基础模式的 18 批回答。位点性质由本次模型重新给出，拟合、融合和评分在本地完成。

## 测试其他平台

认领通义千问、GLM 或本地模型的组员，可直接下载验证提示包。每个文件提供完整的 `input` 和输出 JSON Schema，`manifest.json` 给出题号映射及文件指纹。包中只给出允许用于检索的训练实测值，验证目标的产率由评分器保管。[下载 18 批验证提示](validation-prompts.zip?raw=1)

1. 记录供应商、可复现的完整模型 ID 或快照、推理档位和实际运行日期。关闭网页搜索与工具，每批开独立会话。将每批的 `input` 原样发给模型，并把 `text.format.schema` 配为输出约束。若平台只能在提示词中附加 schema，导入时加 `--schema-mode prompt`，汇总时标出这项差异。
2. 将模型最终返回的数值 JSON 对象分别存为 `answers/direct/batch-01.json`、`answers/retrieval/batch-01.json` 等，文件名与提示包对应。不确定的条件也由模型给出估计，保留首份格式合格的完整回答。若有缺批，先保留现有回答并说明原因。
3. 完成上面的仓库和数据准备后，运行下面的导入命令。把示例中的供应商、模型、档位、公开接口地址和日期换成本次实际值。本地部署可用 `local` 作为地址。负责汇总的组员也可以代跑导入评分。

```bash
python3 -m benchmark.partner_models import --answers answers \
  --provider '供应商' --model '完整模型ID或快照' --effort '实际推理档位' \
  --endpoint '公开接口地址' --run-date 2026-12-04
```

其他平台选做位点融合时，先用下面的命令导出 27 批提示，除直接推理和检索外，还需保存 `site-train` 和 `site-query` 的回答。导入时也加上 `--site-skill`。本地导出与导入都无需 DeepSeek 密钥。

```bash
python3 -m benchmark.partner_models export --site-skill
```

## 交回什么

请发回终端最后打印的 **`submission.zip`**，并附一句“模型 ID / 推理档位 / 验证集 / 有无位点融合”。压缩包包含逐条预测 CSV 和 `summary.json`。选做位点融合的结果还附有该模型给出的位点性质。自动运行会记录接口返回的模型名、批次、时间和接口返回的 token 用量。其他平台导入的设置标为组员自报。API Key 只放在各自的本地环境。

看结果时，先比较同一模型的三列 **总分 / 产率平均绝对误差（MAE，百分点）/ 前三推荐与实测最优的产率差距（百分点）**，另报覆盖率。后两项越低越好，检索后保序校准应保持同一模型的条件推荐顺序。GPT-6.2 Astra 在相同验证集的三种基础模式依次为 **46.56 / 55.36 / 55.52 分**，选做的位点融合为 **61.28 分**。总分和逐条预测可用原评分器复核，例如解压后运行 `python3 -m benchmark score direct.csv --split validation`。[既有实验和分项](../../reports/amide-progress/README.md)

提示包使用 AIChemEco 的酰胺偶联实验，按项目划分重组，检索样例取自训练集。源自 ORD 的数据部分按 CC BY-SA 4.0 分发。[论文](https://doi.org/10.1039/D5SC03364K) · [项目数据说明](../../data/README.md) · [ORD 许可](https://github.com/open-reaction-database/ord-data#license)
