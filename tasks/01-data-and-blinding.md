# 01 数据接入与标签隔离

## 问题与目标

GEO 补充 CSV 同时存有细胞标识、barcode、作者细胞类型和 UMI 计数。这个阶段要把计数与参考标签拆开，确保分析可追溯，也确保分析人员和 agent 在预测冻结前只接触无标签输入。

## 从哪里开始

- 用 `configs/cohort.yaml` 登记 `GSE84133` 及三个样本的 accession、别名、下载地址和列结构。先用 human1 验证解析和输出结构，然后跑 human2、human3。
- 指定一位标签保管人。原始文件和评估标签存放在仓库根目录下的 `data/restricted/`，由保管人在独立环境中运行 `prepare ingest`。盲态分析环境只提供 `data/blind/` 中的去标签文件和所需工具。

| 样本别名 | sample_id | GEO 记录 |
| --- | --- | --- |
| human1 | GSM2230757 | [GEO 样本 1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2230757) |
| human2 | GSM2230758 | [GEO 样本 2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2230758) |
| human3 | GSM2230759 | [GEO 样本 3](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2230759) |

## 执行任务

1. **获取与登记。** 保存原始压缩文件，记录下载日期、GEO accession、源 URL、SHA-256 和样本别名。逐个核对 GEO 的字段定义，确认行为细胞、列为基因，第 3 列是作者标签，第 4 列起是 UMI 计数。
2. **拆出评估标签。** 在受控导入步骤将 `sample_id`、`source_cell_id`、`reference_label` 写入独立评估表。去标签输出只保留计数、基因 ID、细胞 ID、barcode 和明确允许的样本元数据。错误消息、日志、预览和 prompt 也只使用允许字段。
3. **验证输入。** 确认 `sample_id + source_cell_id` 唯一，基因列名可区分，计数为非负整数，表头与预期一致。遇到缺列、无效计数或重复键时，报告样本与问题位置并停止该样本导入，供保管人处理。
4. **产出去标签文件。** 每个样本存为稀疏计数 H5AD，按样本分别记录细胞数、基因数、键检查和可供分析使用的文件校验和。保管人单独确认标签表键唯一，并核对其与导入前细胞键的覆盖关系。

## 输出与验收

| 输出 | 使用方 |
| --- | --- |
| `configs/cohort.yaml` | 记录样本选择、源文件和解析约定 |
| `data/blind/<sample_id>/counts.h5ad` | 阶段 02 的三个样本输入 |
| `data/blind/manifest.tsv` | 样本标识、来源、输出路径、维度、校验和 |
| 独立评估标签表 | 阶段 06 的受控输入，由标签保管人提供 |

- [ ] 三个 accession 均可追溯，清单里的维度和校验和与文件吻合。
- [ ] 每个样本的细胞键和基因标识通过检查，计数满足整数与非负约束。
- [ ] 用含模拟标签的小输入验证去标签规则，并检查交给分析的文件和日志中仅含允许字段。
- [ ] 分析环境能读取去标签文件。原始文件和评估标签留在独立环境中，正式盲态运行使用预先取得的去标签输入，并关闭联网数据检索。

下一步进入 [02 质控与 H5AD 构建](02-qc-and-h5ad.md)。
