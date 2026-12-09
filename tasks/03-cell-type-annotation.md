# 03 细胞类型注释

## 问题与目标

对人胰岛细胞给出可解释的粗粒度类型预测，并保留每个结果依赖的表达证据。先做可重复的固定 marker 打分基线，低证据或冲突样本统一标为 `Unknown`，便于随后量化覆盖率及误差。

## 从哪里开始

读取 [阶段 02](02-qc-and-h5ad.md) 的 `analysis.h5ad`。先整理一份带文献来源的粗粒度标签与 marker 表。可以从 alpha、beta、delta、PP/gamma、腺泡、导管和内皮等常见类型开始，按文献证据与分析输入实际覆盖确定最终范围。

参考 [Baron 等的胰腺单细胞研究](https://pubmed.ncbi.nlm.nih.gov/27667365/) 和 [Muraro 等的独立胰腺图谱](https://pubmed.ncbi.nlm.nih.gov/27693023/)。

## 执行任务

1. **定义两套 marker。** 在 `configs/markers.tsv` 记录打分用基因、规范类型和来源。评估负责人另存不参与打分的 marker 及其来源，供阶段 06 做补充表达检查。两边各自记录缺失基因。
2. **实现固定规则。** 用 `analyze annotate` 从归一化表达计算各类型的 marker 分数，按预定规则比较最高分和次高分。把最低证据、分差条件、最少可用 marker 数和打分范围写入 `configs/annotation.yaml`。先根据去标签 pilot 确认规则能运行，再冻结正式配置。
3. **输出逐细胞证据。** 每个细胞记录 `sample_id`、`source_cell_id`、`predicted_type`、最高分、次高分或分差、有效 marker 数。对 `Unknown` 补充原因，如覆盖不足或分数接近。分数作为规则证据保留，按配置定义其含义。
4. **做盲态诊断。** 按供体画预测类型构成和打分用 marker 的表达图。检查类型是否只集中在某个供体、`Unknown` 是否异常集中、marker 是否缺失。记录疑难案例的细胞键。阶段 06 用留出 marker 和作者标签独立评估这些结果。

## 输出与验收

- [ ] `runs/<run_id>/predictions.tsv` 覆盖每个 QC 后细胞，键唯一，标签属于事先定义的类型集或 `Unknown`。
- [ ] 打分规则及 marker 来源随运行保存。可从相同的 H5AD 和配置重现预测表。
- [ ] 有逐供体预测类型分布、`Unknown` 数及原因分布，以及用于人工复核的表达图。
- [ ] 给评估负责人交接粗粒度标签定义。标签映射在评估端预先固定，预测过程只用无标签输入。

这些预测也可用于 [04 跨供体整合](04-donor-integration.md) 的预览图。正式评分见 [06 盲评与误差分析](06-blind-evaluation.md)。
