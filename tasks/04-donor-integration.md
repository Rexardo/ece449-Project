# 04 跨供体整合

## 问题与目标

评估三位供体中同一类型的细胞能否在共同空间中对齐，以及对齐后不同类型是否仍可区分。保留未校正 PCA 和 Harmony 两套结果，作为同细胞集合上的整合对照和消融。

## 从哪里开始

用 [阶段 02](02-qc-and-h5ad.md) 的同一份 `analysis.h5ad` 建立未校正 PCA 基线。先在 `configs/integration.yaml` 明确高变基因选择、PCA 维数、邻居数、随机种子和 Harmony 的供体字段。两个分支使用完全相同的细胞键和预处理输出。

## 执行任务

1. **建立未校正分支。** 在选定的高变基因上计算 PCA，再从 PCA 构建邻居图和 UMAP。保留高变基因列表、输入细胞顺序与运行参数。
2. **建立整合分支。** 用 `analyze integrate` 在同一 PCA 表示上按 `sample_id` 运行 Harmony，重新构建邻居图与 UMAP。两套低维表示都按同一细胞顺序保存，保留上一阶段交付的表达和计数矩阵。
3. **出对照图。** 用相同图例并排查看整合前后按供体着色的 UMAP。收到阶段 03 的预测后补预测类型着色图，图注明确标签来源。选出供体可能未充分混合或类型可能被挤在一起的群，记录键和观察。
4. **准备量化对照。** 把 PCA 与 Harmony 嵌入交给阶段 06。冻结后在嵌入空间用同一批参考匹配细胞计算供体混合与类型分离指标，记录每个指标纳入的类型和样本覆盖。

方法参考 [Scanpy 的 Harmony 接口](https://scanpy.readthedocs.io/en/stable/api/generated/scanpy.pp.harmony_integrate.html) 和 [Luecken 等的整合评估框架](https://doi.org/10.1038/s41592-021-01336-8)。

## 输出与验收

- [ ] `runs/<run_id>/integrated.h5ad` 在 `obsm` 中保留 `X_pca`、`X_harmony`、`X_umap_pca`、`X_umap_harmony`，全部行与 `obs` 一致。
- [ ] 报告两个分支的细胞数、样本组成和配置。仅改变是否执行 Harmony，其余设计条件一致。
- [ ] 一套并排图可以解释同类细胞混合与不同类型分离。整合对某些类型效果弱或出现过度混合时，保留对应证据。

交接给 [05 Agent 与人工对照](05-agent-and-manual-comparison.md) 和 [06 盲评与误差分析](06-blind-evaluation.md)。
