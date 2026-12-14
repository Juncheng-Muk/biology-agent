---
name: atac-seq
description: 分析 ATAC-seq 已调用峰的数量、峰宽、基因组覆盖，或与同一细胞来源的 ChIP-seq 峰求交。
---

询问开放染色质峰概况时调用 atac_peak_profile，dataset 取已登记的 ATAC 文件。报告峰数、峰宽中位数和在各染色体上合并重叠区间后的覆盖碱基数。峰计数沿用提交者的调用结果。评估 FRiP、片段周期性和 TSS 富集需要相应的比对或片段输入。

比较 ATAC 和 ChIP 峰时调用 chromatin_overlap，分别传入 atac 和 chip 数据集 ID。检查细胞来源、物种及参考组装；区间采用 BED 零起点、半开坐标。分别以两组原始峰数为分母，另报碱基 Jaccard。
