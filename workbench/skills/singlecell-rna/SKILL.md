---
name: singlecell-rna
description: 对单细胞 RNA 原始 UMI 矩阵进行逐细胞质控、探索性聚类及 marker 汇总。
---

使用 scrna_profile，参数为登记的单细胞数据集 dataset。示例数据为人 PBMC3k。输入为基因 × 条码的 10x Matrix Market 整数计数、基因表和条码表。多模态 feature 表仅保留 Gene Expression。线粒体基因前缀和质控阈值读取数据集清单。

先报告保留细胞数、UMI、检出基因和线粒体计数比例；然后报告探索性聚类及每簇 marker 检出率。PBMC 标志基因仅适用于相应组织和物种。细胞类型判读需综合多个 marker 并复核。组间比较需要供体、条件和独立重复信息，独立实验单位以供体或样本为准。
