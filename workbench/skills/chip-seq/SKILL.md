---
name: chip-seq
description: 对 ChIP-seq narrowPeak 或 broadPeak 的富集区域做峰级汇总，或与 ATAC 开放区间比较。
---

调用 chip_peak_profile 并传入登记的数据集 dataset，先核对靶标、参考组装及峰集类型。报告峰宽、去重叠覆盖和原文件 signalValue 的分布。多个生物学重复共同产生的峰文件计作一套峰集。

与 ATAC 比较时使用 chromatin_overlap，解释区间共定位。要估计差异结合，需要带重复的逐样本计数和实验设计；要重新调用峰，需要 ChIP 与匹配对照的比对文件。将区间重叠与因果调控、特定基因的直接靶向区分开。
