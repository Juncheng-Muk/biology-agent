# GSE18508 上调和下调基因的 GO 生物过程富集

在 BioAgent 目录中运行以下命令。规划和解读由个人沙盒模拟器完成，富集工具使用本地数据现场计算。要只分析一个方向，可提问“GSE18508 下调基因富集在哪些生物过程？”。

```sh
python3 -m bioagent --sandbox-mock --ask '用 GSE18508 的差异表达结果做 GO 富集分析，上调和下调基因分别涉及哪些生物过程？'
```

## 输入与方法

输入是之前保存的 [pasilla 敲低相对未处理的全基因差异分析表](examples/pasilla-de/differential_expression.tsv)。采用该表 5% 基因 FDR 的结果，按 log2FC 正负划分方向。8,382 个基因获得调整 P 值；其中 6,163 个 FlyBase ID 与至少一个具体 BP 条目直接或间接关联，构成实际超几何背景。上调 510 个基因中有 382 个进入检验，下调 603 个基因中有 445 个进入检验。逐基因映射表

注释采用 GO Consortium 2025-07-22 归档中的 FB2025_03 果蝇基因注释及同版 go-basic 本体。按原始 FlyBase ID 精确匹配果蝇（taxon 7227）。保留正向 BP 注释，包含电子注释，排除 NOT、ND 和根节点；按 is_a 和 part_of 传播到 BP 祖先，替换本体内的次级 GO ID，每个基因在每个条目中计一次。精确 ID 匹配会遗漏部分历史 FlyBase ID，也会排除缺少具体 BP 注释的基因。此次输入表有 2,219 个具有调整 P 值的基因未进入注释背景。[GO 发行版](https://release.geneontology.org/2025-07-22/products/pages/downloads.html) · [GO 背景选择说明](https://geneontology.org/docs/go-enrichment-analysis/)

每个方向对背景成员数为 10–500 的全部 2,237 个 BP 条目做单侧超几何过度代表检验，包括命中数为零的条目。按方向分别进行 Benjamini–Hochberg 校正，q < 0.05 为显著。富集倍数等于实际命中数除以随机抽取同期望的命中数。对话按 P 值升序挑选最多四个显著条目；命中基因与已选条目的重叠占较小集合的 60% 或更多时跳过展示。此规则只影响对话举例，所有条目的统计量都保留在表中。

## 结果

上调组有 78 个显著条目。隔膜连接组装命中 14 个基因（期望 1.9 个），包括 sinu、Nrx-IV 和 kune。己糖生物合成命中另一组 10 个基因（期望 1.3 个），包括 Aldo、Eno 和 Fbp。下调组有 20 个显著条目。免疫系统过程命中 44 个基因（期望 16.8 个），其下的先天免疫应答条目命中 22 个。细胞群体增殖的正调控也达到显著，命中 15 个基因（期望 5.1 个）。这些结果描述果蝇细胞培养样本中改变表达的基因所涉及的功能，通路活性与直接调控关系需要独立测量。

上调完整统计与命中基因 · 下调完整统计与命中基因 · [提问、工具参数与回答](examples/pasilla-go-bp/conversation.json)

## 复核与来源

已从差异表重建基因集合，使用 SciPy 的 hypergeom.sf 和 false_discovery_control 逐项复核 4,474 个检验的 P 值、BH 校正值，以及每个条目的命中基因集合。本地工具只需 Python 标准库。需要重建随项目分发的注释索引时，可从官方归档下载以下两个文件后运行脚本。脚本校验来源文件 SHA-256；分析时还会校验解压后的索引和输入差异表。[FlyBase GAF](https://release.geneontology.org/2025-07-22/annotations/fb.gaf.gz) · [GO 本体](https://release.geneontology.org/2025-07-22/ontology/go-basic.obo) · [GO Consortium 引用和许可](https://geneontology.org/docs/go-citation-policy/)

```sh
python3 scripts/build_go_bp.py fb.gaf.gz go-basic.obo data/flybase_bp_20250722.json.gz
python3 -B -m unittest discover -s tests -q
```
