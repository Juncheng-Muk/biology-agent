# 阶段 1 · 单细胞 RNA、空间转录组、ATAC-seq 与 ChIP-seq

进入 BioAgent 目录即可用中文提问。本地模拟器选择工具，分析程序读取随项目提供的公开数据，随后将结构化摘要作为第二条消息提交到同一个模拟会话。每个示例都有问题、工具参数、计算摘要、中文回答和逐项结果。真实 DuMate 个人沙盒的模型选路和鉴权仍待获批后验证。

```sh
python3 -m bioagent --list-skills
python3 -m bioagent --sandbox-mock --ask 'PBMC3k 的单细胞质控后有多少细胞，各簇的 marker 表现如何？'
python3 -m bioagent --sandbox-mock --ask 'GM12878 的 ATAC 峰宽和覆盖是多少？'
python3 -m bioagent --sandbox-mock --ask 'GM12878 的 CTCF ChIP-seq 峰有多少？'
python3 -m bioagent --sandbox-mock --ask 'GM12878 的 ATAC 和 CTCF ChIP 峰有多大比例重叠？'
```

## 如何选工具

| 问题和所需输入 | 调用 | 可检查的会话和产物 |
|---|---|---|
| 单细胞质控、探索性聚类、预设 marker 表达。需要 10x 原始 UMI 矩阵、基因表和条码表 | `scrna_profile(dataset)` | 单细胞会话 · 逐细胞 QC、簇和前两主成分 · 每簇 marker |
| 经典 Visium 组织内 spot 质控或单基因空间分布。需要计数 HDF5 和坐标 CSV | `spatial_qc(dataset)` 或 `spatial_gene(dataset,gene)` | 空间基因会话 |
| 两张经典 Visium 切片的单基因空间表达比较 | `spatial_compare(first,second,gene)` | 会话 · 同色标空间图 · 分层表 |
| ATAC 已调用峰的宽度、数量、覆盖。需要 narrowPeak 或 broadPeak | `atac_peak_profile(dataset)` | ATAC 会话 · 逐染色体统计 |
| ChIP 靶标的峰数、峰宽或信号。需要带靶标信息的峰集 | `chip_peak_profile(dataset)` | ChIP 会话 · 逐染色体统计 |
| 两组峰的共定位。需要同物种、同参考组装、同细胞来源的 ATAC 和 ChIP 峰集 | `chromatin_overlap(atac, chip)` | 求交会话 · 交集 BED · 逐染色体分解 |

个人沙盒的规划提示会读取项目内已登记的组学 SKILL.md 和当前登记的数据集 ID。计划通过工具名、参数、数据集和求交兼容性校验后才执行。离线模式用规则复现常见问法。原有 GSE18508 的样本质控、差异表达和 GO 富集仍通过原入口调用。单细胞 ATAC、从 FASTQ 调峰、FRiP、差异可及性及差异结合超出本轮工具覆盖范围。

## 空间转录组 · 跨切片比较

网页工作台的「空间转录组」提供跨切片示例，命令行也可运行。

```sh
python3 -m bioagent --sandbox-mock --ask '比较 DLPFC-151673 和 DLPFC-151674 的 MOBP 空间表达。'
```

两张相邻切片来自同一供体。MOBP 检出率分别为 45.15% 和 52.82%，白质的平均表达均最高。第二张相对第一张的全片平均 log1p(CP10k) 高 0.027，按共同分层占比加权后低 0.024。两种汇总的方向不同，解读时应考虑分层构成和文库深度。结果仅描述这两张切片，未做逐点配准或跨供体推断。计算摘要

## 空间转录组 · 单张经典 Visium 切片

```sh
python3 -m bioagent --sandbox-mock --ask '这张 Visium 空间转录组切片的组织内 spot 有多少，每个 spot 检出多少基因？'
python3 -m bioagent --sandbox-mock --ask '切片 DLPFC-151673 上 MOBP 的空间分布如何？'
```

使用人背外侧前额叶皮层切片 151673。工具按 barcode 匹配原始 UMI 矩阵和坐标表，保留组织内、Gene Expression 文库非零的 spot。4,992 个阵列位置中，3,639 个标记为组织内，过滤后表达矩阵恰好覆盖这 3,639 个 spot。UMI 中位数为 4,120，检出基因数中位数为 2,113。[项目与原始数据](https://research.libd.org/spatialLIBD/) · 质控会话 · UMI 空间图

MOBP 在 1,643 个 spot 检出，共 4,519 个 UMI。先按每个 spot 的全部基因 UMI 归一到每万计数并取 log1p，再在经典六邻接格点上计算二元权重的全局 Moran’s I。10,562 条无向边连接 3,638 个 spot，1 个孤点仍显示在图中，但不参与自相关的中心化和分母。结果为 0.64191，说明此切片中相邻 spot 的 MOBP 表达倾向相似。该值是描述性统计。此图使用全分辨率像素坐标，未叠加组织学照片；一个 spot 可混合多种细胞。MOBP 空间图 · 逐点计数和坐标 · 计算摘要

**接入自己的切片。** 复制[输入清单](data/assays/manifest.json)中的 spatial 项，填写 id、biosample、species、assembly，platform 用 visium_classic，matrix_type 用 raw_umi。matrix_h5 指向 10x filtered_feature_bc_matrix.h5，positions 指向标准六列 tissue_positions.csv 或无表头旧版 tissue_positions_list.csv。文件路径相对清单解析。同步更新输入哈希或删除旧校验值，使用 `--assay-manifest` 指定清单。空间分析复用文末的 Python 3.12 统计环境。此版本支持经典 Visium 单片分析和双片描述性比较；Visium HD、跨切片推断、空间域识别及细胞类型解卷积尚待开发。

## 单细胞结果

PBMC3k 来自一名健康供体。输入为 32,738 个基因 × 2,700 个经过 Cell Ranger 条码筛选的细胞，合计 6,390,631 个 UMI。逐细胞筛选条件为检出基因数大于 200 且小于 2,500、线粒体 UMI 比例小于 5%。共有 **2,638 个细胞**通过。过滤前每个条码的 UMI 中位数为 2,197，检出基因中位数为 817，线粒体 UMI 比例中位数为 2.03%。[10x 数据页](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-0-0) · [原始下载](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz)

对保留细胞按总量归一到每万 UMI 后取 log1p，保留至少在 3 个细胞中表达的候选基因。按均值分箱后以标准化离散度排序，取前 2,000 个变异基因。按基因标准化，将极端值截在 ±10，取前 20 个主成分做 K-means（K=8，随机种子 17）。例如簇 2 有 342 个细胞，CD74 和 CD79A 的检出率分别约为 100% 和 94%，与 B 细胞标记相符。簇 6 仅 13 个细胞，PF4 和 PPBP 均有检出，解释时应考虑稀有细胞及环境 RNA。正式注释需结合多个标记、双细胞评估和独立参考。单供体数据只能用于这批细胞的探索性描述。变异基因 · 每簇 marker

## 染色质结果

两组数据来自 GM12878 的独立实验，均采用 GRCh38。ATAC 使用 ENCODE 的 replicated peaks，CTCF ChIP 使用 IDR thresholded peaks。每份文件是一组已汇总的峰；number of peaks 指文件中的原始行数，覆盖碱基数则在每条参考序列上合并区间后计算。[ATAC 文件 ENCFF972TMS](https://www.encodeproject.org/files/ENCFF972TMS/) · [CTCF ChIP 文件 ENCFF797SDL](https://www.encodeproject.org/files/ENCFF797SDL/)

| 峰集 | 峰数 | 峰宽中位数 | 合并后覆盖 |
|---|---:|---:|---:|
| ATAC | 270,130 | 736 bp | 98,717,002 bp |
| CTCF ChIP | 41,952 | 356 bp | 12,874,334 bp |

按 BED 半开区间、至少共享 1 bp 定义重叠。在 ATAC 侧有 61,301 个峰（22.69%）命中 CTCF，在 CTCF 侧有 35,123 个峰（83.72%）命中 ATAC。两者的分母不同。共享 9,046,701 bp，碱基 Jaccard 为 0.0882。可据此描述大多数 CTCF 峰与开放区域共定位。推断富集显著性需要合适的基因组背景和零模型，推断调控关系还需要独立证据。两套峰的信号中位数仅在各自文件内解释。完整求交结果

## 接入自己的处理后数据

复制[示例清单](data/assays/manifest.json)，每次可登记每种类型各一套数据（singlecell、spatial、atac、chip），只保留准备使用的类型。将文件路径改为相对于清单的路径，替换研究标识和元数据，并更新各文件的 SHA-256。若省略校验和，运行时仍记录实际输入摘要。物种、组装及生物样本请统一命名，峰文件须使用相同染色体命名体系。

单细胞输入接受标有 Gene Expression 的三列 features 表或两列基因表。请针对物种和组织设置线粒体前缀、基因数阈值、聚类数和 marker 列表。主成分计算会将选中的变异基因矩阵转为稠密矩阵，当前实现用于可在本机内存容纳的单样本分析。峰分析支持 9 列 broadPeak 和 10 列 narrowPeak，可使用 gzip 压缩。第 7 列为 signalValue。

```sh
python3 -m bioagent --sandbox-mock --assay-manifest /path/to/manifest.json --ask '汇总 ATAC 的峰数、宽度和覆盖'
```

本工作区复用阶段 1 的统计环境。移到新机器时，峰分析只需 Python 3.9+ 标准库。单细胞分析使用 NumPy、SciPy、pandas、scikit-learn 和 threadpoolctl，可复用已锁定的 Python 3.12 环境。

```sh
python3.12 -m venv .venv-sc
.venv-sc/bin/python -m pip install -r requirements-de-py312.lock
```

也可将 BIOAGENT_SC_PYTHON 指向已配置的解释器。独立状态目录可通过 `--state` 指定。自定义清单会使用单独的会话目录。真实模式会发送提问、登记的分析标识与元数据、结果摘要和文件哈希；矩阵、峰表、条码和逐细胞表在本机处理。实际上传范围以相应模式的请求为准。
