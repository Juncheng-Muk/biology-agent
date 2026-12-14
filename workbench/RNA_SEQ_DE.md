# GSE18508 差异表达分析

## 重跑本次提问

进入 BioAgent 目录运行以下命令。本工作区已配好统计环境，无需 DuMate Key 或联网。

```sh
python3 -m bioagent --sandbox-mock --ask 'GSE18508 敲低 pasilla 后，哪些基因差异表达？控制文库类型，以 FDR < 0.05 汇总上调与下调基因。'
```

终端也支持“FBgn0003360 在 GSE18508 中是否显著？FDR < 1%”。单基因查询仍拟合全部保留基因并校正多重检验，再取出指定行。只问某个基因的描述性变化时，原有 gene_effect 工具仍可用。

本次[会话记录](examples/pasilla-de/conversation.json)保存了原始问题、选中的工具和参数、真实分析摘要与最终回答。沙盒的规划和回答由规则模拟，统计计算实际执行。获批后可用相同工具接真实沙盒；本阶段未发起任何 DuMate API 请求。

## 数据、设计和结果

数据取自 [GSE18508](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18508) 的 [Bioconductor pasilla 基因计数](https://github.com/bioc/pasilla/tree/3c91e8df8add3549129e46b7a7a078fda4e2755a/inst/extdata)。3 个处理样本使用 RNAi 敲低 pasilla，4 个未处理样本作对照。处理组有 1 个单端、2 个双端文库，对照组有 2 个单端、2 个双端文库。双端测序指文库类型，并不意味着处理和对照样本配对。模型按独立样本估计处理效应，并用文库类型作为协变量。

分析使用 PyDESeq2 0.5.4。输入是原始基因整数计数，先检查文件 SHA-256、样本对应关系和设计矩阵的秩，再保留 7 个样本计数总和至少为 10 的基因。拟合负二项广义线性模型 `~ layout + condition`，对比方向为 treated / untreated。采用中位数比值法归一化、双侧 Wald 检验、Cook 距离过滤、独立过滤和 Benjamini–Hochberg 多重检验校正。显著标准为调整 P < 0.05，没有额外设置效应量下限。表中 log2FC 未做收缩。

| 分析范围 | 基因数 |
|---|---:|
| 输入 | 14,599 |
| 总计数不足 10，预过滤 | 4,678 |
| 进入拟合并获得原始 P 值 | 9,921 |
| 有原始 P 值但经独立过滤未获得调整 P 值 | 1,539 |
| 获得调整 P 值 | 8,382 |
| 敲低组显著上调 | 510 |
| 敲低组显著下调 | 603 |

例如，FBgn0025111 的 log2FC 为 +2.85，敲低组的拟合表达量约为对照组的 7.2 倍；FBgn0003360 的 log2FC 为 −3.13，约为对照组的 11%。这些是本实验中控制文库类型后的基因总表达变化。仅凭该结果无法断言直接调控，剪接变化需用外显子、连接位点或转录本层面的数据另行检验。

[全基因表](examples/pasilla-de/differential_expression.tsv)保留原始 14,599 行。status 标记每行是否进入拟合或 FDR 校正。缺失的检验结果写作 NA。样本与大小因子、MA 图和[结构化结果](examples/pasilla-de/result.json)均来自同一次作业。重跑时输出在所选状态目录的 sandbox-mock/jobs 下。

## 复核与环境

测试从全基因表逐行重算上下调数量，对获得调整 P 的完整基因集合重新计算 BH 校正，并核对会话回答中的数字。另与 [PyDESeq2 官方 pasilla 教程](https://pydeseq2.readthedocs.io/en/stable/auto_examples/plot_pasilla.html)核对了 FBgn0003360 和 FBgn0039155 的未收缩效应量及符号。该教程示例列出 1,104 个显著基因，本项目固定环境的实测为 1,113 个；未逐项归因两套运行的差异，请使用锁定环境重现本项目结果。

在本机运行回归测试：

```sh
python3 -B -m unittest discover -s tests -v
```

迁移到新机器时，推荐 Python 3.12，建立独立环境并安装[锁定依赖](requirements-de-py312.lock)：

```sh
python3.12 -m venv .venv-de
.venv-de/bin/python -m pip install -r requirements-de-py312.lock
```

运行器会识别项目内的 .venv-de，也支持通过 BIOAGENT_DE_PYTHON 指向另一个已安装依赖的解释器。只把分析摘要传给对话层，完整表保存在本地。当前工作流固定使用 GSE18508 的这组比较，未扩展到其他数据集或原始 FASTQ。
