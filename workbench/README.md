# BioAgent · 本地生命科学工作台

[观看中文介绍 · 1 分 24 秒](media/BioAgent-demo.mp4) · [下载视频](https://raw.githubusercontent.com/Juncheng-Muk/biology-agent/main/workbench/media/BioAgent-demo.mp4) · [返回技能首页](../README.zh-CN.md)

用中文提问，运行本机分析，检索公开数据库，再把选中的记录交给工具统计。内置模拟数据，首次运行不用登录或配置模型。这个目录可以独立部署，无需安装 Codex。

[![工作台首页，点击观看视频](media/workbench.jpg)](media/BioAgent-demo.mp4)

## 快速启动

推荐 Python 3.12、macOS 或 Linux。Windows 用户可在 WSL 2 的 Linux 环境中运行。基础工作台只用 Python 标准库。

```sh
git clone https://github.com/Juncheng-Muk/biology-agent.git
cd biology-agent/workbench
python3 -B -m bioagent.web --open
```

从 ZIP 安装时，解压后进入 `workbench` 目录运行最后一条命令。macOS 也可双击「启动BioAgent.command」。保留终端，访问 [127.0.0.1:8765](http://127.0.0.1:8765/)。按 Ctrl+C 退出。端口被占用时使用 `--port 8766`。不要直接打开 HTML 文件。

**一分钟试用**　点击「上传数据」→「试用模拟数据」→「使用此数据」。输入「汇总各样本的文库大小和检出基因数」，运行后查看六个样本的结果。也可以打开「外部数据库」→ GEO → GSE52778，查询后选择「在线 FPKM 矩阵概览」并提交。

## 本机数据与费用

- 默认使用本地规则匹配工具和模拟对话，实际执行计算。无需模型密钥，不消耗模型额度。NCBI 和 UniProt 查询需要联网，检索条件会发给相应服务。
- 工作台仅监听本机，适合单用户。问题、上传表和分析结果存于 `.bioagent/web`。不要共享这个目录，不要把端口暴露到公网。远程主机可通过 SSH 本地端口转发访问。
- 每位部署者管理自己的账号。项目没有公共密钥、作者代理或共享额度。可选 DuMate 企业接口仅在配置专用变量后显示。每次勾选并确认时，会将该问题和工具输出发给服务商，可能创建云端资源并使用部署者额度。仅用于公开示例。矩阵上传和外部数据库任务不支持云端模式。
- 企业用户可用以下命令在 Bash 或 zsh 中隐藏输入密钥。退出后环境变量随该进程结束。也可用自己的密钥管理器设置 `BIOAGENT_WEB_DUMATE_KEY`。请勿将密钥放入源码、命令参数、截图或 Git。个人 OpenAPI 沙盒使用下文的独立命令行入口。

```sh
python3 -c 'import getpass, os, sys; os.environ["BIOAGENT_WEB_DUMATE_KEY"]=getpass.getpass("DuMate API Key: "); os.execv(sys.executable,[sys.executable,"-B","-m","bioagent.web","--open"])'
```

网页云端流程通过模拟传输测试，真实调用还需部署者自行获得百度授权。额度和计费以授权账号为准。

## 完整示例与统计环境

首次安装基础版即可做计数质控、模拟数据上传、GO 示例和数据库检索。要运行差异表达、单细胞与空间分析，请在本目录安装完整环境。先按 Ctrl+C 停止旧服务，再使用虚拟环境的解释器启动。

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-de-py312.lock
.venv/bin/python scripts/fetch_data.py
.venv/bin/python -B -m bioagent.web --open
```

下载器只写入核验过的公开示例。可在脚本名后指定 `spatial`、`singlecell`、`peaks` 或 `protein` 单独获取。公开数据来自 spatialLIBD、10x Genomics、ENCODE、Figshare 与 RCSB。网络中断后重新运行会跳过已校验的文件。使用数据前请查阅各来源的使用条款和引用要求。

[组学数据说明](ASSAY_SKILLS.md) · [差异分析](RNA_SEQ_DE.md) · [GO 注释来源](GO_BP.md) · [固定蛋白案例](PROTEIN_AIDD.md) · [个人沙盒](OPENAPI_SANDBOX.md)

## 外部数据库

进入[外部数据库](http://127.0.0.1:8765/#databases)，选择数据库和物种。默认查询人类，也可以选小鼠或全部物种。输入英文名称、基因符号或编号，再点「查询」。基因符号未命中时会按关键词检索，结果标题下会标出匹配方式。

- 在 NCBI 卡片选择 Gene，用 `TP53` 或 `7157` 试查。工作台调用 [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/sites/books/NBK25499/) 的 ESearch 和 ESummary，展示物种、编号、染色体、位置、别名和摘要。
- 选择 UniProtKB，用 `P04637` 或 `MOBP` 试查。工作台调用 [UniProt REST API](https://www.uniprot.org/api-documentation/)，展示蛋白名称、关联基因、长度、条目状态、亚细胞定位和功能。摘要保留官方原文，完整条目可点击编号查看。
- Gene 和 UniProtKB 最多显示和导出前 10 条。CSV 带中文表头，JSON 包含筛选条件、查询时间和整理后的记录。两种格式都只导出当前结果，不含原始序列。更换查询条件或刷新页面前请先下载。
- RCSB PDB 支持四位结构编号。Ensembl 和 GENCODE 卡片可直达基因组浏览、历史版本或人类和小鼠注释页面。

### 从 NCBI 检索到分析

在 NCBI 卡片选择 GEO、SRA 或 PubMed，输入关键词或编号。单条结果默认选中，多条结果可以勾选或全选本页。每页 10 条，最多查看前 1,000 页。翻页后清空选择。CSV 和 JSON 优先导出勾选的条目，未勾选时导出本页。JSON 还保留返回的样本或运行列表。

选择「分析方式」，点击「交给 BioAgent 分析」。工作台使用本机工具分析选中记录，生成中文解读和结果文件，可从「分析记录」重新查看。

| 来源 | 下载与分析范围 |
|---|---|
| [GEO](https://www.ncbi.nlm.nih.gov/geo/info/geo_paccess.html) | 按 GSE、GSM、GPL 编号或研究关键词查找。汇总物种、研究类型和去重样本数。对 GSE 系列，可展开附件列表，核对大小后从官方存储下载。 |
| [SRA](https://www.ncbi.nlm.nih.gov/Traces/sdl/2/) | 用 `SRR390728` 查询特定运行，或查找实验和项目。分析按运行编号去重，统计平台、测序策略、spots 和碱基数。在运行详情中可查看可公开下载的 SRA 文件和大小。分析不自动下载原始序列，不做 FASTQ 质量评估。 |
| [PubMed](https://pubmed.ncbi.nlm.nih.gov/) | 用 `20921232` 或 `spatial transcriptomics` 检索。查看并导出作者、期刊、年份、DOI 和已提供的摘要。分析年份分布、期刊分布和英文标题词频。未获取文章全文。 |

GEO 另有两个可实际计算表达量的例子，需单独选择相应系列。

- 选择 `GSE52778` 后将分析方式切换为「在线 FPKM 矩阵概览」。从 [GEO 附件](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52778/suppl/) 获取约 2.5 MB 的压缩矩阵，统计每个样本的非零表达行数和均值。报告包含原文件 SHA-256。FPKM 不用于原始计数差异检验。
- 选择 `GSE18508` 后切换为「本地 7 样本计数质控」。分析使用已校验的 pasilla 子集，不涵盖整个研究。其他系列默认分析公开记录及样本列表。

站内查询需要本地服务和联网。浏览器通过 `POST /api/databases` 提交检索条件，Gene 和 UniProtKB 可按物种筛选。无需个人 API Key。可通过 `BIOAGENT_NCBI_EMAIL` 指定向 NCBI 提交的开发者联系邮箱。不会附带本地文件、研究问题或分析记录。请勿输入敏感信息。

只检索不会写入分析记录。服务在内存中保留最近 12 次可分析的结果，选择有效期 30 分钟。服务重启或选择失效后需重新查询。提交分析后，查询条件、选中记录及报告保存在本机。附件由用户主动点击下载，外部存储的可用性和访问权限由对应数据库决定。

## 问题反馈

默认提供 GitHub Issues 入口，公开提交前请移除个人信息、密钥、样本和路径。部署者可通过环境变量 `BIOAGENT_FEEDBACK_TO` 指定自己的收件地址，重启后启用邮件表单。地址会显示给该实例的使用者。

如果要启用网页直接发信，在服务端运行环境设置 `BIOAGENT_SMTP_HOST`、`BIOAGENT_SMTP_FROM` 和 `BIOAGENT_SMTP_PASSWORD` 后重启。发件邮箱同时作为登录名，邮件服务需支持 465 端口的 SMTP over TLS。发信凭据只在服务进程使用，请勿写入网页、代码或反馈表单。直接发信每分钟最多一次，显示“邮件服务已接受”仅代表邮件服务器受理。

## 用自己的 bulk RNA-seq 数据提问

在工作台点击「上传数据」，拖入计数矩阵或选择「试用模拟数据」。[模拟矩阵](web/counts-example.csv)和[分组模板](web/groups-example.csv)含 3 个模拟对照和 3 个模拟处理样本，仅用于熟悉操作。

- 第一列为唯一基因 ID，首行为唯一的样本名。其余各格为非负整数原始计数。使用 UTF-8 编码的 CSV、TSV 或制表符分隔的 TXT，文件上限 32 MB，最多 200 个样本、10 万个基因和 400 万个计数。请确认数据来源，整数格式本身不能保证数据未经标准化。暂不支持 FASTQ、TPM、FPKM、单细胞矩阵或上传数据的 GO 富集。
- 质控和单基因表达可跳过分组。做差异表达时，逐个指定样本角色，或导入两列分组表 `sample,condition`。按样本名匹配，组名可自定义，请核对对照组和方向。两组各至少 2 个独立生物学重复。配对、技术重复及需调整批次的设计请勿勾选确认。
- 点击「使用此数据」后，文件名会显示在问题框上方。点击「示例问题」可选用当前矩阵中的首个基因。可从「分析记录」打开原任务，修改问题或分组，复用同一份输入。
- 预览时由本机服务校验。首次提交时原文件、问题和结果保存在 `.bioagent/web`，后续任务复用原文件并核对 SHA-256。关闭页面或移除输入框中的文件不会删除记录。请使用去标识化样本名，勿公开分享此目录。

| 中文提问示例 | 输出 |
|---|---|
| 汇总每个样本的文库大小和检出基因数。 | 计数和、非零基因数、零计数比例和逐样本表 |
| 查看“Gene001”在各样本中的表达和 CPM。 | 原始计数、CPM 和可用时的组均值。请把 Gene001 换成矩阵中的 ID |
| 处理组相对对照组有哪些显著差异表达基因？FDR < 0.05。 | PyDESeq2 按组别拟合，保留总计数至少 10 的基因参与拟合，结果页显示前 10 条、MA 图和完整表格下载。正 log2FC 表示处理组表达更高 |

## 蛋白设计与 AIDD

可用公开实测荧光训练模型，回顾性评估 avGFP 双替换排序并提名待测候选；另外可核查人 CA1/CA2 配体证据和 CA2–多佐胺共晶结构。[运行方法、数据与实测结果](PROTEIN_AIDD.md)

## 阶段 1 · 单细胞和染色质分析

单细胞 RNA 质控、探索性聚类、经典 Visium 空间转录组的逐点质控和基因空间分布、ATAC 与 ChIP 峰概况和区间重叠分析均可在本地运行。[技能、示例提问与实测结果](ASSAY_SKILLS.md)

```sh
python3 -m bioagent --list-skills
python3 -m bioagent --sandbox-mock --ask 'GM12878 的 ATAC 和 CTCF ChIP 峰有多大比例重叠？'
```

## 阶段 1 · RNA-seq 差异表达

参见[运行方法与已核验结果](RNA_SEQ_DE.md)。当前工作区可直接运行：

```sh
python3 -m bioagent --sandbox-mock --ask "GSE18508 处理组与对照组有哪些显著差异表达基因？"
```

已可基于该差异表达表比较上调和下调基因的 GO Biological Process 富集。[运行方法与完整结果](GO_BP.md)

## 离线试用
```sh
python3 -m bioagent --ask '请汇总 GSE18508 的样本分组和文库大小。'
python3 -m bioagent
```
在终端内可以继续提问、用 /tools 列工具或 /quit 退出。离线对话由规则模拟 DuMate；工具从公开计数矩阵现场计算。第二个示例问题是“比较 FBgn0000008 在处理组和对照组的表达。”两个文库类型分别计算组间平均 log2(CPM+1) 差，然后等权平均。未实施显著性检验。

## 个人开发者 OpenAPI 沙盒

离线验证用 `python3 -m bioagent --sandbox-mock`。获批后用 `--sandbox` 接入分配的沙盒。详见[个人沙盒配置、验收与恢复](OPENAPI_SANDBOX.md)。下面的 `--live` 仅适用于企业版。

## 企业版 Agent API
1. 登录[百度搭子企业版管理平台](https://console.bce.baidu.com/dumate/enterprise/console)，在「API 集成」创建有权限的 API Key，查看账号的可用资源点和限额。
2. 在终端运行下方命令，按提示隐藏输入 Key。环境中已经设置 DUMATE_API_KEY 时会直接使用。Key 不会被本程序持久化。不要将它放在命令参数、截图或聊天消息中。
3. 看到工具名称、回填提示及云端最终回答后，打开 .bioagent/live/jobs 下对应的 result.json 和 sample_qc.tsv 复核。只有云端实际发出工具调用、收到回填并回复，才算完成真实联调。请只在本原型中输入公开演示问题。

```sh
python3 -m bioagent --live --ask '请调用 rnaseq_qc 分析 GSE18508，汇报样本分组和检测到的基因数。'
```

首次使用会创建 Agent、云环境和会话，后续启动会复用已记录的 Agent 和环境。真实模式可能产生用量。云端接收问题和工具结果，计数矩阵不上传。交互模式使用 python3 -m bioagent --live。同一交互进程中的提问复用会话。换账号请用 --state 指定独立目录。

客户端采用 /api/dma/v1 和 Bearer 鉴权。它先订阅会话事件，再发送 user.message，按事件历史的顺序读取 agent.custom_tool_use，执行本地白名单工具，并用原调用 ID 发送 user.custom_tool_result。结果文件按会话和调用 ID 保存，重复交付可复用完成的结果。进程中断后可用 python3 -m bioagent --live --resume 恢复已记录的未完成提问。如果服务器已经终止会话，请用新的 --state 目录发起新会话。原型是单机短作业执行器。接口返回 401/403 时检查凭证和账号权限；访问超时请检查到 api.dumate.cn 的网络。这里没有在真实租户中完成验收。

[API 快速开始](https://cloud.baidu.com/doc/Dumate/s/8mwc0j8yi) · [回填协议](https://aca.bce.baidu.com/doc/Dumate/s/zmwbkrj9r) · [企业版计费](https://cloud.baidu.com/doc/Dumate/s/9mo0w2hld)

## 数据和复验
演示数据来自 Brooks 等人的果蝇 pasilla 实验，[GEO GSE18508](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18508)。随包提供 [Bioconductor pasilla 镜像中的固定版本](https://github.com/bioc/pasilla/tree/3c91e8df8add3549129e46b7a7a078fda4e2755a/inst/extdata) 的基因计数表和样本表，每次计算验证两个文件的 SHA-256。examples 目录保存离线回归测试所需的结果。安装完整依赖并下载全部演示数据后执行以下命令。

```sh
.venv/bin/python -B -m unittest discover -s tests -v
```
