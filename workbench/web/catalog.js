// Only the dedicated search box supplies query text. All destinations are fixed HTTPS URLs.
const databases = [
  {name:'NCBI', group:'基因与注释', icon:'db', color:'blue', home:'https://www.ncbi.nlm.nih.gov/',
   description:'站内检索基因、表达数据、测序运行和文献，勾选研究记录后可交给 BioAgent 分析。', source:'NCBI Gene', api:'gene', family:'NCBI', tab:'Gene',
   hint:'输入基因名或 Gene ID', examples:['TP53','MOBP','7157'],
   search:'https://www.ncbi.nlm.nih.gov/gene/?term='},
  {name:'UniProt', group:'蛋白与结构', icon:'protein', color:'orange', home:'https://www.uniprot.org/',
   description:'查询蛋白质长度、功能和亚细胞定位。', source:'UniProtKB', api:'uniprot',
   hint:'输入蛋白名称、基因名或 UniProt 编号', examples:['P04637','MOBP','BRCA1'],
   search:'https://www.uniprot.org/uniprotkb?query='},
  {name:'Ensembl', group:'基因与注释', icon:'dna', color:'purple', home:'https://www.ensembl.org/',
   description:'浏览不同物种的基因组、基因位置和转录本。',
   links:[['浏览基因组','https://www.ensembl.org/'],['历史版本','https://www.ensembl.org/help/articles/archives']]},
  {name:'GENCODE', group:'基因与注释', icon:'tracks', color:'teal', home:'https://www.gencodegenes.org/',
   description:'下载人类和小鼠的基因注释与参考序列。',
   links:[['人类注释','https://www.gencodegenes.org/human/'],['小鼠注释','https://www.gencodegenes.org/mouse/']]},
  {name:'NCBI GEO', family:'NCBI', tab:'GEO', api:'geo', group:'测序数据', icon:'bars', color:'teal', home:'https://www.ncbi.nlm.nih.gov/geo/',
   description:'查找公开的表达数据集、样本和实验平台。',
   hint:'输入研究关键词或 GSE、GSM、GPL 编号', examples:['GSE52778','GSE18508','DLPFC'],
   search:'https://www.ncbi.nlm.nih.gov/gds/?term='},
  {name:'NCBI SRA', family:'NCBI', tab:'SRA', api:'sra', group:'测序数据', icon:'tracks', color:'blue', home:'https://www.ncbi.nlm.nih.gov/sra/',
   description:'查找原始测序数据和测序运行记录。',
   hint:'输入项目编号、运行编号或关键词', examples:['SRR390728','human brain RNA-seq'],
   search:'https://www.ncbi.nlm.nih.gov/sra/?term='},
  {name:'RCSB PDB', group:'蛋白与结构', icon:'cube', color:'purple', home:'https://www.rcsb.org/',
   description:'按 PDB 编号查看生物大分子的三维结构。',
   hint:'输入四位 PDB 编号', examples:['1CRN','4HHB'],
   search:'https://www.rcsb.org/structure/'},
  {name:'PubMed', family:'NCBI', tab:'PubMed', api:'pubmed', group:'文献', icon:'book', color:'orange', home:'https://pubmed.ncbi.nlm.nih.gov/',
   description:'按关键词、作者或 PMID 检索生物医学文献。',
   hint:'输入关键词、作者或 PMID', examples:['20921232','spatial transcriptomics','MOBP'],
   search:'https://pubmed.ncbi.nlm.nih.gov/?term='}
];

function databaseURL(db, text) {
  const term=text.trim();
  if(!db.search || !term)return null;
  if(db.name==='RCSB PDB')return /^[0-9][a-z0-9]{3}$/i.test(term) ? db.search+term.toUpperCase() : null;
  if(db.name==='NCBI GEO' && /^(GSE|GSM|GPL)[0-9]+$/i.test(term))
    return 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+term.toUpperCase();
  return db.search+encodeURIComponent(term);
}

// Each entry names the registered tool, its display name and an editable prompt.
const groups = [
  {"module":"nucleic","name":"RNA-seq","desc":"样本质控、差异表达与 GO 富集","data":"果蝇细胞 · GSE18508","tools":[
    ["rnaseq_qc","样本质控","请汇总 GSE18508 的样本分组、文库大小和检出基因数。"],
    ["gene_effect","单基因表达比较","比较 GSE18508 中 FBgn0000008 在处理组和对照组的表达。"],
    ["rnaseq_de","差异表达分析","GSE18508 处理组与对照组有哪些显著差异表达基因？FDR < 0.05。"],
    ["go_bp_enrichment","GO 生物过程富集","GSE18508 上调和下调基因分别富集在哪些 GO 生物过程？"]
  ]},
  {"module":"nucleic","name":"单细胞 RNA-seq","desc":"细胞质控、聚类与标记基因分析","data":"人外周血单个核细胞 · PBMC3k","tools":[
    ["scrna_profile","单细胞质控与聚类","PBMC3k 单细胞质控后有多少细胞？各簇的 marker 表现如何？"]
  ]},
  {"module":"nucleic","name":"空间转录组","desc":"空间表达可视化与跨切片比较","data":"人脑皮层 · DLPFC-151673 / 151674","tools":[
    ["spatial_compare","跨切片表达比较","比较 DLPFC-151673 和 DLPFC-151674 的 MOBP 空间表达。"],
    ["spatial_qc","Visium 切片质控","DLPFC-151673 这张 Visium 切片有多少组织内 spot？"],
    ["spatial_gene","单基因空间分布","DLPFC-151673 上 MOBP 的空间分布如何？"]
  ]},
  {"module":"nucleic","name":"染色质分析","desc":"ATAC-seq 与 ChIP-seq 峰分析","data":"GM12878 · ATAC 与 CTCF ChIP 峰集","tools":[
    ["atac_peak_profile","ATAC-seq 峰概况","GM12878 的 ATAC-seq 峰宽和覆盖是多少？"],
    ["chip_peak_profile","ChIP-seq 峰概况","GM12878 的 CTCF ChIP-seq 峰有多少？"],
    ["chromatin_overlap","峰重叠分析","GM12878 的 ATAC 和 CTCF ChIP 峰有多大比例重叠？"]
  ]},
  {"module":"protein","name":"蛋白质设计","desc":"功能需求解析与荧光变体排序","data":"绿色荧光蛋白 · avGFP 亮度数据","tools":[
    ["protein_function_design","设计需求解析","我想设计一种更亮的绿色荧光报告蛋白。"],
    ["gfp_design_review","荧光排序模型评估","用机器学习对 avGFP 双替换做荧光排序，留出评估怎么样？"],
    ["gfp_design_propose","候选变体排序","为 avGFP 提名原表中未测的双替换候选，按预测荧光排序。"]
  ]},
  {"module":"protein","name":"药物靶点与 AIDD","desc":"配体选择性比较与共晶结构分析","data":"碳酸酐酶 · CA1 / CA2 与 4M2U","tools":[
    ["ca_panel_review","配体选择性比较","比较 CA1 和 CA2，布林佐胺和多佐胺哪一个对 CA2 的选择性更高？"],
    ["ca_structure_review","共晶结构分析","用 4M2U 核查人 CA2 与多佐胺的共晶结构。"]
  ]}
];
