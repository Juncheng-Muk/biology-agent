"""Schema and subprocess boundary for the optional differential-expression backend."""
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
NAME = 'rnaseq_de'
SCHEMA = {'type':'custom','name':NAME,'description':'Pasilla knockdown vs untreated, gene-level differential expression adjusted for library layout. Optional single gene from the genome-wide test; default FDR 0.05.',
          'input_schema':{'type':'object','properties':{'dataset':{'type':'string','enum':['GSE18508']},'alpha':{'type':'number','exclusiveMinimum':0,'exclusiveMaximum':1},'gene':{'type':'string','pattern':'^FBgn[0-9]{7}$'}},'required':['dataset'],'additionalProperties':False}}

def validate(args):
    if not isinstance(args,dict) or set(args)-{'dataset','alpha','gene'} or args.get('dataset')!='GSE18508':
        raise ValueError('差异分析仅支持 GSE18508 和已声明的参数')
    a=args.get('alpha',0.05)
    if type(a) not in (int,float) or not 0<a<1:raise ValueError('FDR 阈值必须在 0 和 1 之间')
    if 'gene' in args and not re.fullmatch('FBgn[0-9]{7}',str(args['gene'])):raise ValueError('需要确切的 FlyBase 基因 ID')
    return dict(args,alpha=float(a))

def candidate_plan(q):
    # Only routes the DE branch. Existing QC / descriptive routing remains intact.
    if not re.search(r'差异表达|差异分析|差异基因|显著|哪些基因.{0,12}(上调|下调)|differential|\bDEGs?\b|DESeq|\bFDR\b|\bpadj\b|p[- ]?value',q,re.I):return None
    if any(x!='GSE18508' for x in re.findall(r'GSE\d+',q.upper())):return None
    p={'tool':NAME,'dataset':'GSE18508'}
    m=re.search(r'(?:FDR|padj|校正后\s*P\s*值?)\s*(?:阈值)?\s*(?:为|设为|低于|小于|[<≤=])?\s*(\d*\.?\d+)\s*(%?)',q,re.I)
    if m:p['alpha']=float(m[1])/(100 if m[2] else 1)
    gene=re.search(r'FBgn[0-9]{7}(?![0-9])',q,re.I)
    if gene:p['gene']='FBgn'+gene[0][4:]
    return p

def run(args,out):
    return _run_worker(validate(args),out)


def run_uploaded(matrix, conditions, alpha, out):
    """Local-only entry point. Never accept paths from an agent tool plan."""
    if type(alpha) not in (int, float) or not 0 < alpha < 1:
        raise ValueError('FDR 阈值必须在 0 和 1 之间。')
    if (not isinstance(conditions, (list, tuple))
            or any(c not in ('treated', 'control') for c in conditions)
            or min(conditions.count('control'), conditions.count('treated')) < 2):
        raise ValueError('差异分析需要处理组和对照组各至少 2 个独立生物学重复。')
    try:
        matrix = Path(matrix).resolve(strict=True)
        with matrix.open(encoding='utf-8') as f:
            header = f.readline().rstrip('\r\n').split('\t')
        if header[0] != 'gene_id' or len(header) != len(conditions) + 1:
            raise ValueError('样本分组与上传的计数矩阵列数不匹配。')
        return _run_worker(dict(dataset='uploaded', matrix=str(matrix),
                                conditions=list(conditions), alpha=float(alpha)), out)
    except (OSError, UnicodeError, json.JSONDecodeError):
        raise ValueError('无法读取本地计数矩阵或运行结果，请检查上传文件和分析环境。') from None


def _run_worker(args,out):
    out.mkdir(parents=True,exist_ok=True)
    exe=os.environ.get('BIOAGENT_DE_PYTHON')
    if not exe:
        options=[ROOT/'.venv-de/bin/python']
        exe=sys.executable if importlib.util.find_spec('pydeseq2') else next((str(p) for p in options if p.is_file()),None)
    if not exe:raise ValueError('尚未安装 PyDESeq2。请按 RNA_SEQ_DE.md 配置独立环境。')
    env={k:v for k,v in os.environ.items() if k in ('HOME','PATH','LANG','LC_ALL','TMPDIR','SYSTEMROOT','SSL_CERT_FILE')}
    with tempfile.TemporaryDirectory() as cache, (out/'fit.log').open('w') as log:
        env.update(MPLCONFIGDIR=cache,MPLBACKEND='Agg',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
        try:
            proc=subprocess.run([exe,'-m','bioagent.de_worker',str(out.resolve())],cwd=ROOT,env=env,input=json.dumps(args),text=True,stdout=log,stderr=log,timeout=900)
        except subprocess.TimeoutExpired:raise ValueError('差异分析超时，详见作业目录 fit.log') from None
    if proc.returncode and args['dataset']=='uploaded':
        if proc.returncode == 3:
            raise ValueError('低计数过滤后，基因或各样本的有效计数不足。请使用完整的原始计数矩阵。')
        raise ValueError('上传数据的差异分析未完成。请检查原始计数、样本分组及组内变异，详见本地 fit.log。')
    if proc.returncode:raise ValueError('差异分析未完成，请查看作业目录中的 fit.log。')
    return json.loads((out/'result.json').read_text())

def explain(r):
    def entry(g):return f"{g['gene_id']}（log2FC {g['log2FoldChange']:+.2f}，调整 P={g['padj']:.3g}）"
    if r['dataset']=='uploaded':
        prefix=(f"按独立两组设计，比较上传矩阵的处理组（{r['groups']['treated']} 个样本）与对照组（{r['groups']['control']} 个样本）。"
                "正 log2FC 表示处理组表达更高。仅按分组建模，未调整批次或配对。")
    else:
        prefix="GSE18508 中，比较 pasilla 敲低的 3 个果蝇细胞样本与 4 个未处理样本，模型控制了单端/双端文库类型。"
    s=prefix+(
       f"总计 {r['n_input']:,} 个基因中，{r['n_fitted']:,} 个通过低计数预过滤，{r['n_adjusted']:,} 个有调整 P 值。"
       f"在 BH 调整 P < {r['alpha']:g} 时，处理组有 {r['up']:,} 个基因上调、{r['down']:,} 个下调（共 {r['significant']:,} 个）。")
    if 'query' in r:
        g=r['query'];s+='\n'+(entry(g)+('，达到阈值。' if g['padj']<r['alpha'] else '，未达到阈值。') if g.get('padj') is not None else f"{g['gene_id']} 无可判定的调整 P 值（{g['status']}）。")
    else:
        for label,k in [('上调','up_examples'),('下调','down_examples')]:
            if r[k]:s+='\n'+label+'示例：'+'、'.join(map(entry,r[k][:2]))+'。'
    return s+'\n这些变化描述基因总表达量；单凭该结果无法判断哪些基因受到直接调控或发生了可变剪接。'
