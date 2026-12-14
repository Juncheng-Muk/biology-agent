"""Read-only public RNA-seq tools. Python 3.9+, no external packages."""
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from statistics import mean

from . import aidd, assays, de, design, go_bp

DATA = Path(__file__).resolve().parents[1] / 'data'
COUNTS = 'pasilla_gene_counts.tsv'
META = 'pasilla_sample_annotation.csv'
SHA = {COUNTS:'ea0dafbfcc600559644cfe7dd5cc8de809d631eb64ba3089aaa25c2fa0954dad', META:'1844f871ca5d750f41685c73b87bd7dda291ec0d52304c1afb46a17ae88db745'}
REV = '3c91e8df8add3549129e46b7a7a078fda4e2755a'
VERSION = '0.1.0'
DEFAULT = '请分析 GSE18508 的样本分组、文库大小和检测到的基因数。'
METHOD = '按文库类型分别计算 treated 减 untreated 的平均 log2(CPM+1) 差，再对两种文库类型等权平均。仅为描述性效应，没有显著性检验。'
TOOLS = [dict(type='agent_toolset_20260401',default_config={'enabled':False})]
for name, desc, extra in [('rnaseq_qc','GSE18508 count-level QC, group design, library sizes and detected genes',{}), ('gene_effect','Describe a requested FlyBase gene in GSE18508, treated minus untreated, stratified by library type',{'gene':{'type':'string','pattern':'^FBgn[0-9]{7}$'}})]:
    props={'dataset':{'type':'string','enum':['GSE18508']},**extra}
    TOOLS.append(dict(type='custom',name=name,description=desc,input_schema=dict(type='object',properties=props,required=list(props),additionalProperties=False)))

TOOLS.extend([de.SCHEMA, go_bp.SCHEMA, *assays.SCHEMAS, *aidd.SCHEMAS, design.SCHEMA])

def load(data=DATA):
    for f,s in SHA.items():
        if hashlib.sha256((data/f).read_bytes()).hexdigest()!=s: raise ValueError(f'数据校验失败 {f}')
    with (data/META).open() as f: samples=list(csv.DictReader(f))
    ann={r['file'].removesuffix('fb'):r for r in samples}
    with (data/COUNTS).open() as f:
        it=csv.reader(f,delimiter='\t'); header=next(it); ids=header[1:]; genes={}
        if len(ids)!=len(set(ids)) or len(ann)!=len(samples) or set(ids)!=set(ann): raise ValueError('样本 ID 不匹配')
        for gid,*raw in it:
            vals=list(map(int,raw))
            if gid in genes or len(vals)!=len(ids) or min(vals)<0: raise ValueError('重复基因或计数格式错误')
            genes[gid]=vals
    return ids, ann, genes

def run(name, args, out):
    if name==design.NAME:
        return design.run(args,out)
    if name in aidd.OPTIONS:
        return aidd.run(name,args,out)
    if name in assays.KINDS:
        return assays.run(name, args, out)
    if name == go_bp.NAME:
        return go_bp.run(args, out)
    if name==de.NAME:return de.run(args,out)
    if name not in {'rnaseq_qc','gene_effect'}: raise ValueError('未注册工具')
    required={'dataset'} if name=='rnaseq_qc' else {'dataset','gene'}
    if not isinstance(args,dict) or set(args)!=required or args['dataset']!='GSE18508': raise ValueError('参数或数据集不受支持')
    ids,ann,genes=load(); cols=list(zip(*genes.values())); sizes=list(map(sum,cols)); found=[sum(v>0 for v in col) for col in cols]
    out.mkdir(parents=True,exist_ok=True)
    summary={'dataset':'GSE18508','source_commit':REV,'tool':name,'tool_version':VERSION,'input_sha256':SHA,'n_samples':len(ids),'n_genes':len(genes)}
    if name=='rnaseq_qc':
        rows=[dict(sample=s,condition=ann[s]['condition'],library_type=ann[s]['type'],gene_count_sum=sizes[i],detected_genes=found[i]) for i,s in enumerate(ids)]
        summary.update(groups=dict(Counter(row['condition'] for row in rows)),samples=rows,genes_with_any_count=sum(any(v) for v in genes.values()),note='基因计数列和不等于测序总 reads。此工具未读取 FASTQ，未做差异表达检验。')
        with (out/'sample_qc.tsv').open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
    else:
        gene=args['gene']; vals=genes.get(gene) if isinstance(gene,str) else None
        if vals is None: raise ValueError('计数矩阵中没有该基因 ID')
        y=[math.log2(v*1e6/n+1) for v,n in zip(vals,sizes)]; effects={}
        for kind in sorted({r['type'] for r in ann.values()}):
            def avg(group):return mean(a for s,a in zip(ids,y) if ann[s]['type']==kind and ann[s]['condition']==group)
            effects[kind]=avg('treated')-avg('untreated')
        summary.update(gene=gene,counts=dict(zip(ids,vals)),effects_by_layout=effects,mean_effect=mean(effects.values()),method=METHOD)
    (out/'result.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    return summary

def render(r):
    if 'error' in r:return '分析未完成。'+r['error']
    if r['tool']==design.NAME:
        return design.explain(r)
    if r['tool'] in aidd.OPTIONS:
        return aidd.explain(r)
    if r['tool'] in assays.KINDS:
        return assays.explain(r)
    if r['tool'] == go_bp.NAME:
        return go_bp.explain(r)
    if r['tool']==de.NAME:return de.explain(r)
    if r['tool']=='gene_effect':return f"{r['gene']} 的分层平均差为 {r['mean_effect']:+.3f}。"+METHOD
    rows=r['samples']; return (f"GSE18508 有 {r['n_samples']} 个样本（处理 {r['groups']['treated']}、对照 {r['groups']['untreated']}），计数表含 {r['n_genes']:,} 个基因，其中 {r['genes_with_any_count']:,} 个至少有一个非零样本。\n\n"+'\n'.join(f"{a['sample']:12} {a['library_type']:12} 计数和 {a['gene_count_sum']:>10,}  检测基因 {a['detected_genes']:>6,}" for a in rows)+'\n\n'+r['note'])
