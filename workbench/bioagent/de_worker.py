"""Fit raw counts from a trusted local source in the isolated statistics worker."""
import csv
import hashlib
import json
import platform
import sys
from collections import Counter
from importlib.metadata import version
from pathlib import Path
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from .analysis import SHA,REV,load
from .de import validate

def _pasilla(args):
    ids,ann,genes=load()
    if args.get('gene') and args['gene'] not in genes:raise ValueError('所问基因不在计数矩阵中')
    counts=pd.DataFrame(genes,index=ids,dtype='int64')
    meta=pd.DataFrame({'layout':[ann[s]['type'] for s in ids],'condition':[ann[s]['condition'] for s in ids]},index=ids)
    X=np.column_stack([np.ones(len(ids)),meta.layout=='single-read',meta.condition=='treated'])
    if np.linalg.matrix_rank(X)!=3 or meta.condition.value_counts().min()<2:raise ValueError('设计不可估计或缺乏独立重复')
    return counts, meta, dict(dataset='GSE18508', source_commit=REV, input_sha256=SHA,
                              design='~ layout + condition')


def _uploaded(args):
    path = Path(args['matrix'])
    with path.open('rb') as f:
        digest = hashlib.file_digest(f, 'sha256').hexdigest()
    with path.open(encoding='utf-8') as f:
        ids = next(csv.reader(f, delimiter='\t'))[1:]
        # Never let pandas infer numeric gene IDs or interpret "NA" as missing.
        raw = pd.read_csv(f, sep='\t', header=None, dtype={0: str}, keep_default_na=False)
    if (len(set(ids)) != len(ids) or not raw[0].is_unique
            or raw.shape[1] != len(ids)+1 or len(ids) != len(args['conditions'])):
        raise ValueError('样本、分组或基因 ID 不匹配。')
    counts = raw.set_index(0).T
    if counts.values.dtype.kind not in ('i', 'u') or (counts.values < 0).any():
        raise ValueError('需要非负整数原始计数。')
    counts.index = ids
    meta = pd.DataFrame({'condition':args['conditions']}, index=ids)
    if set(meta.condition) != {'control', 'treated'} or meta.condition.value_counts().min() < 2:
        raise ValueError('需要每组至少两个独立重复。')
    return counts, meta, dict(dataset='uploaded', input_sha256={'counts.tsv': digest},
                              design='~ condition')


def fit(args,out):
    uploaded = args.get('dataset') == 'uploaded'
    if uploaded:
        counts, meta, source = _uploaded(args)
    else:
        args = validate(args)
        counts, meta, source = _pasilla(args)
    alpha = args['alpha']
    reference = 'control' if uploaded else 'untreated'
    counts.columns.name='gene_id'
    keep=counts.sum(0)>=10
    if uploaded and (keep.sum() < 2 or (counts.loc[:,keep].sum(axis=1)==0).any()):
        print('Insufficient counts after filtering', file=sys.stderr)
        raise SystemExit(3)
    dds=DeseqDataSet(counts=counts.loc[:,keep],metadata=meta,design=source['design'],n_cpus=1,quiet=True)
    dds.deseq2()
    stats=DeseqStats(dds,contrast=['condition','treated',reference],alpha=alpha,cooks_filter=True,independent_filter=True,n_cpus=1,quiet=True)
    stats.summary()
    df=stats.results_df.reindex(counts.columns).copy()
    if uploaded and not df.padj.notna().any():
        raise ValueError('没有可解释的调整后 P 值。')
    df['status']='tested'
    df.loc[df.padj.isna(),'status']='independent_filter'
    df.loc[df.pvalue.isna(),'status']='no_pvalue'
    df.loc[~keep,'status']='low_count'
    sig=df.padj<alpha
    df['direction']=np.select([sig&(df.log2FoldChange>0),sig&(df.log2FoldChange<0)],['up','down'],default='')
    df['total_count']=counts.sum(0)
    df.index.name='gene_id'
    df.to_csv(out/'differential_expression.tsv',sep='\t',na_rep='NA')
    meta['size_factor']=np.asarray(dds.obs['size_factors']).reshape(-1)
    meta['gene_count_sum']=counts.sum(axis=1)
    meta.to_csv(out/'samples.tsv',sep='\t',index_label='sample')
    def record(g):
        s=df.loc[g]
        return dict(gene_id=g,status=s.status,**{k:float(s[k]) if pd.notna(s[k]) else None for k in ['log2FoldChange','lfcSE','pvalue','padj']})
    top=lambda d:[record(g) for g in df[df.direction==d].sort_values(['padj','pvalue']).head(5).index]
    summary=dict(
        tool='rnaseq_de',tool_version='1.0',**source,n_input=len(df),
        n_fitted=int(keep.sum()),n_pvalue=int(df.pvalue.count()),n_adjusted=int(df.padj.count()),
        up=int((df.direction=='up').sum()),down=int((df.direction=='down').sum()),
        significant=int(sig.sum()),alpha=alpha,contrast=f'treated / {reference}',
        prefilter=f'sum of counts across all {len(meta)} samples >= 10',
        test='negative binomial GLM; two-sided Wald test; Cook filtering; independent filtering; Benjamini-Hochberg; unshrunk log2FC',
        groups=dict(Counter(meta.condition)),status_counts={k:int(v) for k,v in df.status.value_counts().items()},
        up_examples=top('up'),down_examples=top('down'),
        versions={k:version(k) for k in ['pydeseq2','pandas','numpy','scipy','anndata','matplotlib']},
        python=platform.python_version())
    if uploaded:
        ranked = df.dropna(subset=['padj','log2FoldChange']).sort_values(['padj','pvalue'])
        summary['top'] = [record(g) for g in ranked.head(10).index]
    if 'gene' in args:summary['query']=record(args['gene'])
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7.4,4.1),layout='constrained')
    label_suffix = 'in treated' if uploaded else 'after knockdown'
    for kind,col,label in [('', '#a9b1ba','Other fitted genes'),('down','#236c9a','Lower '+label_suffix),('up','#b34e29','Higher '+label_suffix)]:
        sub=df[(df.direction==kind)&df.baseMean.notna()]
        ax.scatter(sub.baseMean,sub.log2FoldChange,s=6,alpha=.55,c=col,label=label,linewidths=0,rasterized=True)
    ax.set(xscale='log',xlabel='Mean normalized count',ylabel=f"log2 fold change ({summary['contrast']})",
           title='Uploaded RNA-seq   |   treated vs control' if uploaded else 'GSE18508   |   pasilla knockdown')
    ax.axhline(0,c='#47515e',lw=.7);ax.spines[['right','top']].set_visible(False);ax.legend(frameon=False,fontsize=8)
    fig.savefig(out/'ma_plot.png',dpi=165);plt.close(fig)
    (out/'result.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':fit(json.load(sys.stdin),Path(sys.argv[1]))
