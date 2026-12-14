"""Sparse UMI QC, exploratory PCA/K-means and marker summaries."""
import csv
import gzip
import json
import sys
from pathlib import Path
from importlib.metadata import version
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import issparse
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits

def read_table(path):
    opener=gzip.open if path.endswith('.gz') else open
    with opener(path,'rt') as f:
        return list(csv.reader(f,delimiter='\t'))

def analyze(cfg,out):
    f=read_table(cfg['features'])
    barcodes=[row[0] for row in read_table(cfg['barcodes'])]
    matrix=mmread(cfg['matrix'])
    if not issparse(matrix) or matrix.shape!=(len(f),len(barcodes)) or len(set(barcodes))!=len(barcodes):
        raise ValueError('矩阵形状、条码唯一性或稀疏格式不符合 10x 输入')
    if not np.isfinite(matrix.data).all() or (matrix.data<0).any() or (matrix.data!=np.floor(matrix.data)).any():
        raise ValueError('需要非负整数 UMI 计数')
    if any(len(row)<2 for row in f):
        raise ValueError('基因表需要稳定 ID 和名称')
    keep_features=[i for i,row in enumerate(f) if len(row)==2 or row[2]=='Gene Expression']
    ids=[f[i][0] for i in keep_features]
    if not ids or len(set(ids))!=len(ids):
        raise ValueError('需要唯一的 Gene Expression 特征 ID')
    symbols=np.array([f[i][1] for i in keep_features])
    x=matrix.tocsr()[keep_features].T.tocsr()
    x.sum_duplicates()
    x.eliminate_zeros()
    umi=np.asarray(x.sum(axis=1)).ravel()
    genes=np.diff(x.indptr)
    mito=np.array([s.startswith(cfg['mito_prefix']) for s in symbols])
    if not mito.any():
        raise ValueError('基因表没有匹配的线粒体前缀，请核对基因名称')
    mt=100*np.asarray(x[:,mito].sum(axis=1)).ravel()/np.maximum(umi,1)
    keep=(genes>cfg['min_genes'])&(genes<cfg['max_genes'])&(mt<cfg['max_mt_pct'])&(umi>0)
    k=cfg['clusters']
    if keep.sum()<=k or k<2:
        raise ValueError('通过质控的细胞数不足或聚类参数无效')
    cells=pd.DataFrame(dict(barcode=barcodes,umi=umi,detected_genes=genes,mt_pct=mt,retained=keep))
    z=x[keep].multiply((10000/umi[keep])[:,None]).tocsr()
    z.data=np.log1p(z.data)
    # Rank log-expression variability within bins of genes with comparable mean expression.
    means=np.asarray(z.mean(axis=0)).ravel()
    var=np.maximum(0,np.asarray(z.power(2).mean(axis=0)).ravel()-means**2)
    usable=np.flatnonzero((np.asarray((z>0).sum(axis=0)).ravel()>=3)&(var>0))
    scores=np.full(z.shape[1],-np.inf)
    for group in np.array_split(usable[np.argsort(means[usable],kind='stable')],min(20,len(usable)) or 1):
        if len(group):
            dispersion=np.log(var[group]/means[group])
            scores[group]=(dispersion-dispersion.mean())/(dispersion.std() or 1)
    hvg=usable[np.argsort(-scores[usable],kind='stable')[:2000]]
    pcs=min(20,len(hvg),int(keep.sum())-1)
    if pcs<2:
        raise ValueError('可用变异基因或细胞不足以计算 PCA')
    features=z[:,hvg].toarray()
    features-=features.mean(axis=0)
    features/=np.maximum(features.std(axis=0),1e-8)
    np.clip(features,-10,10,out=features)
    with threadpool_limits(limits=1):
        coords=PCA(n_components=pcs,svd_solver='randomized',random_state=17).fit_transform(features)
        labels=KMeans(n_clusters=k,n_init=15,random_state=17).fit_predict(coords)
    cells['cluster']=pd.array([None]*len(cells),dtype='Int64')
    cells.loc[keep,'cluster']=labels
    cells.loc[keep,'PC1']=coords[:,0]
    cells.loc[keep,'PC2']=coords[:,1]
    cells.to_csv(out/'cells.tsv',sep='\t',index=False,na_rep='NA')
    pd.DataFrame({'feature_id':np.array(ids)[hvg],'symbol':symbols[hvg],'variability_score':scores[hvg]}).to_csv(out/'variable_genes.tsv',sep='\t',index=False)
    markers=cfg.get('markers',[])
    cluster_examples={}
    with (out/'cluster_markers.tsv').open('w') as dest:
        w=csv.writer(dest,delimiter='\t')
        w.writerow(['cluster','cells','marker','detected_fraction','mean_log1p_cp10k'])
        for label in sorted(set(labels)):
            sub=z[labels==label]
            observed=[]
            for m in markers:
                idx=np.flatnonzero(symbols==m)
                if len(idx)==1:
                    v=sub[:,idx[0]]
                    fraction=v.nnz/sub.shape[0]
                    w.writerow([int(label),sub.shape[0],m,fraction,float(v.mean())])
                    if fraction:
                        observed.append((fraction,m))
            cluster_examples[str(label)]=[dict(marker=m,fraction=v) for v,m in sorted(observed,reverse=True)[:2]]
    return dict(cells=len(cells),retained=int(keep.sum()),features=len(ids),total_umi=int(umi.sum()),
                median_umi=float(np.median(umi)),median_genes=float(np.median(genes)),median_mt_pct=float(np.median(mt)),
                variable_genes=len(hvg),pcs=pcs,clusters={str(i):int(n) for i,n in zip(*np.unique(labels,return_counts=True))},
                qc_settings={p:cfg[p] for p in ['min_genes','max_genes','max_mt_pct','mito_prefix']},
                marker_examples=cluster_examples,seed=17,versions={p:version(p) for p in ['numpy','scipy','pandas','scikit-learn']})

if __name__=='__main__':
    result=analyze(json.load(sys.stdin),Path(sys.argv[1]))
    print(json.dumps(result))
