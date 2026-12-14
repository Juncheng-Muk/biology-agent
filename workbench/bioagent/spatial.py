"""Classic Visium section and paired summaries on independent hex grids."""
import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csc_matrix

COLUMNS = ['barcode','in_tissue','array_row','array_col','pxl_row_in_fullres','pxl_col_in_fullres']


def read_positions(path):
    spots = {}
    grid = set()
    with open(path, encoding='utf-8-sig', newline='') as f:
        reader = csv.reader(f)
        for i, row in enumerate(reader):
            if i == 0 and row == COLUMNS:
                continue
            if len(row) != 6:
                raise ValueError('需要经典 Visium 六列 tissue_positions CSV')
            barcode = row[0]
            tissue, r, c = map(int,row[1:4])
            y,x = map(float,row[4:])
            if (not barcode or barcode in spots or (r,c) in grid or tissue not in (0,1)
                    or min(r,c,x,y)<0 or not np.isfinite([x,y]).all()):
                raise ValueError('检查条码、组织标记和空间坐标是否有效且唯一')
            grid.add((r,c))
            spots[barcode] = (tissue,r,c,y,x)
    return spots


def spatial_index(rc, values):
    lookup = {tuple(coords): i for i,coords in enumerate(rc)}
    # Visit each undirected edge once on the staggered classic Visium lattice.
    pairs = [(i,lookup[n]) for (r,c),i in lookup.items()
             for n in ((r,c+2),(r+1,c-1),(r+1,c+1)) if n in lookup]
    if not pairs:
        return None, 0, 0
    left,right = np.array(pairs).T
    linked = np.unique(np.concatenate((left,right)))
    centered = values-values[linked].mean()
    denominator = centered[linked] @ centered[linked]
    index = None if np.ptp(values[linked])==0 else float(
        len(linked)*np.dot(centered[left],centered[right])/(len(pairs)*denominator))
    return index,len(pairs),len(linked)


def analyze(cfg):
    positions=read_positions(cfg['positions'])
    with h5py.File(cfg['matrix_h5'],'r') as h:
        m=h['matrix']
        labels=list(m['barcodes'].asstr()[:])
        features=m['features']
        ids=features['id'].asstr()[:]
        symbols=features['name'].asstr()[:]
        gex=features['feature_type'].asstr()[:]=='Gene Expression'
        shape=tuple(m['shape'][:])
        if shape!=(len(ids),len(labels)) or len(symbols)!=len(ids) or len(gex)!=len(ids) or not gex.any():
            raise ValueError('矩阵维度或 Gene Expression 标记异常')
        vals=m['data'][:]
        if not np.issubdtype(vals.dtype,np.integer) or np.any(vals<0):
            raise ValueError('仅支持原始非负整数 UMI')
        matrix=csc_matrix((vals.astype(np.int64),m['indices'][:],m['indptr'][:]),shape=shape)
        matrix.check_format(full_check=True)
    if len(set(labels))!=len(labels) or any(b not in positions for b in labels):
        raise ValueError('表达矩阵条码重复或存在未匹配坐标的条码')
    matrix=matrix[gex,:].tocsc()
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    ids,symbols=ids[gex],symbols[gex]
    all_umi=np.asarray(matrix.sum(axis=0)).ravel()
    tissue=np.array([bool(positions[b][0]) for b in labels])
    selected=np.flatnonzero(tissue & (all_umi>0))
    if not len(selected):
        raise ValueError('没有匹配且非零的组织内 spot')
    names=[labels[i] for i in selected]
    coords=np.array([positions[b][1:] for b in names])
    umi=all_umi[selected]
    genes=np.diff(matrix.indptr)[selected]
    result=dict(matrix_spots=len(labels),coordinate_spots=len(positions),
                coordinate_tissue_spots=sum(p[0] for p in positions.values()),
                matrix_off_tissue=int((~tissue).sum()),empty_on_tissue=int(np.sum(tissue & (all_umi==0))),
                spots=len(names),features=len(ids),median_umi=float(np.median(umi)),
                median_genes=float(np.median(genes)),total_umi=int(umi.sum()))
    gene=cfg.get('gene')
    column_values=[names,coords[:,0].astype(int),coords[:,1].astype(int),coords[:,2],coords[:,3],umi,genes]
    headers=['barcode','array_row','array_col','pxl_row_in_fullres','pxl_col_in_fullres','umi','detected_genes']
    color=umi
    legend='Total UMI per spot'
    if gene:
        match=np.flatnonzero(ids==gene)
        if not len(match):
            match=np.flatnonzero(np.char.lower(symbols.astype(str))==gene.lower())
        if len(match)!=1:
            raise ValueError(f'基因 {gene} 在此切片中缺失或名称不唯一，请核对 feature ID')
        idx=match[0]
        counts=matrix.getrow(idx).toarray().ravel()[selected]
        color=np.log1p(counts*10000.0/umi)
        index,edges,linked=spatial_index(coords[:,:2].astype(int),color)
        legend=f'{symbols[idx]}   log1p(CP10k)'
        result.update(gene=str(symbols[idx]),feature_id=str(ids[idx]),detected_spots=int((counts>0).sum()),
                      gene_umi=int(counts.sum()),moran_i=index,edges=edges,connected_spots=linked)
        headers.extend(['gene_umi','gene_log1p_cp10k'])
        column_values.extend([counts,color])
    return result,headers,column_values,coords,color,legend


def write_spots(path,headers,columns):
    with path.open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t')
        writer.writerow(headers)
        writer.writerows(zip(*columns))


def run(cfg,out):
    if 'sections' in cfg:
        return compare(cfg,out)
    result,headers,columns,coords,color,legend=analyze(cfg)
    write_spots(out/'spots.tsv',headers,columns)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(6.5,5.5),layout='constrained')
    points=ax.scatter(coords[:,3],coords[:,2],c=color,s=6,cmap='viridis',linewidths=0)
    ax.set_aspect('equal')
    ax.invert_yaxis()
    ax.set(xlabel='Full-resolution pixel column',ylabel='Full-resolution pixel row',title=str(cfg['id']))
    fig.colorbar(points,ax=ax,label=legend,shrink=.8)
    fig.savefig(out/'spatial_map.png',dpi=160)
    plt.close(fig)
    return result


def layer_labels(path, names):
    if not path:
        return np.full(len(names),'NA')
    mapping={}
    with open(path,encoding='utf-8-sig',newline='') as f:
        rows=csv.DictReader(f,delimiter='\t')
        if rows.fieldnames!=['barcode','layer']:
            raise ValueError('分层表需要 barcode 和 layer 两列')
        for row in rows:
            if not row['barcode'] or not row['layer'] or row['barcode'] in mapping:
                raise ValueError('分层表有重复条码或缺少标签')
            mapping[row['barcode']]=row['layer']
    if not set(mapping).intersection(names):
        raise ValueError('切片与分层表没有共同条码')
    return np.array([mapping.get(b,'NA') for b in names])


def compare(cfg,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    sections=cfg['sections']
    metrics=[]
    panels=[]
    for section in sections:
        stats,headers,columns,coords,color,_=analyze(dict(section,gene=cfg['gene']))
        if metrics and stats['feature_id']!=metrics[0]['feature_id']:
            raise ValueError('两张切片的基因 ID 不匹配，请核对注释')
        layers=layer_labels(section.get('layers'),columns[0])
        detected=columns[-2]>0
        stats.update(id=section['id'],mean_log1p_cp10k=float(color.mean()),
                     detection_pct=100*float(detected.mean()),unlabeled=int((layers=='NA').sum()))
        stats['layers']={}
        for layer in sorted(set(layers)-{'NA'}):
            mask=layers==layer
            stats['layers'][str(layer)]=dict(spots=int(mask.sum()),detected=int(detected[mask].sum()),
                                           mean_log1p_cp10k=float(color[mask].mean()))
        metrics.append(stats)
        panels.append((coords,color))
        write_spots(out/f'section_{len(metrics)}.tsv',headers+['layer'],columns+[layers])
    a,b=metrics
    shared=sorted(a['layers'].keys() & b['layers'].keys())
    if shared:
        with (out/'layers.tsv').open('w',newline='') as f:
            w=csv.writer(f,delimiter='\t')
            w.writerow(['section','layer','spots','detected','mean_log1p_cp10k'])
            for stats in metrics:
                for layer,row in stats['layers'].items():
                    w.writerow([stats['id'],layer,row['spots'],row['detected'],row['mean_log1p_cp10k']])
    if shared:
        weights=np.array([a['layers'][k]['spots']+b['layers'][k]['spots'] for k in shared])
        for stats in metrics:
            layer_means=[stats['layers'][k]['mean_log1p_cp10k'] for k in shared]
            stats['standardized_mean']=float(np.average(layer_means,weights=weights))
    top=[]
    for stats in metrics:
        if shared and len(shared)>1:
            means={layer:stats['layers'][layer]['mean_log1p_cp10k'] for layer in shared}
            highest=max(means.values())
            if list(means.values()).count(highest)==1:
                top.append(max(means,key=means.get))
    maximum=max(float(color.max()) for _,color in panels) or 1
    fig,axes=plt.subplots(1,2,figsize=(10.5,5.6),layout='constrained')
    for ax,(coords,color),stats in zip(axes,panels,metrics):
        points=ax.scatter(coords[:,3],coords[:,2],c=color,s=6,linewidths=0,cmap='viridis',vmin=0,vmax=maximum)
        ax.set_aspect('equal')
        ax.invert_yaxis()
        ax.set_axis_off()
        ax.set_title(stats['id'],fontsize=13,weight='bold')
        ax.text(.5,-.025,f"{stats['spots']:,} spots    ·    {stats['detection_pct']:.1f}% detected",
                transform=ax.transAxes,ha='center',fontsize=10)
    fig.colorbar(points,ax=axes,label='log1p(CP10k)',shrink=.75,aspect=28,pad=.02)
    fig.suptitle(f"{a['gene']}    /    Spatial expression",fontsize=16)
    fig.savefig(out/'comparison.png',dpi=170)
    plt.close(fig)
    serial=bool(sections[0].get('serial_pair') and sections[0]['serial_pair']==sections[1].get('serial_pair'))
    return dict(gene=a['gene'],feature_id=a['feature_id'],sections=metrics,
                standardized_delta=b['standardized_mean']-a['standardized_mean'] if shared else None,
                serial_pair=serial,common_layers=shared,peak_layers=top if len(top)==2 else [],
                delta_detection_pp=b['detection_pct']-a['detection_pct'],
                delta_mean_log1p_cp10k=b['mean_log1p_cp10k']-a['mean_log1p_cp10k'],
                delta_moran_i=None if None in (a['moran_i'],b['moran_i']) else b['moran_i']-a['moran_i'],
                scope='按切片分别归一化和构图，差值为第二张减第一张。未配准，限于描述性比较。')


if __name__=='__main__':
    try:
        print(json.dumps(run(json.load(sys.stdin),Path(sys.argv[1])),allow_nan=False))
    except (ValueError, KeyError, OSError) as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(2)
