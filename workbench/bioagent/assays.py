"""Project assay skills, local dataset registry and tool dispatch."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from . import peaks

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / 'data/assays/manifest.json'
SKILLS = {'singlecell': 'singlecell-rna', 'atac': 'atac-seq', 'chip': 'chip-seq', 'spatial': 'spatial-transcriptomics'}
KINDS = {'spatial_compare': ('spatial',), 'spatial_qc': ('spatial',), 'spatial_gene': ('spatial',), 'scrna_profile': ('singlecell',), 'atac_peak_profile': ('atac',),
         'chip_peak_profile': ('chip',), 'chromatin_overlap': ('atac', 'chip')}
DESCRIPTIONS = {'spatial_compare':'比较两张经典 Visium 切片的指定基因空间表达',
                'spatial_qc':'经典 Visium 切片逐 spot 质控和空间图',
                'spatial_gene':'经典 Visium 指定基因的表达空间图和 Moran I',
                'scrna_profile': '单细胞 UMI 质控、PCA 聚类和 marker 汇总',
                'atac_peak_profile': 'ATAC 峰数、峰宽和覆盖',
                'chip_peak_profile': 'ChIP 峰数、峰宽、信号和覆盖',
                'chromatin_overlap': '同来源 ATAC 与 ChIP 峰的双向重叠'}
SCHEMAS = []
for name, kinds in KINDS.items():
    keys = ['dataset'] if len(kinds) == 1 else list(kinds)
    if name=='spatial_compare':
        keys=['first','second','gene']
    elif name=='spatial_gene':
        keys.append('gene')
    schema = dict(type='object', properties={k: {'type': 'string'} for k in keys},
                  required=keys, additionalProperties=False)
    SCHEMAS.append(dict(type='custom', name=name, description=DESCRIPTIONS[name], input_schema=schema))

def sections(items):
    if 'spatial' not in items:
        return {}
    primary=items['spatial']
    others=primary.get('additional_sections',[])
    if not isinstance(others,list):
        raise ValueError('additional_sections 必须为切片列表')
    result={}
    for section in [primary,*others]:
        required=('id','matrix_h5','positions','species','assembly','biosample')
        if (not isinstance(section,dict) or section.get('platform')!='visium_classic'
                or section.get('matrix_type')!='raw_umi'
                or not all(isinstance(section.get(k),str) and section[k].strip() for k in required)):
            raise ValueError('请核对每张经典 Visium 切片的输入与物种、参考组装信息')
        if section['id'].casefold() in {key.casefold() for key in result}:
            raise ValueError('重复切片 ID')
        result[section['id']]={k:v for k,v in section.items() if k!='additional_sections'}
    return result


def registry():
    items = json.loads(MANIFEST.read_text())
    if not isinstance(items, dict) or not items or set(items)-set(SKILLS):
        raise ValueError('请登记 singlecell、atac、chip 或 spatial 数据集')
    for kind, cfg in items.items():
        fields = ['id','assembly','species']
        if kind=='spatial':
            fields += ['matrix_h5','positions','biosample']
        elif kind=='singlecell':
            fields += ['matrix','features','barcodes','mito_prefix']
        else:
            fields += ['peaks','biosample']
        if kind=='chip':
            fields.append('target')
        if kind=='spatial' and (not isinstance(cfg,dict) or cfg.get('platform')!='visium_classic' or cfg.get('matrix_type')!='raw_umi'):
            raise ValueError('需要标注 visium_classic 平台和 raw_umi 矩阵的单切片清单')
        if not isinstance(cfg,dict) or not all(isinstance(cfg.get(k),str) and cfg[k].strip() for k in fields):
            raise ValueError('数据集清单缺少标识、文件或实验元数据：'+kind)
        if kind=='singlecell':
            if (cfg.get('matrix_type')!='raw_umi' or
                not all(type(cfg.get(k)) is int for k in ('min_genes','max_genes','clusters')) or
                not 0 <= cfg['min_genes'] < cfg['max_genes'] or cfg['clusters'] < 2 or
                type(cfg.get('max_mt_pct')) not in (float,int) or not 0 < cfg['max_mt_pct'] <= 100 or
                not isinstance(cfg.get('markers',[]),list) or
                not all(isinstance(m,str) for m in cfg.get('markers',[]))):
                raise ValueError('请核对原始 UMI 矩阵声明、质控阈值、marker 列表和聚类数')
    if len({c['id'].casefold() for c in items.values()})!=len(items):
        raise ValueError('各数据集 ID 必须唯一')
    sections(items)
    return items

def listing():
    items=registry()
    available=items.keys()
    return '\n'.join(name+' · '+desc for name,desc in DESCRIPTIONS.items() if set(KINDS[name])<=available and (name!='spatial_compare' or len(sections(items))>=2))

def guidance():
    items=registry()
    instructions=[(ROOT/'skills'/s/'SKILL.md').read_text() for k,s in SKILLS.items() if k in items]
    ids={k:{key:v for key,v in cfg.items() if key in ('id','assembly','biosample','target','experiment')}
         for k,cfg in items.items()}
    if 'spatial' in items:
        ids['spatial']['sections']=list(sections(items))
    return ('\n本地登记的数据集 '+json.dumps(ids,ensure_ascii=False)+'。只能选择与问题及输入一致的工具。'
            '沙盒计划 JSON 中 tool 与参数放在同一层；单数据集参数为 dataset，求交参数为 atac 和 chip。\n'+'\n'.join(instructions))

def validate(name,args):
    items=registry()
    kinds=KINDS[name]
    keys=('dataset',) if len(kinds)==1 else kinds
    expected=set(keys)
    if name=='spatial_compare':
        expected={'first','second','gene'}
    if name in ('spatial_gene','spatial_compare'):
        expected.add('gene')
        if not isinstance(args,dict) or not isinstance(args.get('gene'),str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,79}',args['gene']):
            raise ValueError('请提供单个基因名或 feature ID')
    if kinds==('spatial',):
        choices=sections(items)
        fields=['first','second'] if name=='spatial_compare' else ['dataset']
        if not isinstance(args,dict) or set(args)!=expected or any(
                not isinstance(args[k],str) or args[k] not in choices for k in fields):
            raise ValueError('请核对切片 ID 和分析参数')
        if len(fields)==2:
            a,b=choices[args['first']],choices[args['second']]
            if a['id']==b['id'] or any(a[k]!=b[k] for k in ('species','assembly','biosample')):
                raise ValueError('比较需要两张不同的、物种、组装和组织来源匹配的切片')
        return args
    if not isinstance(args,dict) or set(args)!=expected or any(
        k not in items or args[key]!=items[k]['id'] for key,k in zip(keys,kinds)):
        raise ValueError('分析工具与登记的数据集或参数不匹配')
    if len(kinds)>1 and any(items['atac'][k]!=items['chip'][k] for k in ('species','assembly','biosample')):
        raise ValueError('峰集物种、参考组装及细胞来源必须一致才能直接求交')
    return args

def route(q):
    items=registry()
    patterns={'spatial':r'空间转录组|空间表达|空间分布|空间自相关|visium|spatial transcript|莫兰指数|moran',
              'singlecell':r'单细胞|scrna|sc[- ]?rna|single[ -]?cell|pbmc\d+k',
              'atac':r'atac|开放染色质|染色质可及', 'chip':r'chip|染色质免疫沉淀'}
    kinds={k for k,pat in patterns.items() if re.search(pat,q,re.I)}
    choices=sections(items)
    if any(key.lower() in q.lower() for key in choices) or re.search(r'跨切片|两张切片|151[56]\d{2}',q):
        kinds.add('spatial')
    spatial_query='spatial' in kinds
    for kind,cfg in items.items():
        aliases=('id','experiment') if spatial_query else ('id','experiment','target')
        if any(str(cfg[t]).lower() in q.lower() for t in aliases if cfg.get(t)):
            kinds.add(kind)
    if not kinds:
        return None
    def clarify(msg):
        return {'tool':'clarify','question':msg}
    allowed={str(cfg[t]).upper() for k,cfg in items.items() if k in kinds for t in ('id','experiment') if t in cfg}
    if kinds-set(items) or set(re.findall(r'GSE\d+|ENC(?:FF|SR)[A-Z0-9]{6}|PBMC\d+K',q.upper()))-allowed:
        return clarify('所提数据集与该分析类型不匹配。请核对清单中的数据集和组学类型。')
    if 'spatial' in kinds:
        if kinds!={'spatial'} or re.search(r'解卷积|注释细胞|配体|通讯|差异检验|全基因|最强|哪些基因|空间域|聚类|fastq|配准|组织分割|visium\s*hd|xenium|显著|p值',q,re.I):
            return clarify('支持经典 Visium 质控、单基因空间分布和双切片描述性比较。请明确切片和要查询的指标。')
        dataset=items['spatial']['id']
        aliases={key.casefold():key for key in choices}
        for key in choices:
            if re.fullmatch(r'DLPFC-\d+',key,re.I):
                aliases[key.split('-')[1]]=key
        pattern='|'.join(re.escape(x) for x in sorted(aliases,key=len,reverse=True))
        pattern=r'(?<![a-z0-9])(?:dlpfc[-_]\d+|151[56]\d{2}|'+pattern+r')(?![a-z0-9])'
        matches=[m[0].casefold().replace('dlpfc_','dlpfc-') for m in re.finditer(pattern,q,re.I)]
        if any(m not in aliases for m in matches):
            return clarify('可用切片为 '+'、'.join(choices))
        mentioned=[aliases[m] for m in matches]
        compare=len(mentioned)>1 or re.search(r'跨切片|两张|两片|另一张|对比|比较|compare|versus|\bvs\b',q,re.I)
        if mentioned:
            dataset=mentioned[0]
        scrubbed=re.sub(pattern,' ',q,flags=re.I)
        tokens=re.findall(r'(?<![A-Za-z0-9_.-])[A-Za-z][A-Za-z0-9_.-]*',scrubbed)
        ignored=set('visium spatial transcriptomics transcriptome tissue section slice spot spots qc umi umis gene genes feature id expression map plot the of on in for is how many profiled profile show moran morans i s dl pfc dlpfc please calculate distribution autocorrelation marker compare versus vs and between sections across expression comparison'.split())
        symbols=list(dict.fromkeys(t.rstrip('.') for t in tokens if t.rstrip('.').lower() not in ignored))
        if compare:
            if len(mentioned)<2 and len(choices)==2:
                mentioned=[dataset,next(x for x in choices if x!=dataset)]
            if len(mentioned)!=2 or len(set(mentioned))!=2 or len(symbols)!=1:
                return clarify('请指定两张不同切片和一个基因。可用切片为 '+'、'.join(choices))
            args=dict(first=mentioned[0],second=mentioned[1],gene=symbols[0])
            try:
                validate('spatial_compare',args)
            except ValueError as exc:
                return clarify(str(exc))
            return dict(tool='spatial_compare',**args)
        if len(symbols)==1:
            return dict(tool='spatial_gene',dataset=dataset,gene=symbols[0])
        if symbols or re.search(r'空间分布|基因表达|空间表达|哪个基因|指定基因|表达图|空间自相关|moran|marker|gene expression',q,re.I) and not re.search(r'质控|每.{0,3}spot.{0,10}基因数',q,re.I):
            return clarify('请指定一个要查看空间表达的基因符号或 feature ID。')
        return dict(tool='spatial_qc',dataset=dataset)
    if re.search(r'sc[- ]?atac|单细胞.{0,8}atac|fastq|frip|tss.{0,3}富集|差异|differential|peak.call|重新.{0,3}调峰|片段周期',q,re.I):
        return clarify('当前单细胞工具支持表达矩阵质控、聚类和 marker 汇总；染色质工具支持已有峰的概况和重叠。该问题需要其他输入或分析工具。')
    if 'chip' in kinds:
        marks=re.findall(r'H[1-4]K[0-9]+(?:me[123]|ac)|CTCF',q,re.I)
        if any(mark.casefold()!=items['chip']['target'].casefold() for mark in marks):
            return clarify('当前 ChIP 峰集的靶标是 '+items['chip']['target']+'。请登记与问题靶标一致的峰集。')
    if kinds=={'atac','chip'}:
        if not re.search(r'重叠|求交|交集|共定位|相交|overlap|intersect|jaccard|落入|开放区',q,re.I):
            return clarify('请分别询问 ATAC 或 ChIP 的峰概况，或指定计算两者的区间重叠。')
        name='chromatin_overlap'
        args={k:items[k]['id'] for k in ('atac','chip')}
    elif len(kinds)==1:
        kind=next(iter(kinds))
        name=next(n for n in KINDS if KINDS[n]==(kind,))
        args={'dataset':items[kind]['id']}
    else:
        return clarify('请先指定要分析的单细胞矩阵或要比较的 ATAC、ChIP 峰集。')
    try:
        validate(name,args)
    except ValueError as e:
        return clarify(str(e))
    return dict(tool=name,**args)

def run(name,args,out):
    validate(name,args)
    items=registry()
    configs={}
    hashes={}
    inputs={k:items[k] for k in KINDS[name]}
    if name=='spatial_compare':
        inputs={key:sections(items)[args[key]] for key in ('first','second')}
    elif 'spatial' in inputs:
        inputs['spatial']=sections(items)[args['dataset']]
    for kind,entry in inputs.items():
        cfg=entry.copy()
        files=('matrix','features','barcodes') if kind=='singlecell' else ('peaks',)
        if kind in ('spatial','first','second'):
            files=('matrix_h5','positions')
            if name=='spatial_compare' and cfg.get('layers'):
                files+=('layers',)
        for key in files:
            path=(MANIFEST.parent/cfg[key]).resolve()
            if not path.is_file():
                raise ValueError('缺少演示文件，请在 workbench 下运行 python3 scripts/fetch_data.py，或检查个人数据清单。')
            sha=hashlib.sha256()
            with path.open('rb') as f:
                for chunk in iter(lambda:f.read(1024*1024),b''):
                    sha.update(chunk)
            digest=sha.hexdigest()
            expected=cfg.get('sha256',{}).get(key)
            if expected is not None and digest!=expected:
                raise ValueError('数据校验失败：'+kind+'/'+key)
            hashes[kind+'/'+key]=digest
            cfg[key]=str(path)
        configs[kind]=cfg
    out.mkdir(parents=True,exist_ok=True)
    if name in ('scrna_profile','spatial_gene','spatial_qc','spatial_compare'):
        kind=KINDS[name][0]
        configured=os.getenv('BIOAGENT_SC_PYTHON')
        candidates=[ROOT/'.venv-sc/bin/python',ROOT/'.venv-de/bin/python']
        configured=configured or os.getenv('BIOAGENT_DE_PYTHON')
        python=configured or next((str(p) for p in candidates if p.is_file()),sys.executable)
        env={k:v for k,v in os.environ.items() if k in ('PATH','HOME','LANG','LC_ALL','TMPDIR','SYSTEMROOT')}
        env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
        if name=='spatial_compare':
            if hashes['first/matrix_h5']==hashes['second/matrix_h5']:
                raise ValueError('两个切片使用了同一份表达矩阵')
            cfg=dict(sections=list(configs.values()),gene=args['gene'])
        else:
            cfg=configs[kind].copy()
        if name=='spatial_gene':
            cfg['gene']=args['gene']
        elif name=='spatial_qc':
            cfg.pop('gene',None)
        with tempfile.TemporaryDirectory() as cache:
            env['MPLCONFIGDIR']=cache
            proc=subprocess.run([python,'-B','-m','bioagent.'+kind,str(out.resolve())],
                                cwd=ROOT,env=env,input=json.dumps(cfg),text=True,capture_output=True)
        if proc.returncode:
            (out/'fit.log').write_text(proc.stderr)
            if kind=='spatial':
                detail=proc.stderr.strip().splitlines()[-1:] if proc.returncode==2 else []
                raise ValueError('空间计算失败。'+(' '.join(detail) if detail else '请查看作业目录 fit.log 并核对空间分析依赖。'))
            raise ValueError('单细胞计算失败，请查看作业目录 fit.log 并核对单细胞依赖和输入。')
        stats=json.loads(proc.stdout)
    elif name=='chromatin_overlap':
        stats=peaks.overlap(Path(configs['atac']['peaks']),Path(configs['chip']['peaks']),out)
    else:
        stats=peaks.profile(Path(next(iter(configs.values()))['peaks']),out)
    public_keys=('id','species','assembly','biosample','target','experiment','biological_replicates','output_type','donors')
    meta={k:{t:cfg[t] for t in public_keys if t in cfg} for k,cfg in configs.items()}
    result=dict(tool=name,datasets=meta,input_sha256=hashes,**stats)
    (out/'result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    return result

def explain(r):
    if r['tool']=='spatial_compare':
        lines=[f"{r['gene']} 空间表达比较"]
        for m in r['sections']:
            moran='不可计算' if m['moran_i'] is None else f"{m['moran_i']:.3f}"
            lines.append(f"{m['id']} 在 {m['detected_spots']:,}/{m['spots']:,} 个 spot 检出"
                         f"（{m['detection_pct']:.2f}%），平均 log1p(CP10k) 为 {m['mean_log1p_cp10k']:.3f}，Moran’s I 为 {moran}。")
        lines.append(f"第二张相对第一张，检出率变化 {r['delta_detection_pp']:+.2f} 个百分点，平均归一化表达变化 {r['delta_mean_log1p_cp10k']:+.3f}。")
        first,second=r['sections']
        if r['peak_layers']:
            x,y=r['peak_layers']
            if x==y:
                region='白质' if x=='WM' else x
                lines.append(f"两张切片的平均表达均在{region}最高，分别为 {first['layers'][x]['mean_log1p_cp10k']:.3f} 和 {second['layers'][y]['mean_log1p_cp10k']:.3f}。")
            else:
                lines.append(f"在共同标注区域中，平均表达最高的区域分别为 {x} 和 {y}。")
        if r['standardized_delta'] is not None:
            lines.append(f"按两片合并的共同分层占比加权后，均值差为 {r['standardized_delta']:+.3f}。")
        if r['delta_moran_i'] is not None and all(m['moran_i']>0 for m in r['sections']):
            lines.append(f"两片均呈正空间自相关，第二张 Moran’s I 变化 {r['delta_moran_i']:+.3f}。")
        lines.append(f"每点 UMI 中位数分别为 {first['median_umi']:g} 和 {second['median_umi']:g}，检出率可能受测序深度影响。")
        if r['serial_pair']:
            lines.append('两张切片来自同一供体的相邻位置。')
        lines.append('按各自空间网格独立汇总，未逐点配准，结论限于这两张切片。')
        return '\n'.join(lines)
    if r['tool'] in ('spatial_qc','spatial_gene'):
        text=(f"{r['datasets']['spatial']['id']} 的表达矩阵有 {r['matrix_spots']:,} 个条码，"
              f"坐标表有 {r['coordinate_spots']:,} 个位置。分析纳入 {r['spots']:,} 个组织内非零文库 spot，"
              f"每个 spot 的 UMI 中位数为 {r['median_umi']:g}，检出基因中位数为 {r['median_genes']:g}。")
        if r['tool']=='spatial_gene':
            text+=(f" {r['gene']} 在 {r['detected_spots']:,} 个 spot 中检出，共 {r['gene_umi']:,} 个 UMI。"
                   f"六邻接图有 {r['edges']:,} 条无向边。")
            if r['moran_i'] is None:
                text+='表达无变异或邻接边不足，无法计算 Moran I。'
            else:
                text+=f"归一化表达的 Moran I 为 {r['moran_i']:.3f}，描述这张切片的空间自相关。"
        return text
    if r['tool']=='scrna_profile':
        info=r['datasets']['singlecell']
        marker_rows=[]
        for label,examples in r.get('marker_examples',{}).items():
            if examples:
                markers='、'.join(f"{entry['marker']} {100*entry['fraction']:.0f}%" for entry in examples)
                marker_rows.append(f"簇 {label}（{r['clusters'][label]} 个细胞）：{markers}")
        detail=('\n各簇在预设 marker 面板中检出率最高的两项（簇内阳性细胞占比）：\n'+'\n'.join(marker_rows)) if marker_rows else ''
        return (f"{info['id']} 共 {r['cells']:,} 个条码，通过质控 {r['retained']:,} 个。"
                f"过滤前每个条码的 UMI 中位数为 {r['median_umi']:g}，检出基因中位数为 {r['median_genes']:g}，"
                f"线粒体 UMI 占比中位数为 {r['median_mt_pct']:.2f}%。"
                f"使用 {r['variable_genes']} 个变异基因、{r['pcs']} 个主成分，按设定的 K 值得到 {len(r['clusters'])} 个探索性簇。"
                "可用 cluster_markers.tsv 的多标记检出率和表达量复核细胞身份。"+detail)
    if r['tool']=='chromatin_overlap':
        a,b=r['datasets']['atac'],r['datasets']['chip']
        return (f"{a['biosample']}（{a['assembly']}）中，{r['atac_hits']:,}/{r['atac_peaks']:,} 个 ATAC 峰"
                f"（{100*r['atac_hits']/r['atac_peaks']:.2f}%）与 {b['target']} ChIP 峰相交；"
                f"从 ChIP 侧看，{r['chip_hits']:,}/{r['chip_peaks']:,} 个峰（{100*r['chip_hits']/r['chip_peaks']:.2f}%）落入至少一个 ATAC 峰。"
                f"共有 {r['shared_bp']:,} bp 重叠，碱基 Jaccard 为 {r['jaccard']:.4f}。这衡量两套峰的空间共定位，因果调控需要独立证据。")
    cfg=next(iter(r['datasets'].values()))
    signal='' if r['median_signal'] is None else f"文件内 signalValue 中位数为 {r['median_signal']:.2f}。"
    return (f"{cfg['id']}（{cfg['biosample']}，{cfg.get('target','ATAC')}，{cfg['assembly']}）含 {r['peaks']:,} 个峰，"
            f"分布在 {r['contigs']} 条参考序列上，峰宽中位数 {r['median_width_bp']:g} bp，"
            f"合并区间共覆盖 {r['union_bp']:,} bp。"+signal)
