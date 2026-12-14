"""Local bulk RNA-seq count matrices. No cloud or public-data fallback."""
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import tempfile

from . import de
from .transport import write_json

LIMIT = 32 * 1024 * 1024
MAX_CELLS = 4_000_000
ROLES = {'control':'对照组', 'treated':'处理组', '':'未分组'}
INTEGER = re.compile(r'[0-9]{1,10}')
SAFE_ID = re.compile(r'[\w][\w.:|+\- ]{0,127}')


def rows(text):
    if not isinstance(text, str) or not text.strip():
        raise ValueError('文件为空，请选择 UTF-8 编码的 CSV 或 TSV 文件。')
    if len(text.encode('utf8')) > LIMIT:
        raise ValueError('矩阵超过 32 MB，请缩小后再试。')
    stream = io.StringIO(text.removeprefix('\ufeff'), newline='')
    header = stream.readline()
    stream.seek(0)
    reader = csv.reader(stream, delimiter='\t' if '\t' in header else ',', strict=True)
    try:
        for row in reader:
            if row:
                yield reader.line_num, [s.strip() for s in row]
    except csv.Error:
        raise ValueError(f'第 {reader.line_num} 行无法解析，请核对引号和分隔符。') from None


def inspect(text, name, targets=(), canonical=None):
    if (not isinstance(name, str) or not re.fullmatch(r'[^/\\\x00-\x1f]{1,180}\.(csv|tsv|txt)', name, re.I)):
        raise ValueError('请选择 CSV、TSV 或 TXT 格式的基因计数矩阵。')
    it = rows(text)
    _, header = next(it, (0, []))
    ids = header[1:]
    if not 1 <= len(ids) <= 200:
        raise ValueError('首行应包含基因列和 1 至 200 个样本名，请用逗号或制表符分隔。')
    if any(not SAFE_ID.fullmatch(s) for s in ids) or len(set(ids)) != len(ids):
        raise ValueError('样本名为空、重复或含特殊字符。请用字母、数字或下划线开头，长度不超过 128。')
    if any(re.search(r'(?i)(?<![a-z])(?:tpm|fpkm|rpkm|cpm)(?![a-z])', s) for s in header):
        raise ValueError('检测到标准化表达量标记，请使用原始整数计数矩阵。')
    size = [0]*len(ids)
    detected = [0]*len(ids)
    seen, preview, hits = set(), [], {}
    if canonical:
        canonical.writerow(['gene_id', *ids])
    for n,row in it:
        if len(row) != len(header):
            raise ValueError(f'第 {n} 行有 {len(row)} 列，应为 {len(header)} 列。')
        gene = row[0]
        if not SAFE_ID.fullmatch(gene):
            raise ValueError(f'第 {n} 行基因 ID 为空或含特殊字符，请核对第一列。')
        if gene in seen:
            raise ValueError(f'第 {n} 行基因 ID 重复（{gene}），请先核实并整理重复条目。')
        seen.add(gene)
        if len(seen)>100000 or len(seen)*len(ids)>MAX_CELLS:
            raise ValueError('最多支持 10 万个基因和 400 万个计数值。')
        values = []
        for i,raw in enumerate(row[1:]):
            if not INTEGER.fullmatch(raw) or int(raw)>2147483647:
                raise ValueError(f'第 {n} 行样本 {ids[i]} 需要非负整数原始计数，请检查缺失、小数或负数。')
            count = int(raw)
            size[i] += count
            detected[i] += count>0
            values.append(count)
        if canonical:
            canonical.writerow([gene, *values])
        if len(preview)<3:
            preview.append([gene, *values[:5]])
        if gene.casefold() in targets:
            hits[gene] = values
    if not seen:
        raise ValueError('首行下方没有基因计数，请检查输入。')
    meta = dict(name=name, samples=ids, genes=len(seen), preview=preview,
                totals=size, detected=detected, sha256=hashlib.sha256(text.encode('utf8')).hexdigest())
    return meta, hits


def parse_groups(text, ids):
    if not isinstance(ids, list) or not 1<=len(ids)<=200 or not all(isinstance(s,str) for s in ids):
        raise ValueError('需要先读取计数矩阵。')
    if not isinstance(text,str) or len(text.encode('utf8'))>1024*1024:
        raise ValueError('分组文件上限为 1 MB。')
    it = rows(text)
    _, header = next(it, (0, []))
    if len(header)!=2 or header[0].lower() not in ('sample','sample_id','样本','样本名') or header[1].lower() not in ('condition','group','分组','组别'):
        raise ValueError('分组表需要两列，表头请用 sample,condition。')
    mapping = {}
    for n,row in it:
        if len(row)!=2 or not all(row) or not SAFE_ID.fullmatch(row[1]):
            raise ValueError(f'分组表第 {n} 行需要样本名和有效的组名。')
        if row[0] in mapping:
            raise ValueError(f'分组表第 {n} 行样本重复。')
        if len(mapping)>=len(ids):
            raise ValueError('分组表的样本数量超过了计数矩阵。')
        mapping[row[0]]=row[1]
    if set(mapping)!=set(ids):
        raise ValueError('分组表的样本名与计数矩阵不完全一致，请核对拼写、缺失和多余样本。')
    if len(set(mapping.values()))!=2:
        raise ValueError('分组表需包含两组样本。只做质控时可以跳过分组。')
    return [mapping[s] for s in ids]


def attach(state, info, data):
    if not isinstance(data,dict) or info['parent'] or set(data)-{'id','name','text','conditions','independent'}:
        raise ValueError('请重新选择上传数据。')
    source = data.get('id')
    if source is not None:
        if not isinstance(source,str) or not re.fullmatch('[a-f0-9]{32}',source) or 'text' in data or 'name' in data:
            raise ValueError('无效的数据记录。')
        root = state/source
        if not (root/'counts.input').is_file() or not (root/'info.json').is_file():
            raise ValueError('找不到原始计数文件，请重新上传。')
        meta = json.loads((root/'info.json').read_text())['upload']
    else:
        meta,_ = inspect(data.get('text'), data.get('name'))
        meta['id'] = info['id']
    roles = data.get('conditions', {})
    independent = data.get('independent', False)
    if (not isinstance(roles,dict) or set(roles)-set(meta['samples']) or type(independent)!=bool
            or any(not isinstance(r,str) or r not in ROLES for r in roles.values())):
        raise ValueError('请检查分组和样本名称。')
    info['upload'] = dict(meta,conditions={s:roles.get(s,'') for s in meta['samples']},independent=independent)


def route(q, meta):
    if re.search(r'GSE\d+|(?<![a-z])GO(?![a-z])|富集|KEGG|单细胞|空间|ATAC|ChIP|配对|批次|FASTQ|TPM|FPKM|PCA|聚类|火山图|热图|生存分析',q,re.I):
        raise ValueError('当前使用上传的 bulk RNA-seq 计数。可询问样本质控、单基因表达或两独立组差异表达。其他任务请先切换数据或分析方式。')
    if re.search(r'差异|显著|上调|下调|\bDEGs?\b|DESeq|FDR|padj|校正.*[pP]', q, re.I):
        roles = list(meta['conditions'].values())
        if '' in roles or min(roles.count('control'),roles.count('treated'))<2:
            raise ValueError('差异分析需要所有样本完成分组，且每组至少 2 个独立生物学重复。请编辑分组或先进行样本质控。')
        if not meta['independent']:
            raise ValueError('请在分组设置中确认独立重复与两组设计。如有配对或需控制批次，请先做描述性分析。')
        if min(meta['totals'])==0:
            raise ValueError('存在计数和为零的样本，无法进行差异分析。请先核对样本质控。')
        if re.search(r'对照组?\s*(相对|相比|比|相较|vs\.?|/|对比)\s*处理',q,re.I):
            raise ValueError('当前方向固定为处理组相对对照组，反向比较请先交换分组。')
        alpha=.05
        if re.search(r'FDR|padj|校正.*[pP]',q,re.I):
            match=re.search(r'(?:FDR|padj|校正后?\s*p\s*值?)\s*(?:阈值)?\s*(?:为|设为|低于|小于|<|≤|=)?\s*(\d*\.?\d+)\s*(%?)',q,re.I)
            if match:
                alpha=float(match[1])/(100 if match[2] else 1)
                if not 0<alpha<1 or re.match(r'[eE][+-]?\d',q[match.end():]):
                    raise ValueError('FDR 需要在 0 和 1 之间，例如 FDR < 0.05。')
            elif re.search(r'[=<>≤≥%\d]',q):
                raise ValueError('请使用 FDR < 0.05 这样的格式指定阈值。')
        return 'rnaseq_de',alpha
    if re.search(r'质控|质量|文库|检测到|检出|分组|计数和|测序深度|(?<![a-z])qc(?![a-z])|多少个?基因|多少个?样本',q,re.I):
        return 'rnaseq_qc',None
    if re.search(r'表达|比较|计数|查看|基因|CPM|counts?',q,re.I):
        return 'gene_effect',None
    raise ValueError('试试“汇总每个样本的文库大小和检出基因数”，或指定一个基因查看表达。')


def table(path, records):
    with path.open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=list(records[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(records)


def fit_note(out):
    log = out / 'fit.log'
    if log.is_file() and 'mean-based dispersion trend' in log.read_text(errors='replace'):
        return '拟合提示：离散度趋势曲线未收敛，PyDESeq2 已改用均值法估计离散度趋势。'
    return ''


def analyze(state, info, out):
    meta=info['upload']
    q=info['question']
    tool,alpha=route(q,meta)
    info['tool']=tool
    text=(state/meta['id']/'counts.input').read_bytes().decode('utf8')
    if hashlib.sha256(text.encode('utf8')).hexdigest()!=meta['sha256']:
        raise ValueError('计数文件校验失败，请重新上传。')
    ids=meta['samples']
    roles=[meta['conditions'][s] for s in ids]
    summary=dict(tool=tool, dataset='uploaded', n_input=meta['genes'],n_samples=len(ids))
    if tool=='rnaseq_de':
        with tempfile.TemporaryDirectory(dir=out.parent) as temp:
            matrix=Path(temp)/'counts.tsv'
            with matrix.open('w',newline='',encoding='utf8') as f:
                inspect(text, meta['name'], canonical=csv.writer(f,delimiter='\t'))
            summary=de.run_uploaded(matrix,roles,alpha,out)
        answer=(f"处理组 {roles.count('treated')} 个样本，对照组 {roles.count('control')} 个样本。"
                f"以对照组为基准，PyDESeq2 在 {summary['n_input']:,} 个基因中为 {summary['n_adjusted']:,} 个计算了调整 P 值。\n"
                f"按 FDR < {alpha:g}，处理组有 {summary['up']:,} 个基因上调，{summary['down']:,} 个下调。"
                "正的 log2FC 表示处理组表达更高。模型只考虑组别，未校正批次或配对。")
        note = fit_note(out)
        if note:
            summary['fit_note'] = note
            answer += '\n' + note
        info['top']=summary['top']
        info['metrics']=[['有调整 P 值',summary['n_adjusted']],['上调',summary['up']],['下调',summary['down']]]
    elif tool=='rnaseq_qc':
        samples=[dict(sample=s,condition=ROLES[r],gene_count_sum=n,detected_genes=d,
                      zero_percent=round(100*(1-d/meta['genes']),2))
                 for s,r,n,d in zip(ids,roles,meta['totals'],meta['detected'])]
        table(out/'sample_qc.tsv',samples)
        summary.update(samples=samples)
        info['qc']=samples
        info['metrics']=[['样本',len(ids)],['基因',meta['genes']],['零计数样本',meta['totals'].count(0)]]
        def span(values):
            low, high = min(values), max(values)
            return f'{low:,} 至 {high:,}' if low != high else f'{low:,}'
        answer=(f"各样本计数和为 {span(meta['totals'])}，"
                f"检出 {span(meta['detected'])} 个基因。检出指原始计数大于零。"
                "\n计数和仅统计矩阵内的基因，不能据此评估原始 reads 的比对率或测序质量。")
        if 0 in meta['totals']:
            answer+='\n请检查零计数样本，当前无法进行差异分析。'
    else:
        tokens={s.casefold().strip('.:') for s in re.findall(r'[a-zA-Z0-9_][a-zA-Z0-9_.:|+\-]*',q)}
        tokens.update(s.strip().casefold() for s in re.findall(r'[“"‘](.+?)[”"’]',q))
        _,hits=inspect(text,meta['name'],tokens)
        if len(hits)!=1:
            raise ValueError('请提供一个在矩阵第一列中唯一匹配的基因 ID，例如“'+meta['preview'][0][0]+'”。')
        gene,values=next(iter(hits.items()))
        samples=[dict(sample=s,condition=ROLES[r],count=v,cpm=round(v*1e6/n,4) if n else None)
                 for s,r,n,v in zip(ids,roles,meta['totals'],values)]
        table(out/'gene_expression.tsv',samples)
        summary.update(gene=gene,samples=samples)
        info['expression']=samples
        answer=f"{gene} 在 {sum(v>0 for v in values)}/{len(ids)} 个样本中检出。CPM 为该基因计数占该样本总计数的百万分比。"
        if '' not in roles and set(roles)=={'control','treated'} and all(meta['totals']):
            means={r:sum(x['cpm'] for x,k in zip(samples,roles) if k==r)/roles.count(r) for r in set(roles)}
            summary['mean_cpm']=means
            answer+=f"\n处理组平均 CPM 为 {means['treated']:,.2f}，对照组为 {means['control']:,.2f}。"
        answer+='\n仅作描述性比较，未进行显著性检验。'
    summary.update(input_sha256=meta['sha256'], filename=meta['name'],conditions=meta['conditions'],
                   independent_confirmed=meta['independent'],question=q)
    write_json(out/'result.json',summary)
    info.update(answer=answer,status='done')
