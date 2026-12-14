"""Descriptive tools for a selection from one public search."""
from collections import Counter, OrderedDict
import csv
import gzip
import hashlib
import io
import math
import re
import secrets
import statistics
import threading
import time
import zlib

from . import analysis, databases
from .transport import write_json

TOOLS = {'geo':'研究与样本概览', 'sra':'测序运行统计', 'pubmed':'文献分布与主题词',
         'GSE18508':'本地 7 样本计数质控', 'GSE52778':'在线 FPKM 矩阵概览'}


class Searches:
    """Short-lived, bounded server snapshots. The browser submits IDs, never records or URLs."""
    def __init__(self):
        self.cache = OrderedDict()
        self.lock = threading.Lock()

    def remember(self, result):
        if result['source'] not in ('geo','sra','pubmed') or not result['records']:
            return result
        token = secrets.token_hex(16)
        with self.lock:
            self.cache[token] = (time.monotonic(),result)
            while len(self.cache)>12:
                self.cache.popitem(last=False)
        return dict(result, ticket=token)

    def select(self, data):
        if set(data) != {'ticket','ids','action'} or not isinstance(data['ticket'],str):
            raise ValueError('请从查询结果中选择数据。')
        with self.lock:
            created,result = self.cache.get(data['ticket'],(0,None))
        if result is None or time.monotonic()-created>1800:
            raise ValueError('查询已过期，请重新查询并选择条目。')
        ids, action = data['ids'],data['action']
        if (not isinstance(ids,list) or not 1<=len(ids)<=databases.LIMIT or
                not all(isinstance(uid,str) for uid in ids) or len(set(ids))!=len(ids)):
            raise ValueError('请选择不重复的条目。')
        rows=[r for r in result['records'] if r['id'] in ids]
        if len(rows)!=len(ids):
            raise ValueError('条目与本次查询不匹配。')
        source = result['source']
        if action=='matrix' and source=='geo' and len(ids)==1 and ids[0] in ('GSE18508','GSE52778'):
            tool = ids[0]
        elif action=='overview':
            tool = source
        else:
            raise ValueError('当前选择不支持此分析。')
        return dict(result,records=rows,operation=tool)


def title(selected):
    ids='、'.join(r['id'] for r in selected['records'])
    return f"{selected['database']} · {TOOLS[selected['operation']]}（{ids}）"


def distribution(values):
    return dict(Counter(v or '未标注' for v in values).most_common())


def describe(counts):
    return '、'.join(f'{k}（{v}）' for k,v in list(counts.items())[:8]) or '无可用信息'


def table(out, name, rows):
    def safe(value):
        text=str(value if value is not None else '')
        return "'"+text if re.match(r'\s*[=+@-]',text) else text
    with (out/name).open('w',newline='',encoding='utf-8-sig') as handle:
        writer=csv.writer(handle)
        writer.writerow(rows[0].keys())
        for row in rows:
            writer.writerow([safe(row[k]) for k in rows[0]])


def overview(source, rows, out):
    count=len(rows)
    if source=='geo':
        samples=[dict(series=r['id'],**s) for r in rows for s in r['samples']]
        if samples:
            table(out,'samples.csv',samples)
        unique=len({s['id'] for s in samples})
        species=distribution(r['organism'] for r in rows)
        methods=distribution(r['technology'] for r in rows)
        info=dict(organisms=species,technologies=methods,distinct_linked_samples=unique)
        detail='\n'.join(f"{r['id']} · {r['name']} · 样本数 {r['count'] if r['count'] not in ('',None) else '未标注'}" for r in rows)
        text=(f"共选择 {count} 条 GEO 记录，返回的样本列表中有 {unique} 个不同的 GSM 编号。\n"
              f"物种分布为 {describe(species)}。研究类型为 {describe(methods)}。\n{detail}\n"
              "以上统计来自研究记录。列表可能不完整，样本编号数不能直接视为独立生物学重复数。未读取表达矩阵。")
    elif source=='sra':
        runs={run['id']:dict(experiment=r['experiment'],**run) for r in rows for run in r['runs']}
        if runs:
            table(out,'runs.csv',list(runs.values()))
        spots=sum(run['spots'] for run in runs.values())
        bases=sum(run['bases'] for run in runs.values())
        methods=distribution(r['strategy'] for r in rows)
        platforms=distribution(r['platform'] for r in rows)
        info=dict(runs=len(runs),spots=spots,bases=bases,strategies=methods,platforms=platforms)
        text=(f"已汇总 {count} 条记录，去重后有 {len(runs)} 个测序运行。\n"
              f"按记录统计，测序策略为 {describe(methods)}，平台为 {describe(platforms)}。\n"
              + (f"运行表共报告 {spots:,} 个 spots、{bases:,} 个碱基。" if runs else "没有可用的运行统计。")
              + (f"平均每个 spot 有 {bases/spots:,.1f} 个碱基。" if spots else "")
              + "\n一个 spot 可包含多条 reads。此处只统计运行信息，未读取原始序列或评估碱基质量。")
    else:
        years=distribution(r['year'] for r in rows)
        journals=distribution(r['journal'] for r in rows)
        stop=set('the and for with from this are that into using through between during study analysis novel based via its not has their have was new role can'.split())
        words=Counter()
        for r in rows:
            words.update(sorted(set(re.findall(r'[a-z][a-z0-9-]{2,}',r['name'].lower()))-stop))
        terms=dict(words.most_common(10))
        abstracts=sum(bool(r['summary']) for r in rows)
        info=dict(years=years,journals=journals,title_document_frequency=terms,abstracts=abstracts)
        text=(f"选中 {count} 篇文献，其中 {abstracts} 篇有摘要。\n发表年份分布为 {describe(years)}。\n"
              f"期刊分布为 {describe(journals)}。\n英文标题词及出现篇数为 {describe(terms)}。\n"
              "同一标题内重复的词只计一次。统计仅涵盖选中文献，不能据此推断整个领域的趋势。")
        table(out,'references.csv',[{k:r[k] for k in ('id','name','year','journal','authors','doi','url')} for r in rows])
    return text,info


def fpkm(out):
    url=databases.geo_directory('GSE52778')+databases.MATRIX
    raw,_=databases.fetch(url,raw_limit=8*1024*1024)
    try:
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
            content=stream.read(48*1024*1024+1)
        if len(content)>48*1024*1024:
            raise ValueError('矩阵超出本地读取上限。')
        lines=io.StringIO(content.decode('utf-8'))
        header=lines.readline().split()
        names=header[-16:]
        if len(set(names))!=16 or not all(re.fullmatch(r'(Dex|Alb|Untreated|Alb_Dex)_LL[0-9]+',s) for s in names):
            raise ValueError('GEO 矩阵列发生变化，请检查官方文件。')
        sums=[0.0]*16
        positive=[0]*16
        count=0
        for line in lines:
            fields=line.split()
            if not fields:
                continue
            if len(fields)!=len(header):
                raise ValueError('表达矩阵列数异常。')
            for i,value in enumerate(fields[-16:]):
                x=float(value)
                if not math.isfinite(x) or x<0:
                    raise ValueError('表达量存在缺失或异常值。')
                sums[i]+=x
                positive[i]+=x>0
            count+=1
        if count==0:
            raise ValueError('未读取到有效表达行。')
    except (EOFError, OSError, zlib.error, UnicodeError) as exc:
        raise ValueError('无法读取 GEO 压缩矩阵，请稍后重试。') from exc
    stats=[dict(sample=s,positive_rows=positive[i],mean_fpkm=round(sums[i]/count,5)) for i,s in enumerate(names)]
    table(out,'sample_fpkm.csv',stats)
    text=(f"从 GEO 在线读取 GSE52778 的 {len(names)} 个样本，共 {count:,} 个表达行。\n"
          f"各样本 FPKM 大于 0 的行数范围为 {min(positive):,} 至 {max(positive):,}，中位数为 {statistics.median(positive):,.1f}。\n"
          "样本均值包含零值。FPKM 是标准化表达量，未作为原始计数进行差异检验。")
    return text,dict(url=url,sha256=hashlib.sha256(raw).hexdigest(),rows=count,samples=stats)


def analyze(selected, info, out):
    out.mkdir(parents=True,exist_ok=True)
    tool=selected['operation']
    try:
        if tool=='GSE18508':
            result=analysis.run('rnaseq_qc',dict(dataset=tool),out)
            answer="使用项目自带的 pasilla 7 样本计数子集，未下载整个 GEO 研究。\n"+analysis.render(result)
            info['samples']=result['samples']
        elif tool=='GSE52778':
            answer,result=fpkm(out)
        else:
            answer,result=overview(tool,selected['records'],out)
    except databases.LookupFailure as exc:
        raise ValueError(str(exc)) from exc
    write_json(out/'result.json',dict(selection=selected,statistics=result,answer=answer))
    info.update(answer=answer,tool='database_'+tool,status='done')
