"""Directional GO BP over-representation analysis of the saved pasilla DE fit."""
import csv
from functools import lru_cache
import gzip
import hashlib
import json
from math import comb
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DE_TABLE = ROOT / 'examples/pasilla-de/differential_expression.tsv'
INDEX = ROOT / 'data/flybase_bp_20250722.json.gz'
DE_SHA = '1507b67e68569653cd73dafd3a41ea9c37ff5cd6d1e9cc075999d92679e47ccd'
INDEX_SHA = '9cd4be6d200a60905139d1efb1003be10a1f39a81732d154d31bbdff3225573c'
NAME = 'go_bp_enrichment'
SCHEMA = {'type':'custom', 'name':NAME, 'description':'Test GO Biological Process enrichment in up/down genes from the saved GSE18508 treated/untreated DE fit at gene FDR 0.05.',
          'input_schema':{'type':'object','properties':{'dataset':{'type':'string','enum':['GSE18508']}, 'direction':{'type':'string','enum':['both','up','down']}}, 'required':['dataset'], 'additionalProperties':False}}

def validate(args):
    if not isinstance(args, dict) or set(args) - {'dataset', 'direction'} or args.get('dataset') != 'GSE18508':
        raise ValueError('GO BP 工具需要 GSE18508 已保存的差异表达结果')
    direction = args.get('direction', 'both')
    if direction not in ('both', 'up', 'down'):
        raise ValueError('direction 应为 both、up 或 down')
    return {'dataset':'GSE18508', 'direction':direction}

def candidate_plan(question):
    if not re.search(r'富集|生物过程|生物学过程|gene ontology|biological process|\bGO\b|GO分析', question, re.I):
        return None
    if any(x != 'GSE18508' for x in re.findall(r'GSE\d+', question.upper())):
        return None
    up = bool(re.search(r'上调|upregulated|up-regulated', question, re.I))
    down = bool(re.search(r'下调|downregulated|down-regulated', question, re.I))
    direction = 'both' if up == down or '上下调' in question else ('up' if up else 'down')
    return {'tool':NAME, 'dataset':'GSE18508', 'direction':direction}

@lru_cache(maxsize=8192)
def upper_tail(N, K, n, k):
    """Exact integer hypergeometric tail, rounded only for the final ratio."""
    if k <= max(0, n - (N - K)):
        return 1.0
    highest = min(n, K)
    weight = comb(K, k) * comb(N - K, n - k)
    total = weight
    for i in range(k, highest):
        weight = weight * (K-i) * (n-i) // ((i+1) * (N-K-n+i+1))
        total += weight
    return total / comb(N, n)

def enrich(terms, target, background):
    rows = []
    for go_id, (label, gene_ids) in terms.items():
        members = background.intersection(gene_ids)
        if not 10 <= len(members) <= 500:
            continue
        overlap = sorted(members & target)
        k, K, n, N = len(overlap), len(members), len(target), len(background)
        expected = n * K / N
        rows.append(dict(go_id=go_id, term=label, hits=k, term_background=K, list_size=n,
                         universe=N, expected=expected, fold=k/expected, p=upper_tail(N,K,n,k), genes=overlap))
    rows.sort(key=lambda r:(r['p'], r['go_id']))
    q = 1.0
    for rank in range(len(rows), 0, -1):
        row = rows[rank - 1]
        q = min(q, row['p'] * len(rows) / rank)
        row['q'] = q
    return rows

def representative_terms(significant, max_terms=4):
    """Select in p-value order, skipping strong overlap with any previous example."""
    selected = []
    hit_sets = []
    for row in significant:
        hits = set(row['genes'])
        if any(len(hits & prev) / min(len(hits), len(prev)) >= 0.60 for prev in hit_sets):
            continue
        hit_sets.append(hits)
        selected.append({k:row[k] for k in ('go_id','term','hits','term_background','expected','fold','q')})
        if len(selected) == max_terms:
            break
    return selected

def run(args, out):
    params = validate(args)
    raw = gzip.decompress(INDEX.read_bytes())
    if hashlib.sha256(raw).hexdigest() != INDEX_SHA or hashlib.sha256(DE_TABLE.read_bytes()).hexdigest() != DE_SHA:
        raise ValueError('GO 注释或来源差异表达表校验失败')
    index = json.loads(raw)
    with DE_TABLE.open() as src:
        eligible = {r['gene_id']:r for r in csv.DictReader(src, delimiter='\t') if r['padj'] != 'NA'}
    background = set(eligible).intersection(index['symbols'])
    out.mkdir(parents=True, exist_ok=True)
    groups = {}
    with (out/'gene_mapping.tsv').open('w') as dest:
        dest.write('gene_id\tsymbol\tdirection\thas_bp\n')
        for gene, row in eligible.items():
            dest.write(f"{gene}\t{index['symbols'].get(gene,'')}\t{row['direction']}\t{int(gene in background)}\n")
    directions = ('up','down') if params['direction']=='both' else (params['direction'],)
    for direction in directions:
        selected = {g for g, row in eligible.items() if row['direction'] == direction}
        mapped = selected & background
        rows = enrich(index['terms'], mapped, background)
        with (out/f'{direction}.tsv').open('w', newline='') as dest:
            writer = csv.DictWriter(dest, ['go_id','term','hits','list_size','term_background','universe','expected','fold','p','q','genes','symbols'], delimiter='\t')
            writer.writeheader()
            for row in rows:
                writer.writerow(dict(row, genes='|'.join(row['genes']), symbols='|'.join(index['symbols'][g] for g in row['genes'])))
        positive = [r for r in rows if r['q'] < 0.05]
        examples = representative_terms(positive)
        groups[direction] = dict(selected=len(selected), mapped=len(mapped), tested=len(rows), significant=len(positive), examples=examples)
    result = dict(tool=NAME, dataset='GSE18508', contrast='pasilla knockdown / untreated', de_fdr=0.05, go_fdr=0.05,
                  release=index['release'], de_sha256=DE_SHA, annotation_sha256=INDEX_SHA, background_eligible=len(eligible),
                  background_mapped=len(background), term_size=[10,500], groups=groups)
    (out/'result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    return result

# Display translations for the representative terms in the frozen pasilla analysis.
TERM_ZH = {
    'GO:0019991':'隔膜连接组装', 'GO:0019319':'己糖生物合成',
    'GO:0007155':'细胞黏附', 'GO:0009888':'组织发育',
    'GO:0002376':'免疫系统过程', 'GO:0008284':'细胞群体增殖的正调控',
    'GO:0006040':'氨基糖代谢', 'GO:1901700':'对含氧化合物的响应',
}

def explain(result):
    lines = [f"以敲低 pasilla 相对对照组的差异基因为输入。{result['background_eligible']:,} 个有调整 P 值的基因中，{result['background_mapped']:,} 个具有 GO 生物过程注释，作为检验背景。"]
    for direction, group in result['groups'].items():
        label = '上调' if direction=='up' else '下调'
        lines.append(f"{label}组有 {group['mapped']}/{group['selected']} 个基因纳入检验，{group['tested']:,} 个条目中有 {group['significant']} 个达到 GO FDR < 0.05。")
        for row in group['examples']:
            term = TERM_ZH.get(row['go_id'], row['term'])
            lines.append(f"  {term}（{row['go_id']}）：命中 {row['hits']} 个，期望 {row['expected']:.1f} 个，富集 {row['fold']:.2f} 倍，q={row['q']:.3g}。")
    lines.append('富集倍数表示该类注释在差异基因中的比例相对背景的倍数。相关条目可能共享基因。过程活性需要功能实验验证。')
    return '\n'.join(lines)
