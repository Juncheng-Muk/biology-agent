"""Retrospective avGFP double-substitution ranking on published measurements."""
import csv
import gzip
import hashlib
import heapq
from itertools import combinations
import io
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean

DATA = Path(__file__).resolve().parents[1] / 'data/gfp'
TOKEN = re.compile(r'S([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])')
RIDGE = 5.0

def holdout(positions):
    key = ','.join(map(str, sorted(positions)))
    return int(hashlib.sha256(key.encode()).hexdigest()[:8], 16) % 5 == 0

def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    result = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        for k in order[i:j]:
            result[k] = (i+j-1)/2
        i = j
    return result

def correlation(a,b):
    x, y = ranks(a), ranks(b)
    center = (len(x)-1)/2
    den = math.sqrt(sum((v-center)**2 for v in x)*sum((v-center)**2 for v in y))
    return sum((v-center)*(w-center) for v,w in zip(x,y))/den if den else None

def run(out, propose=False, limit=10):
    raw = gzip.decompress((DATA/'amino_acid_genotypes_to_brightness.tsv.gz').read_bytes())
    source = json.loads((DATA/'source.json').read_text())
    digest = hashlib.sha256(raw).hexdigest()
    if digest != source['uncompressed_sha256']:
        raise ValueError('avGFP 实测数据校验失败')
    train, test, seen = [], [], set()
    for row in csv.DictReader(io.StringIO(raw.decode()),delimiter='\t'):
        tokens = row['aaMutations'].split(':')
        parsed = [TOKEN.fullmatch(t) for t in tokens]
        if len(tokens) not in (1,2) or not all(parsed):
            continue
        positions = [int(m[2]) for m in parsed]
        if len(set(positions)) != len(positions):
            continue
        variant = tuple(sorted(tokens))
        if variant in seen:
            raise ValueError('重复氨基酸基因型')
        seen.add(variant)
        y = float(row['medianBrightness'])
        if not math.isfinite(y):
            raise ValueError('无效荧光标签')
        dest = test if len(tokens)==2 and holdout(positions) else train
        dest.append((variant,y))
    # Ridge regression with an unpenalized intercept, sparse substitution indicators and
    # a double-mutant indicator. All coefficients and the baseline use training rows only.
    groups = defaultdict(list)
    for i,(variant,_) in enumerate(train):
        for t in variant:
            groups[t].append(i)
        if len(variant)==2:
            groups['double'].append(i)
    labels = [y for _,y in train]
    intercept = mean(labels)
    residual = [y-intercept for y in labels]
    coeff = {key:0.0 for key in groups}
    for iteration in range(300):
        delta = mean(residual)
        intercept += delta
        residual = [v-delta for v in residual]
        change = abs(delta)
        for key,ids in groups.items():
            delta = (sum(residual[i] for i in ids)-RIDGE*coeff[key])/(len(ids)+RIDGE)
            coeff[key] += delta
            change = max(change,abs(delta))
            for i in ids:
                residual[i] -= delta
        if change < 1e-7:
            break
    ranking = []
    for variant, y in test:
        pred = intercept + coeff['double'] + sum(coeff.get(t,0) for t in variant)
        ranking.append((':'.join(variant),pred,y))
    ranking.sort(key=lambda row:(-row[1],row[0]))
    base = mean(y for v,y in train if len(v)==2)
    with (out/'heldout_ranking.tsv').open('w',newline='') as f:
        writer = csv.writer(f,delimiter='\t')
        writer.writerow(['source_variant_id','predicted_log_brightness','measured_log_brightness'])
        writer.writerows(ranking)
    predicted = [p for _,p,_ in ranking]
    observed = [y for _,_,y in ranking]
    result = dict(tool='gfp_design_review', dataset='avGFP',source=source['dataset'],input_sha256=digest,
                train=len(train),train_singles=sum(len(v)==1 for v,y in train),test=len(test),
                test_with_unseen_substitution=sum(any(t not in coeff for t in v) for v,y in test),
                ridge=RIDGE,iterations=iteration+1,spearman=correlation(predicted,observed),
                rmse=math.sqrt(mean((p-y)**2 for p,y in zip(predicted,observed))),
                baseline_rmse=math.sqrt(mean((base-y)**2 for y in observed)),
                top10_measured_mean=mean(observed[:10]),pool_measured_mean=mean(observed),
                method='固定惩罚的加性岭回归；双替换按位点对哈希留出，单替换进入训练。训练双替换均值为常数基线。',
                scope='仅回顾性评估已测量的 avGFP 双替换，位点可在训练与测试中分别出现。')

    if propose:
        # Search pairs of individually measured substitutions. Exclude every measured
        # double genotype, including the held-out benchmark; use no test label to rank.
        singles = sorted(v[0] for v,_ in train if len(v)==1)
        positions = {t:int(TOKEN.fullmatch(t)[2]) for t in singles}
        considered = 0
        def candidates():
            nonlocal considered
            for a,b in combinations(singles,2):
                if positions[a]==positions[b] or (a,b) in seen:
                    continue
                considered += 1
                yield (-(intercept+coeff['double']+coeff[a]+coeff[b]),a,b)
        best=heapq.nsmallest(limit,candidates())
        proposals=[dict(source_variant_id=a+':'+b,predicted_log_brightness=-score)
                   for score,a,b in best]
        with (out/'proposals.tsv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=['source_variant_id','predicted_log_brightness'],delimiter='\t')
            writer.writeheader()
            writer.writerows(proposals)
        result.update(tool='gfp_design_propose',considered=considered,proposals=proposals,
                      proposal_scope='精确双替换基因型未收录于该公开表；单个替换均有训练集单替换记录。候选荧光有待实验。')
    return result

def explain(r):
    if r['tool']=='gfp_design_propose':
        top=r['proposals'][0]
        return (f"从 {r['considered']:,} 个该表未收录的 avGFP 双替换中，按模型预测提名 {len(r['proposals'])} 个。"
                f"首位 {top['source_variant_id']} 的预测对数亮度为 {top['predicted_log_brightness']:.3f}（作者原表零起点编号）。"
                f"留出集 Spearman ρ={r['spearman']:.3f}。提名清单的亮度均待测。")
    return (f"用 {r['train']:,} 条 avGFP 单/双替换记录拟合加性岭回归；按位点对留出的 {r['test']:,} 个双替换中，"
            f"预测与实测荧光的 Spearman ρ={r['spearman']:.3f}，RMSE={r['rmse']:.3f}，训练均值基线 RMSE={r['baseline_rmse']:.3f}。"
            f"预测前十名的实测平均对数亮度为 {r['top10_measured_mean']:.3f}，候选池平均为 {r['pool_measured_mean']:.3f}。"
            "这些候选已有公开测量，当前评估限于同一报告蛋白。")
