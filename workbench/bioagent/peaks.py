"""Summaries and overlap for BED half-open peak intervals."""
import csv
import gzip
import math
from bisect import bisect_right
from collections import defaultdict
from statistics import median

def read_peaks(path):
    peaks = defaultdict(list)
    signals = []
    widths = []
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as src:
        for line in src:
            if not line.strip() or line.startswith(('#','track ','browser ')):
                continue
            fields = line.rstrip().split('\t')
            if len(fields) not in (9,10):
                raise ValueError('需要 broadPeak（9 列）或 narrowPeak（10 列）')
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if not chrom or start < 0 or end <= start:
                raise ValueError('峰坐标无效')
            signal = float(fields[6])
            if not math.isfinite(signal):
                raise ValueError('峰信号缺失或无效')
            if signal >= 0:
                signals.append(signal)
            widths.append(end-start)
            peaks[chrom].append((start,end))
    if not widths:
        raise ValueError('峰文件为空')
    for intervals in peaks.values():
        intervals.sort()
    return peaks, widths, signals

def merge(intervals):
    merged = []
    for start,end in intervals:
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(end,merged[-1][1])
        else:
            merged.append([start,end])
    return merged

def bases(intervals):
    return sum(end-start for start,end in intervals)

def intersection(a,b):
    i=j=0
    while i<len(a) and j<len(b):
        start=max(a[i][0],b[j][0])
        end=min(a[i][1],b[j][1])
        if start<end:
            yield start,end
        if a[i][1] <= b[j][1]:
            i+=1
        else:
            j+=1

def count_hits(peaks, other):
    ends=[end for start,end in other]
    hits=0
    for start,end in peaks:
        i=bisect_right(ends,start)
        hits+=i<len(other) and other[i][0]<end
    return hits

def profile(path,out):
    peaks,widths,signals=read_peaks(path)
    total=0
    with (out/'chromosomes.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['chrom','peaks','union_bp','median_width_bp'])
        for chrom, intervals in sorted(peaks.items()):
            covered=bases(merge(intervals))
            total+=covered
            w.writerow([chrom,len(intervals),covered,median(end-start for start,end in intervals)])
    return dict(peaks=len(widths),contigs=len(peaks),median_width_bp=median(widths),
                union_bp=total,median_signal=median(signals) if signals else None)

def overlap(left,right,out):
    a,_,_=read_peaks(left)
    b,_,_=read_peaks(right)
    # Reject recognizable chromosome aliases across files before exact-name matching.
    def canonical(chrom):
        key=chrom.removeprefix('chr')
        return 'MT' if key=='M' else key
    only_a={canonical(chrom) for chrom in a.keys()-b.keys()}
    only_b={canonical(chrom) for chrom in b.keys()-a.keys()}
    if only_a & only_b:
        raise ValueError('峰集染色体命名不一致，请将坐标序列名统一后再求交')
    counts=dict(atac_peaks=0,chip_peaks=0,atac_hits=0,chip_hits=0,atac_bp=0,chip_bp=0,shared_bp=0)
    with (out/'intersection.bed').open('w') as bed, (out/'chromosomes.tsv').open('w') as stats:
        w=csv.writer(stats,delimiter='\t')
        w.writerow(['chrom',*counts])
        for chrom in sorted(a.keys()|b.keys()):
            x,y=a.get(chrom,[]),b.get(chrom,[])
            mx,my=merge(x),merge(y)
            shared=0
            for start,end in intersection(mx,my):
                bed.write(f'{chrom}\t{start}\t{end}\n')
                shared+=end-start
            values=[len(x),len(y),count_hits(x,my),count_hits(y,mx),bases(mx),bases(my),shared]
            w.writerow([chrom,*values])
            for key,value in zip(counts,values):
                counts[key]+=value
    counts['jaccard']=counts['shared_bp']/(counts['atac_bp']+counts['chip_bp']-counts['shared_bp'])
    return counts
