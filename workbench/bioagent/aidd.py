"""Bounded, source-backed CA and avGFP case studies."""
import csv
import hashlib
import json
import math
import re
from pathlib import Path

from . import design, gfp

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data/aidd'
SKILL = ROOT/'skills/protein-aidd/SKILL.md'
PDB_HASH = '41a9fc4a43c7bc8d3e41fe3cf23dc9dba39618ffa08d104592d074f9b6a63ee9'
OPTIONS = {
    'ca_panel_review': ('objective',['target','potency','selectivity'],'CA1/CA2 体外靶点与配体选择性比较'),
    'ca_structure_review': ('pdb',['4M2U'],'CA2 与多佐胺晶体结构的重原子接触'),
    'gfp_design_propose': ('dataset',['avGFP'],'在已实测单替换间组合并提名待验证的 avGFP 双替换'),
    'gfp_design_review': ('dataset',['avGFP'],'avGFP 双替换荧光预测与回顾性排序'),
}
SCHEMAS = [dict(type='custom',name=name,description=desc,
                input_schema=dict(type='object',properties={key:dict(type='string',enum=values)},
                                  required=[key],additionalProperties=False))
           for name,(key,values,desc) in OPTIONS.items()]

def listing():
    return '\n'.join(f'{name} · {desc}' for name,(_,_,desc) in OPTIONS.items())+'\n'+design.NAME+' · 中文设计需求与追问'

def validate(name,args):
    key,values,_ = OPTIONS[name]
    if not isinstance(args,dict) or set(args)!={key} or args[key] not in values:
        raise ValueError('请指定已登记的蛋白、结构或比较目标。')

def route(q):
    if re.search(r'空间转录组|空间表达|空间分布|visium|dlpfc[-_]\d+',q,re.I):
        return None
    gfp_match = re.search(r'gfp|绿色荧光蛋白',q,re.I)
    ca = re.search(r'(?<![a-z0-9])ca[12](?![a-z0-9])|碳酸酐酶|多佐胺|布林佐胺|dorzolamide|brinzolamide|4m2u',q,re.I)
    if not (gfp_match or ca or re.search(r'aidd|蛋白质?设计|设计蛋白|药物靶点|药物筛选',q,re.I)):
        return None
    clarify = dict(tool='clarify',question='可选案例为 avGFP 荧光变体排序、CA1/CA2 体外亲和力与选择性，或 4M2U 多佐胺共晶结构。请指定要比较的对象和指标。')
    if (ca and gfp_match) or re.search(r'从头|de novo|剂量|用药|全新序列',q,re.I):
        return clarify
    if gfp_match and re.search(r'新.{0,5}(变体|双替换|候选)|提名|提出.{0,6}(候选|双替换)|propose|unmeasured',q,re.I):
        return dict(tool='gfp_design_propose',dataset='avGFP')
    if gfp_match and re.search(r'排序|设计|亮度|荧光|rank|fluorescen|变体',q,re.I):
        return dict(tool='gfp_design_review',dataset='avGFP')
    if ca:
        if re.search(r'4m2u|结构|晶体|口袋|配位|structure',q,re.I):
            if re.search(r'ca1|布林佐胺|brinzolamide',q,re.I):
                return clarify
            return dict(tool='ca_structure_review',pdb='4M2U')
        for objective,pattern in [('selectivity','选择性|selectivity'),('potency','亲和力|affinity|效力|ki'),('target','靶点|比较|筛选|target')]:
            if re.search(pattern,q,re.I):
                return dict(tool='ca_panel_review',objective=objective)
    return clarify

def panel(objective):
    raw = (DATA/'evidence.json').read_bytes()
    e = json.loads(raw)
    rows = e['measurements']
    if len(rows)!=4 or any(r['endpoint']!='Ki' or r['unit']!='nM' or r['value']<=0
                           or r['assay_id']!='fda_dnsa_37c' for r in rows):
        raise ValueError('输入 Ki 实验证据不匹配')
    values = {(r['ligand'],r['target']):r['value'] for r in rows}
    pairs = []
    for drug in ('brinzolamide','dorzolamide'):
        ca1,ca2 = values[drug,'CA1'],values[drug,'CA2']
        pairs.append(dict(ligand=drug,CA1_Ki_nM=ca1,CA2_Ki_nM=ca2,selectivity=ca1/ca2))
    return dict(objective=objective,comparisons=pairs,targets=e['targets'],sources=e['sources'],
                assay=e['assays']['fda_dnsa_37c'],input_sha256=hashlib.sha256(raw).hexdigest())

def structure(out):
    raw = (DATA/'4M2U.pdb').read_bytes()
    if hashlib.sha256(raw).hexdigest()!=PDB_HASH:
        raise ValueError('结构坐标校验失败')
    ligand,protein,zinc = {},[],[]
    for line in raw.decode('ascii').splitlines():
        kind = line[:6].strip()
        if kind not in ('ATOM','HETATM') or line[21]!='A' or line[16] not in (' ','A'):
            continue
        if line[76:78].strip() in ('H','D') or float(line[54:60])<=0:
            continue
        atom,res,num = line[12:16].strip(),line[17:20].strip(),line[22:27].strip()
        xyz = tuple(float(line[n:n+8]) for n in (30,38,46))
        if kind=='ATOM':
            protein.append((res,num,atom,xyz))
        elif (res,num)==('ETS','302'):
            ligand[atom]=xyz
        elif (res,num)==('ZN','301'):
            zinc.append(xyz)
    if not protein or len(ligand)!=19 or len(zinc)!=1:
        raise ValueError('结构实体与登记信息不一致')
    contacts={}
    for res,num,atom,xyz in protein:
        dist,near = min((math.dist(xyz,v),k) for k,v in ligand.items())
        key = res,num
        if dist<=4 and (key not in contacts or dist<contacts[key][0]):
            contacts[key] = (dist,atom,near)
    with (out/'contacts.tsv').open('w',newline='') as f:
        writer = csv.writer(f,delimiter='\t')
        writer.writerow(['chain','residue','author_number','protein_atom','ETS_atom','distance_A'])
        for (res,num),(dist,atom,near) in sorted(contacts.items(),key=lambda x:x[1]):
            writer.writerow(['A',res,num,atom,near,f'{dist:.3f}'])
    dist,near=min((math.dist(zinc[0],v),k) for k,v in ligand.items())
    return dict(pdb='4M2U',chain='A',source='https://www.rcsb.org/structure/4M2U',resolution_A=2.0,
                cutoff_A=4,contact_residues=len(contacts),nearest_atom=near,zinc_distance_A=dist,input_sha256=PDB_HASH)

def run(name,args,out):
    validate(name,args)
    out.mkdir(parents=True,exist_ok=True)
    if name in ('gfp_design_review','gfp_design_propose'):
        result=gfp.run(out,propose=name=='gfp_design_propose')
    elif name=='ca_panel_review':
        result=panel(args['objective'])
    else:
        result=structure(out)
    result['tool']=name
    (out/'result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
    return result

def explain(r):
    if r['tool'] in ('gfp_design_review','gfp_design_propose'):
        return gfp.explain(r)
    if r['tool']=='ca_structure_review':
        return (f"4M2U 是分辨率 2.00 Å 的人 CA2–多佐胺晶体结构。A 链有 {r['contact_residues']} 个残基的重原子在配体 4 Å 以内。"
                f"最近的配体原子为 {r['nearest_atom']}，距锌 {r['zinc_distance_A']:.2f} Å。该结果描述晶体中的结合构象。")
    names={'brinzolamide':'布林佐胺','dorzolamide':'多佐胺'}
    conclusion={'target':'在指定的两种酶中，两种配体均对 CA2 显示更低的 Ki。',
                'potency':'布林佐胺的 CA2 Ki 更低。','selectivity':'根据 Ki 点估计，多佐胺对 CA2 相对 CA1 的选择性更高。'}[r['objective']]
    measurements=[f"{names[p['ligand']]}的 CA2 和 CA1 Ki 分别为 {p['CA2_Ki_nM']:g} 和 {p['CA1_Ki_nM']:g} nM，"
                  f"选择性约 {p['selectivity']:.0f} 倍。" for p in r['comparisons']]
    return conclusion+'\n'+'\n'.join(measurements)+'\n37 °C，人红细胞纯化酶 DNSA 竞争置换。'+r['assay']['caveat']
