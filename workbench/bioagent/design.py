"""Local Chinese design intake for the registered avGFP brightness benchmark."""
import json
import re

from . import gfp

NAME = 'protein_function_design'
SCHEMA = dict(type='custom', name=NAME, description='中文蛋白功能需求、追问和已登记设计模型的选择',
              input_schema=dict(type='object', properties={'turns': dict(type='array', minItems=1,
                  maxItems=24, items=dict(type='string', minLength=1,maxLength=1500))},
                  required=['turns'],additionalProperties=False))
GUIDANCE = ('用户用自然语言描述希望蛋白实现的功能时，调用 protein_function_design。'
            '参数 turns 为本次设计需求的用户原话数组，按顺序逐字保留追问后的补充。'
            '仅要求复跑已知 avGFP 工具时沿用原工具。needs_input 时将 question 原样交给用户，勿自行补全。')
INTENT = re.compile(r'设计|开发|构建|我想|希望|需要|想要|帮我做|我想要')
PROTEIN = re.compile(r'蛋白|报告分子|荧光|绿光|avGFP',re.I)
GREEN = r'绿色信号|绿色荧光|绿荧光|绿色报告|绿光|绿(?:色)?荧光报告|avGFP'
BRIGHT = r'亮度(?:更高|更强)|(?:绿色信号|荧光信号)(?:更强|增强)|(?:变|更加)亮|更亮|亮一些|更明亮|更强.{0,4}(?:绿光|荧光|信号)|(?:提高|提升|增强|优化|最大化).{0,5}(?:亮度|荧光强度)|(?:亮度|荧光强度).{0,5}(?:提高|提升|优先|越高越好)|按(?:照)?(?:预测)?(?:荧光)?亮度'
DIGITS = dict(zip('一二三四五六七八九十两', [1,2,3,4,5,6,7,8,9,10,2]))
NUMBER = r'([0-9]+|[零一二两三四五六七八九十百]+)'
COUNT = re.compile(NUMBER+r'\s*(?:个|种|条|组|名)\s*(?:设计)?(候选(?:体|变体)?|变体|方案|结果)?')
EDITS = re.compile(NUMBER+r'\s*(?:处|个氨基酸|个位点|个残基|个位点的替换|次替换|点突变)')
NEGATION = re.compile(r'不要|不想|不允许|不接受|不能|不考虑|排除|无需|避免|禁止|不使用|不用|不做|不提高')
LIMITS = re.compile(r'耐热|热稳定|稳定性|折叠|耐酸|结合|靶向|识别|解离|亲和力|红色|蓝色|红光|蓝光|波长|纳米|nm\b|℃|摄氏|倍|%|％|毒性|抗体|插入|缺失|从头|半衰期|细胞内|egfp|sfGFP|mNeonGreen|mCherry',re.I)
FILLER = re.compile(r'更明亮|我想要|明亮|它|呈现|发射|颜色|推荐前|更高|我希望|帮我|请|我想|希望|我需要|想要|可以|允许|只要|只需|就行|即可|最多|至多|只|优先|给我|给|限制|改变|修改|改动|改|替换|突变|氨基酸|提名|返回|输出|推荐|筛选|个|的|用|为|让|我要|按|和|做|能|支持|接受|控制在|是|要|在|内|仅|报告|设计|开发|构建|蛋白质|蛋白|一种|一个|发出|发|更强|能否|绿色|信号|发光|荧光|变亮|亮度|提高|提升|增强|更亮|按亮度排序|排序|预测|现有|骨架|基于|先|都|以|为主|作为|指标|评价|比以前|更加|亮一点|亮一些|优化|强度|高一些|保持|不超过|上限|每个|方案|候选|变体|验证|相对|原有|更高|性能|生成|只看|两处以内')

def number(token):
    if token.isascii() and token.isdigit():
        return int(token)
    return DIGITS.get(token,0)

def validate(args):
    t=args.get('turns') if isinstance(args,dict) else None
    if (not isinstance(t,list) or set(args)!={'turns'} or not 1<=len(t)<=24 or
            any(not isinstance(s,str) or not s.strip() or len(s)>1500 for s in t)):
        raise ValueError('需要按顺序提供本次设计中的用户原话。')

def route(q,previous=None):
    if previous and previous.get('tool')==NAME and previous.get('status')=='needs_input':
        if not re.search(r'GSE\d+|ATAC|ChIP|单细胞|Visium|空间转录组|空间分布|空间表达|CA[12]|切换话题',q,re.I):
            return dict(tool=NAME,turns=[*previous['turns'],q])
    if PROTEIN.search(q) and INTENT.search(q):
        # Explicit requests for the existing benchmark remain direct tool calls.
        if re.search(r'avGFP',q,re.I) and re.search(r'留出|回顾|评估模型|原表中未测',q) and not re.search(r'限制|约束|最多|至多',q):
            return None
        return dict(tool=NAME,turns=[q])
    return None

def extract(turns):
    green=bright=False
    edits=count=None
    edit_rule=None
    unresolved=[]
    for turn in turns:
        for raw in re.split(r'[，,。；;！？?！\n]+',turn):
            clause=raw.strip()
            if not clause:
                continue
            if clause=='仅保留已识别条件':
                unresolved.clear()
                continue
            if not NEGATION.search(clause):
                green |= bool(re.search(GREEN,clause,re.I))
                bright |= bool(re.search(BRIGHT,clause))
            if NEGATION.search(clause) or LIMITS.search(clause):
                unresolved.append(clause)
                continue
            bare=re.fullmatch(NUMBER,clause)
            if bare:
                if edits is not None and count is None:
                    count=number(bare[1])
                    continue
                if count is not None and edits is None:
                    edits,edit_rule=number(bare[1]),'exact'
                    continue
            remaining=clause
            rule='at_most' if re.search(r'最多|至多|上限|不超过|以内',clause) else 'exact'
            if re.search(r'双(?:替换|突变|位点)',remaining):
                edits,edit_rule=2,rule
                remaining=re.sub(r'双(?:替换|突变|位点)','',remaining)
            if re.search(r'单(?:替换|点突变|突变)',remaining):
                edits,edit_rule=1,rule
                remaining=re.sub(r'单(?:替换|点突变|突变)','',remaining)
            for match in EDITS.finditer(remaining):
                edits,edit_rule=number(match[1]),rule
            remaining=EDITS.sub('',remaining)
            for match in COUNT.finditer(remaining):
                # Count shortlists, not objects in "我想设计一个蛋白".
                if match[2] or re.search(r'给我?|推荐前?|返回|输出|提名|选|^\s*$',remaining[:match.start()]) and not remaining[match.end():].strip():
                    count=number(match[1])
            remaining=COUNT.sub('',remaining)
            remaining=re.sub(GREEN,'',remaining,flags=re.I)
            remaining=FILLER.sub('',remaining)
            if remaining.strip(' ：:、/（）()'):
                unresolved.append(clause)
    return dict(function='绿色荧光报告' if green else None,
                goal='提高荧光亮度' if bright else None,
                metric='预测对数亮度，按降序排名' if bright else None,
                substitutions=edits,substitution_rule=edit_rule,candidate_count=count,
                unmodeled=list(dict.fromkeys(unresolved)))

def run(args,out):
    validate(args)
    turns=args['turns']
    out.mkdir(parents=True,exist_ok=True)
    brief=extract(turns)
    result=dict(tool=NAME,turns=turns,brief=brief,selection=None)
    questions=[]
    if brief['unmodeled']:
        questions.append('这些条件尚未匹配已登记模型：'+'、'.join(brief['unmodeled'])+'。请澄清；若确实可省略，请说“仅保留已识别条件”。')
    if not brief['function'] or not brief['goal']:
        questions.append('你希望蛋白实现什么功能，用哪个可测量的读出排序？当前可执行示例为提高绿色报告蛋白的荧光亮度。')
    if not (brief['substitutions']==2 or (brief['substitution_rule']=='at_most' and (brief['substitutions'] or 0)>=2)):
        questions.append('允许每个候选替换几个氨基酸？当前 avGFP 模型可提名双替换。')
    if not 1<=(brief['candidate_count'] or 0)<=10:
        questions.append('希望返回几个候选？可以选 1 到 10 个。')
    if questions:
        result.update(status='needs_input',question=' '.join(questions))
    else:
        selection=dict(scaffold='avGFP',model='加性岭回归',executor='gfp_design_propose',
                       rationale='该骨架有同一报告蛋白的公开亮度测量，模型用替换身份预测双替换组合的对数亮度。')
        model=gfp.run(out,propose=True,limit=brief['candidate_count'])
        result.update(status='complete',selection=selection,design_result=model)
    (out/'result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    return result

def explain(r):
    b=r['brief']
    parts=['功能：'+(b['function'] or '待明确'),'目标：'+(b['goal'] or '待明确'),'指标：'+(b['metric'] or '待明确')]
    if b['substitutions'] is not None:
        label='最多替换' if b['substitution_rule']=='at_most' else '替换数'
        parts.append(f"{label}：{b['substitutions']}")
    if b['candidate_count'] is not None:
        parts.append(f"候选数：{b['candidate_count']}")
    summary='，'.join(parts)+'。'
    if r['status']=='needs_input':
        return summary+'\n'+r['question']
    s=r['selection']
    model=r['design_result']
    rows=[f"{i}. {p['source_variant_id']}  {p['predicted_log_brightness']:.3f}" for i,p in enumerate(model['proposals'],1)]
    return (summary+f"\n选用 {s['scaffold']} 和{s['model']}。"+s['rationale']+' 本次搜索每个候选恰有两处替换。'+
            f" 留出双替换排序相关系数为 {model['spearman']:.3f}。\n候选及预测对数亮度（原表零起点编号）：\n"+
            '\n'.join(rows)+'\n候选亮度待实验验证。')
