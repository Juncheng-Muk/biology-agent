"""Application-level two-message bridge. No native tool callback is assumed."""
import fcntl
import getpass
import hashlib
import json
import os
import re
import sys
import uuid
from . import aidd, assays, de, design, go_bp
from .analysis import DEFAULT
from .openapi import Sandbox,dispatch_base
from .sandbox_mock import MockWire
from .transport import write_json

PLAN = """你是 BioAgent。根据研究问题只输出一个 JSON 对象，不使用远程工具。
可以选择 {"tool":"rnaseq_qc","dataset":"GSE18508"} 或 {"tool":"gene_effect","dataset":"GSE18508","gene":"具体 FBgn ID"}。
对 GSE18508 已有差异结果做 GO 生物过程富集使用 {"tool":"go_bp_enrichment","dataset":"GSE18508","direction":"both"}。单方向可选 up 或 down。基因与条目 FDR 均固定 0.05。
显著性或差异表达问题选择 {"tool":"rnaseq_de","dataset":"GSE18508"}，默认 BH 阈值 0.05；可加 alpha 和单个 gene 参数。此模型仅支持处理相对对照，并调整文库类型。不支持的任务或缺少关键信息时返回 {"tool":"clarify","question":"说明或澄清问题"}。不要自己计算。"""
REPORT = '下条消息是本地白名单工具的计算结果。请用中文回答上一轮研究问题，仅引用其中可核查的值；不要把描述性效应解释为显著性检验。不要调用工具。'

def plan_for(text):
    try:p=json.loads(text)
    except ValueError:raise ValueError('未收到有效 JSON 分析计划；未执行任何工具。') from None
    if not isinstance(p,dict):raise ValueError('无效的分析计划')
    if p.get('tool')=='clarify' and set(p)=={'tool','question'} and isinstance(p['question'],str) and 0<len(p['question'])<=1000:return p
    if p.get('tool')==design.NAME:
        design.validate({k:v for k,v in p.items() if k!='tool'})
        return p
    if isinstance(p.get('tool'),str) and p['tool'] in aidd.OPTIONS:
        aidd.validate(p['tool'],{k:v for k,v in p.items() if k!='tool'})
        return p
    if isinstance(p.get('tool'),str) and p['tool'] in assays.KINDS:
        assays.validate(p['tool'], {k:v for k,v in p.items() if k!='tool'})
        return p
    if p.get('tool') == go_bp.NAME:
        return dict(tool=go_bp.NAME, **go_bp.validate({k:v for k,v in p.items() if k!='tool'}))
    if p.get('tool')==de.NAME:
        return dict(tool=de.NAME,**de.validate({k:v for k,v in p.items() if k!='tool'}))
    expected={'tool','dataset'}
    if p.get('tool')=='gene_effect':
        expected.add('gene')
        if not isinstance(p.get('gene'),str) or not re.fullmatch(r'FBgn\d{7}',p['gene']):raise ValueError('无效的基因 ID')
    elif p.get('tool')!='rnaseq_qc':raise ValueError('未注册的工具；未执行。')
    if set(p)!=expected or p['dataset']!='GSE18508':raise ValueError('工具参数或数据集不在允许范围')
    return p

def new_id():return 'msg_'+uuid.uuid4().hex

def drive(api,root,j,result_for,poll):
    pending=root/'pending.json'
    def stage(name):
        j['stage']=name;write_json(pending,j)
    if j['stage']=='plan_new':
        stage('plan_wait')  # never replay a POST if acknowledgement is lost
        api.submit(j['session'],j['plan_id'],PLAN+design.GUIDANCE+assays.guidance()+'\n'+aidd.SKILL.read_text(),j['question'])
    if j['stage']=='plan_wait':
        text=api.wait(j['session'],j['plan_id'],poll=poll)
        try:p=plan_for(text)
        except ValueError as err:
            j.update(stage='rejected',error=str(err))
            write_json(root/(j['plan_id']+'.json'),j)
            pending.unlink()
            raise
        j['plan']=p;stage('tool')
    p=j['plan']
    if p['tool']=='clarify':
        answer=p['question']
    else:
        if j['stage']=='tool':
            args={k:v for k,v in p.items() if k!='tool'}
            r=result_for(root,j['session'],{'id':j['plan_id'],'name':p['tool'],'input':args})
            j['result']=r
            print('  → 本地工具 '+p['tool']+(' 失败' if 'error' in r else ' 已计算'),file=sys.stderr)
            stage('report_new')
        if j['stage']=='report_new':
            stage('report_wait')
            api.submit(j['session'],j['report_id'],REPORT,'BIOAGENT_RESULT\n'+json.dumps(j['result'],ensure_ascii=False))
            print('  ← 摘要已作为同一会话的第二条消息提交',file=sys.stderr)
        answer=api.wait(j['session'],j['report_id'],poll=poll)
    j['answer']=answer;j['stage']='complete';write_json(root/(j['plan_id']+'.json'),j)
    pending.unlink();return answer

def launch(a,result_for):
    mock=a.sandbox_mock;mode='sandbox-mock' if mock else 'sandbox'
    root=a.state/mode;root.mkdir(parents=True,exist_ok=True)
    with (root/'session.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError('当前目录已有沙盒会话运行中。')
        if mock:
            host,route,user,key='sandbox.invalid','mock','mock-user','mock-key'
            wire=MockWire(root/'simulated-service.json')
        else:
            host=os.getenv('DUMATE_SANDBOX_HOST','');route=os.getenv('DUMATE_SANDBOX_ROUTE','')
            user=os.getenv('DUMATE_SANDBOX_USER_ID','');key=os.getenv('DUMATE_SANDBOX_KEY')
            dispatch_base(host,route)
            if not user:raise ValueError('请配置 DUMATE_SANDBOX_USER_ID（渠道 userId）。')
            if not key and sys.stdin.isatty():key=getpass.getpass('沙盒 Key（隐藏输入）: ').strip()
            wire=None
        device_file=root/'device.json'
        if not device_file.exists():write_json(device_file,{'id':'1|web.'+uuid.uuid4().hex})
        device=json.loads(device_file.read_text())['id'];api=Sandbox(key,user,device,host,route,wire)
        scope=hashlib.sha256(json.dumps([api.base,user,device]).encode()).hexdigest()
        print('个人 OpenAPI · '+('本地协议模拟，不联网' if mock else '真实沙盒，请只输入公开数据问题'),file=sys.stderr)
        pending=root/'pending.json'; sid=None
        if pending.exists()!=bool(a.resume):raise ValueError('存在待恢复问题，请用相同模式 --resume。' if pending.exists() else '没有待恢复的问题。')
        while True:
            if a.resume:
                j=json.loads(pending.read_text())
                if j.get('scope')!=scope:raise ValueError('待恢复记录与当前渠道用户、设备或沙盒路由不匹配。')
            else:
                if a.ask is None:
                    try:q=input('BioAgent › ').strip()
                    except EOFError:return
                else:q=a.ask.strip()
                if q in ('/quit','/exit'):return
                if not q or q in ('/tools','/help','/skills'):
                    print(assays.listing()+'\n'+aidd.listing())
                    print('rnaseq_qc · 样本质控；gene_effect · 单基因比较；rnaseq_de · 差异表达；go_bp_enrichment · GO 生物过程富集\n'+DEFAULT+'\n比较 FBgn0000008 在两组的表达。')
                    if a.ask is not None:return
                    continue
                if sid is None:sid=api.session()
                j=dict(mode=mode,scope=scope,session=sid,question=q,plan_id=new_id(),report_id=new_id(),stage='plan_new')
                write_json(pending,j)
            print(drive(api,root,j,result_for,0 if mock else 1))
            if a.ask is not None or a.resume:return
