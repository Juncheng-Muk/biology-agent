"""DuMate v1 transport and a local, deterministic protocol simulator."""
import json
import re
import threading
import urllib.error
import urllib.parse
import urllib.request
import uuid
from pathlib import Path
from . import aidd, assays, design, go_bp
from .de import candidate_plan
from .analysis import TOOLS, render

BASE='https://api.dumate.cn/api/dma/v1'
SYSTEM='你是终端科研助手 BioAgent。bulk RNA-seq 数据集为 GSE18508。GO 生物过程富集调用 go_bp_enrichment，使用已保存的差异分析。按用户研究目的调用 rnaseq_qc、gene_effect 或 rnaseq_de；回答数据问题必须先调用对应工具并等待实际结果。单基因比较必须知道确切 FBgn ID，缺少则询问。工具出错就告知。差异表达及显著性检验使用 rnaseq_de，支持 gene 和 alpha，方向为处理/对照，调整文库类型。不可编造数字、引用或作业结果。使用中文简明回答。'
def content(text):return [{'type':'text','text':text}]
def bodytext(event):return '\n'.join(c['text'] for c in event.get('content',[]) if c.get('type')=='text')
def write_json(path,obj):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2));tmp.replace(path)

class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self,*a):return None

class Live:
    mode='live'
    def __init__(self,key):
        if not key:raise ValueError('live 模式需要 DUMATE_API_KEY；请勿在聊天或命令参数中粘贴密钥。')
        self.key=key; self.opener=urllib.request.build_opener(NoRedirect())
    def request(self,path,payload=None,stream=False):
        req=urllib.request.Request(BASE+path,data=None if payload is None else json.dumps(payload).encode(),headers={'Authorization':'Bearer '+self.key,'Content-Type':'application/json','Accept':'text/event-stream' if stream else 'application/json'})
        try:
            resp=self.opener.open(req,timeout=20)
            if stream:return resp
            with resp:return json.load(resp)
        except urllib.error.HTTPError as e:raise RuntimeError('DuMate HTTP %s (%s)，请检查权限、配额和 API 配置。'%(e.code,path.split('?')[0])) from None
    def session(self,root):
        prof=root/'resources-phase1-spatial-pair.json'; cfg=json.loads(prof.read_text()) if prof.exists() else {}
        if 'agent' not in cfg:
            a=self.request('/agents',{'name':'BioAgent Phase 0','system':SYSTEM+design.GUIDANCE+assays.guidance()+'\n'+aidd.SKILL.read_text(),'tools':TOOLS});cfg['agent']={'type':'agent','id':a['id'],'version':a['version']};write_json(prof,cfg)
        if 'environment_id' not in cfg:
            cfg['environment_id']=self.request('/environments',{'name':'BioAgent Phase 0','config':{'type':'cloud'}})['id'];write_json(prof,cfg)
        return self.request('/sessions',cfg)['id']
    def send(self,sid,event):return self.request('/sessions/'+sid+'/events',{'events':[event]})['data'][0]
    def history(self,sid):
        path='/sessions/'+sid+'/events?order=asc&limit=100'; page=''; pages=set(); events=[]
        while True:
            data=self.request(path+('&page='+urllib.parse.quote(page,safe='') if page else ''));events+=data['data'];page=data.get('next_page')
            if not page:return events
            if page in pages:raise ValueError('历史分页游标重复')
            pages.add(page)
    def watch(self,sid):
        # Use SSE as a wake-up signal. Ordered history is authoritative even if SSE disconnects.
        signal=threading.Event(); stream=self.request('/sessions/'+sid+'/events/stream',stream=True)
        def listen():
            try:
                with stream:
                    for line in stream:
                        if not line.strip():signal.set()
            except (OSError,ValueError):pass
            finally:signal.set()
        t=threading.Thread(target=listen,daemon=True);t.start();return signal

class Demo:
    mode='demo'
    def __init__(self,root):self.root=root
    def session(self,root):
        sid='demo_'+uuid.uuid4().hex;write_json(self.root/(sid+'.json'),[]);return sid
    def watch(self,sid):return threading.Event()
    def history(self,sid):return json.loads((self.root/(sid+'.json')).read_text())
    def send(self,sid,event):
        h=self.history(sid)
        def add(kind,**data):
            e={'type':kind,'id':'sim_'+uuid.uuid4().hex,**data};h.append(e);return e
        if event['type']=='user.custom_tool_result':
            for e in h:
                if e.get('custom_tool_use_id')==event['custom_tool_use_id']:return e
            if not any(e.get('id')==event['custom_tool_use_id'] and e['type']=='agent.custom_tool_use' for e in h):raise ValueError('模拟服务找不到关联调用')
        ack=add(**{'kind':event['type'],**{k:v for k,v in event.items() if k!='type'}})
        if event['type']=='user.message':
            q=bodytext(event); g=re.search(r'FBgn\d{7}\b',q,re.I); accs=re.findall(r'GSE\d+',q.upper());args={'dataset':'GSE18508'};name=None
            add('session.status_running')
            previous=None
            for prior in reversed(h[:h.index(ack)]):
                if prior['type']=='user.message':
                    break
                if prior['type']=='user.custom_tool_result':
                    previous=json.loads(bodytext(prior))
                    break
            if (plan := design.route(q,previous) or aidd.route(q) or assays.route(q)) is not None:
                if plan['tool']=='clarify':answer=plan['question']
                else:name=plan.pop('tool');args=plan
            elif any(a!='GSE18508' for a in accs):answer='当前阶段仅支持 GSE18508。'
            elif (plan := go_bp.candidate_plan(q)):
                name=plan.pop('tool');args=plan
            elif candidate_plan(q):
                plan=candidate_plan(q);name=plan.pop('tool');args=plan
            elif g:name='gene_effect';args['gene']='FBgn'+g.group()[4:]
            elif re.search(r'样本|分组|文库|质控|检测|\bqc\b|sample|library',q,re.I):name='rnaseq_qc'
            else:answer='离线模拟支持样本质控，以及给出 FBgn ID 后的基因比较。可输入 /help 查看示例。'
            if name:add('agent.custom_tool_use',name=name,input=args)
            else:add('agent.message',content=content(answer));add('session.status_idle',stop_reason={'type':'end_turn'})
        else:
            res=json.loads(bodytext(event));add('agent.message',content=content(render(res)));add('session.status_idle',stop_reason={'type':'end_turn'})
        write_json(self.root/(sid+'.json'),h);return ack
