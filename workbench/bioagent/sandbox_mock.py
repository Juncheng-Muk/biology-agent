"""Offline imitation of the documented HTTP contract. No sockets, keys, or model."""
import datetime as dt
import json
import re
import uuid
from urllib.parse import parse_qs,urlsplit
from . import aidd, assays, design, go_bp
from .de import candidate_plan
from .analysis import render
from .transport import write_json

class MockWire:
    def __init__(self,path):
        self.path=path
        self.token=None
    def __call__(self,url,h,b):
        u=urlsplit(url)
        if u.netloc=='www.dumate.cn' and u.path=='/openapi-sandbox':
            action=parse_qs(u.query)['Action'][0]
            if h.get('Authorization')!='Bearer mock-key':return 401,None
            if action=='DescribeToken':
                if self.token and h.get('X-Dumate-Token')!=self.token:return 200,{'code':'401'}
                if not self.token and h.get('X-Dumate-User-Id')!='mock-user':return 401,None
                self.token='mock-token-'+uuid.uuid4().hex
                return 200,{'token':self.token,'expired_at':(dt.datetime.now(dt.timezone.utc)+dt.timedelta(hours=1)).isoformat()}
            if h.get('X-Dumate-Token')!=self.token:return 200,{'code':'401'}
            db=json.loads(self.path.read_text())
            if action=='DescribeSessionStatus':
                busy={s:{'type':'busy'} for s,state in db.items() if state['busy']}
                for state in db.values():state['busy']=False
                write_json(self.path,db);return 200,busy
            if action=='DescribeSessionMessages':
                q=parse_qs(u.query);return 200,{'result':db[q['sessionID'][0]]['messages'][-int(q['limit'][0]):]}
        if u.netloc!='sandbox.invalid' or not u.path.startswith('/dispatch/mock/'):raise AssertionError('意外的模拟地址')
        if h.get('Authorization')!='Bearer '+str(self.token) or not h.get('X-Dumate-Device-Id'):return 401,None
        db=json.loads(self.path.read_text()) if self.path.exists() else {}
        if u.path.endswith('/session'):
            sid='ses_'+uuid.uuid4().hex;db[sid]={'busy':False,'messages':[]};write_json(self.path,db);return 200,{'id':sid}
        if u.path.endswith('/prompt_async'):
            sid=u.path.split('/')[-2]; history=db[sid]['messages']; question=b['parts'][0]['text']
            history.append({'info':{'id':b['messageID'],'role':'user','sessionID':sid},'parts':b['parts']})
            if question.startswith('BIOAGENT_RESULT\n'):
                result=json.loads(question.split('\n',1)[1]);answer=render(result)
            else:
                gene=re.search(r'FBgn[0-9]{7}(?![0-9])',question,re.I)
                previous=None
                if len(history)>=3:
                    last=history[-3]['parts'][0]['text']
                    if last.startswith('BIOAGENT_RESULT\n'):
                        previous=json.loads(last.split('\n',1)[1])
                if (assay_plan := design.route(question,previous) or aidd.route(question) or assays.route(question)) is not None:
                    plan=assay_plan
                elif any(i!='GSE18508' for i in re.findall(r'GSE\d+',question.upper())):
                    plan={'tool':'clarify','question':'目前限 GSE18508 基因计数分析。'}
                elif (go_plan := go_bp.candidate_plan(question)):
                    plan = go_plan
                elif candidate_plan(question):plan=candidate_plan(question)
                elif gene:plan={'tool':'gene_effect','dataset':'GSE18508','gene':'FBgn'+gene.group()[4:]}
                elif re.search(r'样本|文库|质控|分组|检测|\bqc\b|sample',question,re.I):plan={'tool':'rnaseq_qc','dataset':'GSE18508'}
                else:plan={'tool':'clarify','question':'请指定样本质控问题或提供 FlyBase 基因 ID。'}
                answer=json.dumps(plan,ensure_ascii=False)
            history.append({'info':{'id':'msg_'+uuid.uuid4().hex,'role':'assistant','sessionID':sid,'finish':'stop'},'parts':[{'type':'text','text':answer}]})
            db[sid]['busy']=True;write_json(self.path,db);return 204,None
        raise AssertionError('未知模拟接口')
