"""Terminal entry point. Run with python3 -m bioagent."""
import argparse
import fcntl
import getpass
import hashlib
import json
import os
from pathlib import Path
import sys
import threading
import time
from . import aidd, assays
from .analysis import DEFAULT, run
from .transport import Demo, Live, bodytext, content, write_json

HELP = '/help 列出示例　/tools 查看工具　/quit 退出\n' + DEFAULT + '\n比较 FBgn0000008 在处理组和对照组的表达。'
def result_for(root, sid, e):
    ident=hashlib.sha256((sid+'|'+e['id']).encode()).hexdigest()[:24]
    out=root/'jobs'/ident
    out.mkdir(parents=True,exist_ok=True)
    record=out/'job.json'
    with (out/'job.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if record.exists():
            j=json.loads(record.read_text())
            if j['status'] in ('done','error'):return j['result']
        j={'status':'running','session_id':sid,'call_id':e['id'],'name':e['name'],'input':e.get('input')}
        write_json(record,j)
        try:r=run(e['name'],e.get('input'),out);j['status']='done'
        except (ValueError,OSError) as err:r={'error':str(err)};j['status']='error'
        j['result']=r;write_json(record,j)
    return r

def monitor(api,root,sid,anchor,signal,timeout=180):
    sent=set();deadline=time.monotonic()+timeout
    while time.monotonic()<deadline:
        events=api.history(sid)
        start=next((i for i,e in enumerate(events) if e.get('id')==anchor),len(events))
        turn=events[start+1:]
        echoed={e.get('custom_tool_use_id') for e in turn if e['type']=='user.custom_tool_result'}
        replies=[]
        for e in turn:
            typ=e['type']
            if typ=='user.message':raise RuntimeError('会话已出现下一轮消息，不能混用两轮结果。')
            if typ=='agent.custom_tool_use' and e['id'] not in (echoed|sent):
                r=result_for(root,sid,e)
                print('  → '+e['name']+(' 失败' if 'error' in r else ' 已计算'),file=sys.stderr)
                api.send(sid,dict(type='user.custom_tool_result',custom_tool_use_id=e['id'],is_error='error' in r,content=content(json.dumps(r,ensure_ascii=False))))
                sent.add(e['id']);print('  ← 工具结果已回填',file=sys.stderr)
            elif typ=='agent.message':replies.append(bodytext(e))
            elif typ in ('session.error','session.status_terminated','session.deleted'):raise RuntimeError('会话未正常结束：'+typ)
            elif typ=='session.status_idle':
                reason=(e.get('stop_reason') or {}).get('type')
                if reason=='requires_action':continue
                if reason!='end_turn' or not replies:raise RuntimeError('会话未返回最终回答：'+str(reason))
                return '\n'.join(replies)
        if api.mode=='live':signal.wait(1.0);signal.clear()
    raise TimeoutError('等待回复超时。可使用 --resume 恢复本轮。')

def main():
    p=argparse.ArgumentParser(description='BioAgent · 组学与蛋白研究助手')
    modes=p.add_mutually_exclusive_group()
    modes.add_argument('--sandbox-mock',action='store_true',help='个人 OpenAPI 本地模拟，无网络')
    modes.add_argument('--sandbox',action='store_true',help='个人 OpenAPI 真实沙盒，需已获准的专用凭证')
    modes.add_argument('--live',action='store_true',help='连接真实 DuMate，可能产生费用')
    p.add_argument('--ask',help='运行一个问题后退出。默认打开多轮交互')
    p.add_argument('--resume',action='store_true',help='恢复本机上一次已提交的未完成问题')
    p.add_argument('--state',type=Path,default=Path('.bioagent'))
    p.add_argument('--list-skills',action='store_true',help='列出组学技能和分析工具')
    p.add_argument('--assay-manifest',type=Path,help='指定本地组学数据清单')
    a=p.parse_args()
    if a.assay_manifest:
        assays.MANIFEST=a.assay_manifest.resolve()
        assays.registry()
        digest=hashlib.sha256(str(assays.MANIFEST).encode()+assays.MANIFEST.read_bytes()).hexdigest()
        a.state=a.state/('inputs-'+digest[:16])
    if a.list_skills:
        print('、'.join(assays.SKILLS[k] for k in assays.registry())+'、protein-aidd\n'+assays.listing()+'\n'+aidd.listing())
        return
    if a.resume and a.ask:p.error('--resume 和 --ask 不能同时使用')
    if a.sandbox_mock or a.sandbox:
        from .sandbox_cli import launch
        return launch(a,result_for)
    if a.live:
        print('真实 DuMate 模式。会创建或复用云端资源，提问和工具摘要会发送到百度，可能消耗资源点。',file=sys.stderr)
        key=os.getenv('DUMATE_API_KEY')
        if not key and sys.stdin.isatty():key=getpass.getpass('DuMate API Key（隐藏输入，仅本次进程使用）: ').strip()
        api=Live(key)
    mode='live' if a.live else 'demo'; root=a.state/mode;root.mkdir(parents=True,exist_ok=True)
    if not a.live:api=Demo(root);print('离线模式 · 模拟 DuMate，使用本地研究数据。',file=sys.stderr)
    with (root/'session.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError('此状态目录已有运行中的终端。')
        pending=root/'pending.json'
        if a.resume:
            if not pending.exists():raise ValueError('没有待恢复的问题。')
            j=json.loads(pending.read_text());sid=j['session'];anchor=j['anchor']
        else:
            if pending.exists():raise ValueError('上一轮尚未结束。请使用 --resume，或用 --state 选择独立目录。')
            sid=None
        signal=None
        while True:
            if not a.resume:
                if a.ask is not None:q=a.ask
                else:
                    try:q=input('BioAgent › ').strip()
                    except EOFError:return
                if q in ('/quit','/exit'):return
                if q in ('/help','/tools','/skills') or not q:
                    print(assays.listing()+'\n'+aidd.listing())
                    print(HELP if q!='/tools' else 'rnaseq_qc · 样本质控\ngene_effect · 指定基因的描述性比较；rnaseq_de · 差异表达；go_bp_enrichment · GO 生物过程富集')
                    if a.ask is not None:return
                    continue
            if sid is None:sid=api.session(root)
            if signal is None:
                try:signal=api.watch(sid)
                except OSError:signal=threading.Event();print('SSE 未连接，将通过事件历史继续。',file=sys.stderr)
            if not a.resume:
                anchor=api.send(sid,{'type':'user.message','content':content(q)})['id']
                write_json(pending,{'session':sid,'anchor':anchor})
            answer=monitor(api,root,sid,anchor,signal)
            print(answer);pending.unlink()
            if a.resume or a.ask is not None:return
if __name__=='__main__':
    try:main()
    except (ValueError,OSError,RuntimeError,KeyError) as err:print('BioAgent：'+str(err),file=sys.stderr);sys.exit(1)
    except KeyboardInterrupt:print('\n已退出。已提交的问题可用 --resume 尝试恢复。',file=sys.stderr);sys.exit(130)
