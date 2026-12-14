"""Personal developer sandbox. Standard actions and Dispatch have different credentials."""
import datetime as dt
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from .transport import NoRedirect

ACTION = 'https://www.dumate.cn/openapi-sandbox'
UTC = dt.timezone.utc

class APIError(RuntimeError):
    def __init__(self, status, auth=False):
        self.auth = auth
        super().__init__(f'DuMate 请求失败（{status}）。请核对沙盒授权、参数及配额。')

def dispatch_base(host, route):
    host = host.removeprefix('https://').rstrip('/')
    if not re.fullmatch(r'[A-Za-z0-9](?:[A-Za-z0-9.-]*[A-Za-z0-9])?', host) or '.' not in host:
        raise ValueError('请填写官方分配的沙盒 HTTPS 域名，不含路径、用户名或密码。')
    if not re.fullmatch(r'[A-Za-z0-9_-]+', route):
        raise ValueError('请填写 /dispatch/ 后官方分配的路由段。')
    return 'https://'+host+'/dispatch/'+route

def safe_id(value, prefix):
    if not isinstance(value, str) or not re.fullmatch(prefix+r'[a-zA-Z0-9_.-]+', value):
        raise ValueError('服务返回的标识格式不正确')
    return value

class Wire:
    def __init__(self):
        self.opener = urllib.request.build_opener(NoRedirect())
    def __call__(self, url, headers, payload):
        body = None if payload is None else json.dumps(payload,ensure_ascii=False).encode()
        request = urllib.request.Request(url, method='POST', data=body,
                    headers={'Content-Type':'application/json', **headers})
        try:
            with self.opener.open(request, timeout=20) as r:
                raw = r.read(4_000_001)
                if len(raw)>4_000_000: raise ValueError('响应超出阶段 0 大小限制')
                return r.status, json.loads(raw) if raw else None
        except urllib.error.HTTPError as err:
            return err.code, None

class Sandbox:
    def __init__(self, key, user, device, host, route, wire=None):
        if not key or not user or not device: raise ValueError('缺少沙盒 Key、渠道用户或设备标识。')
        self.base = dispatch_base(host,route)
        self.key,self.user,self.device = key,user,device
        self.wire=wire or Wire()
        self.token=None
        self.expiry=0

    def exchange(self,url,headers,body=None,expect=200):
        status,obj=self.wire(url,headers,body)
        code = str(obj.get('code','')) if isinstance(obj,dict) else ''
        if status==401 or code in ('401','PermissionDenied') or (code and isinstance(obj,dict) and obj.get('message')=='PermissionDenied'):
            raise APIError(401,True)
        if status!=expect or code:
            raise APIError(f'HTTP {status}'+('，业务错误' if code else ''))
        return obj

    def renew(self):
        h={'Authorization':'Bearer '+self.key}
        if self.token: h['X-Dumate-Token']=self.token
        else: h['X-Dumate-User-Id']=self.user
        r=self.exchange(ACTION+'?Action=DescribeToken',h)
        expiry=dt.datetime.fromisoformat(r['expired_at'].replace('Z','+00:00'))
        if not r['token'] or expiry.tzinfo is None or expiry.timestamp()<=time.time():
            raise ValueError('沙盒返回的 Token 或有效期无效')
        self.token,self.expiry=r['token'],expiry.timestamp()

    def authenticated(self,call):
        if self.expiry-time.time()<600: self.renew()
        try: return call()
        except APIError as err:
            if not err.auth: raise
        self.renew()
        return call()  # only an explicit authentication failure is retried

    def action(self,name,**params):
        url=ACTION+'?'+urllib.parse.urlencode({'Action':name,**params})
        return self.authenticated(lambda:self.exchange(url,{'Authorization':'Bearer '+self.key,'X-Dumate-Token':self.token}))
    def dispatch(self,path,body,expect):
        def request():
            h={'Authorization':'Bearer '+self.token,'X-Dumate-Device-Id':self.device}
            if path.endswith('/prompt_async'): h['X-Dumate-Token']=self.token
            return self.exchange(self.base+path,h,body,expect)
        return self.authenticated(request)

    def session(self):
        r=self.dispatch('/session',{'title':'BioAgent · GSE18508','permission':[{'permission':'*','pattern':'*','action':'deny'}]},200)
        return safe_id(r['id'],'ses_')

    def submit(self,sid,mid,system,text):
        self.dispatch('/session/'+safe_id(sid,'ses_')+'/prompt_async',
            {'messageID':safe_id(mid,'msg_'),'system':system,'parts':[{'type':'text','text':text}]},204)

    def wait(self,sid,mid,timeout=150,poll=1.0):
        end=time.monotonic()+timeout
        while time.monotonic()<end:
            if sid not in self.action('DescribeSessionStatus'):
                entries=self.action('DescribeSessionMessages',sessionID=sid,limit=50)['result']
                found=False
                candidates=[]
                for entry in entries:
                    info=entry.get('info',entry)
                    if info.get('sessionID')!=sid:continue
                    if info.get('role')=='user':
                        if found and info.get('id')!=mid:raise RuntimeError('发现后续提问，无法可靠关联本轮回复。')
                        found=info.get('id')==mid
                    elif found and info.get('role')=='assistant':
                        if info.get('error'):raise RuntimeError('DuMate 会话报告执行失败。')
                        if info.get('finish') in ('length','error','content_filter'):
                            raise RuntimeError('云端回复不完整，请检查会话。')
                        if info.get('finish')=='stop' or (info.get('time',{}).get('completed') and info.get('finish') in (None,'')):
                            text=''.join(p.get('text','') for p in entry.get('parts',info.get('parts',[])) if p.get('type')=='text').strip()
                            if text:candidates.append(text)
                if candidates:return candidates[-1]
            time.sleep(poll)
        raise TimeoutError('未取得匹配当前消息的完整回复；用同模式 --resume 继续查询，不会重发。')
