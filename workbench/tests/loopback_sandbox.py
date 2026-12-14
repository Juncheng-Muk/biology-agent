"""Manual HTTP integration check. Binds only to 127.0.0.1, uses fake credentials."""
import json
import sys
import tempfile
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from bioagent.__main__ import result_for
from bioagent.openapi import Sandbox, Wire
from bioagent.sandbox_cli import drive,new_id
from bioagent.sandbox_mock import MockWire

def main():
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp);mock=MockWire(root/'mock.json');methods=[]
        class Handler(BaseHTTPRequestHandler):
            def do_POST(self):
                origin='https://www.dumate.cn' if self.path.startswith('/openapi-sandbox?') else 'https://sandbox.invalid'
                data=self.rfile.read(int(self.headers.get('Content-Length',0)))
                code,r=mock(origin+self.path,self.headers,json.loads(data) if data else None)
                raw=b'' if r is None else json.dumps(r).encode()
                methods.append((self.path,code))
                self.send_response(code);self.send_header('Content-Length',str(len(raw)));self.end_headers()
                self.wfile.write(raw)
            def log_message(self,*args):pass
        with ThreadingHTTPServer(('127.0.0.1',0),Handler) as srv:
            bg=threading.Thread(target=srv.serve_forever,daemon=True);bg.start()
            try:
                http=Wire()
                def local(url,h,b):
                    u=urlsplit(url);local_url='http://127.0.0.1:%d'%srv.server_port+u.path+('?'+u.query if u.query else '')
                    return http(local_url,h,b)
                api=Sandbox('mock-key','mock-user','1|web.0123456789abcdef','sandbox.invalid','mock',local)
                j=dict(session=api.session(),question='样本分组',plan_id=new_id(),report_id=new_id(),stage='plan_new')
                answer=drive(api,root,j,result_for,0)
                assert '12,359' in answer
                assert sum(1 for p,s in methods if p.endswith('/prompt_async') and s==204)==2
                print(f'PASS · {len(methods)} HTTP requests over loopback, two 204 responses, one local job')
            finally:srv.shutdown();bg.join(2)
if __name__=='__main__':main()
