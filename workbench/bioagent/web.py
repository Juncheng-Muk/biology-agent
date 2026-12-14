"""Loopback-only BioAgent workbench. Only MockWire is wired to the web UI."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import shutil
import threading
import uuid
from urllib.parse import urlsplit
import webbrowser

from . import databases, record_analysis, upload
from .feedback import Feedback
from .__main__ import result_for, monitor
from .openapi import Sandbox
from .sandbox_cli import drive, new_id
from .sandbox_mock import MockWire
from .transport import write_json, Live, content

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / 'web'
STATIC = {'index.html': 'text/html; charset=utf-8', 'app.js': 'text/javascript',
          'databases.js': 'text/javascript', 'feedback.js': 'text/javascript', 'catalog.js': 'text/javascript', 'upload.js':'text/javascript',
          'counts-example.csv':'text/csv; charset=utf-8', 'groups-example.csv':'text/csv; charset=utf-8', 'site.css': 'text/css',
          'helix.png': 'image/png', 'topics.png': 'image/png', 'logo.svg': 'image/svg+xml'}
JOB = r'[0-9a-f]{32}'
FILE = r'[A-Za-z0-9_-]+\.(?:png|tsv|json|csv|bed)'
FIELDS = ('id', 'time', 'question', 'status', 'tool')


def read(path):
    return json.loads(path.read_text(encoding='utf8'))


def prepare(state, question, parent=None, dataset=None):
    if not isinstance(question, str) or not 0 < len(question.strip()) <= 1500:
        raise ValueError('请填写 1 到 1500 个字符的研究问题。')
    question = question.strip()
    if question.startswith('BIOAGENT_RESULT') or '\0' in question:
        raise ValueError('请输入研究问题。')
    earlier = None
    if parent is not None:
        if not isinstance(parent, str) or not re.fullmatch(JOB, parent):
            raise ValueError('无效的上轮记录。')
        previous = state / parent / 'info.json'
        if not previous.is_file() or read(previous)['status'] != 'needs_input':
            raise ValueError('请从待补充的分析记录继续。')
        earlier = read(previous)
    info = dict(id=uuid.uuid4().hex, time=datetime.now().astimezone().isoformat(),
                question=question, status='running', tool=None, files=[], parent=parent)
    if earlier:
        info['context'] = earlier.get('context', []) + [earlier['question']]
        if len(info['context']) >= 24:
            raise ValueError('这次对话已达 24 轮，请整理条件后开始新分析。')
    if dataset is not None:
        upload.attach(state, info, dataset)
    elif not parent and re.search(r'上传|我的(?:样本|数据|矩阵|文件)|自己的(?:样本|数据|矩阵|文件)', question):
        raise ValueError('请先点击「上传数据」选择自己的 RNA-seq 计数矩阵。')
    root = state / info['id']
    root.mkdir(mode=0o700, parents=True)
    if dataset and 'text' in dataset:
        (root / 'counts.input').write_bytes(dataset['text'].encode('utf8'))
    write_json(root / 'info.json', info)
    return info


def execute(state, info, selection=None):
    info = info.copy()
    root = state / info['id']
    service = root / 'service.json'
    try:
        if selection is not None:
            record_analysis.analyze(selection, info, root / 'jobs' / 'database')
        elif info.get('cloud'):
            api = Live(os.environ.get('BIOAGENT_WEB_DUMATE_KEY'))
            sid = api.session(root)
            signal = api.watch(sid)
            start = api.send(sid,{'type':'user.message','content':content(info['question'])})
            answer = monitor(api,root,sid,start['id'],signal)
            info.update(answer=answer,status='done',tool='dumate')
        elif 'upload' in info:
            out = root / 'jobs' / 'rnaseq'
            out.mkdir(parents=True)
            upload.analyze(state, info, out)
        else:
            api = Sandbox('mock-key', 'mock-user', '1|web.local', 'sandbox.invalid', 'mock', MockWire(service))
            if info['parent']:
                shutil.copyfile(state / info['parent'] / service.name, service)
                sid = next(iter(read(service)))
            else:
                sid = api.session()
            job = dict(session=sid, question=info['question'], plan_id=new_id(),
                       report_id=new_id(), stage='plan_new', mode='sandbox-mock')
            answer = drive(api, root, job, result_for, 0)
            result = job.get('result', {})
            tool = job['plan']['tool']
            status = ('clarify' if tool == 'clarify' else 'error' if 'error' in result
                      else 'needs_input' if result.get('status') == 'needs_input' else 'done')
            info.update(answer=answer, status=status, tool=tool)
        if info.get('cloud'):
            info['files'] = []
        elif info['status'] in ('done', 'needs_input'):
            out = next((root / 'jobs').iterdir())
            info['files'] = sorted(f.name for f in out.iterdir() if re.fullmatch(FILE, f.name)
                                   and (f.suffix != '.json' or f.name == 'result.json')
                                   and f.is_file() and not f.is_symlink())
            if info.get('tool') == 'rnaseq_qc' and 'upload' not in info:
                info['samples'] = result['samples']
    except (RuntimeError,TimeoutError,OSError) as exc:
        info.update(status='error',answer='DuMate 调用失败，请检查部署者的凭据、网络和配额。' if info.get('cloud') else '本地工具未完成，请检查数据和依赖。')
    except ValueError as exc:
        info.update(status='error', answer=str(exc))
    except Exception:
        import traceback
        traceback.print_exc()
        info.update(status='error', answer='本地任务未完成。请检查运行窗口中的提示和分析环境。')
    write_json(root / 'info.json', info)
    return info


class Handler(BaseHTTPRequestHandler):
    def allowed(self):
        hosts = {f'{host}:{self.server.server_port}' for host in ('localhost', '127.0.0.1')}
        host = self.headers.get('Host')
        return (host in hosts and self.headers.get('Origin', 'http://' + host) == 'http://' + host
                and self.headers.get('Sec-Fetch-Site') not in ('cross-site', 'same-site'))

    def reply(self, body, status=200, kind='application/json; charset=utf-8', filename=None):
        if not isinstance(body, bytes):
            body = json.dumps(body, ensure_ascii=False).encode('utf8')
        self.send_response(status)
        self.send_header('Content-Type', kind)
        self.send_header('X-Content-Type-Options', 'nosniff')
        self.send_header('Content-Security-Policy', "default-src 'self'; frame-ancestors 'none'; object-src 'none'; base-uri 'none'")
        self.send_header('Cache-Control', 'no-store' if kind.startswith('application/') or filename else 'no-cache')
        if filename and kind != 'image/png':
            self.send_header('Content-Disposition', f'attachment; filename="{filename}"')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        try:
            self.wfile.write(body)
        except (BrokenPipeError, ConnectionResetError):
            pass

    def do_GET(self):
        if not self.allowed():
            return self.reply({'error':'只接受本机访问。'}, 403)
        path = urlsplit(self.path).path
        name = 'index.html' if path == '/' else path[1:]
        if name in STATIC:
            return self.reply((WEB / name).read_bytes(), kind=STATIC[name])
        state = self.server.state
        if path == '/api/cloud':
            return self.reply({'enabled':bool(os.environ.get('BIOAGENT_WEB_DUMATE_KEY'))})
        if path == '/api/feedback':
            return self.reply(self.server.feedback.public())
        if path == '/api/history':
            jobs = [read(f) for f in state.glob('*/info.json') if re.fullmatch(JOB, f.parent.name)]
            jobs.sort(key=lambda j: j['time'], reverse=True)
            return self.reply([dict({k: j[k] for k in FIELDS}, source=j.get('database') or j.get('upload',{}).get('name')) for j in jobs])
        match = re.fullmatch(f'/api/jobs/({JOB})(?:/({FILE}))?', path)
        if match:
            root = state / match[1]
            if (root / 'info.json').is_file():
                info = read(root / 'info.json')
                if not match[2]:
                    return self.reply(info)
                if match[2] in info['files']:
                    file = next((root / 'jobs').iterdir()) / match[2]
                    if file.is_file() and not file.is_symlink():
                        kind = 'image/png' if file.suffix == '.png' else 'application/octet-stream'
                        return self.reply(file.read_bytes(), kind=kind, filename=file.name)
        self.reply({'error':'没有找到这条记录或文件。'}, 404)

    def do_POST(self):
        if not self.allowed() or self.path not in ('/api/ask', '/api/inspect', '/api/groups', '/api/feedback', '/api/databases',
                '/api/databases/analyze', '/api/databases/files'):
            return self.reply({'error':'无效的请求来源。'}, 403)
        if self.headers.get_content_type() != 'application/json':
            return self.reply({'error':'需要 JSON 格式。'}, 415)
        try:
            size = int(self.headers.get('Content-Length', '0'))
            if self.path.startswith('/api/databases') and not 0 < size <= 4096:
                return self.reply({'error':'查询内容为空或过长。'}, 400)
            if self.path == '/api/feedback' and not 0 < size <= 16384:
                return self.reply({'error':'反馈内容为空或过长。'}, 400)
            if not 0 < size <= upload.LIMIT * 2 + 131072:
                raise ValueError('请求过长或为空，计数文件上限 32 MB。')
            data = json.loads(self.rfile.read(size))
            if not isinstance(data, dict):
                raise ValueError('请检查输入格式。')
            if self.path == '/api/feedback':
                return self.reply(*self.server.feedback.send(data))
            if self.path == '/api/databases':
                return self.reply(self.server.searches.remember(databases.lookup(data)))
            if self.path == '/api/databases/files':
                return self.reply(databases.public_files(data.get('source'), data.get('id')))
            if self.path == '/api/databases/analyze':
                selected = self.server.searches.select(data)
                info = prepare(self.server.state, record_analysis.title(selected))
                info['database'] = selected['database']
                write_json(self.server.state / info['id'] / 'info.json', info)
                self.server.pool.submit(execute, self.server.state, info, selected)
                return self.reply(info, 202)
            if self.path == '/api/inspect':
                return self.reply(upload.inspect(data.get('text'), data.get('name'))[0])
            if self.path == '/api/groups':
                return self.reply(upload.parse_groups(data.get('text'), data.get('samples')))
            cloud = data.pop('cloud',False)
            if type(cloud) is not bool or (cloud and (not os.environ.get('BIOAGENT_WEB_DUMATE_KEY') or data.get('parent') is not None or 'upload' in data)):
                raise ValueError('云端模式需要本机部署者设置专用密钥，仅接受独立的公开示例问题。')
            if set(data) - {'question','parent','upload'} or ('upload' in data and not isinstance(data['upload'],dict)):
                raise ValueError('请检查问题或数据格式。')
            info = prepare(self.server.state, data.get('question'), data.get('parent'), data.get('upload'))
            if cloud:
                info['cloud']=True
        except databases.LookupFailure as e:
            return self.reply({'error':str(e)}, 502)
        except (ValueError, UnicodeError) as e:
            return self.reply({'error':str(e)}, 400)
        self.server.pool.submit(execute, self.server.state, info)
        self.reply(info, 202)


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser()
    parser.add_argument('--port', type=int, default=8765)
    parser.add_argument('--state', type=Path, default=ROOT / '.bioagent' / 'web')
    parser.add_argument('--open', action='store_true')
    args = parser.parse_args()
    with ThreadingHTTPServer(('127.0.0.1', args.port), Handler) as server, ThreadPoolExecutor(2) as pool:
        server.feedback = Feedback()
        server.searches = record_analysis.Searches()
        server.pool, server.state = pool, args.state.resolve()
        server.state.mkdir(mode=0o700, exist_ok=True, parents=True)
        for f in server.state.glob('*/info.json'):
            info = read(f)
            if info['status'] == 'running':
                info.update(status='error', answer='上次运行被中断，请重新提交。')
                write_json(f, info)
        url = f'http://127.0.0.1:{server.server_port}/'
        print(f'BioAgent · {url}  按 Ctrl+C 停止服务', flush=True)
        if args.open:
            threading.Timer(.35, webbrowser.open, (url,)).start()
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == '__main__':
    main()
