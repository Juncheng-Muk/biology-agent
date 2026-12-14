"""Feedback transport. Only the server operator may set the recipient."""
from email.message import EmailMessage
from email.utils import formatdate, make_msgid
import os
import re
import smtplib
import ssl
import threading
import time


KINDS = ('功能异常', '结果疑问', '功能建议', '其他')
AREAS = ('工作台与其他', '核酸数据分析', '蛋白数据分析', '文件上传与下载', '分析记录', '外部数据库')
ADDRESS = re.compile(r"[a-zA-Z0-9_+-]+(?:\.[a-zA-Z0-9_+-]+)*@[a-zA-Z0-9-]+(?:\.[a-zA-Z0-9-]+)+")
DEFAULT_RECIPIENT = ''


def address(value):
    if not isinstance(value, str) or len(value)>254 or not ADDRESS.fullmatch(value):
        raise ValueError('请填写有效的邮箱地址。')
    return value


def compose(data):
    if set(data) != {'kind', 'area', 'message', 'contact'} or not all(isinstance(v, str) for v in data.values()):
        raise ValueError('请检查反馈表单。')
    kind, area = data['kind'], data['area']
    if kind not in KINDS or area not in AREAS:
        raise ValueError('请选择反馈类型和相关模块。')
    body = data['message'].strip()
    if not 1 <= len(body) <= 600 or '\0' in body:
        raise ValueError('请填写 1 到 600 个字符的问题描述。')
    body.encode('utf-8')
    contact = address(data['contact']) if data['contact'] else ''
    subject = f'[BioAgent] {kind} · {area}'
    return subject, body + (f'\n\n回复邮箱  {contact}' if contact else ''), contact


class Feedback:
    def __init__(self):
        self.recipient = address(os.environ['BIOAGENT_FEEDBACK_TO']) if os.environ.get('BIOAGENT_FEEDBACK_TO') else ''
        self.host = os.environ.get('BIOAGENT_SMTP_HOST')
        self.sender = os.environ.get('BIOAGENT_SMTP_FROM')
        self.password = os.environ.get('BIOAGENT_SMTP_PASSWORD')
        self.direct = bool(self.recipient and self.host and self.sender and self.password)
        if self.direct:
            address(self.sender)
        self.lock = threading.Lock()
        self.next_send = 0.0

    def public(self):
        return dict(recipient=self.recipient, direct=self.direct, kinds=KINDS, areas=AREAS)

    def send(self, data):
        if not self.direct:
            return {'error':'请通过邮件应用发送反馈。'}, 503
        subject, body, contact = compose(data)
        msg = EmailMessage()
        msg['To'], msg['From'], msg['Subject'] = self.recipient, self.sender, subject
        msg['Date'] = formatdate(localtime=True)
        msg['Message-ID'] = make_msgid(domain=self.sender.split('@')[1])
        if contact:
            msg['Reply-To'] = contact
        msg.set_content(body)
        with self.lock:
            now = time.monotonic()
            if now < self.next_send:
                return {'error':'请稍后再提交，每分钟可直接发送一次。'}, 429
            self.next_send = now + 60
        try:
            with smtplib.SMTP_SSL(self.host, 465, timeout=12, context=ssl.create_default_context()) as smtp:
                smtp.login(self.sender, self.password)
                smtp.send_message(msg, from_addr=self.sender, to_addrs=[self.recipient])
        except (OSError, smtplib.SMTPException, UnicodeError):
            return {'error':'无法确认邮件是否已提交，请检查邮件服务。反馈内容已保留。'}, 502
        return {'accepted': True}, 200
