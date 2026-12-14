import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.parse import urlsplit
from bioagent.__main__ import result_for
from bioagent.openapi import APIError, Sandbox, dispatch_base
from bioagent.sandbox_cli import drive, new_id, plan_for
from bioagent.sandbox_mock import MockWire
from bioagent.transport import write_json

class SandboxTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);self.mock=MockWire(self.root/'fixture.json')
        self.requests=[]
        def wire(url,h,b):
            self.requests.append((url,h.copy(),b))
            return self.mock(url,h,b)
        self.api=Sandbox('mock-key','mock-user','1|web.0123456789abcdef','sandbox.invalid','mock',wire)
    def job(self,question):
        j=dict(mode='sandbox-mock',session=self.api.session(),question=question,stage='plan_new',plan_id=new_id(),report_id=new_id())
        write_json(self.root/'pending.json',j)
        return j
    def test_contract_and_real_data(self):
        j=self.job('GSE18508 有几个样本？');a=drive(self.api,self.root,j,result_for,0)
        self.assertIn('12,359',a)
        submits=[(url,h,b) for url,h,b in self.requests if url.endswith('/prompt_async')]
        self.assertEqual(len(submits),2)
        self.assertEqual(submits[0][0],submits[1][0])
        self.assertNotEqual(submits[0][2]['messageID'],submits[1][2]['messageID'])
        self.assertIn('BIOAGENT_RESULT',str(submits[1][2]))
        for url,h,b in self.requests:
            if urlsplit(url).hostname=='www.dumate.cn':
                self.assertEqual(h['Authorization'],'Bearer mock-key')
            else:self.assertNotIn('mock-key',str(h))
        stored=''.join(f.read_text() for f in self.root.rglob('*.json'))
        for secret in ['mock-key',self.api.token]:self.assertNotIn(secret,stored)
    def test_gene(self):
        j=self.job('比较 FBgn0000008 的表达。')
        self.assertIn('+0.035',drive(self.api,self.root,j,result_for,0))
        self.assertEqual(92,j['result']['counts']['untreated1'])
    def test_clarification_no_jobs(self):
        j=self.job('分析 GSE999 的样本')
        self.assertIn('限 GSE18508',drive(self.api,self.root,j,result_for,0))
        self.assertFalse((self.root/'jobs').exists())
    def test_token_preemptive_refresh(self):
        sid=self.api.session();old=self.api.token;self.api.expiry-=3500
        self.api.action('DescribeSessionStatus')
        headers=[h for url,h,b in self.requests if url.endswith('DescribeToken')]
        self.assertEqual(len(headers),2);self.assertEqual(headers[1]['X-Dumate-Token'],old)
        self.assertNotEqual(self.api.token,old)
    def test_business_401_refresh_only_once(self):
        self.api.session();original=self.api.wire;calls=[]
        def reject(url,h,b):
            if url.endswith('DescribeSessionStatus'):calls.append(1);return 200,{'code':'401','message':'PermissionDenied'}
            return original(url,h,b)
        self.api.wire=reject
        with self.assertRaises(APIError):self.api.action('DescribeSessionStatus')
        self.assertEqual(len(calls),2)
    def test_http401_recovers(self):
        self.api.session();original=self.api.wire;once=[True]
        def reject(url,h,b):
            if url.endswith('DescribeSessionStatus') and once:
                once.pop();return 401,None
            return original(url,h,b)
        self.api.wire=reject
        self.assertIsInstance(self.api.action('DescribeSessionStatus'),dict)
        self.assertFalse(once)
    def test_non_auth_failure_not_retried(self):
        self.api.session()
        with patch.object(self.api,'wire',return_value=(429,None)) as w:
            with self.assertRaises(APIError):self.api.action('DescribeSessionStatus')
            self.assertEqual(1,w.call_count)
    def test_old_answer_cannot_satisfy_wait(self):
        j=self.job('样本');self.api.submit(j['session'],j['plan_id'],'plan','样本')
        with self.assertRaises(TimeoutError):self.api.wait(j['session'],j['report_id'],timeout=.01,poll=.001)
    def test_interrupted_second_reply(self):
        j=self.job('样本');wait=self.api.wait
        def interrupted(s,m,**kw):
            if m==j['report_id']:raise TimeoutError('模拟断线')
            return wait(s,m,**kw)
        with patch.object(self.api,'wait',side_effect=interrupted):
            with self.assertRaises(TimeoutError):drive(self.api,self.root,j,result_for,0)
        restored=json.loads((self.root/'pending.json').read_text())
        with patch.object(self.api,'submit',side_effect=AssertionError('重复提交')):
            self.assertIn('14,599',drive(self.api,self.root,restored,lambda *x:self.fail('重复执行'),0))
    def test_invalid_model_plan_archived(self):
        j=self.job('样本')
        with patch.object(self.api,'wait',return_value='{"tool":"unknown"}'):
            with self.assertRaises(ValueError):drive(self.api,self.root,j,result_for,0)
        self.assertFalse((self.root/'pending.json').exists())
        self.assertEqual('rejected',json.loads((self.root/(j['plan_id']+'.json')).read_text())['stage'])
    def test_no_freeform_parameters(self):
        for p in [{'tool':'rnaseq_qc','dataset':'else'}, {'tool':'rnaseq_qc','dataset':'GSE18508','path':'data'}, {'tool':'gene_effect','dataset':'GSE18508','gene':22}]:
            with self.assertRaises(ValueError):plan_for(json.dumps(p))
    def test_dispatch_config(self):
        for h,r in [('http://a.test','good'),('a.test/query','good'),('a.test','../x'),('user@a.test','ok')]:
            with self.assertRaises(ValueError):dispatch_base(h,r)
