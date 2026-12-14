import json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from bioagent.analysis import DEFAULT
from bioagent.transport import Demo,Live,content
from bioagent.__main__ import result_for,monitor

class Cases(unittest.TestCase):
    def setUp(self):
        self.t=tempfile.TemporaryDirectory();self.addCleanup(self.t.cleanup);self.root=Path(self.t.name)
        self.d=Demo(self.root);self.sid=self.d.session(self.root)
    def ask(self,q):
        a=self.d.send(self.sid,dict(type='user.message',content=content(q)))
        return monitor(self.d,self.root,self.sid,a['id'],self.d.watch(self.sid),timeout=2)
    def test_qc_multiple_turns(self):
        self.assertIn('14,599',self.ask(DEFAULT));self.assertIn('FBgn0000008',self.ask('compare FBgn0000008'))
        self.assertEqual(len(list((self.root/'jobs').glob('*/job.json'))),2)
    def test_unknown_gene(self):self.assertIn('没有该基因',self.ask('compare FBgn9999999'))
    def test_unknown_dataset(self):self.assertIn('仅支持',self.ask('GSE999 样本'))
    def test_replay(self):
        self.ask(DEFAULT);h=self.d.history(self.sid)
        with patch('bioagent.__main__.run',side_effect=AssertionError('duplicate')):
            r=result_for(self.root,self.sid,next(e for e in h if e['type']=='agent.custom_tool_use'))
            self.assertEqual(r['groups'],{'treated':3,'untreated':4})
            self.assertIn('14,599',monitor(self.d,self.root,self.sid,h[0]['id'],self.d.watch(self.sid)))
    def test_recover_after_callback_loss(self):
        a=self.d.send(self.sid,dict(type='user.message',content=content(DEFAULT)))
        with patch.object(self.d,'send',side_effect=OSError('断线')):
            with self.assertRaises(OSError):monitor(self.d,self.root,self.sid,a['id'],self.d.watch(self.sid))
        with patch('bioagent.__main__.run',side_effect=AssertionError('duplicate')):
            self.assertIn('14,599',monitor(self.d,self.root,self.sid,a['id'],self.d.watch(self.sid)))
    def test_live_payload(self):
        live=Live('test-only')
        with patch.object(live,'request',side_effect=[{'id':'agt','version':1},{'id':'env'},{'id':'ses'}]) as req:
            self.assertEqual(live.session(self.root),'ses')
            self.assertEqual(req.call_args_list[-1].args[1]['environment_id'],'env')
            self.assertEqual(req.call_args_list[0].args[1]['tools'][1]['type'],'custom')
