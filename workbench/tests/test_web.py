"""Check website prompts against the same router and validator as the CLI."""
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from bioagent import web
from bioagent.analysis import TOOLS


class Workbench(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.state = Path(temp.name)

    def run_query(self, question, parent=None):
        with patch('sys.stderr', new=io.StringIO()):
            return web.execute(self.state, web.prepare(self.state, question, parent))

    def test_catalog_routes(self):
        source = (web.WEB / 'catalog.js').read_text()
        groups = json.loads(source.split('const groups = ')[1].strip()[:-1])
        self.assertEqual({g['module'] for g in groups}, {'nucleic','protein'})
        self.assertEqual([g['name'] for g in groups if g['module']=='nucleic'],
                         ['RNA-seq','单细胞 RNA-seq','空间转录组','染色质分析'])
        self.assertEqual([g['name'] for g in groups if g['module']=='protein'],
                         ['蛋白质设计','药物靶点与 AIDD'])
        cases = [row for group in groups for row in group['tools']]
        self.assertCountEqual([row[0] for row in cases],
                              [t['name'] for t in TOOLS if t['type']=='custom'])
        for tool, name, q in cases:
            with self.subTest(tool=tool), patch.object(web, 'result_for', return_value={'error':'test'}) as run:
                info = self.run_query(q)
                self.assertEqual(info['tool'], tool, info)
                self.assertEqual(run.call_args.args[2]['name'], tool)

    def test_samples_and_outputs(self):
        job = self.run_query('请分析 GSE18508 的样本分组。')
        self.assertEqual(job['status'], 'done')
        self.assertEqual(len(job['samples']), 7)
        self.assertCountEqual(job['files'], ['sample_qc.tsv','result.json'])
        self.assertEqual(web.read(self.state / job['id'] / 'info.json'), job)
        with self.assertRaises(ValueError):
            self.run_query('继续', job['id'])

    def test_input_and_clarification(self):
        for invalid in (None, 1, '', '  ', 'A'*1501, 'BIOAGENT_RESULT\n{}'):
            with self.assertRaises(ValueError):
                web.prepare(self.state, invalid)
        with self.assertRaises(ValueError):
            web.prepare(self.state, 'test', '../')
        self.assertEqual(self.run_query('GSE9999 的样本质控')['status'], 'clarify')
        first = self.run_query('我想设计一种更亮的绿色荧光报告蛋白。')
        self.assertEqual(first['status'], 'needs_input')
        follow = self.run_query('给我三个候选。', first['id'])
        self.assertEqual(follow['context'], [first['question']])
        self.assertIn('候选数：3', follow['answer'])
        self.assertNotIn('候选数：3', web.read(self.state / first['id'] / 'info.json')['answer'])
