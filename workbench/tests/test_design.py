import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bioagent import design
from bioagent.__main__ import result_for
from bioagent.openapi import Sandbox
from bioagent.sandbox_cli import drive,new_id,plan_for
from bioagent.sandbox_mock import MockWire

class DesignTests(unittest.TestCase):
    def test_turns_share_session_and_execute_requested_count(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            api=Sandbox('mock-key','mock-user','1|web.test','sandbox.invalid','mock',MockWire(root/'mock.json'))
            sid=api.session()
            def turn(q):
                j=dict(stage='plan_new',question=q,session=sid,plan_id=new_id(),report_id=new_id())
                drive(api,root,j,result_for,0)
                return j['result']
            first=turn('我想设计一种更亮的绿色荧光报告蛋白')
            self.assertEqual(first['status'],'needs_input')
            self.assertIsNone(first['selection'])
            second=turn('最多改两处')
            self.assertIsNone(second['brief']['candidate_count'])
            last=turn('3')
            self.assertEqual(last['brief']['substitution_rule'],'at_most')
            self.assertEqual(last['turns'],['我想设计一种更亮的绿色荧光报告蛋白','最多改两处','3'])
            self.assertEqual(last['selection']['scaffold'],'avGFP')
            self.assertEqual(len(last['design_result']['proposals']),3)
            self.assertIsNone(design.route('3',last))

    def test_unmet_constraints_and_unknown_function(self):
        with tempfile.TemporaryDirectory() as d, patch.object(design.gfp,'run',side_effect=AssertionError('早于追问执行')):
            for q in ['我想设计一个发绿色荧光的蛋白，希望亮度更高，最多改一处，给我3个候选',
                      '我想设计一种更亮的绿色荧光报告蛋白，耐热，双替换，给我3个候选',
                      '我需要一种识别葡萄糖的蛋白，双替换，给我3个候选',
                      '我想设计一种更亮的绿色荧光蛋白，但不要用avGFP，双替换，给我3个候选']:
                r=design.run({'turns':[q]},Path(d))
                self.assertEqual(r['status'],'needs_input')
                self.assertIsNone(r['selection'])
    def test_schema_and_routing(self):
        self.assertIsNone(design.route('分析 GSE18508'))
        with self.assertRaises(ValueError):
            plan_for(json.dumps(dict(tool=design.NAME,turns='自由文本')))
        b=design.extract(['我想设计一个发绿色荧光的蛋白，希望亮度更高'])
        self.assertIsNone(b['candidate_count'])
        self.assertEqual(b['goal'],'提高荧光亮度')
