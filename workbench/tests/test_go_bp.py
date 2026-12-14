import json
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
from bioagent import go_bp
from bioagent.sandbox_cli import plan_for

class GoTests(unittest.TestCase):
    def test_tail_and_family(self):
        self.assertAlmostEqual(go_bp.upper_tail(10,4,3,2),1/3)
        rows=go_bp.enrich({'a':['A',range(10)],'b':['B',range(10,20)]},set(range(5)),set(range(20)))
        self.assertEqual([r['hits'] for r in rows],[5,0])
        self.assertAlmostEqual(rows[0]['q'], rows[0]['p']*2)

    def test_go_precedence_and_single_direction(self):
        p=go_bp.candidate_plan('GSE18508 下调的差异表达基因有哪些 GO 生物过程？')
        self.assertEqual(plan_for(json.dumps(p))['direction'],'down')
        with TemporaryDirectory() as tmp:
            r=go_bp.run({k:v for k,v in p.items() if k!='tool'},Path(tmp))
            self.assertEqual(set(r['groups']),{'down'})
            self.assertEqual(r['groups']['down']['mapped'],445)
        self.assertIsNone(go_bp.candidate_plan('GSE123 GO 富集'))

    def test_published_conversation(self):
        root=go_bp.ROOT/'examples/pasilla-go-bp'
        conv=json.loads((root/'conversation.json').read_text())
        self.assertEqual(conv['plan']['tool'],go_bp.NAME)
        self.assertEqual(conv['result'],json.loads((root/'result.json').read_text()))
        self.assertEqual(go_bp.explain(conv['result']),conv['answer'])
