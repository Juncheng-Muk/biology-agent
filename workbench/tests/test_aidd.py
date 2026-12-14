import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path

from bioagent import aidd, gfp
from bioagent.sandbox_cli import plan_for


class ProteinAIDD(unittest.TestCase):
    def test_routing_and_argument_scope(self):
        for question, tool in [('比较 CA1 与 CA2 靶点','ca_panel_review'),
                               ('4M2U 的晶体结构','ca_structure_review'),
                               ('avGFP 亮度排序','gfp_design_review'),
                               ('avGFP 提名候选','gfp_design_propose'),
                               ('为 avGFP 从头设计序列','clarify')]:
            plan = aidd.route(question)
            self.assertEqual(plan['tool'], tool)
            self.assertEqual(plan_for(json.dumps(plan)), plan)
        with self.assertRaises(ValueError):
            plan_for('{"tool":"gfp_design_propose","dataset":"other"}')

    def test_geometry_and_biochemical_comparison(self):
        with tempfile.TemporaryDirectory() as d:
            s=aidd.structure(Path(d))
            self.assertEqual(s['nearest_atom'],'N13')
            self.assertAlmostEqual(s['zinc_distance_A'],2.04,places=2)
        b,d=aidd.panel('selectivity')['comparisons']
        self.assertLess(b['CA2_Ki_nM'],d['CA2_Ki_nM'])
        self.assertLess(b['selectivity'],d['selectivity'])

    def test_unmeasured_proposals_and_holdout(self):
        with tempfile.TemporaryDirectory() as temp:
            out=Path(temp)
            r=gfp.run(out,propose=True)
            with gzip.open(gfp.DATA/'amino_acid_genotypes_to_brightness.tsv.gz','rt') as f:
                original={frozenset(row['aaMutations'].split(':')) for row in csv.DictReader(f,delimiter='\t')}
            proposed=[frozenset(p['source_variant_id'].split(':')) for p in r['proposals']]
            self.assertEqual(len(set(proposed)),10)
            self.assertTrue(all(len(v)==2 and v not in original and all({s} in original for s in v) for v in proposed))
            with (out/'heldout_ranking.tsv').open() as f:
                tested=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(tested),r['test'])
            self.assertTrue(all(gfp.holdout([int(gfp.TOKEN.fullmatch(t)[2]) for t in row['source_variant_id'].split(':')]) for row in tested))
            self.assertLess(r['rmse'],r['baseline_rmse'])
