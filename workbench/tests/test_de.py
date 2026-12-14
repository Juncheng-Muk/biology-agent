import csv
import json
import math
from pathlib import Path
import unittest
from bioagent.de import candidate_plan,validate,explain
from bioagent.sandbox_cli import plan_for
from bioagent.analysis import TOOLS

class RoutingTests(unittest.TestCase):
    def test_de_routes(self):
        p=candidate_plan('GSE18508 中 FBgn0003360 是否显著？FDR<1%')
        self.assertEqual(plan_for(json.dumps(p)),{'tool':'rnaseq_de','dataset':'GSE18508','gene':'FBgn0003360','alpha':.01})
        self.assertEqual(plan_for(json.dumps(candidate_plan('哪些基因下调？')))['alpha'],.05)
        self.assertIn('rnaseq_de',[t.get('name') for t in TOOLS])
    def test_other_routes(self):
        self.assertIsNone(candidate_plan('GSE18508 有多少样本？'))
        self.assertIsNone(candidate_plan('GSE123 哪些基因差异表达？'))
    def test_reject_inputs(self):
        for bad in [{'alpha':True},{'alpha':0},{'alpha':float('nan')},{'gene':'-x'},{'script':'x'}]:
            with self.assertRaises(ValueError):validate(dict(dataset='GSE18508',**bad))

class PublishedRunTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=Path(__file__).resolve().parents[1]/'examples/pasilla-de'
        cls.s=json.loads((cls.p/'result.json').read_text())
        with (cls.p/'differential_expression.tsv').open() as f:
            cls.rows={r['gene_id']:r for r in csv.DictReader(f,delimiter='\t')}
    def test_all_rows_and_counts(self):
        s=self.s;rows=self.rows.values()
        self.assertEqual(len(self.rows),14599)
        self.assertEqual(sum(int(r['total_count'])>=10 for r in rows),9921)
        self.assertEqual(sum(r['baseMean']!='NA' for r in rows),s['n_fitted'])
        usable=[r for r in rows if r['padj']!='NA']
        self.assertEqual(len(usable),s['n_adjusted'])
        hit=[r for r in usable if float(r['padj'])<s['alpha']]
        self.assertEqual(len(hit),s['significant'])
        self.assertEqual(sum(float(r['log2FoldChange'])>0 for r in hit),s['up'])
        self.assertEqual(len(hit)-s['up'],s['down'])
    def test_bh_recomputed(self):
        vals=sorted((float(r['pvalue']),float(r['padj'])) for r in self.rows.values() if r['padj']!='NA')
        best=1.
        for i in range(len(vals),0,-1):
            p,q=vals[i-1];best=min(best,p*len(vals)/i)
            self.assertTrue(math.isclose(q,best,rel_tol=2e-11,abs_tol=1e-300))
    def test_independent_reference(self):
        # Rounded unshrunk effects from the upstream PyDESeq2 pasilla tutorial, treated / untreated.
        for gene,want in [('FBgn0003360',-3.126596),('FBgn0039155',-4.619895)]:
            self.assertAlmostEqual(float(self.rows[gene]['log2FoldChange']),want,delta=.03)
        self.assertEqual(self.s['groups'],{'treated':3,'untreated':4})
    def test_linked_answer(self):
        record=json.loads((self.p/'conversation.json').read_text())
        self.assertEqual(record['plan']['tool'],'rnaseq_de')
        self.assertEqual(record['answer'],explain(self.s))
        self.assertEqual(record['result'],self.s)
