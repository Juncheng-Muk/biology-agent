"""Verify two independent groups in the local-only upload path."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import random
import tempfile
import unittest

from bioagent import de


class UploadedDE(unittest.TestCase):
    groups = ['control','treated'] * 3

    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.out = self.root / 'results'
        self.matrix = self.root / 'counts.tsv'
        self.matrix.write_text('gene_id\t01\t02\t03\t04\t05\t06\n', encoding='utf-8')

    def test_no_untrusted_path_or_fallback(self):
        with self.assertRaises(ValueError):
            de.run({'dataset':'uploaded','matrix':str(self.matrix)}, self.out)
        with self.assertRaises(ValueError):
            de.run_uploaded(self.root/'absent.tsv', self.groups, .05, self.out)
        for groups, alpha in [
                (['control','treated'] * 2,.05), (['control']*5+['treated'],.05),
                (['treatment','control']*3,.05), (self.groups,1.0), (self.groups,float('nan'))]:
            with self.subTest(groups=groups,alpha=alpha), self.assertRaises(ValueError):
                de.run_uploaded(self.matrix, groups, alpha, self.out)
        self.assertFalse(self.out.exists())

    @unittest.skipUnless(importlib.util.find_spec('pydeseq2'), 'requires RNA-seq statistics environment')
    def test_real_fit_and_outputs(self):
        rng = random.Random(48)
        with self.matrix.open('a', encoding='utf-8') as f:
            f.write('0001\t21\t950\t22\t800\t25\t900\n'
                    'NA\t700\t25\t850\t21\t735\t24\n'
                    'filtered\t0\t0\t0\t1\t0\t0\n')
            for i in range(240):
                avg = rng.uniform(10,400)
                counts = [max(1, round(rng.gammavariate(15, avg/15))) for _ in self.groups]
                f.write('g%d\t%s\n' % (i, '\t'.join(map(str,counts))))
        summary = de.run_uploaded(self.matrix, self.groups, .01, self.out)
        self.assertEqual(summary, json.loads((self.out/'result.json').read_text()))
        self.assertEqual(summary['dataset'],'uploaded')
        self.assertEqual(summary['contrast'],'treated / control')
        self.assertEqual(summary['input_sha256']['counts.tsv'],hashlib.sha256(self.matrix.read_bytes()).hexdigest())
        self.assertNotIn('GSE18508',de.explain(summary))
        self.assertTrue((self.out/'ma_plot.png').read_bytes().startswith(b'\x89PNG'))
        with (self.out/'samples.tsv').open() as f:
            samples = list(csv.DictReader(f,delimiter='\t'))
        self.assertEqual([s['sample'] for s in samples],['01','02','03','04','05','06'])
        self.assertEqual([s['condition'] for s in samples], self.groups)
        with (self.out/'differential_expression.tsv').open() as f:
            rows = {r['gene_id']:r for r in csv.DictReader(f,delimiter='\t')}
        self.assertEqual(len(rows),243)
        self.assertEqual(rows['0001']['direction'],'up')
        self.assertEqual(rows['NA']['direction'],'down')
        self.assertEqual(rows['filtered']['status'],'low_count')
        testable = [r for r in rows.values() if r['padj']!='NA']
        self.assertEqual(summary['n_adjusted'],len(testable))
        self.assertEqual(summary['significant'],sum(float(r['padj']) < .01 for r in testable))
        self.assertEqual([r['padj'] for r in summary['top']], sorted(float(r['padj']) for r in testable)[:10])
