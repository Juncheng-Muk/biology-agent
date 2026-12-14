import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from bioagent import assays, peaks
from bioagent.sandbox_cli import plan_for


class Assays(unittest.TestCase):
    def test_natural_language(self):
        for question,tool in [
                ('PBMC3k 单细胞聚类','scrna_profile'),('ENCFF972TMS 峰有多少','atac_peak_profile'),
                ('CTCF ChIP-seq 峰宽','chip_peak_profile'),('CTCF 和 ATAC 重叠多少','chromatin_overlap'),
                ('ATAC FRiP','clarify'),('GSE18508 的单细胞质控','clarify'),
                ('单细胞 ATAC 聚类','clarify'),('ChIP-seq H3K27ac 峰宽','clarify')]:
            with self.subTest(question=question):
                plan=assays.route(question)
                self.assertEqual(plan['tool'],tool)
                self.assertEqual(plan_for(json.dumps(plan)),plan)
        self.assertIsNone(assays.route('GSE18508 差异表达'))

    def test_whitelisted_args(self):
        for plan in [dict(tool='scrna_profile',dataset='GSE18508'),
                     dict(tool='atac_peak_profile',dataset='ENCFF972TMS',path='/tmp/x')]:
            with self.assertRaises(ValueError):
                plan_for(json.dumps(plan))

    def test_half_open_intersection(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            def bed(name, intervals):
                path=root/name
                path.write_text(''.join(f'{c}\t{x}\t{y}\t.\t0\t.\t1\t0\t0\n' for c,x,y in intervals))
                return path
            a=bed('a.bed',[('chr1',10,20),('chr1',12,13),('chr1',22,23),('chr2',10,12)])
            b=bed('b.bed',[('chr1',13,22),('chr1',18,24)])
            result=peaks.overlap(a,b,root)
            self.assertEqual((result['atac_hits'],result['chip_hits']),(2,2))
            self.assertEqual((result['atac_bp'],result['chip_bp'],result['shared_bp']),(13,11,8))
            self.assertEqual(result['jaccard'],0.5)

    def test_registry_compatibility_and_integrity(self):
        items=assays.registry()
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            items['chip']['assembly']='hg19'
            (root/'manifest.json').write_text(json.dumps(items))
            with patch.object(assays,'MANIFEST',root/'manifest.json'):
                self.assertEqual(assays.route('ATAC 和 ChIP 峰求交')['tool'],'clarify')
                (root/items['atac']['peaks']).write_bytes(b'wrong file')
                with self.assertRaisesRegex(ValueError,'数据校验失败'):
                    assays.run('atac_peak_profile',{'dataset':items['atac']['id']},root)
