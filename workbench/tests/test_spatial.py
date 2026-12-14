import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from bioagent import assays
from bioagent.sandbox_cli import plan_for


class SpatialRouting(unittest.TestCase):
    def test_registry_and_intents(self):
        cfg=assays.registry()['spatial']
        with tempfile.TemporaryDirectory() as d:
            manifest=Path(d)/'manifest.json'
            manifest.write_text(json.dumps({'spatial': dict(cfg, id='myslice')}))
            with patch.object(assays,'MANIFEST',manifest):
                for question,tool in [('myslice 的组织内 spot 质控','spatial_qc'),
                                      ('myslice 上 SNAP25 的空间表达','spatial_gene'),
                                      ('Visium 空间分布','clarify'),('Visium HD 质控','clarify'),
                                      ('Visium 解卷积','clarify'),('DLPFC-151674 空间表达','clarify')]:
                    plan=assays.route(question)
                    self.assertEqual(plan['tool'],tool)
                    self.assertEqual(plan_for(json.dumps(plan)),plan)
                with self.assertRaises(ValueError):
                    assays.validate('spatial_gene',dict(dataset='myslice',gene=''))


try:
    import h5py
    import numpy as np
    from bioagent import spatial
except ImportError:
    h5py=None


@unittest.skipUnless(h5py is not None,'run worker tests with the analysis environment')
class NumericTests(unittest.TestCase):
    def test_moran_with_isolate_and_no_variation(self):
        rc=[(0,0),(0,2),(0,4),(8,8)]
        v=np.array([1.,0.,1.,400.])
        index,edges,n=spatial.spatial_index(rc,v)
        self.assertAlmostEqual(index,-1)
        self.assertEqual((edges,n),(2,3))
        self.assertIsNone(spatial.spatial_index(rc,np.ones(4))[0])
        self.assertEqual(spatial.spatial_index([(0,0)],np.array([1.])),(None,0,0))

    def test_alignment_and_feature_filter(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            h5=root/'slice.h5'
            with h5py.File(h5,'w') as f:
                m=f.create_group('matrix')
                m['shape']=[3,3]
                m['barcodes']=[b'B',b'A',b'C']
                m['data']=[3,90,2,1]
                m['indices']=[0,2,1,0]
                m['indptr']=[0,2,3,4]
                m['features/id']=[b'G1',b'G2',b'AB1']
                m['features/name']=[b'G',b'H',b'Antibody']
                m['features/feature_type']=[b'Gene Expression',b'Gene Expression',b'Antibody Capture']
            pos=root/'pos.csv'
            pos.write_text(','.join(spatial.COLUMNS)+'\nA,1,0,0,8,9\nB,1,0,2,10,11\nC,0,0,4,12,13\n')
            cfg=dict(id='toy',matrix_h5=h5,positions=pos,gene='g')
            r=spatial.run(cfg,root)
            self.assertEqual((r['spots'],r['gene_umi'],r['total_umi'],r['matrix_off_tissue']),(2,3,5,1))
            with self.assertRaisesRegex(ValueError,'缺失'):
                spatial.run(dict(cfg,gene='unknown'),root)
            pos.write_text('A,1,0,0,8,9\n')
            with self.assertRaisesRegex(ValueError,'未匹配'):
                spatial.run(cfg,root)
