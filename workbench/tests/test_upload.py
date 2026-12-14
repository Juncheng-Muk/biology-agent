import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from bioagent import web, upload

TEXT='\ufeffgene_id,甲,乙,丙,丁\r\nBRCA1,10,0,100,75\r\nGene-2,15,30,0,25\r\n'
DATA=dict(text=TEXT,name='计数表.csv')
ROLES=dict(甲='control',乙='control',丙='treated',丁='treated')


class UploadTests(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.state=Path(temp.name)

    def ask(self,q,data=DATA):
        with patch('bioagent.web.Sandbox',side_effect=AssertionError('public fallback')):
            return web.execute(self.state,web.prepare(self.state,q,dataset=data))

    def test_matrix(self):
        for data in (TEXT,TEXT.replace(',','\t')):
            meta,_=upload.inspect(data,'1.txt')
            self.assertEqual(meta['samples'],list(ROLES))
            self.assertEqual(meta['totals'],[25,30,100,100])
            self.assertEqual(meta['detected'],[2,1,1,2])
        for bad in ['a,b,b\ng,1,2','a,b\ng,0\ng,1','a,b\ng,1.5','a,b\ng,NaN','a,b\ng,-1',
                    'a,b\ng,','a,b\n=1,1','a,b\n+1,0','a,b\ng,1,2','a,b','a,b\n,2','a,TPM\ng,0']:
            with self.subTest(bad=bad),self.assertRaises(ValueError):
                upload.inspect(bad,'x.csv')

    def test_group_file(self):
        samples=['A','B']
        self.assertEqual(upload.parse_groups('sample,condition\nB,t\nA,c',samples),['c','t'])
        for text in ['sample,condition\nB,t\nB,c','sample,condition\nA,t\nB,t','sample,condition\nC,t\nA,c']:
            with self.assertRaises(ValueError):
                upload.parse_groups(text,samples)

    def test_qc_then_gene(self):
        job=self.ask('我的数据每个样本的文库大小是多少？')
        self.assertEqual(job['status'],'done')
        self.assertEqual(job['qc'][1]['zero_percent'],50)
        self.assertNotIn('counts.input',job['files'])
        root=self.state/job['id']
        self.assertEqual((root/'counts.input').read_bytes(),TEXT.encode())
        follow=self.ask('查看 brca1 的表达',dict(id=job['id'],conditions=ROLES))
        self.assertEqual(follow['expression'][2]['cpm'],1000000)
        self.assertIn('处理组平均',follow['answer'])
        self.assertIn('gene_expression.tsv',follow['files'])
        summary=web.read(self.state/follow['id']/'jobs/rnaseq/result.json')
        self.assertEqual(summary['input_sha256'],hashlib.sha256(TEXT.encode()).hexdigest())
        self.assertEqual(self.ask('查看 Gene-2 表达量')['expression'][0]['count'],15)
        (root/'counts.input').write_text('changed')
        self.assertEqual(self.ask('样本质控',dict(id=job['id']))['status'],'error')

    def test_no_wrong_data_or_inference(self):
        for q in ['GSE18508 质控','做GO富集','TP53 的表达是多少？','两组的差异基因','配对差异分析']:
            job=self.ask(q)
            self.assertEqual(job['status'],'error',q)
            self.assertEqual(job['files'],[])
        with self.assertRaises(ValueError):
            web.prepare(self.state,'请分析我的数据')
        for data in [dict(id='../'),dict(DATA,conditions={'X':'treated'}),dict(DATA,independent='true')]:
            with self.assertRaises(ValueError):
                self.ask('质控',data)
        data=dict(DATA,conditions=ROLES)
        self.assertIn('确认',self.ask('差异分析',data)['answer'])
        data['independent']=True
        self.assertIn('FDR',self.ask('差异表达 FDR < 1.3',data)['answer'])
        with patch('bioagent.de.run_uploaded',side_effect=ValueError('fit')) as worker:
            self.assertEqual(self.ask('差异基因 FDR < 1%',data)['answer'],'fit')
            self.assertEqual(worker.call_args.args[1:3],(list(ROLES.values()),.01))

    def test_template_and_warning(self):
        sample=web.WEB/'counts-example.csv'
        text=sample.read_bytes().decode()
        meta,_=upload.inspect(text,sample.name)
        self.assertEqual(meta['genes'],600)
        roles=upload.parse_groups((web.WEB/'groups-example.csv').read_text(),meta['samples'])
        self.assertEqual(roles,['control']*3+['treated']*3)
        self.assertEqual(upload.fit_note(self.state),'')
        (self.state/'fit.log').write_text('Switching to a mean-based dispersion trend.')
        self.assertIn('均值法',upload.fit_note(self.state))
