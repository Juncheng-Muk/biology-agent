"""Offline fixtures for E-utilities, record selection, and analysis reports."""
import gzip
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from bioagent import databases as db, record_analysis as ra, web


class Records(unittest.TestCase):
    @patch.object(db,'ncbi')
    def test_geo_exact(self,ncbi):
        ncbi.side_effect=[{'esearchresult':{'count':'1','idlist':['12']}},
                          {'result':{'12':{'accession':'GSE52778','n_samples':16,
                                         'samples':[{'accession':'GSM1','title':'first'}]}}}]
        r=db.lookup(dict(source='geo',query='gse52778'))
        self.assertEqual('GSE52778[ACCN] AND GSE[ETYP]',ncbi.call_args_list[0].kwargs['term'])
        self.assertEqual(r['records'][0]['samples'][0]['id'],'GSM1')

    @patch.object(db,'ncbi')
    def test_article_pages_and_abstract(self,ncbi):
        xml=b"""<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>11</PMID><Article>
        <ArticleTitle>Article <i>title</i></ArticleTitle><Journal><JournalIssue><PubDate>
        <Year>2020</Year></PubDate></JournalIssue></Journal><Abstract><AbstractText Label="A">First.</AbstractText>
        <AbstractText>Second.</AbstractText></Abstract></Article></MedlineCitation></PubmedArticle></PubmedArticleSet>"""
        ncbi.side_effect=[{'esearchresult':{'count':'11','idlist':['11']}},xml]
        r=db.lookup(dict(source='pubmed',query='data',page=2))
        self.assertEqual(ncbi.call_args_list[0].kwargs['retstart'],10)
        self.assertEqual(r['records'][0]['name'],'Article title')
        self.assertEqual(r['records'][0]['summary'],'A First.\nSecond.')
        self.assertEqual(r['records'][0]['year'],'2020')

    def test_run_scope(self):
        data={'expxml':'<Experiment acc="SRX1"/>',
              'runs':'<Run acc="SRR1" total_spots="10" total_bases="25"/><Run acc="SRR2" total_spots="7" total_bases="11"/>'}
        row=db.sra_record(data,'SRR2')
        self.assertEqual(row['spots'],7)
        with tempfile.TemporaryDirectory() as tmp:
            _,stats=ra.overview('sra',[row,db.sra_record(data,'')],Path(tmp))
            self.assertEqual(stats['runs'],2)
            self.assertEqual(stats['bases'],36)
        with self.assertRaises(db.LookupFailure):
            db.sra_record(data,'SRR3')

    def test_invalid_limits(self):
        for page in [True,0,1001,1.2]:
            with self.assertRaises(ValueError):
                db.lookup(dict(source='geo',query='test',page=page))
        with self.assertRaises(ValueError):
            db.public_files('geo','../series')
        with self.assertRaises(ValueError):
            db.public_files('sra','https://example.org')
        with self.assertRaises(ValueError):
            db.xml_root(b'<!ENTITY invalid>')

    @patch.object(db,'fetch')
    def test_file_hosts(self,fetch):
        fetch.return_value=({'result':[dict(bundle='SRR1',status=200,files=[dict(type='sra',size=12,
          locations=[dict(link='https://example.org/x'),dict(link='https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR1/SRR1')])])]}, {})
        files=db.public_files('sra','SRR1')['files']
        self.assertEqual(len(files),1)
        self.assertIn('amazonaws.com/',files[0]['url'])

    def test_selection_and_job(self):
        cache=ra.Searches()
        rows=[dict(id=str(i),name='Study one',journal='Journal',year='2025',authors='Author',doi='',url='',summary='abstract') for i in range(3)]
        token=cache.remember(dict(source='pubmed',database='PubMed',records=rows))['ticket']
        req=dict(ticket=token,ids=['0','2'],action='overview')
        for bad in (dict(ids=['0','0']),dict(ids=['5']),dict(ids=[]),dict(action='matrix'),dict(ticket='other')):
            with self.assertRaises(ValueError):
                cache.select({**req,**bad})
        selected=cache.select(req)
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            job=web.execute(root,web.prepare(root,ra.title(selected)),selected)
            self.assertEqual(job['status'],'done')
            self.assertIn('references.csv',job['files'])
            saved=web.read(root/job['id']/'jobs'/'database'/'result.json')
            self.assertEqual([r['id'] for r in saved['selection']['records']],['0','2'])
        with patch.object(ra.time,'monotonic',return_value=10**14):
            with self.assertRaises(ValueError):
                cache.select(req)

    @patch.object(db,'fetch')
    def test_matrix(self,fetch):
        names=' '.join(f'Dex_LL{i:02d}' for i in range(16))
        fetch.return_value=(gzip.compress((names+'\n'+'1 '*16+'\n'+'0 '*16).encode()),{})
        with tempfile.TemporaryDirectory() as tmp:
            _,res=ra.fpkm(Path(tmp))
            self.assertEqual(res['samples'][0]['mean_fpkm'],0.5)
            self.assertEqual(res['samples'][0]['positive_rows'],1)
            fetch.return_value=(gzip.compress(b'bad header'),{})
            with self.assertRaises(ValueError):
                ra.fpkm(Path(tmp))

    def test_local_subset(self):
        selected=dict(source='geo',database='NCBI GEO',operation='GSE18508',records=[{'id':'GSE18508'}])
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)
            job=web.execute(path,web.prepare(path,ra.title(selected)),selected)
            self.assertEqual(len(job['samples']),7)
            self.assertIn('子集',job['answer'])
