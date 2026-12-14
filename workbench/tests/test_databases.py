"""Offline tests for the workbench's public metadata API."""
import unittest
from unittest.mock import patch

from bioagent import databases as db


class Databases(unittest.TestCase):
    def test_validation(self):
        with patch.object(db, 'fetch') as fetch:
            for data in (dict(source='other',query='abc'), dict(source='gene',query=' '),
                         dict(source='gene',query='abc',file='private.csv'),
                         dict(source='uniprot',query='A' * 121),
                         dict(source='gene',query='a',taxon='10090 OR 9606')):
                with self.assertRaises(ValueError):
                    db.lookup(data)
            fetch.assert_not_called()

    @patch.object(db, 'ncbi')
    def test_gene(self, ncbi):
        ncbi.side_effect = [{'esearchresult':{'count':'1','idlist':['7157']}},
                            {'result':{'7157':{'uid':'7157','name':'TP53','chromosome':'17',
                              'organism':{'taxid':9606,'scientificname':'Homo sapiens'}}}}]
        result = db.lookup(dict(source='gene',query=' TP53 ',taxon='9606'))
        self.assertEqual(ncbi.call_args_list[0].kwargs['term'],'TP53[sym] AND txid9606[Organism:exp]')
        self.assertEqual(ncbi.call_args_list[1].kwargs['id'],'7157')
        self.assertEqual(result['records'][0]['symbol'],'TP53')
        self.assertEqual(result['records'][0]['taxon'],9606)
        self.assertEqual(result['mode'],'基因符号')

    @patch.object(db, 'ncbi')
    def test_no_cross_species_fallback_for_id(self, ncbi):
        ncbi.return_value = {'esearchresult':{'count':'0','idlist':[]}}
        self.assertEqual(db.lookup(dict(source='gene',query='7157',taxon='10090'))['records'],[])
        self.assertEqual(ncbi.call_count,1)
        self.assertIn('7157[uid]',ncbi.call_args.kwargs['term'])

    @patch.object(db, 'fetch')
    def test_protein(self, fetch):
        fetch.return_value = ({'results':[{'primaryAccession':'P04637','sequence':{'length':393},
          'genes':[{'geneName':{'value':'TP53'}}],
          'proteinDescription':{'recommendedName':{'fullName':{'value':'p53'}}},
          'comments':[{'commentType':'FUNCTION','texts':[{'value':'annotation'}]},
                      {'commentType':'SUBCELLULAR LOCATION','subcellularLocations':[{'location':{'value':'Nucleus'}}]}]}]},
          {'x-total-results':'1'})
        r = db.lookup(dict(source='uniprot',query='p04637',taxon='9606'))
        self.assertEqual(fetch.call_args.args[1]['query'],'accession:P04637 AND organism_id:9606')
        self.assertEqual(r['records'][0]['length'],393)
        self.assertEqual(r['records'][0]['location'],'Nucleus')
        self.assertEqual(r['records'][0]['summary'],'annotation')
        self.assertEqual(r['total'],1)

    @patch.object(db, 'fetch')
    def test_fallback_and_limit(self, fetch):
        fetch.side_effect = [({'results':[]},{}),
                             ({'results':[{'primaryAccession':'P04637'}]*12},{'x-total-results':'50'})]
        r = db.lookup(dict(source='uniprot',query='example'))
        self.assertEqual(fetch.call_args_list[0].args[1]['query'],'gene_exact:example')
        self.assertEqual(r['mode'],'关键词')
        self.assertEqual(r['total'],50)
        self.assertEqual(len(r['records']),10)

    @patch.object(db, 'fetch', return_value=({'unexpected':True},{}))
    def test_bad_response(self, _):
        with self.assertRaises(db.LookupFailure):
            db.lookup(dict(source='gene',query='7157'))
