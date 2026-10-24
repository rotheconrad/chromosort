"""Source identity, separate mapping blocks, and region-only graph outsiders."""
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError
from chromosort._assembly import reference_view
from ._support.service import envelope
from chromosort._assembly.schemas import input_schema
from jsonschema import validate

GFA = 'S\ta\tAACCGG\nS\tb\tTTCCGG\nS\tisolated225\tGGTTAA\nL\ta\t+\tb\t-\t4M\n'
FASTA = '>a\nAACCGG\n>b\nTTCCGG\n>isolated225\nGGTTAA\n'


class ReferenceViewTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.project = Project(Path(self.temp.name) / 'project')
        self.source = self.project.call('import_gfa', {'name':'fixture', 'mode':'assembly', 'text':GFA})['id']
        self.folder = Path(self.temp.name) / 'chromosort'
        self.folder.mkdir()
        (self.folder / 'sha256.txt').write_text(hashlib.sha256(FASTA.encode()).hexdigest() + '  /remote/source.fa\n')
        (self.folder / 'sorted.contig_assignments.tsv').write_text('contig\tlength\tstatus\tkept\tassigned_ref\n' + ''.join(n+'\t6\tkept\tTrue\tGm06\n' for n in ('a','b','isolated225')))
        (self.folder / 'before.paf').write_text('a\t6\t0\t2\t+\tGm06\t100\t10\t12\t2\t2\t60\n' +
            'a\t6\t4\t6\t-\tGm06\t100\t80\t82\t2\t2\t60\n' +
            'isolated225\t6\t0\t6\t+\tGm06\t100\t11\t17\t6\t6\t60\n')
        (self.folder / 'sorted.run_summary.txt').write_text('min_aligned_bp 100000\n')

    def tearDown(self):
        self.project.close()
        self.temp.cleanup()

    def prepare(self):
        return self.project.call('import_reference_evidence', {'source_id':self.source,'directory':str(self.folder)})

    def query(self, **args):
        return self.project.call('query_reference_evidence', {'source_id':self.source,'node_ids':['a'],**args})

    def test_missing_preparation_and_exact_source_binding(self):
        self.assertEqual(self.query()['status'], 'not_prepared')
        ready = self.prepare()
        self.assertEqual(ready['status'], 'ready')
        self.assertEqual(ready['references'], [{'name':'Gm06','length':100}])
        self.assertEqual(ready['provenance']['fasta_sha256'], hashlib.sha256(FASTA.encode()).hexdigest())
        result = self.query()
        self.assertEqual([(b['target_start'], b['target_end']) for b in result['blocks']],[(10,12),(80,82)])
        self.assertEqual(result['nodes'][0]['assignment']['status'],'kept')
        self.assertFalse(result['truncated'])

    def test_region_includes_unselected_isolated_contig(self):
        self.prepare()
        result = self.query(region={'reference':'Gm06','start':10,'end':20})
        self.assertEqual(len(result['blocks']),2)
        self.assertEqual({n['segment']:n['selected'] for n in result['nodes']},{'a':True,'isolated225':False})
        self.assertTrue(all(b['target_start'] < 20 for b in result['blocks']))
        self.assertEqual(self.query(region={'reference':'Gm06','start':12,'end':13})['blocks'][0]['segment'],'isolated225')

    def test_limits_unknown_nodes_and_stale_revision(self):
        self.prepare()
        self.assertTrue(self.query(limit=1)['truncated'])
        for args in ({'node_ids':['a']*21},{'limit':1001},{'limit':True},{'region':{'reference':'Gm06','start':0,'end':101}},{'node_ids':['unknown']}):
            with self.subTest(args=args), self.assertRaises(DomainError): self.query(**args)
        self.project.connection.execute('UPDATE sources SET revision=? WHERE id=?',('newrevision',self.source))
        self.assertEqual(self.query()['status'],'stale')

    def test_indexed_source_uses_original_segment_order_and_sequences(self):
        path = Path(self.temp.name) / 'source.gfa'
        path.write_text(GFA + '# indexed fixture\n')
        indexed_source = self.project.index_gfa(path, 'disk source', 'assembly')
        self.source = indexed_source['id']
        self.prepare()
        result = self.query(region={'reference':'Gm06','start':10,'end':20})
        nodes = {n['segment']:n for n in result['nodes']}
        self.assertNotEqual(nodes['a']['component'], nodes['isolated225']['component'])
        self.assertEqual(len(result['blocks']), 2)

    def test_failed_reimport_preserves_previous_cache(self):
        self.prepare()
        (self.folder/'sha256.txt').write_text('0'*64+'  source.fa\n')
        with self.assertRaises(DomainError) as error: self.prepare()
        self.assertEqual(error.exception.code,'source_mismatch')
        self.assertEqual(self.query()['status'],'ready')
        self.assertEqual(list((self.project.directory/'reference-evidence').glob('reference-*')),[])

    def test_paf_mismatch_invalid_ranges_and_assignment_mismatch(self):
        original = (self.folder/'before.paf').read_text()
        for change in (original.replace('a\t6\t','a\t7\t',1),original.replace('\t10\t12\t','\t12\t10\t',1)):
            (self.folder/'before.paf').write_text(change)
            with self.assertRaises(DomainError): self.prepare()
        (self.folder/'before.paf').write_text(original)
        (self.folder/'sorted.contig_assignments.tsv').write_text('contig\tlength\tstatus\tkept\tassigned_ref\na\t6\tkept\tTrue\tGm06\n')
        with self.assertRaises(DomainError): self.prepare()

    def test_bounded_rows_and_local_file_grants(self):
        with patch.object(reference_view,'MAX_ROWS',1), self.assertRaises(DomainError): self.prepare()
        args={'source_id':self.source,'directory':str(self.folder)}
        result=envelope(self.project,'import_reference_evidence',args,allow_write=True,allow_sequence=True)
        self.assertEqual(result['error']['code'],'NOT_AUTHORIZED')
        validate(args,input_schema('import_reference_evidence'))
        validate({'source_id':self.source,'node_ids':[],'limit':1000},input_schema('query_reference_evidence'))
