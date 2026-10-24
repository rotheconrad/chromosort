"""Source connection identity, orientation and bounded overlap inspection."""
from contextlib import contextmanager, closing
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from jsonschema import validate, ValidationError
from chromosort._assembly import indexed, overlaps
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError, parse_gfa
from chromosort._assembly.schemas import input_schema
from ._support.service import envelope

SOURCE = {'id': 'fixture', 'revision': 'immutable'}
GFA = ('S\ta\tAACCGG\nS\tb\tTTCCGG\nS\tc\tGGTTAA\n'
       'L\ta\t+\tb\t-\t4M\nL\tb\t+\ta\t-\t4M\n'
       'L\ta\t+\tc\t+\t2M\n')


class OverlapTests(unittest.TestCase):
    def query(self, text=GFA, nodes=None, **kwargs):
        return overlaps.query(SOURCE, nodes or ['a'], graph=parse_gfa(text), **kwargs)

    def test_reciprocals_group_without_losing_orientation_and_branch_degree(self):
        result = self.query(verify=True)
        self.assertEqual(len(result['connections']), 2)
        connection = result['connections'][0]
        self.assertEqual(connection['endpoints'], [{'segment':'a','side':'R'},{'segment':'b','side':'R'}])
        self.assertEqual(connection['record_count'], 2)
        self.assertEqual(connection['declared_overlap_bp'], 4)
        self.assertEqual(connection['verification']['matches'], 4)
        self.assertTrue(connection['verification']['literal_equal'])
        self.assertEqual(result['nodes'][0]['right_degree'], 2)
        self.assertEqual(result['nodes'][0]['left_degree'], 0)
        self.assertEqual(result['source_revision'], 'immutable')

    def test_self_loop_counts_one_neighbor_per_end_and_literal_mismatches(self):
        result = self.query('S\ta\tAAACCC\nL\ta\t+\ta\t+\t3M\nL\ta\t-\ta\t-\t3M\n', verify=True)
        self.assertEqual(len(result['connections']), 1)
        item=result['connections'][0]
        self.assertTrue(item['self_link'])
        self.assertEqual(item['record_count'],2)
        self.assertEqual(item['verification']['mismatches'],3)
        self.assertEqual((result['nodes'][0]['left_degree'],result['nodes'][0]['right_degree']),(1,1))

    def test_ambiguous_equal_bases_not_unambiguous_evidence(self):
        result = self.query('S\ta\tACNN\nS\tb\tNNAC\nL\ta\t+\tb\t+\t2M\n', verify=True)
        v=result['connections'][0]['verification']
        self.assertTrue(v['literal_equal'])
        self.assertEqual(v['ambiguous_positions'],2)

    def test_unknown_complex_conflicting_and_absent_sequence(self):
        for cigar, sequence, expected in [('*','AC','simple kM'),('1M1I','AC','simple kM'),('2M','*','absent'),('9M','AC','exceeds an endpoint')]:
            with self.subTest(cigar=cigar,sequence=sequence):
                result=self.query(f'S\ta\tAC\nS\tb\t{sequence}\nL\ta\t+\tb\t+\t{cigar}\n',verify=True)
                self.assertIn(expected,result['connections'][0]['verification']['reason'])
        result=self.query(GFA+'L\ta\t+\tb\t-\t3M\n',verify=True)
        self.assertTrue(result['connections'][0]['overlap_conflict'])
        self.assertIsNone(result['connections'][0]['declared_overlap_bp'])
        self.assertEqual(result['connections'][0]['verification']['status'],'unavailable')

    def test_all_four_strand_pairs_fetch_correct_native_ends(self):
        from chromosort._assembly.gfa import reverse_complement
        for ao in '+-':
            for bo in '+-':
                a='AACCGG';b='CCGGTT'
                native_a = a if ao=='+' else reverse_complement(a)
                native_b = b if bo=='+' else reverse_complement(b)
                result=self.query(f'S\ta\t{native_a}\nS\tb\t{native_b}\nL\ta\t{ao}\tb\t{bo}\t4M\n',verify=True)
                self.assertTrue(result['connections'][0]['verification']['literal_equal'])

    def test_context_degrees_include_neighbors_outside_selection_and_limit(self):
        result=self.query(GFA+'S\td\tGG\nL\tb\t+\td\t+\t2M\n',limit=1)
        self.assertTrue(result['truncated'])
        b=next(n for n in result['nodes'] if n['segment']=='b')
        self.assertEqual(b['right_degree'],2)
        self.assertTrue(b['complete'])

    def test_record_caps_are_explicit_lower_bounds(self):
        with patch.object(overlaps,'MAX_RECORDS',1),patch.object(overlaps,'MAX_CONTEXT_RECORDS',0):
            result=self.query()
        self.assertTrue(result['truncated'])
        self.assertFalse(result['record_counts_complete'])
        self.assertIsNone(result['nodes'][0]['right_degree'])
        self.assertEqual(result['nodes'][0]['right_observed'],1)

    def test_caps_and_validation(self):
        for nodes,kwargs in [([],{}),(['a']*21,{}),([True],{}),(['\ud800'],{}),(['a'],{'verify':1}),(['a'],{'limit':True})]:
            with self.assertRaises(DomainError):
                overlaps.query(SOURCE,nodes,graph=parse_gfa(GFA),**kwargs)
        with patch.object(overlaps,'MAX_OVERLAP',3):
            self.assertIn('cap', self.query(verify=True)['connections'][0]['verification']['reason'])
        with patch.object(overlaps,'MAX_TOTAL_BASES',4):
            self.assertIn('budget', self.query(verify=True)['connections'][0]['verification']['reason'])

    def test_large_native_nodes_are_sliced_and_large_CIGAR_is_omitted(self):
        sequence = 'A' * 200000 + 'C' * 30000
        cigar = '1M' * 10000
        text = f'S\ta\t{sequence}\nS\tb\t' + 'C' * 30000 + f'GG\nL\ta\t+\tb\t+\t30000M\nL\ta\t-\tb\t-\t{cigar}\n'
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); path = root/'large.gfa'; path.write_text(text)
            with closing(Project(root/'project')) as project:
                sources = [project.index_gfa(path,'indexed','assembly'), project.call('import_gfa',{'name':'inline','mode':'assembly','text':text})]
                for source in sources:
                    result = project.call('query_overlaps',{'source_id':source['id'],'node_ids':['a'],'verify':True})
                    checked = next(c for c in result['connections'] if c['verification']['status']=='checked')
                    self.assertEqual(checked['verification']['matches'],30000)
                    self.assertEqual(checked['verification']['intervals'][0], {'segment':'a','orientation':'+','start':200000,'end':230000})
                    omitted = next(c for c in result['connections'] if c['records'][0]['overlap_omitted'])
                    self.assertEqual(omitted['records'][0]['overlap_bytes'],20000)
                    self.assertEqual(omitted['records'][0]['overlap'],'*')
                    self.assertEqual(omitted['verification']['status'],'unavailable')

    def test_indexed_parity_and_large_sequence_SQL_slices(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);path=root/'graph.gfa';path.write_text(GFA)
            with closing(Project(root/'project')) as project:
                source=project.index_gfa(path,'test','assembly')
                statements=[];connect=indexed.connect
                @contextmanager
                def traced(path):
                    with connect(path) as db:
                        db.set_trace_callback(statements.append)
                        yield db
                with patch.object(indexed,'connect',traced),patch.object(project,'_graph',side_effect=AssertionError('inline load')):
                    result=project.call('query_overlaps',{'source_id':source['id'],'node_ids':['a'],'verify':True})
                expected=self.query(verify=True)
                self.assertEqual(result['connections'],expected['connections'])
                self.assertTrue(any('substr(sequence' in sql for sql in statements))
                self.assertFalse(any('SELECT sequence FROM' in sql for sql in statements))
                self.assertTrue(all('WHERE' in sql for sql in statements if 'FROM edges' in sql))
                args={'source_id':source['id'],'node_ids':['a'],'verify':True}
                validate(args,input_schema('query_overlaps'))
                self.assertFalse(envelope(project,'query_overlaps',args,allow_sequence=False)['ok'])
                self.assertTrue(envelope(project,'query_overlaps',args,allow_write=False)['ok'])
                with self.assertRaises(ValidationError):
                    validate(dict(args,node_ids=['a']*21),input_schema('query_overlaps'))

if __name__ == '__main__':
    unittest.main()
