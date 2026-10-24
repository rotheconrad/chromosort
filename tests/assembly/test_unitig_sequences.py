"""Cross-source identity, stale bindings and real reverse-strand indel inspection."""
from contextlib import contextmanager
from pathlib import Path
import random
import shutil
import sqlite3
import tempfile
import unittest
from unittest.mock import patch
from ._support import service
from chromosort._assembly import context, dotplot, indexed, schemas, sequence_view
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError, reverse_complement


class UnitigSequenceTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.project = Project(self.temporary.name)

    def tearDown(self):
        self.project.close()
        self.temporary.cleanup()

    def source(self, sequence, product, name='same'):
        row = self.project.call('import_gfa', {'name':product, 'mode':'assembly', 'text':'S\t'+name+'\t'+sequence+'\n'})
        self.project.call('set_source_context', {'source_id':row['id'], 'expected_revision':0,
            'context':{'sample_id':'sample', 'assembly_run_id':'run', 'producer':'hifiasm', 'product':product}})
        return row

    def pair(self, a='ACGTTACC', b='ACGGTTAC'):
        return self.source(a,'p_ctg'), self.source(b,'p_utg')

    def args(self, a, b):
        return {'source_id':a['id'], 'unitig_source_id':b['id'],
                'expected_source_revision':a['revision'], 'expected_unitig_source_revision':b['revision'],
                'expected_context_revision':1, 'expected_unitig_context_revision':1,
                'selections':[{'source_id':a['id'],'segment':'same'}, {'source_id':b['id'],'segment':'same'}]}

    def test_same_segment_name_is_two_immutable_sequences(self):
        a,b = self.pair()
        args = self.args(a,b);args['align']=False
        args['selections'][1].update(start=1,end=6,orientation='-')
        result = self.project.call('query_unitig_alignment', args)
        self.assertEqual([r['sequence'] for r in result['rows']], ['ACGTTACC',reverse_complement('CGGTT')])
        self.assertEqual([r['source_id'] for r in result['rows']], [a['id'],b['id']])
        self.assertEqual([r['role'] for r in result['rows']], ['contig','unitig'])
        self.assertEqual(result['total_bases'],13)
        self.assertEqual(result['limits']['total_bases'],4000)
        self.assertIn('source_id='+a['id'],result['fasta'])
        self.assertIn('source_id='+b['id'],result['fasta'])
        self.assertEqual(result['unitig_source_revision'],b['revision'])
        self.assertEqual(result['unitig_context_revision'],1)

    def test_current_pair_gate_and_strict_binding_types(self):
        a,b = self.pair()
        for key,value in [('expected_source_revision','old'), ('expected_unitig_source_revision','old'),
                          ('expected_context_revision',0), ('expected_unitig_context_revision',0),
                          ('expected_context_revision',True), ('expected_source_revision',{})]:
            args=self.args(a,b);args[key]=value
            with self.subTest(key=key), self.assertRaises(DomainError), patch.object(dotplot,'_run') as run:
                self.project.call('query_unitig_dotplot',args)
            run.assert_not_called()
        self.project.call('set_source_context',{'source_id':b['id'],'expected_revision':1,
            'context':{'sample_id':'other','assembly_run_id':'run','producer':'hifiasm','product':'p_utg'}})
        with self.assertRaisesRegex(DomainError,'same explicit sample'):
            self.project.call('query_unitig_alignment',self.args(a,b))

    def test_ineligible_product_and_same_source_rejected(self):
        a,b=self.pair()
        for product in ['p_ctg','hap1.p_ctg','unknown']:
            self.project.call('set_source_context',{'source_id':b['id'],'expected_revision':context.card(self.project,self.project._source(b['id']))['context_revision'],
                'context':{'sample_id':'sample','assembly_run_id':'run','producer':'hifiasm','product':product}})
            with self.assertRaisesRegex(DomainError,'Declare a contig product'):
                self.project.call('query_unitig_alignment',self.args(a,b))
        with self.assertRaises(DomainError):
            self.project.call('query_unitig_alignment',self.args(a,a))

    def test_malformed_source_rows_and_native_bounds_rejected_before_aligner(self):
        a,b=self.pair()
        cases=[[],[{'source_id':a['id'],'segment':'same'}]*2,
               [{'source_id':a['id'],'segment':'same'}, {'source_id':'other','segment':'same'}],
               [{'source_id':a['id'],'segment':'same'}, {'source_id':b['id'],'segment':'same','sequence':'AAAA'}],
               [{'source_id':a['id'],'segment':'same'}, {'source_id':b['id'],'segment':'same','start':True}],
               [{'source_id':a['id'],'segment':'same'}, {'source_id':b['id'],'segment':'same','end':9}],
               [{'source_id':a['id'],'segment':'same'}, {'source_id':b['id'],'segment':'absent'}]]
        with patch.object(sequence_view,'_mafft') as mafft, patch.object(dotplot,'_run') as minimap:
            for selections in cases:
                for operation in ['query_unitig_alignment','query_unitig_dotplot']:
                    with self.subTest(operation=operation,selections=selections), self.assertRaises(DomainError):
                        self.project.call(operation,{**self.args(a,b),'selections':selections})
            mafft.assert_not_called();minimap.assert_not_called()

    def test_schema_service_disclosure_and_revision_requirements(self):
        a,b=self.pair()
        for operation in ['query_unitig_alignment','query_unitig_dotplot']:
            self.assertIn(operation,service.READ_OPERATIONS)
            with self.assertRaisesRegex(DomainError,'allow-sequence'):
                service.dispatch(None,operation,{},allow_sequence=False)
            schema=schemas.input_schema(operation)
            self.assertEqual(schema['properties']['selections']['maxItems'],2)
            self.assertIn('expected_unitig_context_revision',schema['required'])
            missing=self.args(a,b);del missing['expected_unitig_source_revision']
            with self.assertRaises(DomainError):self.project.call(operation,missing)
        result=service.dispatch(self.project,'query_unitig_alignment',{**self.args(a,b),'align':False},allow_write=False)
        self.assertEqual(result['status'],'inspected')

    def test_pair_budget_and_small_native_windows_on_large_nodes(self):
        a,b=self.pair('A'*260000+'CCGTA','C'*260000+'ACGTT')
        args=self.args(a,b)
        with self.assertRaises(DomainError):self.project.call('query_unitig_dotplot',args)
        with self.assertRaises(DomainError):self.project.call('query_unitig_alignment',{**args,'selections':[
            {'source_id':a['id'],'segment':'same','end':2001}, {'source_id':b['id'],'segment':'same','end':1}]})
        for selected in args['selections']:selected.update(start=260000,end=260005)
        result=self.project.call('query_unitig_alignment',{**args,'align':False})
        self.assertEqual([r['sequence'] for r in result['rows']],['CCGTA','ACGTT'])
        self.assertEqual(result['total_bases'],10)

    def test_indexed_reads_are_cropped_and_do_not_conflate_same_names(self):
        sources=[]
        for sequence,product in [('A'*12000+'GCTTA','p_ctg'),('C'*12000+'TGCAT','r_utg')]:
            path=Path(self.temporary.name)/(product+'.gfa')
            path.write_text('S\tsame\t'+sequence+'\n')
            row=self.project.index_gfa(path,product,'assembly')
            self.project.call('set_source_context',{'source_id':row['id'],'expected_revision':0,
                'context':{'sample_id':'sample','assembly_run_id':'run','producer':'hifiasm','product':product}})
            sources.append(row)
        args=self.args(*sources)
        for row in args['selections']:row.update(start=12000,end=12005)
        statements=[]
        connect=indexed.connect
        @contextmanager
        def traced(path):
            with connect(path) as db:
                db.set_trace_callback(statements.append)
                yield db
        with patch.object(indexed,'connect',traced):
            result=self.project.call('query_unitig_alignment',{**args,'align':False})
        self.assertEqual([r['sequence'] for r in result['rows']],['GCTTA','TGCAT'])
        self.assertEqual(sum('substr(sequence,12001,5)' in sql for sql in statements),2)
        self.assertFalse(any('SELECT sequence FROM' in sql for sql in statements))

    @unittest.skipUnless(shutil.which('minimap2') and shutil.which('mafft'),'aligners unavailable')
    def test_actual_reverse_single_base_insertion_dotplot_and_local_alignment(self):
        rng=random.Random(1079)
        target=''.join(rng.choices('ACGT',k=14000))
        oriented=target[2000:12000]
        inserted=oriented[:5050]+'T'+oriented[5050:]
        a,b=self.pair(target,reverse_complement(inserted))
        args=self.args(a,b)
        plot=self.project.call('query_unitig_dotplot',args)
        block=plot['pairs'][0]['blocks'][0]
        self.assertEqual(block['strand'],'-')
        self.assertIn('1I',block['cigar'])
        self.assertEqual((block['target_start'],block['target_end']),(2000,12000))
        self.assertEqual((block['query_start'],block['query_end']),(0,10001))
        # Native UTG [4900,5001) -> reverse-oriented [5000,5101).
        args['selections'][0].update(start=7000,end=7100)
        args['selections'][1].update(start=4900,end=5001,orientation='-')
        result=self.project.call('query_unitig_alignment',args)
        first,second=result['rows']
        self.assertEqual(first['sequence'],target[7000:7100])
        self.assertEqual(second['sequence'],inserted[5000:5101])
        self.assertEqual(first['aligned_sequence'].replace('-',''),first['sequence'])
        self.assertEqual(second['aligned_sequence'].replace('-',''),second['sequence'])
        self.assertEqual(first['aligned_sequence'].count('-'),1)
        self.assertEqual(second['aligned_sequence'].count('-'),0)
        self.assertEqual(result['alignment_columns'],101)
