"""Independent record occurrences, provenance and native interval safeguards."""
import json
from pathlib import Path
import random
import shutil
import sqlite3
import tempfile
import unittest
from unittest.mock import patch
from ._support import service
from chromosort._assembly import evidence, unitig_intervals, schemas
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError, reverse_complement


class UnitigIntervalTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.project = Project(self.tmp.name)

    def tearDown(self):
        self.project.close()
        self.tmp.cleanup()

    def source(self, text, product):
        row = self.project.call('import_gfa', {'name':product, 'mode':'assembly', 'text':text})
        self.project.call('set_source_context', {'source_id':row['id'], 'expected_revision':0,
            'context':{'sample_id':'sample', 'assembly_run_id':'run', 'producer':'hifiasm', 'product':product}})
        return row

    def prepare(self, row):
        evidence.prepare(self.project.directory/'evidence'/row['id'], row['revision'], text=self.project._source(row['id'])['text'])

    def query(self, a, b, ids=None):
        return self.project.call('query_utg_intervals', {'source_id':a['id'], 'unitig_source_id':b['id'], 'node_ids':ids or ['ctg']})

    def sources(self, a='ACTG', b='ACTG'):
        return self.source('S\tctg\t'+a+'\nA\tctg\t0\t+\tread\t0\t4\n', 'p_ctg'), self.source('S\tutg\t'+b+'\nA\tutg\t0\t+\tread\t0\t4\n','p_utg')

    def test_readiness_provenance_schema_and_disclosure(self):
        a,b = self.sources()
        with self.assertRaisesRegex(DomainError,'Prepare graph evidence'):
            self.query(a,b)
        self.project.call('set_source_context', {'source_id':b['id'], 'expected_revision':1,'context':{'producer':'hifiasm','sample_id':'other','assembly_run_id':'run','product':'p_utg'}})
        with self.assertRaisesRegex(DomainError,'same explicit sample'):
            self.query(a,b)
        with self.assertRaisesRegex(DomainError,'allow-sequence'):
            service.dispatch(None,'query_utg_intervals',{},allow_sequence=False)
        self.assertEqual(schemas.input_schema('query_utg_intervals')['properties']['node_ids']['maxItems'],3)

    def test_occurrences_positive_intersection_and_orientation_conflict(self):
        a = self.source('S\tctg\tACTG\nA\tctg\t0\t+\tr\t0\t4\nA\tctg\t1\t-\tr\t0\t4\nA\tctg\t0\tx\tr\t0\t4\n', 'p_ctg')
        b = self.source('S\tu\tACTG\nS\tedge\tACTG\nA\tu\t0\t+\tr\t2\t6\nA\tedge\t0\t+\tr\t4\t8\n','p_utg')
        self.prepare(a);self.prepare(b)
        with patch.object(unitig_intervals.dotplot, '_run', return_value=('',0)):
            result = self.query(a,b)
        candidate = result['contigs'][0]['candidates'][0]
        self.assertEqual(candidate['unitig'],'u')
        self.assertEqual(candidate['shared_record_pairs'],2)
        self.assertEqual(candidate['orientations'],{'+':1,'-':1})
        self.assertTrue(candidate['orientation_conflict'])
        self.assertEqual(len(candidate['occurrences']),2)
        self.assertNotEqual(candidate['occurrences'][0]['contig_occurrence'],candidate['occurrences'][1]['contig_occurrence'])
        self.assertEqual(candidate['occurrences'][0]['shared_read_start'],2)
        self.assertEqual(candidate['status'],'no_alignment')
        self.assertEqual(result['invalid_a_records']['contig'],1)
        self.assertEqual(result['contigs'][0]['uncovered'],[{'start':0,'end':4}])

    @unittest.skipUnless(shutil.which('minimap2'),'minimap2 unavailable')
    def test_actual_reverse_indel_intervals_and_union(self):
        rng=random.Random(449)
        sequence=''.join(rng.choices('ACGT',k=18000))
        query=reverse_complement(sequence[3000:15000])
        query=query[:6000]+'A'+query[6000:]
        a,b = self.sources(sequence,query)
        self.prepare(a);self.prepare(b)
        result=self.query(a,b)
        item=result['contigs'][0];candidate=item['candidates'][0]
        block=candidate['blocks'][0]
        self.assertEqual(block['strand'],'-')
        self.assertEqual((block['target_start'],block['target_end']),(3000,15000))
        self.assertEqual((block['query_start'],block['query_end']),(0,12001))
        self.assertIn('1I',block['cigar'])
        self.assertTrue(candidate['sequence_orientation_conflict'])
        self.assertEqual(item['uncovered'],[{'start':0,'end':3000},{'start':15000,'end':18000}])
        self.assertEqual(item['aligned_bases'],12000)
        self.assertEqual(result['source_revision'],a['revision'])
        self.assertEqual(result['unitig_source_revision'],b['revision'])

    def test_missing_sequence_and_size_limit_stay_candidates(self):
        a=self.source('S\tctg\t*\tLN:i:4\nA\tctg\t0\t+\tr\t0\t4\n','p_ctg')
        b=self.source('S\tu\tAAAA\nA\tu\t0\t+\tr\t0\t4\n','p_utg')
        self.prepare(a);self.prepare(b)
        with patch.object(unitig_intervals.dotplot,'_run') as run:
            self.assertEqual(self.query(a,b)['contigs'][0]['candidates'][0]['status'],'sequence_unavailable')
            run.assert_not_called()

    def test_candidates_truncation_missing_contributions_and_native_alternatives(self):
        a=self.source('S\tctg\t'+'A'*100+'\nA\tctg\t0\t+\tr\t0\t4\n','p_ctg')
        b=self.source('S\tu\t'+'A'*100+'\nS\tv\t'+'A'*100+'\nA\tu\t0\t+\tr\t0\t4\nA\tv\t0\t+\tr\t0\t4\n','p_utg')
        self.prepare(a);self.prepare(b)
        paf='row_1\t100\t0\t40\t+\trow_0\t100\t0\t40\t40\t40\t60\tcg:Z:40=\ttp:A:P\n' + 'row_1\t100\t50\t90\t-\trow_0\t100\t50\t90\t40\t40\t0\tcg:Z:40=\ttp:A:S\n'
        with patch.object(unitig_intervals,'MAX_CANDIDATES',1), patch.object(unitig_intervals.dotplot,'_run',return_value=(paf,100)):
            item=self.query(a,b)['contigs'][0]
        self.assertEqual(item['candidate_count'],2)
        self.assertEqual(item['omitted_candidates'],1)
        self.assertTrue(item['candidates_truncated'])
        self.assertEqual(item['aligned_bases'],80)
        self.assertEqual([x['alignment_type'] for x in item['candidates'][0]['blocks']],['primary','secondary'])
        self.assertEqual(item['uncovered'],[{'start':40,'end':50},{'start':90,'end':100}])
        c=self.source('S\tctg\tACTG\n','p_ctg');self.prepare(c)
        self.assertEqual(self.query(c,b)['contigs'][0]['candidate_evidence_status'],'no_contig_contributions')

    def test_resource_limit_is_explicit_and_does_not_fetch_or_align(self):
        a,b=self.sources();self.prepare(a);self.prepare(b)
        with patch.object(unitig_intervals,'MAX_BASES',3), patch.object(unitig_intervals.dotplot,'_run') as run:
            candidate=self.query(a,b)['contigs'][0]['candidates'][0]
        self.assertEqual(candidate['status'],'sequence_limit')
        run.assert_not_called()
        with patch.object(unitig_intervals,'MAX_PAIRS',0):
            with self.assertRaisesRegex(DomainError,'contribution pairs'):
                self.query(a,b)

    def test_union_does_not_double_count_overlapping_alternatives(self):
        self.assertEqual(unitig_intervals._union([(2,8),(5,10),(15,17),(2,8)],20),
            (10,[{'start':0,'end':2},{'start':10,'end':15},{'start':17,'end':20}]))

    def test_legacy_cache_reused_for_general_reads_but_not_contributions(self):
        a,_=self.sources()
        directory=self.project.directory/'evidence'/a['id'];directory.mkdir(parents=True)
        legacy=evidence.cache_path(directory,a['revision']).with_name('evidence-v5-'+a['revision']+'.sqlite3')
        with sqlite3.connect(legacy) as db:
            db.execute('CREATE TABLE meta(key TEXT PRIMARY KEY,value TEXT)')
            db.execute('INSERT INTO meta VALUES (?,?)',('metadata',json.dumps({'version':5,'revision':a['revision']})))
        self.assertTrue(evidence.ready(directory,a['revision']))
        self.assertFalse(evidence.ready(directory,a['revision'],require_contributions=True))
        evidence.prepare(directory,a['revision'],text=self.project._source(a['id'])['text'])
        self.assertFalse(evidence.cache_path(directory,a['revision']).exists())
        evidence.prepare(directory,a['revision'],text=self.project._source(a['id'])['text'],require_contributions=True)
        self.assertTrue(evidence.ready(directory,a['revision'],require_contributions=True))
        self.assertTrue(legacy.exists())

    def test_invalid_legacy_cache_rebuild_opens_new_cache(self):
        a,_=self.sources()
        directory=self.project.directory/'evidence'/a['id'];directory.mkdir(parents=True)
        legacy=evidence.cache_path(directory,a['revision']).with_name('evidence-v5-'+a['revision']+'.sqlite3')
        with sqlite3.connect(legacy) as db:
            db.execute('CREATE TABLE meta(key TEXT PRIMARY KEY,value TEXT)')
            db.execute('INSERT INTO meta VALUES (?,?)',('metadata',json.dumps({'version':5,'revision':'wrong'})))
        result=evidence.query(directory,a['revision'],['ctg'],text=self.project._source(a['id'])['text'])
        self.assertTrue(evidence.ready(directory,a['revision'],require_contributions=True))
        self.assertIn('omissions',result)
