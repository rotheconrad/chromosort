"""Exact candidate discovery, immutable binding and conservative flank support."""
import copy
import hashlib
import json
from pathlib import Path
import random
import tempfile
import unittest
from unittest.mock import patch

from ._support import service
from chromosort._assembly import read_copies as copies, read_support, schemas
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError, reverse_complement as rc


def fake_align(strings):
    n=max(map(len,strings)); return [s+'-'*(n-len(s)) for s in strings],'test'


class CopyTests(unittest.TestCase):
    def setUp(self):
        self.mapping=patch.object(copies,'_map_reads',return_value=dict(status='ready'));self.mapping.start();self.addCleanup(self.mapping.stop)
        self.temp=tempfile.TemporaryDirectory();self.project=Project(Path(self.temp.name)/'project')
        rng=random.Random(494);self.ctg=''.join(rng.choices('ACGT',k=1200))
        alt=list(self.ctg)
        for p in (300,900):alt[p]=next(b for b in 'ACGT' if b!=alt[p])
        self.alt=''.join(alt)
        self.mixed=self.ctg[:650]+self.alt[650:]
        utg=self.ctg[:600]+'A'+self.ctg[600:]
        sources=[]
        for text,product in [('S\tc\t'+self.ctg+'\nS\tp\t'+rc(self.alt)+'\n','p_ctg'),('S\tu\t'+rc(utg)+'\nS\tcopy\t'+self.mixed+'\nS\treverse_copy\t'+rc(self.mixed)+'\n','p_utg')]:
            s=self.project.call('import_gfa',dict(name=product,mode='assembly',text=text))
            self.project.call('set_source_context',dict(source_id=s['id'],expected_revision=0,context=dict(sample_id='s',assembly_run_id='r',producer='hifiasm',product=product)));sources.append(s)
        a,b=sources;binding=dict(source_id=a['id'],unitig_source_id=b['id'],source_revision=a['revision'],unitig_source_revision=b['revision'],context_revision=1,unitig_context_revision=1)
        self.args={k if k.endswith('_id') else 'expected_'+k:v for k,v in binding.items()}
        self.args.update(selections=[dict(source_id=a['id'],segment='c',start=550,end=650,orientation='+'),dict(source_id=b['id'],segment='u',start=550,end=651,orientation='-')],comparison_contig='p',sites=[dict(position=300,base=self.mixed[300]),dict(position=900,base=self.mixed[900])])
        fastq='@r\n'+rc(self.mixed)+'\n+\n'+'I'*1200+'\n';self.digest=hashlib.sha256(fastq.encode()).hexdigest()
        folder=Path(self.temp.name)/'bundle';folder.mkdir();(folder/'reads.fastq').write_text(fastq)
        (folder/'manifest.json').write_text(json.dumps(dict(format=read_support.FORMAT,**binding,sample_id='s',assembly_run_id='r',technology='HiFi',scope='Synthetic test',provenance={'recruitment_scope':'whole_source'},reads_sha256=self.digest)))
        self.project.call('import_read_evidence',{k:v for k,v in self.args.items() if k not in ('selections','comparison_contig','sites')}|{'directory':str(folder)})
        self.args['expected_reads_sha256']=self.digest

    def tearDown(self):self.project.close();self.temp.cleanup()

    def query(self,**change):return self.project.call('query_read_copies',dict(self.args,**change))

    def test_both_strands_same_sequence_representations_tie_and_cache(self):
        r=self.query();self.assertEqual(r['status'],'ready');self.assertEqual(r['conflicting_reads'],1)
        found=[c for c in r['candidates'] if c['signature_matches']]
        self.assertEqual({c['segment'] for c in found},{'copy','reverse_copy'})
        self.assertEqual({c['orientation'] for c in found},{'+','-'})
        self.assertTrue(all(c['matching_flank_windows'] for c in found))
        self.assertEqual(r['reads'][0]['status'],'tied')
        self.assertEqual(r['reads'][0]['orientation'],'-')
        self.assertEqual(r['reads'][0]['site_positions'],[899,299])
        for c in r['candidates']:
            e=c['read_evidence'][0]
            self.assertGreater(e['left_matches'],0);self.assertGreater(e['right_matches'],0)
            self.assertEqual(e['distinguishing_left']+e['distinguishing_right'],0)
            for m in e['markers']:
                native=[p for p in c['site_positions']]
                self.assertTrue(m['reference_end']<=min(native)-15 or m['reference_start']>=max(native)+16)
        self.assertTrue(self.query()['cache_hit'])

    def test_local_base_alignment_native_reverse_and_quality(self):
        r=self.query();c=next(c for c in r['candidates'] if c['segment']=='reverse_copy')
        with patch.object(copies.sequence_view,'_mafft',side_effect=fake_align):
            a=self.project.call('query_read_copy_alignment',dict(self.args,candidate_id=c['id'],read_name='r',site_index=1,padding=50))
        self.assertEqual(a['alignment']['status'],'aligned');self.assertEqual(len(a['rows']),4)
        for row in a['rows']:
            self.assertEqual(row['aligned_sequence'].replace('-',''),row['sequence']);self.assertEqual(sum(row['marker_mask']),1)
            coords=[p for p in row['native_positions'] if p is not None]
            self.assertEqual(coords,list(range(row['start'],row['end']))[::1 if row['orientation']=='+' else -1])
        read=a['rows'][-1];self.assertEqual(set(read['qualities']),{40});self.assertEqual(read['sequence'][50],self.mixed[900])

    def test_stale_read_source_context_and_forged_locator(self):
        self.query()
        for change in [dict(expected_reads_sha256='0'*64),dict(expected_source_revision='stale'),dict(expected_unitig_context_revision=2)]:
            with self.assertRaises(DomainError):self.query(**change)
        for changes in [dict(candidate_id='forged',read_name='r'),dict(candidate_id=self.query()['candidates'][0]['id'],read_name='not_imported')]:
            with self.assertRaises(DomainError):self.project.call('query_read_copy_alignment',dict(self.args,site_index=0,**changes))
        with self.assertRaises(DomainError):self.query(sites=[dict(position=True,base='A'),dict(position=900,base='T')])

    def test_budget_partial_never_unique_and_never_cached(self):
        with patch.object(copies,'MAX_BASES',1201):r=self.query()
        self.assertEqual(r['status'],'partial');self.assertFalse(r['scan']['complete']);self.assertFalse(self.query()['cache_hit'])
        self.assertTrue(all(e['distinguishing_left']==0 and e['distinguishing_right']==0 for c in r['candidates'] for e in c['read_evidence']))

    def test_motif_repetition_and_spacing_retained(self):
        words=[self.mixed[285:316],self.mixed[885:916]]
        hits,limited=copies.pairs(self.mixed+'N'*1000+self.mixed,words,600)
        self.assertEqual(len(hits),2);self.assertFalse(limited)
        with patch.object(copies,'MAX_OCCURRENCES',1):
            _,limited=copies.pairs(self.mixed+'N'*1000+self.mixed,words,600)
        self.assertTrue(limited)

    def test_quality_rejection_and_unlocalized_signature(self):
        source=dict(id='s',revision='r');c=copies._candidate(source,'x',self.mixed,'+',300,900,'signature',5000)
        words=[self.mixed[285:316],self.mixed[885:916]]
        rows=copies._flanks([c],{'q':(self.mixed,'4'*1200),'repeat':(self.mixed+self.mixed,'I'*2400)},words,600,True)
        self.assertEqual(rows[0]['status'],'unresolved');self.assertEqual(c['read_evidence'][0]['left_matches'],0)
        self.assertEqual(rows[1]['status'],'unresolved_signature')

    def test_candidate_window_budget_reports_partial(self):
        with patch.object(copies,'MAX_WINDOW_BASES',1200):r=self.query()
        self.assertEqual(r['status'],'partial');self.assertGreater(r['scan']['candidates_omitted'],0)
        self.assertLessEqual(r['scan']['candidate_window_bases'],1200)

    def test_competitive_mapping_reverse_coordinates_and_ties(self):
        self.mapping.stop()
        source=dict(id='s',revision='r')
        candidates=[copies._candidate(source,'forward',self.mixed,'+',300,900,'signature',5000),copies._candidate(source,'reverse',rc(self.mixed),'-',300,900,'signature',5000)]
        paf='\n'.join('read_0\t1200\t100\t1100\t+\trow_'+str(i)+'\t1200\t120\t1120\t990\t1000\t3\tAS:i:990\tNM:i:10\ttp:A:P\tcg:Z:1000M' for i in range(2))
        reads=[dict(name='r')]
        with patch.object(copies.shutil,'which',return_value='/fake/minimap2'), patch.object(copies.dotplot,'_run',return_value=(paf,len(paf))), patch.object(copies.sequence_view,'_version',return_value='test'):
            result=copies._map_reads(candidates,{'r':(self.mixed,'I'*1200)},reads)
        self.assertEqual(result['status'],'ready');self.assertEqual(len(reads[0]['best_alignment_candidate_ids']),2)
        block=candidates[1]['read_evidence'][0]['alignments'][0]
        self.assertEqual((block['target_start'],block['target_end'],block['strand']),(80,1080,'-'))
        self.assertEqual((block['read_start'],block['read_end'],block['alignment_score'],block['edit_distance']),(100,1100,990,10))

    def test_mapping_failure_retains_exact_evidence(self):
        self.mapping.stop();c=copies._candidate(dict(id='s',revision='r'),'x',self.mixed,'+',300,900,'signature',5000)
        with patch.object(copies.shutil,'which',return_value=None):
            result=copies._map_reads([c],{'r':(self.mixed,'I'*1200)},[dict(name='r')])
        self.assertEqual(result['status'],'unavailable');self.assertEqual(c['read_evidence'][0]['alignments'],[])

    def test_projection_reverse_gaps_and_disagreeing_split_blocks(self):
        block=dict(target_start=100,target_end=201,read_start=300,read_end=400,strand='-',cigar='50M1D50M')
        c=dict(orientation='+',node_length=1000,read_evidence=[dict(name='r',alignments=[block])])
        self.assertEqual(copies._project_read_site(c,'r',100)['position'],399)
        self.assertIsNone(copies._project_read_site(c,'r',150))
        self.assertEqual(copies._project_read_site(c,'r',151)['position'],349)
        # Same consistent coordinate across split reports is acceptable; conflicting is not.
        c['read_evidence'][0]['alignments'].append(dict(block))
        self.assertEqual(copies._project_read_site(c,'r',151)['position'],349)
        c['read_evidence'][0]['alignments'][-1]['read_end']=410
        self.assertIsNone(copies._project_read_site(c,'r',151))
        c=dict(orientation='-',node_length=1000,read_evidence=[dict(name='r',alignments=[dict(target_start=799,target_end=900,read_start=300,read_end=400,strand='+',cigar='50M1D50M')])])
        self.assertEqual(copies._project_read_site(c,'r',899)['position'],399)
        self.assertEqual(copies._project_read_site(c,'r',848)['position'],349)

    def test_candidate_span_does_not_change_cohort_span_or_read_group(self):
        original=copies.read_support.query
        with patch.object(copies.read_support,'query',wraps=original) as query:
            short=self.query(flank_bases=5000,cohort_flank_bases=20000)
            long=self.query(flank_bases=20000,cohort_flank_bases=20000)
            self.assertEqual([call.args[1]['flank_bases'] for call in query.call_args_list],[20000,20000])
        self.assertEqual([r['name'] for r in short['reads']],[r['name'] for r in long['reads']])
        self.assertEqual(short['conflicting_reads'],1)
        self.assertEqual(short['requested_cohort_flank_bases'],20000)
        self.assertEqual(long['requested_cohort_flank_bases'],20000)
        with patch.object(copies.read_support,'query',wraps=original) as query:
            changed=self.query(flank_bases=5000,cohort_flank_bases=5000)
            self.assertFalse(changed['cache_hit'])
            self.assertEqual(query.call_args.args[1]['flank_bases'],5000)
        with self.assertRaises(DomainError):self.query(cohort_flank_bases=True)

    def test_schema_and_service_registration(self):
        for op in ('query_read_copies','query_read_copy_alignment'):
            self.assertIn(op,service.READ_OPERATIONS);self.assertIn('sites',schemas.input_schema(op)['required'])
            self.assertIn('orientation',schemas.input_schema(op)['properties']['selections']['items']['properties'])
