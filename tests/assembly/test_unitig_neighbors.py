"""Neighbor overlap geometry, scoped uniqueness and linked native-base evidence."""
import hashlib
import json
from pathlib import Path
import random
import tempfile
import unittest
from unittest.mock import patch
from chromosort._assembly import unitig_neighbors as n, read_support
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError, reverse_complement as rc

class NeighborTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.project=Project(Path(self.temp.name)/'project');self.addCleanup(self.project.close)
        rng=random.Random(1929);self.seed=''.join(rng.choices('ACGT',k=1000));self.left=''.join(rng.choices('ACGT',k=300))+self.seed[:100]
        self.right=self.seed[-80:]+''.join(rng.choices('ACGT',k=300))
        self.read=self.left[:-100]+self.seed+self.right[80:]
        inputs=[('S\tc\t'+self.read+'\nS\tp\t'+self.read+'\n','p_ctg'),('S\tseed\t'+self.seed+'\nS\tleft\t'+self.left+'\nS\tright\t'+rc(self.right)+'\nL\tleft\t+\tseed\t+\t100M\nL\tseed\t-\tleft\t-\t100M\nL\tseed\t+\tright\t-\t80M\nL\tright\t+\tseed\t-\t79M\n','p_utg')]
        sources=[]
        for text,product in inputs:
            s=self.project.call('import_gfa',dict(name=product,mode='assembly',text=text));self.project.call('set_source_context',dict(source_id=s['id'],expected_revision=0,context=dict(sample_id='s',assembly_run_id='r',producer='hifiasm',product=product)));sources.append(s)
        a,b=sources;binding=dict(source_id=a['id'],unitig_source_id=b['id'],source_revision=a['revision'],unitig_source_revision=b['revision'],context_revision=1,unitig_context_revision=1)
        self.args={k if k.endswith('_id') else 'expected_'+k:v for k,v in binding.items()}
        self.args.update(seed_unitig='seed',selections=[dict(source_id=a['id'],segment='c',start=300,end=400,orientation='+'),dict(source_id=b['id'],segment='seed',start=0,end=100,orientation='+')],comparison_contig='p',sites=[dict(position=400,base='C'),dict(position=900,base='T')])
        fastq='@r\n'+self.read+'\n+\n'+'I'*len(self.read)+'\n@reverse\n'+rc(self.read)+'\n+\n'+'I'*len(self.read)+'\n@overlap\n'+self.seed[-80:]+'\n+\n'+'I'*80+'\n';digest=hashlib.sha256(fastq.encode()).hexdigest()
        folder=Path(self.temp.name)/'bundle';folder.mkdir();(folder/'reads.fastq').write_text(fastq);(folder/'manifest.json').write_text(json.dumps(dict(format=read_support.FORMAT,**binding,sample_id='s',assembly_run_id='r',technology='HiFi',scope='synthetic full subset',provenance={'recruitment_scope':'whole_source'},reads_sha256=digest)))
        self.project.call('import_read_evidence',{k:v for k,v in self.args.items() if k not in ('seed_unitig','selections','comparison_contig','sites')}|{'directory':str(folder)})
        self.args['expected_reads_sha256']=digest
        self.copies=patch.object(n.read_copies,'query',return_value=dict(primary_segment='c',candidates=[dict(source_id=b['id'],segment='seed')],reads=[dict(name='r')]))
        self.copies.start();self.addCleanup(self.copies.stop)
        self.mapping=patch.object(n.read_copies,'_map_reads',return_value=dict(status='ready'));self.mapping.start();self.addCleanup(self.mapping.stop)
        self.contigs=patch.object(n,'_map_contigs',side_effect=lambda seq,ctrl:{s:[] for s in seq});self.contigs.start();self.addCleanup(self.contigs.stop)

    def query(self,**change):return n.query(self.project,dict(self.args,**change))

    def test_geometry_spans_reciprocals_and_conflicting_overlap(self):
        result=self.query();self.assertEqual(len(result['connections']),2)
        for c in result['connections']:
            self.assertEqual(c['record_count'],2)
            self.assertEqual({r['name'] for r in c['spanning_reads']},{'r','reverse'})
            self.assertEqual({r['orientation'] for r in c['spanning_reads']},{'+','-'})
            self.assertNotIn('overlap',{r['name'] for r in c['spanning_reads']})
            self.assertTrue(next(r for r in c['spanning_reads'] if r['name']=='r')['in_conflicting_group'])
        right=next(c for c in result['connections'] if c['geometry']['neighbor_segment']=='right')
        self.assertTrue(right['overlap_conflict']);self.assertIsNone(right['declared_overlap_bp'])
        self.assertEqual((right['geometry']['neighbor_start'],right['geometry']['neighbor_end']),(0,300))
        self.assertEqual(right['geometry']['overlap_bases'],80)

    def test_counts_separate_sources_and_reverse_native_anchors(self):
        result=self.query();self.assertTrue(result['scan']['complete'])
        for a in result['anchors']:
            self.assertTrue(a['counts_complete']);self.assertEqual(a['source_occurrences'],dict(contig=2,unitig=1))
            if a['segment']=='right':
                self.assertEqual(a['sequence'],rc(self.right)[a['start']:a['end']])
                self.assertEqual(next(r for r in a['reads'] if r['name']=='r')['orientation'],'-')
        self.assertTrue(self.query()['cache_hit'])

    def test_partial_scan_not_cached_and_no_unique_assertion(self):
        with patch.object(n,'MAX_SCAN_BASES',100):r=self.query()
        self.assertFalse(r['scan']['complete']);self.assertEqual(r['status'],'partial')
        self.assertTrue(all(not a['counts_complete'] for a in r['anchors']))
        self.assertFalse(self.query()['cache_hit'])

    def test_stale_bindings_invalid_seed_and_resource_limit(self):
        self.query()
        for change in (dict(expected_reads_sha256='0'*64),dict(expected_unitig_context_revision=2),dict(seed_unitig='forged')):
            with self.assertRaises(DomainError):self.query(**change)
        # Change seed cache key to bypass the already populated successful request.
        with patch.object(n,'MAX_READS',1),patch.object(n.read_copies,'query',return_value=dict(primary_segment='c',candidates=[dict(source_id=self.args['unitig_source_id'],segment='left')],reads=[])):
            with self.assertRaises(DomainError):self.query(seed_unitig='left')

    def test_q20_and_order_reject_false_spans(self):
        geometry=dict(seed_word=self.seed[:31],neighbor_word=self.seed[100:131],overlap_bases=69)
        raw={'ok':(self.seed,'I'*1000),'low':(self.seed,'!'*1000),'repeat':(self.seed+self.seed,'I'*2000),'wrong':(self.seed[100:131]+self.seed[:31],'I'*62)}
        raw['low-quality-repeat']=(self.seed+self.seed[:31], 'I'*1000+'!'*31)
        found=n._span_reads(geometry,raw,set())
        self.assertEqual([r['name'] for r in found],['ok'])

    def test_long_anchor_unique_context_low_quality_matches_retained(self):
        rng=random.Random(65);seq=''.join(rng.choices('ACGT',k=1000))
        geometry=dict(neighbor_segment='n',neighbor_start=0,neighbor_end=1000)
        quality='I'*220+'$'+'I'*779
        anchors=n._anchors([dict(geometry=geometry)],{'n':seq},{'read':(seq,quality)})
        long=next(a for a in anchors if a['start']==0 and a['end']==500)
        short=next(a for a in anchors if a['start']==0 and a['end']==31)
        self.assertEqual(long['reads'][0]['minimum_quality'],3);self.assertFalse(long['reads'][0]['q20'])
        def source_sequences(project,source):
            yield 'full',1000,seq,True
            yield 'short-copy',31,seq[:31],True
        with patch.object(n.read_copies,'_segments',side_effect=source_sequences):
            scan=n._scan(None,[{},{}],[short,long])
        self.assertTrue(scan['complete'])
        self.assertEqual(short['source_occurrences'],dict(contig=2,unitig=2))
        self.assertEqual(long['source_occurrences'],dict(contig=1,unitig=1))

    def test_neighbor_boundary_mapping_separate_from_exclusive_flank_pair(self):
        def mapping(targets,raw,summaries):
            for t in targets:
                if t['segment']=='right':
                    t['read_evidence']=[dict(name='overlap',alignments=[dict(target_start=250,target_end=350,read_start=0,read_end=100,strand='+',cigar='100M'),dict(target_start=249,target_end=351,read_start=0,read_end=102,strand='+',cigar='102M')])]
            return dict(status='ready')
        with patch.object(n.read_copies,'_map_reads',side_effect=mapping):result=self.query()
        right=next(c for c in result['connections'] if c['geometry']['neighbor_segment']=='right')
        self.assertEqual([r['name'] for r in right['neighbor_boundary_reads']],['overlap'])
        self.assertEqual(right['neighbor_boundary_reads'][0]['matching_block_count'],2)
        self.assertNotIn('overlap',{r['name'] for r in right['spanning_reads']})

    def test_contig_projection_reverse_indel_and_conflict(self):
        block=dict(query_start=10,query_end=20,target_start=40,target_end=51,strand='-',cigar='3M1D7M')
        self.assertEqual(n._contig_projection([block],19),(40,'-'))
        self.assertEqual(n._contig_projection([block],16),(44,'-'))
        self.assertIsNone(n._contig_projection([block,dict(block,target_start=41)],19))
        insertion=dict(query_start=0,query_end=10,target_start=0,target_end=9,strand='+',cigar='4M1I5M')
        self.assertIsNone(n._contig_projection([insertion],4))

    def test_alignment_actual_native_bases_and_quality(self):
        result=self.query();seed=next(s for s in result['segments'] if s['segment']=='seed')
        seed['read_alignments']=[dict(name='reverse',read_start=300,read_end=1300,target_start=0,target_end=1000,strand='-',cigar='1000M')]
        seed['contig_blocks']=[dict(contig=c,query_start=0,query_end=1000,target_start=300,target_end=1300,strand='+',cigar='1000M') for c in ('c','p')]
        def align(rows):return rows,'test'
        with patch.object(n,'query',return_value=result),patch.object(n.sequence_view,'_mafft',side_effect=align):
            out=n.alignment(self.project,dict(self.args,segment='seed',position=200,read_name='reverse',padding=50))
        self.assertEqual(out['status'],'ready');self.assertEqual(len(out['rows']),4)
        for row in out['rows']:
            self.assertEqual(row['sequence'][50],self.seed[200]);self.assertEqual(sum(row['marker_mask']),1)
        read=out['rows'][-1];self.assertEqual(read['orientation'],'-');self.assertEqual(set(read['aligned_qualities']),{40})
        self.assertEqual(read['native_positions'][50],1099)
        with self.assertRaises(DomainError):n.alignment(self.project,dict(self.args,segment='seed',position=True,read_name='reverse'))

if __name__=='__main__':unittest.main()
