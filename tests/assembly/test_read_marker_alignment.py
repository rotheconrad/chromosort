"""Actual marker bases, reverse native coordinates, and source-bound failures."""
import hashlib
import json
from pathlib import Path
import random
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from ._support import service
from chromosort._assembly import read_marker_alignment as marker_api, read_support, schemas
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError, reverse_complement


def display_align(sequences):
    n = max(map(len,sequences))
    return [seq+'-'*(n-len(seq)) for seq in sequences], 'test'


class MarkerAlignmentTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.project = Project(Path(self.temp.name)/'project')
        rng = random.Random(194)
        self.ctg = ''.join(rng.choices('ACGT',k=1000))
        self.utg = self.ctg[:500]+'A'+self.ctg[500:]
        alt = list(self.ctg)
        for i in (180,780): alt[i] = next(c for c in 'ACGT' if c != alt[i])
        self.other = ''.join(alt[:500])+'TT'+''.join(alt[500:])
        self.raw = self.ctg[:650]+''.join(alt[650:])
        sources=[]
        for text,product in [('S\tc\t'+self.ctg+'\nS\tp\t'+reverse_complement(self.other)+'\n','p_ctg'),('S\tu\t'+reverse_complement(self.utg)+'\n','p_utg')]:
            src=self.project.call('import_gfa',dict(name=product,mode='assembly',text=text))
            self.project.call('set_source_context',dict(source_id=src['id'],expected_revision=0,context=dict(sample_id='sample',assembly_run_id='run',producer='hifiasm',product=product)))
            sources.append(src)
        a,b=sources
        self.binding=dict(source_id=a['id'],unitig_source_id=b['id'],source_revision=a['revision'],unitig_source_revision=b['revision'],context_revision=1,unitig_context_revision=1)
        self.args={key if key.endswith('_id') else 'expected_'+key:value for key,value in self.binding.items()}
        self.args.update(comparison_contig='p',selections=[dict(source_id=a['id'],segment='c',start=450,end=550,orientation='+'),dict(source_id=b['id'],segment='u',start=450,end=551,orientation='-')])
        folder=Path(self.temp.name)/'bundle';folder.mkdir()
        # Reverse read makes every coordinate and quality conversion observable.
        quality=''.join(chr(33+20+i%30) for i in range(len(self.raw)))
        self.quality=quality
        fastq='@r\n'+reverse_complement(self.raw)+'\n+\n'+quality+'\n'
        self.digest=hashlib.sha256(fastq.encode()).hexdigest()
        (folder/'reads.fastq').write_text(fastq)
        (folder/'manifest.json').write_text(json.dumps(dict(format=read_support.FORMAT,**self.binding,sample_id='sample',assembly_run_id='run',technology='HiFi',scope='Synthetic test',provenance={'recruitment_scope':'whole_source'},reads_sha256=self.digest)))
        self.project.call('import_read_evidence',{key:value for key,value in self.args.items() if key not in ('comparison_contig','selections')}|{'directory':str(folder)})
        self.evidence=self.project.call('query_read_support',{**self.args,'align':False})
        self.read=self.evidence['read_rows'][0]
        self.assertEqual(self.read['flank_support']['classification'],'conflicting')

    def tearDown(self):
        self.project.close();self.temp.cleanup()

    def request(self,role='contig',**changes):
        marker=self.read['flank_support']['evidence'][role]['markers'][0]
        args=dict(self.args,expected_reads_sha256=self.digest,read_name='r',marker_role=role,marker={k:marker[k] for k in marker_api.LOCATOR})
        args.update(changes)
        with patch.object(marker_api.sequence_view,'_mafft',side_effect=display_align):
            return self.project.call('query_read_marker_alignment',args)

    def test_verified_reverse_read_and_comparison_native_positions_and_quality(self):
        for role in ('contig','comparison'):
            result=self.request(role)
            self.assertEqual(result['status'],'ready')
            self.assertEqual([r['role'] for r in result['rows']],['contig','comparison','read'])
            self.assertEqual(result['flank_classification'],'conflicting')
            for row in result['rows']:
                full = {'contig':self.ctg,'comparison':reverse_complement(self.other),'read':reverse_complement(self.raw)}[row['role']]
                native=full[row['start']:row['end']]
                expected=native if row['orientation']=='+' else reverse_complement(native)
                self.assertEqual(row['sequence'],expected)
                self.assertEqual(row['aligned_sequence'].replace('-',''),expected)
                positions=[p for p in row['native_positions'] if p is not None]
                self.assertEqual(positions,list(range(row['start'],row['end']))[::1 if row['orientation']=='+' else -1])
                if row['role']=='read':
                    self.assertEqual(row['qualities'],[ord(q)-33 for q in self.quality[row['start']:row['end']][::-1]])
                    self.assertEqual(sum(row['marker_mask']),31)
            self.assertEqual(result['summary']['reference_difference_columns'],1)
            expected_key='read_matches_contig' if role=='contig' else 'read_matches_comparison'
            self.assertEqual(result['summary'][expected_key],1)

    def test_stale_hash_revision_forged_and_unknown_read_rejected(self):
        for args in [dict(expected_reads_sha256='0'*64),dict(expected_context_revision=0),dict(read_name='absent'),dict(marker=dict(reference_start=1,reference_end=32,read_start=1,read_end=32))]:
            with self.subTest(args=args),self.assertRaises(DomainError): self.request(**args)
        with self.assertRaises(DomainError):self.request(padding=True)
        with self.assertRaises(DomainError):self.request(marker=dict(reference_start=True,reference_end=32,read_start=1,read_end=32))

    def test_unresolved_preserves_read_and_target_no_summary(self):
        with patch.object(marker_api,'locate',return_value=None):
            result=self.request()
        self.assertEqual(result['status'],'unresolved_comparison')
        self.assertEqual([r['role'] for r in result['rows']],['contig','read'])
        self.assertIsNone(result['summary'])
        self.assertEqual(result['missing_reference']['role'],'comparison')

    def test_missing_mafft_preserves_exact_windows(self):
        marker=self.read['flank_support']['evidence']['comparison']['markers'][0]
        args=dict(self.args,expected_reads_sha256=self.digest,read_name='r',marker_role='comparison',marker={k:marker[k] for k in marker_api.LOCATOR})
        with patch.object(marker_api.sequence_view,'_mafft',side_effect=DomainError('aligner_unavailable','Unavailable')):
            result=self.project.call('query_read_marker_alignment',args)
        self.assertEqual(result['alignment']['status'],'alignment_unavailable')
        self.assertEqual(len(result['rows']),3)
        self.assertTrue(all(row['sequence'] and row['aligned_sequence'] is None for row in result['rows']))

    def test_locate_repeated_missing_reversed_and_remote_anchors_fail_closed(self):
        target,other=self.evidence['hypotheses']['rows'][0],self.evidence['hypotheses']['rows'][2]
        marker=self.read['flank_support']['evidence']['contig']['markers'][0]
        native_other=reverse_complement(self.other)
        self.assertIsNotNone(marker_api.locate(target,other,self.ctg,native_other,marker,50))
        for sequence in [native_other+native_other,'N'*len(native_other),self.other]:
            self.assertIsNone(marker_api.locate(target,other,self.ctg,sequence,marker,50))
        self.assertIsNone(marker_api.locate(target,dict(other,start=0,end=100),self.ctg,native_other,marker,50))

    def test_indel_columns_do_not_vote_on_base_evidence(self):
        rows=[dict(role=role,orientation='+',start=10,end=13,marker_start=10,marker_end=13,qualities=[20,30,40] if role=='read' else None) for role in ('contig','comparison','read')]
        counts=marker_api.annotate(rows,['AC-G','AT-G','A-CG'])
        self.assertEqual(counts['shared_reference_columns'],2)
        self.assertEqual(counts['gap_columns'],2)
        self.assertEqual(counts['reference_difference_columns'],0)
        self.assertEqual(rows[2]['native_positions'],[10,None,11,12])
        self.assertEqual(rows[2]['aligned_qualities'],[20,None,30,40])

    def test_replacement_between_validation_and_base_fetch_is_rejected(self):
        original=read_support.query
        def replaced(project,args,**kwargs):
            result=original(project,args,**kwargs)
            path=read_support._path(project,self.binding)
            with sqlite3.connect(path) as db:
                metadata=json.loads(db.execute('SELECT value FROM meta').fetchone()[0])
                metadata['id']='new-import'
                db.execute('UPDATE meta SET value=?',(json.dumps(metadata),))
            return result
        with patch.object(read_support,'query',side_effect=replaced),self.assertRaisesRegex(DomainError,'changed during'):
            self.request()

    def test_operation_grants_and_schema(self):
        with self.assertRaises(DomainError): service.dispatch(self.project,'query_read_marker_alignment',{},allow_sequence=False)
        schema=schemas.input_schema('query_read_marker_alignment')
        self.assertEqual(schema['properties']['selections']['maxItems'],2)
        self.assertIn('expected_reads_sha256',schema['required'])
        self.assertFalse(schema['properties']['marker']['additionalProperties'])
