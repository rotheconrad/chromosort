"""Exact allele evidence, provenance binding and read identity regression tests."""
import hashlib
import json
from pathlib import Path
import random
import tempfile
import unittest
from unittest.mock import patch
from ._support import service
from chromosort._assembly import read_support, schemas
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError, reverse_complement


class ReadSupportTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.project = Project(Path(self.temp.name)/'project')
        rng = random.Random(42)
        self.left = ''.join(rng.choices('ACGT',k=60))
        self.right = ''.join(rng.choices('ACGT',k=60))
        self.ctg = self.left+'ATATAT'+self.right
        self.utg = self.left+'ATATTAT'+self.right
        self.comparison = self.left+'ATATATAT'+self.right
        self.sources=[]
        for text,product in [(self.ctg,'p_ctg'), (reverse_complement(self.utg),'p_utg')]:
            gfa='S\tsame\t'+text+'\n'
            if product == 'p_ctg':
                gfa += 'S\tcomparison\t'+reverse_complement(self.comparison)+'\n'
                gfa += 'S\tidentical\t'+self.ctg+'\n'
                gfa += 'S\trepeated\t'+self.comparison+self.comparison+'\n'
                gfa += 'S\tunmatched\t'+self.left+'\n'
            row=self.project.call('import_gfa',dict(name=product,mode='assembly',text=gfa))
            self.project.call('set_source_context',dict(source_id=row['id'],expected_revision=0,
                context=dict(sample_id='sample',assembly_run_id='run',producer='hifiasm',product=product)))
            self.sources.append(row)
        a,b=self.sources
        self.binding=dict(source_id=a['id'],unitig_source_id=b['id'],source_revision=a['revision'],unitig_source_revision=b['revision'],context_revision=1,unitig_context_revision=1)
        self.args={key if key in ['source_id','unitig_source_id'] else 'expected_'+key:value for key,value in self.binding.items()}
        self.selections=[dict(source_id=a['id'],segment='same',orientation='+',start=10,end=116),dict(source_id=b['id'],segment='same',orientation='-',start=10,end=117)]

    def tearDown(self):
        self.project.close();self.temp.cleanup()

    def bundle(self,reads=None,**changes):
        reads=reads if reads is not None else [('ctg',self.ctg),('utg',self.utg),('reverse',reverse_complement(self.utg)),('partial',self.left),('other',self.left+'ATCTAT'+self.right)]
        folder=Path(self.temp.name)/'bundle';folder.mkdir(exist_ok=True)
        text=''.join('@'+name+'\n'+sequence+'\n+\n'+'I'*len(sequence)+'\n' for name,sequence in reads)
        (folder/'reads.fastq').write_text(text)
        manifest=dict(format=read_support.FORMAT,**self.binding,sample_id='sample',assembly_run_id='run',technology='HiFi',scope='Synthetic selected reads, not whole-genome coverage',provenance={'recruitment_scope':'whole_source','contribution_membership':{'utg':['unitig']}},reads_sha256=hashlib.sha256(text.encode()).hexdigest())
        manifest.update(changes)
        (folder/'manifest.json').write_text(json.dumps(manifest))
        return folder

    def imported(self,reads=None,**changes):
        return self.project.call('import_read_evidence',{**self.args,'directory':str(self.bundle(reads,**changes))})

    def query(self,**changes):
        return self.project.call('query_read_support',{**self.args,'selections':self.selections,'align':False,**changes})

    def test_exact_counts_reverse_native_quality_and_unresolved(self):
        self.imported()
        result=self.query()
        self.assertEqual(result['counts'],dict(contig_exact=1,unitig_exact=2,other=1,ambiguous=0,not_spanning=1))
        reverse=next(r for r in result['read_rows'] if r['name']=='reverse')
        self.assertEqual(reverse['orientation'],'-')
        self.assertEqual(reverse['sequence'],self.utg[10:117])
        self.assertEqual(reverse['quality_min'],40)
        self.assertEqual(reverse['start'],10)
        self.assertEqual(reverse['end'],117)
        self.assertEqual(result['requested_selections'],self.selections)
        self.assertEqual(next(r for r in result['read_rows'] if r['name']=='utg')['contribution_membership'],['unitig'])
        self.assertEqual(result['alignment']['rows'][0]['role'],'contig')
        self.assertEqual(result['hypotheses']['expanded_by'],0)

    def test_display_cap_never_changes_counts_and_missing_anchors_not_votes(self):
        self.imported()
        result=self.query(display_limit=1)
        self.assertEqual(sum(result['counts'].values()),5)
        self.assertEqual(result['displayed_reads'],1)
        self.assertEqual(result['omitted_reads'],4)
        self.assertEqual(len(result['alignment']['rows']),3)

    def test_repeated_anchor_and_both_strands_are_ambiguous(self):
        self.imported([('dup',self.ctg+self.ctg),('two_strands',self.ctg+'GGG'+reverse_complement(self.utg))])
        self.assertEqual(self.query()['counts']['ambiguous'],2)

    def test_dedup_identical_name_and_reject_conflicting_name(self):
        imported=self.imported([('same',self.ctg),('same',self.ctg)])
        self.assertEqual(imported['readset']['duplicate_records'],1)
        self.assertEqual(sum(self.query()['counts'].values()),1)
        with self.assertRaisesRegex(DomainError,'conflicting'):
            self.imported([('same',self.ctg),('same',self.utg)])
        self.assertEqual(self.query()['counts']['contig_exact'],1)

    def test_manifest_hash_sample_and_source_revision_checks(self):
        for changes in [dict(reads_sha256='0'*64),dict(sample_id='other'),dict(source_revision='old'),dict(context_revision=True),dict(technology='ONT')]:
            with self.subTest(changes=changes),self.assertRaises(DomainError):self.imported(**changes)
        self.imported()
        with self.assertRaises(DomainError):self.query(expected_context_revision=0)
        with self.assertRaises(DomainError):self.query(expected_context_revision=True)

    def test_unavailable_and_no_distinct_allele_states(self):
        result=self.query()
        self.assertEqual(result['status'],'evidence_unavailable')
        self.assertIsNotNone(result['hypotheses'])
        selections=[dict(row,start=0,end=55) for row in self.selections]
        # Selected windows are not colinear hypotheses; no forced nearest match.
        result=self.query(selections=selections)
        self.assertEqual(result['status'],'unresolved_hypotheses')

    def test_read_quality_ascii_and_record_structure_rejected(self):
        folder=self.bundle()
        for text in ['@x\nACGT\n+\nII\n','@x\nACGT\n+\n I I\n','@x\nACGT\n','@\nACGT\n+\nIIII\n']:
            (folder/'reads.fastq').write_text(text)
            with self.assertRaises(DomainError):self.project.call('import_read_evidence',{**self.args,'directory':str(folder)})

    def test_service_grants_and_schema(self):
        args={**self.args,'directory':str(self.bundle())}
        for grants in [dict(allow_local_files=False),dict(allow_local_files=True,allow_write=False),dict(allow_local_files=True,allow_sequence=False)]:
            with self.assertRaises(DomainError):service.dispatch(self.project,'import_read_evidence',args,**grants)
        with self.assertRaises(DomainError):service.dispatch(self.project,'query_read_support',{},allow_sequence=False)
        self.assertEqual(schemas.input_schema('query_read_support')['properties']['selections']['maxItems'],2)
        self.assertIn('directory',schemas.input_schema('import_read_evidence')['required'])

    def test_alignment_cannot_affect_classifications(self):
        self.imported()
        expected=self.query()['counts']
        def align(sequences):
            maximum=max(map(len,sequences))
            return [s+'-'*(maximum-len(s)) for s in sequences],'test'
        with patch.object(read_support.sequence_view,'_mafft',side_effect=align):
            result=self.query(align=True)
        self.assertEqual(result['counts'],expected)
        self.assertEqual(result['alignment']['status'],'aligned')
        for row in result['alignment']['rows']:
            self.assertEqual(row['aligned_sequence'].replace('-',''),row['sequence'])

    def test_short_shared_flanks_can_expand_but_repetitive_flanks_refuse(self):
        # Shifted selection crops have exact common context after symmetric expansion.
        self.selections[0].update(start=45,end=81)
        self.selections[1].update(start=45,end=82)
        result=self.query()
        self.assertEqual(result['hypotheses']['expanded_by'],25)
        with self.assertRaises(DomainError):self.query(display_limit=0)
        with self.assertRaises(DomainError):self.query(display_limit=True)

    def test_recruitment_region_prevents_unrelated_locus_zero_counts(self):
        windows=[dict(row,start=0,end=1) for row in self.selections]
        self.imported(provenance={'recruitment_windows':windows})
        result=self.query()
        self.assertEqual(result['status'],'outside_recruitment_scope')
        self.assertIsNotNone(result['readset'])
        self.assertEqual(result['read_rows'],[])

    def test_reverse_qualities_follow_oriented_bases_and_missing_mafft_keeps_counts(self):
        allele=self.query()['hypotheses']
        qualities=''.join(chr(33+i%60) for i in range(len(self.utg)))
        row=read_support.classify('reverse',reverse_complement(self.utg),qualities,allele)
        self.assertEqual(row['qualities'],qualities[10:117][::-1])
        self.imported()
        with patch.object(read_support.sequence_view,'_mafft',side_effect=DomainError('aligner_unavailable','Missing MAFFT')):
            result=self.query(align=True)
        self.assertEqual(result['status'],'ready')
        self.assertEqual(result['counts']['unitig_exact'],2)
        self.assertEqual(result['alignment']['status'],'alignment_unavailable')

    def test_scope_requires_containment_and_matching_orientation(self):
        self.imported(provenance={'recruitment_windows':self.selections})
        self.assertEqual(self.query()['status'],'ready')
        for change in [dict(start=115,end=120),dict(start=11,end=116),dict(start=10,end=115),dict(orientation='-')]:
            windows=[dict(row) for row in self.selections]
            windows[0].update(change)
            self.imported(provenance={'recruitment_windows':windows})
            result=self.query()
            self.assertEqual(result['status'],'outside_recruitment_scope')
            self.assertEqual(result['read_rows'],[])

    def test_unscoped_and_malformed_known_provenance_rejected(self):
        bad=[{}, {'recruitment_scope':'subset'}, {'recruitment_windows':[{k:v for k,v in row.items() if k!='orientation'} for row in self.selections]},
             {'recruitment_scope':'whole_source','contribution_membership':{'utg':'unitig'}},
             {'recruitment_scope':'whole_source','contribution_membership':{'utg':['other']}},
             {'recruitment_scope':'whole_source','mapping_summary_by_read':{'utg':{'primary_targets':'ptg'}}},
             {'recruitment_scope':'whole_source','mapping_summary_by_read':{'utg':{'primary_mapq':True}}},
             {'recruitment_scope':'whole_source','mapping_summary_by_read':{'utg':{'alignment_count':-1}}},
             {'recruitment_scope':'whole_source','mapping_summary_by_read':{'utg':{'reference_span_contains_event':'yes'}}}]
        for provenance in bad:
            with self.subTest(provenance=provenance),self.assertRaises(DomainError):self.imported(provenance=provenance)

    def test_comparison_reverse_native_coordinates_and_counts(self):
        self.imported([('ctg',self.ctg),('unitig',self.utg),('third',self.comparison),('third_reverse',reverse_complement(self.comparison))],
                      provenance={'recruitment_windows':self.selections})
        pair=self.query()
        self.assertEqual(pair['counts']['other'],2)
        self.assertNotIn('comparison_exact',pair['counts'])
        result=self.query(comparison_contig='comparison',display_limit=1)
        self.assertEqual(result['status'],'ready')
        self.assertEqual(result['requested_comparison_contig'],'comparison')
        self.assertEqual(result['counts'],dict(contig_exact=1,unitig_exact=1,comparison_exact=2,shared_exact=0,other=0,ambiguous=0,not_spanning=0))
        row=result['hypotheses']['rows'][2]
        self.assertEqual((row['start'],row['end'],row['orientation']),(10,118,'-'))
        self.assertEqual(row['source_id'],self.sources[0]['id'])
        self.assertEqual(row['source_revision'],self.sources[0]['revision'])
        self.assertEqual(row['sequence'],self.comparison[10:118])
        self.assertEqual([r['role'] for r in result['alignment']['rows'][:3]],['contig','unitig','comparison'])
        result=self.query(comparison_contig='comparison')
        third=next(r for r in result['read_rows'] if r['name']=='third_reverse')
        self.assertEqual(third['matching_hypotheses'],['comparison'])

    def test_identical_comparison_is_shared_and_alignment_preserves_all_rows(self):
        self.imported()
        def align(sequences):
            maximum=max(map(len,sequences))
            return [s+'-'*(maximum-len(s)) for s in sequences],'test'
        with patch.object(read_support.sequence_view,'_mafft',side_effect=align):
            result=self.query(comparison_contig='identical',align=True)
        self.assertEqual(result['counts']['shared_exact'],1)
        self.assertEqual(result['counts']['contig_exact'],0)
        self.assertEqual(result['counts']['comparison_exact'],0)
        ctg=next(r for r in result['read_rows'] if r['name']=='ctg')
        self.assertEqual(ctg['matching_hypotheses'],['contig','comparison'])
        for row in result['alignment']['rows']:
            self.assertEqual(row['aligned_sequence'].replace('-',''),row['sequence'])

    def test_comparison_fail_closed_and_original_recruitment_scope_still_enforced(self):
        self.imported()
        for segment in ['repeated','unmatched']:
            with self.subTest(segment=segment):
                result=self.query(comparison_contig=segment)
                self.assertEqual(result['status'],'unresolved_comparison')
                self.assertEqual(result['read_rows'],[])
                self.assertEqual(sum(result['counts'].values()),0)
        for segment in ['absent',None,'',True]:
            with self.subTest(segment=segment),self.assertRaises(DomainError):self.query(comparison_contig=segment)
        self.imported(provenance={'recruitment_windows':[dict(row,end=row['end']-1) for row in self.selections]})
        result=self.query(comparison_contig='comparison')
        self.assertEqual(result['status'],'outside_recruitment_scope')
        self.assertEqual(result['read_rows'],[])
        with self.assertRaises(DomainError):self.query(comparison_contig='comparison',expected_source_revision='changed')
        self.assertIn('comparison_contig',schemas.input_schema('query_read_support')['properties'])

    def test_flank_filter_precedes_page_and_alignment_while_counts_stay_global(self):
        # The matching reads occur after the first display page. A renderer-side
        # filter of the initial 30 rows would incorrectly show an empty group.
        self.imported([(f'read{i:03}', self.ctg if i % 2 else self.utg) for i in range(80)])
        def analyzed(project, source, allele, raw, classified, span):
            rows = {name:dict(classification='primary' if int(name[4:]) >= 40 else 'comparison') for name in classified}
            return dict(status='ready', counts=dict(primary=40,comparison=40,conflicting=0,insufficient=0,unlocalized=0)), rows
        with patch.object(read_support.read_flanks,'analyze',side_effect=analyzed):
            baseline=self.query(comparison_contig='comparison',display_limit=30)
            first=self.query(comparison_contig='comparison',flank_filter='primary',display_limit=30)
            second=self.query(comparison_contig='comparison',flank_filter='primary',display_limit=30,display_offset=30)
            beyond=self.query(comparison_contig='comparison',flank_filter='primary',display_limit=30,display_offset=80)
        first_names=[r['name'] for r in first['read_rows']]
        second_names=[r['name'] for r in second['read_rows']]
        self.assertEqual(len(first_names),30)
        self.assertEqual(len(second_names),10)
        self.assertFalse(set(first_names)&set(second_names))
        self.assertEqual(set(first_names+second_names),{f'read{i:03}' for i in range(40,80)})
        # Round-robin local classes are retained inside the selected flank class.
        self.assertEqual([r['classification'] for r in first['read_rows'][:4]],['contig_exact','unitig_exact']*2)
        for result,displayed,remaining,offset in [(first,30,10,0),(second,10,0,30),(beyond,0,0,80)]:
            self.assertEqual(result['counts'],baseline['counts'])
            self.assertEqual(result['flank_analysis']['counts'],baseline['flank_analysis']['counts'])
            self.assertEqual(result['requested_flank_filter'],'primary')
            self.assertEqual(result['requested_display_offset'],offset)
            self.assertEqual(result['display_limit'],30)
            self.assertEqual(result['matching_reads'],40)
            self.assertEqual(result['filtered_out_reads'],40)
            self.assertEqual(result['displayed_reads'],displayed)
            self.assertEqual(result['remaining_reads'],remaining)
            self.assertEqual(result['omitted_reads'],80-displayed)
            self.assertEqual([r['name'] for r in result['alignment']['rows'][3:]], [r['name'] for r in result['read_rows']])
        self.assertEqual(len(beyond['alignment']['rows']),3)

    def test_empty_flank_group_retains_reference_rows_and_aggregate_evidence(self):
        self.imported()
        result=self.query(comparison_contig='comparison',flank_filter='primary')
        self.assertEqual(result['status'],'ready')
        self.assertEqual(result['read_rows'],[])
        self.assertEqual(result['matching_reads'],0)
        self.assertEqual(result['filtered_out_reads'],5)
        self.assertEqual(result['remaining_reads'],0)
        self.assertEqual(len(result['alignment']['rows']),3)
        self.assertEqual(sum(result['counts'].values()),5)
        self.assertEqual(result['flank_analysis']['counts']['insufficient'],4)

    def test_unavailable_flank_filter_fails_closed_without_unfiltered_read_leakage(self):
        self.imported([(f'read{i:03}',self.ctg) for i in range(501)])
        result=self.query(comparison_contig='comparison',flank_filter='primary')
        self.assertEqual(result['status'],'flank_filter_unavailable')
        self.assertEqual(result['flank_analysis']['status'],'limit_exceeded')
        self.assertEqual(result['read_rows'],[])
        self.assertIsNone(result['alignment'])
        self.assertEqual(result['counts']['contig_exact'],501)
        self.assertEqual(result['omitted_reads'],501)
        self.assertEqual(result['displayed_reads'],0)
        for field in ['matching_reads','filtered_out_reads','remaining_reads']:
            self.assertIsNone(result[field])
        # Explicit all still permits the established local-allele display.
        unfiltered=self.query(comparison_contig='comparison',flank_filter='all')
        self.assertEqual(unfiltered['status'],'ready')
        self.assertEqual(unfiltered['matching_reads'],501)
        self.assertEqual(unfiltered['displayed_reads'],20)

    def test_filter_and_offset_validation_and_machine_schema(self):
        for value in [None,True,[],{},'unexpected',1]:
            with self.subTest(value=value),self.assertRaises(DomainError):
                self.query(comparison_contig='comparison',flank_filter=value)
        for value in [None,True,-1,10001,1.5,'0']:
            with self.subTest(value=value),self.assertRaises(DomainError):
                self.query(display_offset=value)
        for value in read_support.read_flanks.CLASSES:
            with self.subTest(value=value),self.assertRaises(DomainError):
                self.query(flank_filter=value)
        fields=schemas.input_schema('query_read_support')['properties']
        self.assertEqual(fields['display_offset'],dict(type='integer',minimum=0,maximum=10000))
        self.assertEqual(fields['flank_filter']['enum'],['all',*read_support.read_flanks.CLASSES])

    def test_default_pair_and_explicit_all_pagination_are_identical(self):
        self.imported()
        default=self.query()
        explicit=self.query(flank_filter='all',display_offset=0)
        self.assertEqual(default,explicit)
        self.assertEqual(default['matching_reads'],5)
        self.assertEqual(default['filtered_out_reads'],0)
        self.assertEqual(default['remaining_reads'],0)
        self.assertEqual(default['requested_flank_filter'],'all')
        self.assertEqual(default['requested_display_offset'],0)
        beyond=self.query(display_offset=10000)
        self.assertEqual(beyond['matching_reads'],5)
        self.assertEqual(beyond['read_rows'],[])
        self.assertEqual(beyond['omitted_reads'],5)
        self.assertEqual(beyond['remaining_reads'],0)

if __name__=='__main__':unittest.main()
