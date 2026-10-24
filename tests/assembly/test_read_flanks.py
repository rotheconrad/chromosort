"""Flank evidence must be independent of core allele and conservative in repeats."""
import random
import unittest
from unittest.mock import patch
from chromosort._assembly import read_flanks as f
from chromosort._assembly.gfa import reverse_complement as rc


class FlankTests(unittest.TestCase):
    def setUp(self):
        rng = random.Random(117)
        self.a = ''.join(rng.choices('ACGT', k=1000))
        b = list(self.a)
        for pos in (200, 800):
            b[pos] = next(x for x in 'ACGT' if x != b[pos])
        self.b = ''.join(b)
        self.targets = [dict(role='contig', segment='117', source_id='s', source_revision='r',
                             sequence=self.a, orientation='+', start=450, end=550),
                        dict(role='comparison', segment='225', source_id='s', source_revision='r',
                             sequence=rc(self.b), orientation='-', start=450, end=550)]

    def run_reads(self, reads, cores=None, targets=None):
        classified = cores or {name:dict(orientation='+', start=450, end=550, classification='other') for name,_,_ in reads}
        return f.compare(targets or self.targets, reads, classified, 5000)

    def test_both_sides_reverse_coordinates_and_no_overlapping_vote_inflation(self):
        reads = [('a', self.a, 'I'*1000), ('b', rc(self.b), 'I'*1000)]
        cores = {'a':dict(orientation='+', start=450, end=550, classification='contig_exact'),
                 'b':dict(orientation='-', start=450, end=550, classification='comparison_exact')}
        result, rows = self.run_reads(reads, cores)
        self.assertEqual(rows['a']['classification'], 'primary')
        self.assertEqual(rows['b']['classification'], 'comparison')
        for name,role in [('a','contig'),('b','comparison')]:
            self.assertEqual((rows[name]['evidence'][role]['left'],rows[name]['evidence'][role]['right']), (1,1))
            for marker in rows[name]['evidence'][role]['markers']:
                ref = self.targets[0 if role == 'contig' else 1]['sequence']
                read = dict((n,s) for n,s,_ in reads)[name]
                self.assertEqual(ref[marker['reference_start']:marker['reference_end']],
                                 read[marker['read_start']:marker['read_end']])
        self.assertEqual(result['targets'][0]['marker_counts'], dict(left=31,right=31))

    def test_one_side_conflicts_and_core_allele_independence(self):
        # Changing the core cannot decide flank preference.
        changed = self.a[:450]+'A'*100+self.a[550:]
        mixed = self.a[:550]+self.b[550:]
        partial = self.a[300:]
        reads = [('core',changed,'I'*1000),('mixed',mixed,'I'*1000),('one',partial,'I'*700)]
        cores = {n:dict(orientation='+',start=450 if n!='one' else 150,end=550 if n!='one' else 250,classification='other') for n,_,_ in reads}
        _,rows = self.run_reads(reads,cores)
        self.assertEqual([rows[n]['classification'] for n in ('core','mixed','one')], ['primary','conflicting','insufficient'])

    def test_quality_threshold_and_unlocalized(self):
        reads = [('q20',self.a,'5'*1000),('q19',self.a,'4'*1000),('none',self.a,'I'*1000)]
        cores = {n:dict(orientation=None if n=='none' else '+',start=450,end=550,classification='other') for n,_,_ in reads}
        _,rows = self.run_reads(reads,cores)
        self.assertEqual([rows[n]['classification'] for n in ('q20','q19','none')], ['primary','insufficient','unlocalized'])

    def test_repeated_read_words_and_reverse_reference_duplicates_are_rejected(self):
        repeated = self.a+self.a
        _,rows = self.run_reads([('dup',repeated,'I'*2000)])
        self.assertEqual(rows['dup']['classification'],'insufficient')
        targets = [self.targets[0],dict(self.targets[1],sequence=rc(self.a))]
        result,rows = self.run_reads([('a',self.a,'I'*1000)],targets=targets)
        self.assertEqual(result['targets'][0]['marker_counts'],dict(left=0,right=0))
        self.assertEqual(rows['a']['classification'],'insufficient')

    def test_offset_tolerance_and_budget_fail_closed(self):
        # Move the left site 101 bases from its expected core-relative position.
        seq = self.a[:300]+'N'*101+self.a[300:]
        cores = {'a':dict(orientation='+',start=551,end=651,classification='other')}
        _,rows = self.run_reads([('a',seq,'I'*len(seq))],cores)
        self.assertEqual(rows['a']['classification'],'insufficient')
        for field,value in [('MAX_READS',0),('MAX_READ_BASES',999),('MAX_REFERENCE_BASES',1999)]:
            with self.subTest(field=field),patch.object(f,field,value):
                result,rows = self.run_reads([('a',self.a,'I'*1000)])
                self.assertEqual(result['status'],'limit_exceeded')
                self.assertEqual(rows,{})
