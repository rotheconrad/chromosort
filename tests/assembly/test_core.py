"""Adversarial synthetic checks for the prototype's scientific contracts."""
import copy
import json
import tempfile
import threading
import unittest
from concurrent.futures import ThreadPoolExecutor

from chromosort._assembly.core import Project, DomainError, digest
from chromosort._assembly.gfa import parse_gfa, reverse_complement, spell


GFA = 'H\tVN:Z:1.0\nS\ta\tAACCG\nS\tb\tCGTTA\nS\tc\tTTANN\nL\ta\t+\tb\t+\t2M\nL\tb\t+\tc\t+\t3M\nP\tobserved\ta+,b+,c+\t2M,3M\n'


def route(*steps):
    return [{'segment': name[:-1], 'orientation': name[-1]} for name in steps]


class CoreTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.project = Project(self.temp.name)
        self.source = self.import_source(GFA)

    def tearDown(self):
        self.project.close()
        self.temp.cleanup()

    def import_source(self, text, mode='assembly'):
        return self.project.call('import_gfa', {'name': 'synthetic', 'mode': mode, 'text': text})

    def call(self, operation, **args):
        return self.project.call(operation, args)

    def error(self, code, operation, **args):
        with self.assertRaises(DomainError) as cm:
            self.call(operation, **args)
        self.assertEqual(cm.exception.code, code)

    def test_overlapping_contribution_accounting_and_literal_ambiguity(self):
        extracted = self.call('extract_sequence', source_id=self.source['id'], route=route('a+', 'b+', 'c+'))
        self.assertEqual(extracted['sequence'], 'AACCGTTANN')
        self.assertEqual(extracted['route_origin'], 'source_observed')
        covered = [0] * len(extracted['sequence'])
        sequences = {'a': 'AACCG', 'b': 'CGTTA', 'c': 'TTANN'}
        for contribution in extracted['contributions']:
            start, end = int(contribution['child_start']), int(contribution['child_end'])
            self.assertEqual(extracted['sequence'][start:end], sequences[contribution['segment']])
            for base in range(start, end):
                covered[base] += 1
        self.assertTrue(all(covered))
        self.assertGreater(max(covered), 1)

    def test_path_overlap_disagreement_not_observed_and_case_loss_disclosed(self):
        source = self.import_source('S\ta\taaccg\nS\tb\tCGTTA\nL\ta\t+\tb\t+\t2M\nP\tp\ta+,b+\t3M\n')
        result = self.call('extract_sequence', source_id=source['id'], route=route('a+', 'b+'))
        self.assertEqual(result['route_origin'], 'user_proposed')
        self.assertTrue(source['losses']['sequence_case_normalized'])
        self.assertIn('uppercase', result['sequence_normalization'])

    def test_reverse_route_links_and_coordinates(self):
        forward = self.call('extract_sequence', source_id=self.source['id'], route=route('a+', 'b+'))
        reverse = self.call('extract_sequence', source_id=self.source['id'], route=route('b-', 'a-'))
        self.assertEqual(reverse['sequence'], reverse_complement(forward['sequence']))
        for contribution in reverse['contributions']:
            self.assertEqual(contribution['orientation'], '-')
            self.assertEqual(contribution['source_start'], '0')
        self.assertEqual(reverse['route_origin'], 'user_proposed')

    def test_missing_general_ambiguous_containment_and_wrong_overlaps(self):
        for cigar, left, right, code in [('1I', 'AC', 'CT', 'unsupported_overlap'),
                                        ('*', 'AC', 'CT', 'unsupported_overlap'),
                                        ('2M', 'AC', 'AC', 'unsupported_overlap'),
                                        ('1M', 'AN', 'NT', 'overlap_mismatch'),
                                        ('1M', 'AC', 'GT', 'overlap_mismatch')]:
            source = self.import_source('S\tx\t' + left + '\nS\ty\t' + right + '\nL\tx\t+\ty\t+\t' + cigar + '\n')
            self.error(code, 'extract_sequence', source_id=source['id'], route=route('x+', 'y+'))
        self.error('unsupported_join', 'extract_sequence', source_id=self.source['id'], route=route('a+', 'c+'))

    def test_conflicting_parallel_links_refused(self):
        source = self.import_source('S\tx\tAC\nS\ty\tCT\nL\tx\t+\ty\t+\t0M\nL\tx\t+\ty\t+\t1M\n')
        self.error('ambiguous_join', 'extract_sequence', source_id=source['id'], route=route('x+', 'y+'))

    def test_cycles_finite_explicit_and_bounded(self):
        source = self.import_source('S\tx\tAC\nL\tx\t+\tx\t+\t0M\n')
        result = self.call('extract_sequence', source_id=source['id'], route=route('x+', 'x+', 'x+'))
        self.assertEqual(result['sequence'], 'ACACAC')
        self.assertEqual([item['occurrence'] for item in result['contributions']], [0, 1, 2])
        self.error('limit_exceeded', 'extract_sequence', source_id=source['id'], route=route('x+', 'x+'), max_bases=3)
        self.error('invalid_argument', 'extract_sequence', source_id=source['id'], route=route(*(['x+'] * 1001)))

    def test_unresolved_sequence_and_length(self):
        source = self.import_source('S\tx\t*\tLN:i:9\nS\ty\t*\n')
        result = self.call('query_neighborhood', source_id=source['id'])
        self.assertEqual(result['nodes'][0]['length'], '9')
        self.assertIsNone(result['nodes'][1]['length'])
        self.error('sequence_unavailable', 'extract_sequence', source_id=source['id'], route=route('x+'))
        self.error('coordinate_unavailable', 'fetch_features', source_id=source['id'], segment='y', start='0', end='1')

    def test_parser_validation_and_unknown_records_retained(self):
        for text in ('S\ta\tAC\nS\ta\tGT', 'S\ta\tAC\tLN:i:3', 'S\ta\tAC\nL\ta\t+\tb\t+\t0M',
                     'S\ta\tAC\nP\tp\ta+,b+\t0M', 'S\ta\tQZ', 'S\ta\t*\tLN:i:-1'):
            self.error('invalid_gfa', 'import_gfa', name='bad', mode='assembly', text=text)
        self.error('unsupported_format', 'import_gfa', name='bad', mode='assembly', text='H\tVN:Z:2.0\nS\ta\tAC')
        source = self.import_source('S\tx\tAC\nW\tsample\t0\tctg\t0\t2\t>x\n')
        self.assertEqual(source['losses']['uninterpreted_records'], {'W': 1})
        self.assertTrue(source['losses']['raw_source_retained'])
        self.assertFalse(source['capabilities']['path_coordinates'])

    def test_neighborhood_truncation_boundary_and_disconnected(self):
        result = self.call('query_neighborhood', source_id=self.source['id'], seed='a', max_nodes=1)
        self.assertEqual(result['completeness'], 'partial')
        self.assertEqual(result['boundary_connections'][0]['to'], 'b')
        result = self.call('query_neighborhood', source_id=self.source['id'], max_edges=0)
        self.assertEqual(result['edges'], [])
        self.assertIn('edge_limit', [item['kind'] for item in result['omissions']])
        source = self.import_source('S\ta\tAC\nS\tb\tGT\n')
        result = self.call('query_neighborhood', source_id=source['id'])
        self.assertEqual(len(result['nodes']), 2)
        self.assertEqual(result['completeness'], 'complete')

    def projection(self, target, **kwargs):
        return self.call('project_selection', source_id=self.source['id'], segment='a', start='0', end='3', target_source_id=target['id'], **kwargs)

    def test_projection_duplicate_copy_and_reverse(self):
        target = self.import_source('S\tcopy1\tAAC\nS\tcopy2\tCAACT\nS\treverse\tGTT\n', 'pangenome')
        result = self.projection(target)
        self.assertTrue(result['search_complete'])
        self.assertEqual(result['cardinality'], 'multiple_candidates')
        self.assertEqual([(c['segment'], c['start'], c['strand']) for c in result['candidates']], [('copy1', '0', '+'), ('copy2', '1', '+'), ('reverse', '0', '-')])
        self.assertEqual(result['original_anchor']['source_id'], self.source['id'])

    def test_incomplete_search_never_unique(self):
        target = self.import_source('S\tone\tAAC\nS\ttwo\tAAC\nS\tmissing\t*\tLN:i:3\n')
        for bounds in ({'max_candidates': 1}, {'max_bases': 3}, {}):
            result = self.projection(target, **bounds)
            self.assertFalse(result['search_complete'])
            self.assertEqual(result['cardinality'], 'unresolved')
        target = self.import_source('S\tone\tAAC\n')
        result = self.projection(target, max_candidates=1)
        self.assertTrue(result['search_complete'])
        self.assertEqual(result['cardinality'], 'one_candidate')

    def test_overlapping_matches_and_palindrome_alternatives(self):
        source = self.import_source('S\tquery\tAA\nS\ttarget\tAAAA\n')
        result = self.call('project_selection', source_id=source['id'], segment='query', start=0, end=2, target_source_id=source['id'])
        self.assertEqual(len(result['candidates']), 4)
        source = self.import_source('S\tx\tAT\n')
        result = self.call('project_selection', source_id=source['id'], segment='x', start=0, end=2, target_source_id=source['id'])
        self.assertEqual([c['strand'] for c in result['candidates']], ['+', '-'])

    def test_exact_comparison_no_false_alignment_score(self):
        result = self.call('compare_sequences', left={'source_id': self.source['id'], 'route': route('a+')}, right={'source_id': self.source['id'], 'route': route('b+')})
        self.assertFalse(result['equal'])
        self.assertIsNone(result['identity'])
        self.assertEqual(result['method'], 'exact_sequence_equality')

    def test_gff_conversion_parents_native_status_and_immutable_collection(self):
        absent = self.call('fetch_features', source_id=self.source['id'], segment='a', start=0, end=5)
        self.assertEqual(absent['status'], 'annotation_unavailable')
        text = '##gff-version 3\na\tsynthetic\texon\t2\t4\t.\t-\t.\tID=exon;Parent=tx1,tx2;Name=literal%2Ccomma\n'
        result = self.call('import_annotations', source_id=self.source['id'], text=text)
        self.assertEqual(result['feature_count'], 1)
        found = self.call('fetch_features', source_id=self.source['id'], segment='a', start=1, end=2)
        self.assertEqual(found['features'][0]['start'], '1')
        self.assertEqual(found['features'][0]['end'], '4')
        self.assertEqual(found['features'][0]['parents'], ['tx1', 'tx2'])
        self.assertEqual(found['features'][0]['attributes']['Name'], ['literal,comma'])
        empty = self.call('fetch_features', source_id=self.source['id'], segment='a', start=4, end=5)
        self.assertEqual(empty['status'], 'no_feature_in_annotation')
        self.error('immutable_annotation', 'import_annotations', source_id=self.source['id'], text=text + '#different release\n')
        self.error('invalid_annotation', 'import_annotations', source_id=self.source['id'], text='a\tx\tgene\t0\t9\t.\t+\t.\tID=g')

    def test_materialization_idempotency_and_stale_preview(self):
        preview = self.call('preview_proposal', source_id=self.source['id'], route=route('a+', 'b+'))
        args = {'source_id': self.source['id'], 'route': route('a+', 'b+'), 'preview_digest': preview['preview_digest'], 'idempotency_key': 'request1'}
        first = self.call('materialize_proposal', **args)
        self.assertEqual(first, self.call('materialize_proposal', **args))
        self.assertIn('AACCGTTA', first['fasta'])
        self.assertEqual(first['status'], 'draft')
        self.assertEqual(first['validation']['biological_support'], 'not_assessed')
        self.error('stale_preview', 'materialize_proposal', **dict(args, route=route('a+')))
        other = self.call('preview_proposal', source_id=self.source['id'], route=route('a+'))
        self.error('idempotency_conflict', 'materialize_proposal', **dict(args, route=route('a+'), preview_digest=other['preview_digest']))
        self.assertEqual(len(self.call('inspect_project')['artifacts']), 1)

    def test_optimistic_concurrency_across_connections(self):
        observation = self.call('save_observation', title='Question', question='Which copy?', state={})
        other = Project(self.temp.name)
        barrier = threading.Barrier(2)
        def save(project, title):
            barrier.wait()
            try:
                project.call('save_observation', {'id': observation['id'], 'expected_revision': 1, 'title': title, 'question': '', 'state': {}})
                return 'saved'
            except DomainError as error:
                return error.code
        try:
            with ThreadPoolExecutor(max_workers=2) as pool:
                futures = [pool.submit(save, self.project, 'first'), pool.submit(save, other, 'second')]
                self.assertCountEqual([f.result() for f in futures], ['saved', 'revision_conflict'])
        finally:
            other.close()
        self.assertEqual(self.call('read_investigation', id=observation['id'])['revision'], 2)

    def test_capsule_roundtrip_without_original_sources_and_tamper(self):
        self.call('import_annotations', source_id=self.source['id'], text='a\tx\tgene\t1\t3\t.\t+\t.\tID=g\n')
        preview = self.call('preview_proposal', source_id=self.source['id'], route=route('a+', 'b+'))
        artifact = self.call('materialize_proposal', source_id=self.source['id'], route=route('a+', 'b+'), preview_digest=preview['preview_digest'], idempotency_key='capsule-artifact')
        observation = self.call('save_observation', title='Portable', question='Why?', state={'selection': {'source_id': self.source['id'], 'segment': 'a'}, 'artifact': artifact['id']})
        capsule = self.call('export_investigation', id=observation['id'])['capsule']
        with tempfile.TemporaryDirectory() as destination:
            restored = Project(destination)
            try:
                result = restored.call('import_investigation', {'capsule': capsule})
                self.assertEqual(result['investigation'], observation)
                self.assertEqual(restored.call('extract_sequence', {'source_id': self.source['id'], 'route': route('a+', 'b+')}),
                                 self.call('extract_sequence', source_id=self.source['id'], route=route('a+', 'b+')))
                self.assertEqual(restored.call('fetch_features', {'source_id': self.source['id'], 'segment': 'a', 'start': 0, 'end': 5})['features'][0]['id'], 'g')
                restored.call('import_investigation', {'capsule': capsule})
                tampered = copy.deepcopy(capsule)
                tampered['artifacts'][0]['sequence'] = 'WRONG'
                tampered['digest'] = digest({k: v for k, v in tampered.items() if k != 'digest'})
                with self.assertRaises(DomainError) as error:
                    restored.call('import_investigation', {'capsule': tampered})
                self.assertEqual(error.exception.code, 'invalid_capsule')
            finally:
                restored.close()
        tampered = copy.deepcopy(capsule)
        tampered['sources'][0]['text'] += '#tamper\n'
        self.error('invalid_capsule', 'import_investigation', capsule=tampered)

    def test_capsule_conflict_rolls_back_all_sources(self):
        self.call('import_annotations', source_id=self.source['id'], text='a\tx\tgene\t1\t3\t.\t+\t.\tID=g\n')
        extra = self.import_source('S\textra\tACTG\n')
        observation = self.call('save_observation', title='Portable', question='', state={})
        capsule = self.call('export_investigation', id=observation['id'])['capsule']
        with tempfile.TemporaryDirectory() as destination:
            restored = Project(destination)
            try:
                restored.call('import_gfa', {'name': 'local', 'mode': 'assembly', 'text': GFA})
                restored.call('import_annotations', {'source_id': self.source['id'], 'text': 'a\tx\tgene\t2\t3\t.\t+\t.\tID=other\n'})
                with self.assertRaises(DomainError) as error:
                    restored.call('import_investigation', {'capsule': capsule})
                self.assertEqual(error.exception.code, 'annotation_conflict')
                ids = [s['id'] for s in restored.call('inspect_project', {})['sources']]
                self.assertNotIn(extra['id'], ids)
            finally:
                restored.close()

    def test_response_summaries_and_reopen(self):
        observation = self.call('save_observation', title='Retained', question='', state={'large': 'state'})
        summary = self.call('inspect_project')['investigations'][0]
        self.assertNotIn('state', summary)
        second = Project(self.temp.name)
        try:
            self.assertEqual(second.call('read_investigation', {'id': observation['id']})['state'], {'large': 'state'})
        finally:
            second.close()

    def test_malformed_bounds_and_request_fields(self):
        self.error('unknown_operation', 'exec_shell', command='anything')
        self.error('invalid_argument', 'inspect_source', source_id=self.source['id'], file='/etc/passwd')
        for value in (True, -1, 1.2, '1e3', {}, None):
            self.error('invalid_argument', 'query_neighborhood', source_id=self.source['id'], max_nodes=value)
        self.error('invalid_argument', 'extract_sequence', source_id=self.source['id'], route=[{'segment': 'a', 'orientation': '+' , 'extra': True}])
        self.error('invalid_argument', 'project_selection', source_id=self.source['id'], target_source_id=self.source['id'], segment='a', start=3, end=2)
        self.error('invalid_argument', 'save_observation', title='invalid', question='', state={'bad': float('nan')})
        self.error('invalid_argument', 'import_gfa', name='unicode', mode='assembly', text='\ud800')


if __name__ == '__main__':
    unittest.main()
