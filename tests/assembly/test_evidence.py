"""Adversarial source evidence, bounded pages and immutable snapshot reuse."""
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from chromosort._assembly import evidence
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)

    def query(self, text, nodes, **args):
        revision = hashlib.sha256(text.encode()).hexdigest()
        return evidence.query(self.directory / 'evidence', revision, nodes, text=text, **args)

    def test_explicit_w_samples_deduplicate_haplotypes_and_repeated_occurrences(self):
        text = ('S\ta\tA\nS\tb\tA\nS\tc\tA\n'
                'W\tS1\t1\tchr1\t0\t3\t>a<b>a\n'
                'W\tS1\t2\tchr1\t0\t1\t>b\n'
                'W\tS2\t0\tchr1\t0\t1\t>a\n'
                'P\tNotGuessed#1#chr1\tc+\t*\n')
        result = self.query(text, ['a', 'b', 'c'], sample_id='S1', walk_limit=1)
        nodes = {n['id']: n for n in result['nodes']}
        self.assertEqual(result['sample_universe']['count'], 2)
        self.assertTrue(result['sample_universe']['complete'])
        self.assertEqual((nodes['a']['sample_count'], nodes['a']['sample_ratio']), (2, 1))
        self.assertEqual((nodes['b']['sample_count'], nodes['b']['sample_ratio']), (1, .5))
        self.assertEqual((nodes['c']['sample_count'], nodes['c']['sample_ratio']), (0, 0))
        self.assertTrue(nodes['b']['sample_present'])
        self.assertFalse(nodes['c']['sample_present'])
        steps = result['walks'][0]['visible_steps']
        self.assertEqual([(s['index'], s['segment'], s['orientation']) for s in steps], [(0, 'a', '+'), (1, 'b', '-'), (2, 'a', '+')])
        self.assertTrue(result['walks'][0]['steps_complete'])
        self.assertEqual(result['next_offset'], 1)
        selected = self.query(text, ['a'], walk_id='walk_6')
        self.assertEqual(len(selected['walks']), 1)
        self.assertIsNone(selected['next_offset'])
        self.assertEqual(selected['walks'][0]['sample_id'], 'S2')

    def test_path_only_membership_unknown_and_repeats_are_not_collapsed(self):
        result = self.query('S\ta\tA\nP\tsample#1#chr1\ta+,a-\t*\n', ['a'])
        self.assertIsNone(result['nodes'][0]['sample_count'])
        self.assertIsNone(result['nodes'][0]['sample_ratio'])
        self.assertIsNone(result['walks'][0]['sample_id'])
        self.assertEqual([s['orientation'] for s in result['walks'][0]['visible_steps']], ['+', '-'])

    def test_depth_units_missing_invalid_conflict_counts_not_depth(self):
        text = ('S\ta\tA\trd:i:12\nS\tb\tA\tDP:f:3.5\nS\tc\tA\tKC:i:100\tRC:i:5\n'
                'S\td\tA\tDP:f:nan\nS\te\tA\tDP:i:2\trd:i:2\nS\tf\tA\tDP:i:2\tDP:i:2\n'
                'S\tg\tA\tDP:i:-1\nS\th\tA\tDP:f:0\nS\ti\tA\tDP:i\tDP:i:5\n')
        nodes = {n['id']: n for n in self.query(text, list('abcdefghi'))['nodes']}
        self.assertEqual(nodes['a']['depth'], {'value': 12, 'tag': 'rd', 'units': 'read_coverage', 'status': 'reported'})
        self.assertEqual(nodes['b']['depth']['units'], 'reported_depth')
        self.assertIsNone(nodes['c']['depth'])
        self.assertEqual(nodes['c']['counts'], {'KC': 100, 'RC': 5})
        for key in 'defgi':
            self.assertEqual(nodes[key]['depth']['status'], 'ambiguous_or_invalid')
            self.assertIsNone(nodes[key]['depth']['value'])
        self.assertEqual(nodes['h']['depth']['value'], 0)

    def test_malformed_w_withholds_ratios_and_negative_membership(self):
        text = ('S\ta\tA\nS\tb\tA\nW\tS1\t0\tchr1\t*\t*\t>a\n'
                'W\tS2\t0\tchr1\t*\t*\t>a>\n'
                'W\tS3\t0\tchr1\t0\t1\t>missing\n')
        result = self.query(text, ['a', 'b'], sample_id='S1')
        self.assertFalse(result['sample_universe']['complete'])
        self.assertEqual(result['sample_universe']['count'], 3)
        self.assertEqual(result['omissions']['invalid_w_records'], 2)
        nodes = {n['id']: n for n in result['nodes']}
        self.assertEqual(nodes['a']['sample_count'], 1)
        self.assertTrue(nodes['a']['sample_present'])
        self.assertIsNone(nodes['b']['sample_present'])
        self.assertIsNone(nodes['a']['sample_ratio'])
        self.assertEqual(result['walks'][1]['step_count'], 0)
        self.assertEqual(result['walks'][2]['status'], 'missing_segment')

    def test_bare_walk_record_invalidates_completeness_in_accepted_source(self):
        text = 'S\ta\tA\nW\tS1\t0\tchr1\t0\t1\t>a\nW\nP\n'
        result = self.query(text, ['a'])
        self.assertEqual(result['omissions']['invalid_w_records'], 1)
        self.assertFalse(result['sample_universe']['complete'])
        self.assertIsNone(result['nodes'][0]['sample_ratio'])
        self.assertEqual(result['total_walks'], 3)
        self.assertEqual(result['walks'][1]['status'], 'invalid_sample_identity')
        self.assertEqual(result['walks'][2]['status'], 'missing_or_oversized_path')
        with self.assertRaises(DomainError):
            self.query('S\n', ['a'])

    def test_unsupported_jump_paths_and_unknown_segments_are_explicit(self):
        result = self.query('S\ta\tA\nP\tjump\ta+;a-\t*\nP\tmissing\tunknown+\t*\nP\tempty\t\t*\n', ['a', 'notfound'])
        self.assertEqual(result['walks'][0]['status'], 'jump_path_unsupported')
        self.assertFalse(result['walks'][0]['steps_complete'])
        self.assertEqual(result['walks'][1]['status'], 'missing_segment')
        self.assertEqual(result['walks'][2]['status'], 'missing_or_oversized_path')
        self.assertEqual(result['omissions']['unknown_requested_nodes'], 1)
        self.assertEqual(result['omissions']['unknown_node_steps'], 1)

    def test_visible_and_route_budgets_keep_occurrence_indexes_and_global_counts(self):
        text = 'S\ta\tA\nS\tb\tA\n' + ''.join(
            f'W\tS{i}\t0\tchr1\t*\t*\t' + '>a>b' * 700 + '\n' for i in range(7))
        result = self.query(text, ['a', 'b'])
        self.assertEqual(sum(len(w['visible_steps']) for w in result['walks']), 5000)
        self.assertTrue(all(len(w['visible_steps']) <= 1000 for w in result['walks']))
        self.assertEqual(result['walks'][-1]['visible_step_count'], 1400)
        self.assertFalse(result['walks'][-1]['visible_steps_complete'])
        self.assertEqual(result['nodes'][0]['sample_count'], 7)
        clipped = self.query(text, ['b'], walk_id=result['walks'][0]['id'])['walks'][0]
        self.assertTrue(clipped['clipped'])
        self.assertTrue(clipped['visible_steps_complete'])
        self.assertEqual([s['index'] for s in clipped['visible_steps'][:3]], [1, 3, 5])
        revision = hashlib.sha256(text.encode()).hexdigest()
        route = evidence.walk(self.directory / 'evidence', revision, result['walks'][0]['id'], text=text, offset=1000, limit=1000)
        self.assertEqual(len(route['steps']), 400)
        self.assertEqual(route['steps'][0]['index'], 1000)
        self.assertFalse(route['complete'])
        self.assertIsNone(route['next_offset'])

    def test_sample_catalog_pagination_does_not_truncate_denominator(self):
        text = 'S\ta\tA\n' + ''.join(f'W\tS{i:03}\t0\tchr1\t*\t*\t>a\n' for i in range(105))
        result = self.query(text, ['a'])
        self.assertEqual(len(result['sample_ids']), 100)
        self.assertEqual(result['next_sample_offset'], 100)
        self.assertTrue(result['samples_truncated'])
        self.assertEqual(result['sample_universe']['count'], 105)
        second = self.query(text, ['a'], sample_offset=100, sample_id='S104')
        self.assertEqual(len(second['sample_ids']), 5)
        self.assertTrue(second['nodes'][0]['sample_present'])
        self.assertIsNone(second['next_sample_offset'])

    def test_reference_annotations_require_unique_valid_tags_and_global_multiplicity(self):
        text = ('S\ta\tAAA\tSN:Z:chr1\tSO:i:100\tSR:i:0\n'
                'S\tb\t*\tLN:i:3\tSN:Z:chr1\tSO:i:100\tSR:i:0\n'
                'S\tc\tA\tSN:Z:chr1\tSO:i:200\tSR:i:0\n'
                'S\td\tA\tSN:Z:chr1\tSN:Z:chr1\tSO:i:200\tSR:i:0\n'
                'S\te\t*\tSN:Z:chr1\tSO:i:200\tSR:i:0\n')
        nodes = {n['id']: n for n in self.query(text, ['a', 'c', 'd', 'e'])['nodes']}
        self.assertEqual(nodes['a']['reference'], {'sequence': 'chr1', 'start': '100', 'end': '103', 'rank': 0})
        self.assertEqual(nodes['a']['reference_multiplicity'], 2)
        self.assertEqual(nodes['c']['reference_multiplicity'], 1)
        self.assertIsNone(nodes['d']['reference'])
        self.assertIsNone(nodes['e']['reference'])

    def test_existing_indexed_source_reuses_sidecar_without_loading_graph_or_source(self):
        path = self.directory / 'source.gfa'
        text = ('S\ta\tA\trd:i:12\nS\tb\tA\nL\ta\t+\tb\t+\t0M\n'
                'W\tsample\t0\tchr1\t0\t2\t>a>b\n')
        path.write_text(text)
        project = Project(self.directory / 'project')
        self.addCleanup(project.close)
        card = project.index_gfa(path, 'Fixture', 'assembly')
        snapshot = project.directory / 'indexes' / card['id'] / 'source.gfa'
        before = snapshot.read_bytes()
        derived = project.directory / 'evidence' / card['id']
        result = evidence.query(derived, card['revision'], ['a'], snapshot=snapshot)
        self.assertEqual(result['nodes'][0]['depth']['value'], 12)
        with patch.object(evidence, '_build', side_effect=AssertionError('must reuse immutable index')):
            again = evidence.query(derived, card['revision'], ['b'], snapshot=snapshot)
        self.assertEqual(again['nodes'][0]['sample_count'], 1)
        self.assertEqual(snapshot.read_bytes(), before)
        self.assertEqual(path.read_text(), text)

    def test_invalid_unicode_identifier_returns_domain_envelope(self):
        from ._support.service import envelope
        project = Project(self.directory / 'unicode-project')
        self.addCleanup(project.close)
        source = project.call('import_gfa', {'name': 'Unicode guard', 'mode': 'assembly', 'text': 'S\ta\tA\n'})
        response = envelope(project, 'query_graph_evidence', {'source_id': source['id'], 'node_ids': ['\ud800']})
        self.assertFalse(response['ok'])
        self.assertEqual(response['error']['code'], 'invalid_argument')
        for arguments in ({'sample_id': '\udfff'}, {'walk_id': '\ud800'}):
            with self.subTest(arguments=arguments), self.assertRaises(DomainError):
                self.query('S\ta\tA\n', ['a'], **arguments)

    def test_invalid_query_bounds_and_revision_mismatch_publish_nothing(self):
        for args in ({'walk_limit': 101}, {'walk_offset': -1}, {'walk_limit': True}, {'sample_offset': -1}):
            with self.subTest(args=args), self.assertRaises(DomainError):
                self.query('S\ta\tA\n', ['a'], **args)
        with self.assertRaises(DomainError):
            self.query('S\ta\tA\n', ['a'] * 3001)
        with self.assertRaises(DomainError):
            evidence.query(self.directory / 'bad', 'a' * 64, ['a'], text='S\ta\tA\n')
        self.assertEqual(list((self.directory / 'bad').glob('*.sqlite3')), [])
        self.assertEqual(list((self.directory / 'bad').glob('.evidence-*')), [])
        with self.assertRaises(DomainError):
            self.query('S\ta\tA\n', ['a'], walk_id='notfound')
        with self.assertRaises(DomainError):
            self.query('S\ta\tA\n', ['a'], sample_id='unknown')


if __name__ == '__main__':
    unittest.main()
