"""Organization, correspondence and capsule invariants independent of renderer."""
import copy
import hashlib
from pathlib import Path
import tempfile
import unittest

from chromosort._assembly.core import Project, DomainError, digest
from ._support.service import dispatch


class ContextTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.project = Project(self.tmp.name)
        self.a = self.source('S\ta\tAC\nS\tb\tGT\n')
        self.b = self.source('S\tx\tAC\nS\ty\tGT\n')
        self.pair = {'primary_source_id': self.a['id'], 'secondary_source_id': self.b['id']}

    def tearDown(self):
        self.project.close()
        self.tmp.cleanup()

    def source(self, text, mode='assembly'):
        return self.project.call('import_gfa', {'name': 'fixture', 'mode': mode, 'text': text})

    def assign(self, source, value, expected=0):
        return self.project.call('set_source_context', {'source_id': source['id'], 'expected_revision': expected, 'context': value})

    def organize(self):
        value = {'sample_id': 'sample', 'assembly_run_id': 'run1', 'producer': 'hifiasm', 'product': 'r_utg'}
        self.assign(self.a, value)
        self.assign(self.b, {**value, 'product': 'p_utg'})

    def query(self):
        return self.project.call('query_comparison_anchors', self.pair)

    def save(self, anchors=None, revision=0):
        return self.project.call('save_comparison_anchors', {**self.pair, 'expected_primary_context_revision': self.query()['primary_context_revision'], 'expected_secondary_context_revision': self.query()['secondary_context_revision'], 'anchors': anchors if anchors is not None else [{'primary': 'a', 'secondary': 'x'}], 'expected_revision': revision})

    def error(self, code, function):
        with self.assertRaises(DomainError) as exc:
            function()
        self.assertEqual(exc.exception.code, code)

    def test_context_edit_preserves_snapshot_and_guards_revision(self):
        before = dict(self.project._source(self.a['id']))
        self.assertEqual(self.a['context'], {})
        self.assertEqual(self.a['context_revision'], 0)
        updated = self.assign(self.a, {'sample_id': 'A'})
        self.assertEqual(updated['context_revision'], 1)
        self.assertEqual(dict(self.project._source(self.a['id'])), before)
        self.assertEqual(updated['revision'], hashlib.sha256(before['text'].encode()).hexdigest())
        self.error('revision_conflict', lambda: self.assign(self.a, {'sample_id': 'B'}))
        self.error('invalid_argument', lambda: self.assign(self.a, {'collection_id': 'B'}, 1))
        self.assertEqual(self.assign(self.a, {'sample_id': 'A'}, 1)['context_revision'], 1)
        self.assertEqual(self.assign(self.a, {}, 1)['context_revision'], 2)

    def test_assembly_run_producer_and_sample_required(self):
        self.assertFalse(self.query()['eligible'])
        self.error('ineligible_comparison', self.save)
        self.assign(self.a, {'sample_id': 'A'})
        self.assign(self.b, {'sample_id': 'A'})
        self.assertFalse(self.query()['eligible'])
        value = {'sample_id': 'A', 'assembly_run_id': 'one', 'producer': 'hifiasm'}
        self.assign(self.a, value, 1)
        self.assign(self.b, {**value, 'assembly_run_id': 'two'}, 1)
        self.assertFalse(self.query()['eligible'])
        self.assign(self.b, value, 2)
        self.assertTrue(self.query()['eligible'])
        self.assertEqual(self.query()['anchors'], [])
        self.assertEqual(self.save()['anchors'], [{'primary': 'a', 'secondary': 'x'}])
        self.error('revision_conflict', self.save)
        self.assertFalse(self.project.call('query_comparison_anchors', {'primary_source_id': self.a['id'], 'secondary_source_id': self.a['id']})['eligible'])

    def test_anchors_are_one_to_one_real_bounded_and_context_bound(self):
        self.organize()
        self.error('not_found', lambda: self.save([{'primary': 'missing', 'secondary': 'x'}]))
        self.error('invalid_argument', lambda: self.save([{'primary': 'a', 'secondary': 'x'}, {'primary': 'b', 'secondary': 'x'}]))
        self.error('invalid_argument', lambda: self.save([{'primary': 'a', 'secondary': 'x'}] * 257))
        saved = self.save()
        self.assertEqual(saved['revision'], 1)
        self.assertFalse(saved['sequence_validated'])
        self.assign(self.a, {'sample_id': 'sample', 'assembly_run_id': 'run1', 'producer': 'hifiasm', 'product': 'renamed'}, 1)
        stale = self.query()
        self.assertTrue(stale['eligible'])
        self.assertFalse(stale['anchors_current'])
        self.assertEqual(stale['anchors'], [])
        self.assertEqual(stale['saved_anchors'], saved['anchors'])
        self.assertTrue(self.save(revision=1)['anchors_current'])
        self.assertEqual(self.save([], 2)['anchors'], [])

    def test_pangenome_exact_reference_only(self):
        self.a = self.source('S\ta\tAC\n', 'pangenome')
        self.b = self.source('S\tx\tAC\n', 'pangenome')
        self.pair = {'primary_source_id': self.a['id'], 'secondary_source_id': self.b['id']}
        self.assign(self.a, {'collection_id': 'cohort', 'reference_id': 'REF'})
        self.assign(self.b, {'collection_id': 'cohort', 'reference_id': 'REF'})
        self.assertFalse(self.query()['eligible'])
        self.error('invalid_argument', lambda: self.assign(self.a, {'reference_digest': 'REF'}, 1))
        self.assign(self.a, {'reference_digest': 'a' * 64}, 1)
        self.assign(self.b, {'reference_digest': 'b' * 64}, 1)
        self.assertFalse(self.query()['eligible'])
        self.assign(self.b, {'reference_digest': 'a' * 64}, 2)
        self.assertTrue(self.query()['eligible'])
        self.save()

    def test_indexed_ids_are_validated_without_source_changes(self):
        path = Path(self.tmp.name) / 'input.gfa'
        path.write_text('S\tz\tAC\n')
        self.b = self.project.index_gfa(path, 'indexed', 'assembly')
        self.pair['secondary_source_id'] = self.b['id']
        self.organize()
        before = path.read_bytes()
        self.save([{'primary': 'a', 'secondary': 'z'}])
        self.error('not_found', lambda: self.save([{'primary': 'a', 'secondary': 'x'}], 1))
        self.assertEqual(path.read_bytes(), before)

    def capsule(self):
        self.organize()
        self.save()
        inv = self.project.call('save_observation', {'title': 'mapping', 'question': '', 'state': {}})
        return self.project.call('export_investigation', {'id': inv['id']})['capsule']

    def test_capsule_roundtrip_context_conflict_and_tamper_rollback(self):
        capsule = self.capsule()
        with tempfile.TemporaryDirectory() as directory:
            restored = Project(directory)
            try:
                restored.call('import_investigation', {'capsule': capsule})
                self.assertEqual(restored.call('query_comparison_anchors', self.pair), self.query())
                restored.call('import_investigation', {'capsule': capsule})
                restored.call('set_source_context', {'source_id': self.a['id'], 'context': {'sample_id': 'different'}, 'expected_revision': 1})
                self.error('context_conflict', lambda: restored.call('import_investigation', {'capsule': capsule}))
                self.assertEqual(restored.call('inspect_source', {'source_id': self.a['id']})['context'], {'sample_id': 'different'})
            finally:
                restored.close()
        malformed = copy.deepcopy(capsule)
        import json
        doc = json.loads(malformed['comparison_anchors'][0]['document'])
        doc['anchors'] = [{'primary': 'missing', 'secondary': 'x'}]
        malformed['comparison_anchors'][0]['document'] = json.dumps(doc)
        malformed['digest'] = digest({k: v for k, v in malformed.items() if k != 'digest'})
        with tempfile.TemporaryDirectory() as directory:
            restored = Project(directory)
            try:
                self.error('not_found', lambda: restored.call('import_investigation', {'capsule': malformed}))
                self.assertEqual(restored.call('inspect_project', {})['sources'], [])
            finally:
                restored.close()

    def test_context_and_anchors_reject_invalid_unicode_as_domain_errors(self):
        from ._support.service import envelope
        result = envelope(self.project, 'set_source_context', {
            'source_id': self.a['id'], 'expected_revision': 0, 'context': {'sample_id': chr(0xd800)}})
        self.assertFalse(result['ok'])
        self.assertEqual(result['error']['code'], 'invalid_argument')
        self.assertEqual(self.project.call('inspect_source', {'source_id': self.a['id']})['context_revision'], 0)
        self.organize()
        self.error('invalid_argument', lambda: self.save([{'primary': chr(0xd800), 'secondary': 'x'}]))

    def test_stale_context_confirmation_cannot_save_under_new_matching_run(self):
        self.organize()
        before = self.query()
        updated = {'sample_id': 'sample', 'assembly_run_id': 'new-run', 'producer': 'hifiasm'}
        self.assign(self.a, updated, 1)
        self.assign(self.b, updated, 1)
        self.error('revision_conflict', lambda: self.project.call('save_comparison_anchors', {
            **self.pair, 'anchors': [{'primary': 'a', 'secondary': 'x'}], 'expected_revision': 0,
            'expected_primary_context_revision': before['primary_context_revision'],
            'expected_secondary_context_revision': before['secondary_context_revision']}))
        self.assertEqual(self.query()['anchors'], [])
        self.assertTrue(self.save()['anchors_current'])

    def test_capsule_rejects_future_anchor_context_binding(self):
        import json
        capsule = self.capsule()
        doc = json.loads(capsule['comparison_anchors'][0]['document'])
        doc['primary_context_revision'] += 1
        capsule['comparison_anchors'][0]['document'] = json.dumps(doc)
        capsule['digest'] = digest({k: v for k, v in capsule.items() if k != 'digest'})
        with tempfile.TemporaryDirectory() as directory:
            restored = Project(directory)
            try:
                self.error('invalid_capsule', lambda: restored.call('import_investigation', {'capsule': capsule}))
                self.assertEqual(restored.call('inspect_project', {})['sources'], [])
            finally:
                restored.close()

    def test_capsule_cannot_borrow_unrelated_local_context_to_activate_anchors(self):
        capsule = self.capsule()
        capsule['source_contexts'] = []
        capsule['digest'] = digest({k: v for k, v in capsule.items() if k != 'digest'})
        with tempfile.TemporaryDirectory() as directory:
            restored = Project(directory)
            try:
                for source in capsule['sources']:
                    imported = restored.call('import_gfa', {'name': source['name'], 'mode': source['mode'], 'text': source['text']})
                    restored.call('set_source_context', {'source_id': imported['id'], 'expected_revision': 0,
                        'context': {'sample_id': 'unrelated', 'assembly_run_id': 'other-run', 'producer': 'hifiasm'}})
                self.error('invalid_capsule', lambda: restored.call('import_investigation', {'capsule': capsule}))
                self.assertEqual(restored.call('query_comparison_anchors', self.pair)['anchors'], [])
            finally:
                restored.close()

    def test_legacy_capsule_and_launch_permissions(self):
        capsule = self.capsule()
        capsule['schema'] = 'panspy.investigation/0.1'
        del capsule['source_contexts'], capsule['comparison_anchors']
        capsule['digest'] = digest({k: v for k, v in capsule.items() if k != 'digest'})
        with tempfile.TemporaryDirectory() as directory:
            restored = Project(directory)
            try:
                restored.call('import_investigation', {'capsule': capsule})
                self.assertEqual(restored.call('inspect_project', {})['sources'][0]['context'], {})
            finally:
                restored.close()
        self.error('NOT_AUTHORIZED', lambda: dispatch(self.project, 'set_source_context', {'source_id': self.a['id'], 'context': {}, 'expected_revision': 1}, allow_write=False))

    def test_reference_suggestions_global_duplicates_split_intervals_and_confirmation(self):
        self.a = self.source('S\ta\tAC\tSN:Z:chr1\tSO:i:0\tSR:i:0\nS\tb\tAC\tSN:Z:chr1\tSO:i:2\tSR:i:0\nS\tc\tAC\tSN:Z:chr1\tSO:i:4\tSR:i:0\nS\td\tAC\tSN:Z:chr1\tSO:i:4\tSR:i:0\n', 'pangenome')
        self.b = self.source('S\tx\tAC\tSN:Z:chr1\tSO:i:0\tSR:i:0\nS\ty\tA\tSN:Z:chr1\tSO:i:2\tSR:i:0\nS\tz\tAC\tSN:Z:chr1\tSO:i:4\tSR:i:0\n', 'pangenome')
        self.pair = {'primary_source_id': self.a['id'], 'secondary_source_id': self.b['id']}
        for source in (self.a, self.b):
            self.assign(source, {'reference_digest': 'a' * 64})
        args = {**self.pair, 'primary_node_ids': ['a', 'b', 'c'], 'secondary_node_ids': ['x', 'y', 'z']}
        result = self.project.call('suggest_comparison_anchors', args)
        self.assertEqual(result['suggested_anchors'], [{'primary': 'a', 'secondary': 'x'}])
        self.assertEqual(result['suggestion_omissions']['ambiguous_reference_nodes'], 1)
        self.assertEqual(self.query()['anchors'], [])
        self.save(result['suggested_anchors'])
        self.assertEqual(self.query()['anchors'], result['suggested_anchors'])
        self.assign(self.b, {'collection_id': 'no-reference'}, 1)
        self.error('ineligible_comparison', lambda: self.project.call('suggest_comparison_anchors', args))

    def test_evidence_operations_roundtrip_and_schema(self):
        from chromosort._assembly.schemas import input_schema
        from chromosort._assembly.core import OPERATIONS
        from ._support.service import OPERATIONS as transport_operations
        source = self.source('S\ta\tAC\trd:i:20\nS\tb\tGT\nL\ta\t+\tb\t+\t0M\nW\tsample\t0\tchr1\t0\t4\t>a>b\n', 'pangenome')
        result = self.project.call('query_graph_evidence', {'source_id': source['id'], 'node_ids': ['a', 'b'], 'sample_id': 'sample'})
        self.assertEqual(result['source_revision'], source['revision'])
        self.assertEqual(result['nodes'][0]['sample_count'], 1)
        walk_id = result['walks'][0]['id']
        selected = self.project.call('query_graph_evidence', {'source_id': source['id'], 'node_ids': ['a'], 'walk_id': walk_id, 'sample_offset': 0})
        self.assertEqual(selected['walks'][0]['id'], walk_id)
        walk = self.project.call('query_walk', {'source_id': source['id'], 'walk_id': walk_id, 'limit': 1})
        self.assertEqual(walk['steps'][0]['segment'], 'a')
        self.assertEqual(walk['next_offset'], 1)
        for op in OPERATIONS:
            self.assertIn(op, transport_operations)
            self.assertEqual(input_schema(op)['additionalProperties'], False)
        self.assertEqual(input_schema('query_walk')['properties']['limit']['maximum'], 1000)
