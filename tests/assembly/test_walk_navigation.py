"""Occurrence navigation preserves identity and seeks directly into long walks."""
import hashlib
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from chromosort._assembly import evidence
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError


class WalkNavigationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.project = Project(self.directory / 'project')
        self.addCleanup(self.project.close)

    def source(self, text):
        return self.project.call('import_gfa', {'name': 'Walk fixture', 'mode': 'pangenome', 'text': text})

    def walk(self, source, walk_id, **args):
        return self.project.call('query_walk', {'source_id': source['id'], 'walk_id': walk_id, **args})

    def test_pages_preserve_revision_occurrence_identity_and_reverse_orientation(self):
        # No L records: source assertions are navigable without inventing edges.
        source = self.source('S\ta\tAAA\nS\tb\tCC\nW\tsample\t0\tchr1\t200\t208\t>a<b<a\n')
        first = self.walk(source, 'walk_3', limit=2)
        self.assertEqual((first['source_id'], first['source_revision']), (source['id'], source['revision']))
        self.assertEqual(first['steps'], [dict(index=0, segment='a', orientation='+'), dict(index=1, segment='b', orientation='-')])
        self.assertEqual(first['start'], '200')
        self.assertEqual(first['next_offset'], 2)
        self.assertIsNone(first['previous_offset'])
        self.assertFalse(first['complete'])
        last = self.walk(source, 'walk_3', offset=2, limit=2)
        self.assertEqual(last['steps'], [dict(index=2, segment='a', orientation='-')])
        self.assertEqual(last['previous_offset'], 0)
        self.assertIsNone(last['next_offset'])
        # An exact occurrence lookup disambiguates the same segment at index 0.
        lookup = self.walk(source, 'walk_3', offset=2, limit=1)
        self.assertEqual(lookup['steps'], last['steps'])
        self.assertEqual(lookup['previous_offset'], 1)
        self.assertTrue(self.walk(source, 'walk_3')['complete'])
        outside = self.walk(source, 'walk_3', offset=100)
        self.assertEqual(outside['steps'], [])
        self.assertIsNone(outside['next_offset'])
        self.assertFalse(outside['complete'])

    def test_long_walk_seek_uses_primary_key_without_offset_scan(self):
        text = 'S\ta\tA\nW\tsample\t0\tchr1\t*\t*\t' + '>a<a' * 50000 + '\n'
        revision = hashlib.sha256(text.encode()).hexdigest()
        directory = self.directory / 'long-walk'
        evidence.prepare(directory, revision, text=text)
        statements, ticks = [], []
        connect = evidence._connect

        def measured_connect(*args, **kwargs):
            db = connect(*args, **kwargs)
            db.set_trace_callback(statements.append)
            db.set_progress_handler(lambda: ticks.append(1) and 0, 100)
            return db

        with patch.object(evidence, '_connect', measured_connect), patch.object(evidence, '_build', side_effect=AssertionError('cached navigation must not parse source')):
            page = evidence.walk(directory, revision, 'walk_2', text=text, offset=99999, limit=1)
        self.assertEqual(page['steps'], [dict(index=99999, segment='a', orientation='-')])
        self.assertEqual(page['step_count'], 100000)
        statement = next(sql for sql in statements if 'FROM steps' in sql)
        self.assertNotIn('OFFSET', statement.upper())
        with sqlite3.connect(evidence.cache_path(directory, revision)) as db:
            plan = ' '.join(row[3] for row in db.execute('EXPLAIN QUERY PLAN ' + statement))
        self.assertIn('SEARCH steps USING PRIMARY KEY', plan)
        self.assertIn('position>', plan)
        # A linear scan past 99,999 rows needs far more than 2,000 VM opcodes.
        self.assertLess(len(ticks), 20)

    def test_page_bounds_and_missing_walk_are_explicit(self):
        source = self.source('S\ta\tA\nW\tsample\t0\tchr1\t*\t*\t' + '>a' * 1001 + '\n')
        self.assertEqual(len(self.walk(source, 'walk_2')['steps']), 1000)
        for args in ({'limit': 1001}, {'limit': 0}, {'limit': True}, {'offset': -1}, {'offset': True}, {'offset': 1000000001}):
            with self.subTest(args=args), self.assertRaises(DomainError) as error:
                self.walk(source, 'walk_2', **args)
            self.assertEqual(error.exception.code, 'invalid_argument')
        with self.assertRaises(DomainError) as error:
            self.walk(source, 'walk_999')
        self.assertEqual(error.exception.code, 'not_found')

    def test_unsupported_and_missing_segment_walks_are_not_complete(self):
        text = 'S\ta\tA\nP\tjump\ta+;a-\t*\nW\tsample\t0\tchr1\t*\t*\t>a>\nW\tsample\t0\tchr1\t*\t*\t>a>missing\n'
        revision = hashlib.sha256(text.encode()).hexdigest()
        for walk_id, status in [('walk_2', 'jump_path_unsupported'), ('walk_3', 'invalid_walk_steps'), ('walk_4', 'missing_segment')]:
            with self.subTest(walk_id=walk_id):
                page = evidence.walk(self.directory / 'unsupported', revision, walk_id, text=text)
                self.assertEqual(page['status'], status)
                self.assertFalse(page['complete'])
                if status != 'missing_segment':
                    self.assertEqual(page['steps'], [])
                else:
                    self.assertEqual(page['steps'][1]['segment'], 'missing')

    def test_indexed_source_requires_ready_evidence_and_keeps_original_bytes(self):
        path = self.directory / 'source.gfa'
        text = 'S\ta\tA\nW\tsample\t0\tchr1\t*\t*\t<a\n'
        path.write_text(text)
        source = self.project.index_gfa(path, 'Indexed', 'pangenome')
        with patch.object(evidence, '_build', side_effect=AssertionError('query must not build missing indexed evidence')):
            with self.assertRaises(DomainError) as error:
                self.walk(source, 'walk_2')
        self.assertEqual(error.exception.code, 'evidence_not_ready')
        snapshot = self.project.directory / 'indexes' / source['id'] / 'source.gfa'
        evidence.prepare(self.project.directory / 'evidence' / source['id'], source['revision'], snapshot=snapshot)
        result = self.walk(source, 'walk_2')
        self.assertEqual(result['steps'], [dict(index=0, segment='a', orientation='-')])
        self.assertEqual((result['source_id'], result['source_revision']), (source['id'], source['revision']))
        self.assertEqual(path.read_text(), text)
        self.assertEqual(snapshot.read_text(), text)

    def test_inspect_project_classifies_both_landmark_schemas_without_validating_opaque_state(self):
        location = {'walk_id': 'walk_3', 'index': 2, 'segment': 'a', 'orientation': '-'}
        expected = {}
        for schema, kind in [('panspy.landmark/0.3', 'landmark'), ('panspy.landmark/0.6', 'landmark'), ('panspy.immersive/0.6', 'exploration')]:
            state = {'schema': schema, 'mode': 'pangenome', 'walk_location': location}
            saved = self.project.call('save_observation', {'title': schema, 'question': '', 'state': state})
            expected[saved['id']] = kind
            loaded = self.project.call('read_investigation', {'id': saved['id']})
            self.assertEqual(loaded['state'], state)
        listed = self.project.call('inspect_project', {})['investigations']
        self.assertEqual({item['id']: item['kind'] for item in listed}, expected)


if __name__ == '__main__':
    unittest.main()
