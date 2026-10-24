"""Preparation responsiveness, cancellation/publication races and launch grants."""
import hashlib
from pathlib import Path
import tempfile
import threading
import time
import unittest
from unittest.mock import patch

from chromosort._assembly import evidence
from chromosort._assembly.core import Project
from chromosort._assembly.evidence_jobs import Job
from chromosort._assembly.gfa import DomainError
from chromosort._assembly.schemas import input_schema
from ._support.service import envelope

GFA = 'S\ta\tA\trd:i:12\nS\tb\tA\nL\ta\t+\tb\t+\t0M\nW\tsample\t0\tchr1\t0\t2\t>a>b\n'


class EvidenceJobTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.project = Project(self.directory / 'project')
        self.addCleanup(self.project.close)
        self.source = self.index(GFA, 'first')

    def index(self, text, name):
        path = self.directory / (name + '.gfa')
        path.write_text(text)
        return self.project.index_gfa(path, name, 'assembly')

    def call(self, operation, **args):
        return self.project.call(operation, {'source_id': self.source['id'], **args})

    def terminal(self):
        deadline = time.monotonic() + 5
        while time.monotonic() < deadline:
            state = self.call('inspect_graph_evidence')
            if state['state'] not in ('running', 'cancelling'):
                # Includes release of the project lease after the terminal state.
                self.project._evidence_jobs.active.thread.join(timeout=1)
                return state
            time.sleep(.005)
        self.fail('Evidence job did not finish')

    def cache(self):
        return self.project.directory / 'evidence' / self.source['id']

    def assert_empty_cache(self):
        self.assertEqual(list(self.cache().glob('*.sqlite3')), [])
        self.assertEqual(list(self.cache().glob('.evidence-*')), [])

    def test_indexed_queries_never_build_inline_queries_still_do(self):
        self.assertEqual(self.call('inspect_graph_evidence')['state'], 'not_started')
        with patch.object(evidence, '_build', side_effect=AssertionError('must not build')):
            for operation, args in [('query_graph_evidence', {'node_ids': ['a']}), ('query_walk', {'walk_id': 'walk_4'})]:
                response = envelope(self.project, operation, {'source_id': self.source['id'], **args})
                self.assertEqual(response['error']['code'], 'evidence_not_ready')
        inline = self.project.call('import_gfa', {'name': 'inline', 'mode': 'pangenome', 'text': GFA})
        result = self.project.call('query_graph_evidence', {'source_id': inline['id'], 'node_ids': ['a']})
        self.assertEqual(result['nodes'][0]['depth']['value'], 12)

    def test_completion_progress_ready_reuse_and_immutable_source(self):
        snapshot = self.project._index_path(self.project._source(self.source['id'])).parent / 'source.gfa'
        before = snapshot.read_bytes()
        phases = []
        original = Job.progress
        def record(job, phase, scanned_bytes=None):
            phases.append(phase)
            return original(job, phase, scanned_bytes)
        with patch.object(Job, 'progress', record):
            started = self.call('prepare_graph_evidence')
            final = self.terminal()
        self.assertEqual(final['state'], 'ready')
        self.assertEqual(final['scanned_bytes'], len(GFA.encode()))
        self.assertEqual(final['total_bytes'], len(GFA.encode()))
        self.assertEqual(final['source_revision'], hashlib.sha256(before).hexdigest())
        self.assertEqual(final['job_id'], started['job_id'])
        self.assertIn('building_membership', phases)
        self.assertIn('indexing_steps', phases)
        self.assertEqual(snapshot.read_bytes(), before)
        self.assertEqual(self.call('query_graph_evidence', node_ids=['a'])['nodes'][0]['sample_count'], 1)
        self.assertEqual(self.call('query_walk', walk_id='walk_4')['step_count'], 2)
        with patch.object(evidence, '_build', side_effect=AssertionError('reuse')):
            self.assertEqual(self.call('prepare_graph_evidence')['state'], 'ready')
            other = Project(self.project.directory)
            try:
                self.assertEqual(other.call('inspect_graph_evidence', {'source_id': self.source['id']})['state'], 'ready')
                self.assertEqual(other.call('prepare_graph_evidence', {'source_id': self.source['id']})['state'], 'ready')
            finally:
                other.close()

    def test_running_job_does_not_hold_project_lock_duplicate_start_and_busy(self):
        second = self.index('S\tx\tA\n', 'second')
        entered, release = threading.Event(), threading.Event()
        original = evidence._build
        def blocked(*args, **kwargs):
            entered.set()
            self.assertTrue(release.wait(3))
            return original(*args, **kwargs)
        self.addCleanup(release.set)
        with patch.object(evidence, '_build', blocked):
            started = self.call('prepare_graph_evidence')
            self.assertTrue(entered.wait(1))
            before = time.monotonic()
            self.project.call('inspect_project', {})
            self.call('query_neighborhood', max_nodes=1)
            self.assertLess(time.monotonic() - before, .5)
            self.assertEqual(self.call('prepare_graph_evidence')['job_id'], started['job_id'])
            response = envelope(self.project, 'prepare_graph_evidence', {'source_id': second['id']})
            self.assertEqual(response['error']['code'], 'evidence_job_busy')
            other = Project(self.project.directory)
            try:
                response = envelope(other, 'prepare_graph_evidence', {'source_id': self.source['id']})
                self.assertEqual(response['error']['code'], 'evidence_job_busy')
            finally:
                other.close()
            release.set()
            self.assertEqual(self.terminal()['state'], 'ready')

    def test_cancel_scan_retry_and_old_job_cannot_cancel_new_job(self):
        entered, release = threading.Event(), threading.Event()
        original = Job.progress
        def paused(job, phase, scanned_bytes=None):
            original(job, phase, scanned_bytes)
            if phase == 'scanning_source' and scanned_bytes == 0:
                entered.set()
                release.wait(3)
                job.check()
        self.addCleanup(release.set)
        with patch.object(Job, 'progress', paused):
            started = self.call('prepare_graph_evidence')
            self.assertTrue(entered.wait(1))
            wrong = envelope(self.project, 'cancel_graph_evidence', {'source_id': self.source['id'], 'job_id': 'wrong'})
            self.assertEqual(wrong['error']['code'], 'job_not_found')
            cancelled = self.call('cancel_graph_evidence', job_id=started['job_id'])
            self.assertEqual(cancelled['state'], 'cancelling')
            release.set()
            self.assertEqual(self.terminal()['state'], 'cancelled')
        self.assert_empty_cache()
        next_job = self.call('prepare_graph_evidence')
        self.assertNotEqual(started['job_id'], next_job['job_id'])
        stale = envelope(self.project, 'cancel_graph_evidence', {'source_id': self.source['id'], 'job_id': started['job_id']})
        self.assertEqual(stale['error']['code'], 'job_not_found')
        self.assertEqual(self.terminal()['state'], 'ready')

    def test_cancel_long_walk_and_sqlite_phases_publish_nothing(self):
        text = 'S\ta\tA\nW\tsample\t0\tchr1\t*\t*\t' + '>a' * 20000 + '\n'
        self.source = self.index(text, 'long')
        original = Job.progress
        for phase in ('scanning_source', 'indexing_steps', 'building_membership', 'checking_walks'):
            with self.subTest(phase=phase):
                def cancel_at_phase(job, current, scanned_bytes=None):
                    original(job, current, scanned_bytes)
                    if current == phase and (current != 'scanning_source' or scanned_bytes == len(text.encode())):
                        job.cancel()
                with patch.object(Job, 'progress', cancel_at_phase):
                    self.call('prepare_graph_evidence')
                    self.assertEqual(self.terminal()['state'], 'cancelled')
                self.assert_empty_cache()

    def test_cancel_before_publish_wins_and_after_publish_retains_cache(self):
        entered, release = threading.Event(), threading.Event()
        original = Job.publish
        def paused(job, temporary, path):
            entered.set()
            release.wait(3)
            return original(job, temporary, path)
        self.addCleanup(release.set)
        with patch.object(Job, 'publish', paused):
            started = self.call('prepare_graph_evidence')
            self.assertTrue(entered.wait(1))
            self.assertEqual(self.call('cancel_graph_evidence', job_id=started['job_id'])['state'], 'cancelling')
            release.set()
            self.assertEqual(self.terminal()['state'], 'cancelled')
        self.assert_empty_cache()
        started = self.call('prepare_graph_evidence')
        self.assertEqual(self.terminal()['state'], 'ready')
        cache = evidence.cache_path(self.cache(), self.source['revision'])
        before = cache.read_bytes()
        self.assertEqual(self.call('cancel_graph_evidence', job_id=started['job_id'])['state'], 'ready')
        self.assertEqual(cache.read_bytes(), before)

    def test_direct_and_background_builds_share_cache_lock(self):
        entered, release = threading.Event(), threading.Event()
        original = evidence._build
        calls, errors = [], []
        snapshot = self.project._index_path(self.project._source(self.source['id'])).parent / 'source.gfa'
        def paused(*args, **kwargs):
            calls.append(True)
            entered.set()
            release.wait(3)
            return original(*args, **kwargs)
        def synchronous():
            try:
                evidence.query(self.cache(), self.source['revision'], ['a'], snapshot=snapshot)
            except Exception as error:
                errors.append(error)
        self.addCleanup(release.set)
        with patch.object(evidence, '_build', paused):
            direct = threading.Thread(target=synchronous)
            direct.start()
            self.assertTrue(entered.wait(1))
            self.call('prepare_graph_evidence')
            time.sleep(.05)
            self.assertEqual(self.call('inspect_graph_evidence')['phase'], 'waiting_for_cache')
            release.set()
            direct.join(3)
            self.assertFalse(direct.is_alive())
            self.assertEqual(self.terminal()['state'], 'ready')
        self.assertEqual(calls, [True])
        self.assertEqual(errors, [])

    def test_close_cancels_owned_worker_and_cleans_temporary_file(self):
        entered = threading.Event()
        original = Job.progress
        def wait_for_cancel(job, phase, scanned_bytes=None):
            original(job, phase, scanned_bytes)
            if phase == 'scanning_source':
                entered.set()
                job.event.wait(3)
                job.check()
        with patch.object(Job, 'progress', wait_for_cancel):
            self.call('prepare_graph_evidence')
            self.assertTrue(entered.wait(1))
            before = time.monotonic()
            self.project.close()
            self.assertLess(time.monotonic() - before, 1)
        self.assertFalse(self.project._evidence_jobs.active.thread.is_alive())
        self.assert_empty_cache()

    def test_failure_is_sanitized_and_retryable_snapshot_hash_is_checked(self):
        snapshot = self.project._index_path(self.project._source(self.source['id'])).parent / 'source.gfa'
        snapshot.write_text('S\tchanged\tA\n')
        self.call('prepare_graph_evidence')
        failed = self.terminal()
        self.assertEqual(failed['state'], 'failed')
        self.assertEqual(failed['error']['code'], 'revision_mismatch')
        self.assert_empty_cache()
        snapshot.write_text(GFA)
        self.call('prepare_graph_evidence')
        self.assertEqual(self.terminal()['state'], 'ready')

    def test_crash_temporary_cleanup_is_exact_cache_scoped(self):
        path = evidence.cache_path(self.cache(), self.source['revision'])
        path.parent.mkdir(parents=True)
        abandoned = path.parent / ('.' + path.stem + '-abandoned.tmp')
        other_revision = path.parent / ('.evidence-v5-' + 'a' * 64 + '-other.tmp')
        legacy = path.parent / '.evidence-legacy.sqlite3'
        for item in (abandoned, other_revision, legacy):
            item.write_text('private incomplete cache')
        self.call('prepare_graph_evidence')
        self.assertEqual(self.terminal()['state'], 'ready')
        self.assertFalse(abandoned.exists())
        self.assertTrue(other_revision.exists())
        self.assertTrue(legacy.exists())
        self.assertTrue(path.exists())

    def test_public_schema_and_grants(self):
        for operation in ('prepare_graph_evidence', 'inspect_graph_evidence', 'cancel_graph_evidence'):
            schema = input_schema(operation)
            self.assertIn('source_id', schema['required'])
            args = {'source_id': self.source['id']}
            if operation.startswith('cancel'):
                args['job_id'] = 'unknown'
                self.assertIn('job_id', schema['required'])
            result = envelope(self.project, operation, args, allow_sequence=False)
            self.assertEqual(result['error']['code'], 'NOT_AUTHORIZED')
            if operation != 'inspect_graph_evidence':
                result = envelope(self.project, operation, args, allow_write=False)
                self.assertEqual(result['error']['code'], 'NOT_AUTHORIZED')
        result = envelope(self.project, 'inspect_graph_evidence', {'source_id': self.source['id']}, allow_write=False)
        self.assertTrue(result['ok'])
        capabilities = envelope(self.project, 'capabilities', {}, allow_write=False)['result']['transport_operations']
        self.assertIn('inspect_graph_evidence', capabilities)
        self.assertNotIn('prepare_graph_evidence', capabilities)
        self.assertNotIn('cancel_graph_evidence', capabilities)


if __name__ == '__main__':
    unittest.main()
