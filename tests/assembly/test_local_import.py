"""Local batch imports use bounded inventories and independent catalog workers."""
import gzip
import os
import select
import sqlite3
import subprocess
import sys
from pathlib import Path
import tempfile
import threading
import time
import unittest
from unittest.mock import patch

from chromosort._assembly.core import Project
from chromosort._assembly import indexed
from chromosort._assembly.gfa import DomainError
from chromosort._assembly.local_import import LocalImportJobs, discover_paths


class LocalImportTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.project = Project(self.root / 'project')
        self.addCleanup(self.project.close)
        self.jobs = LocalImportJobs(self.project.directory, Project)
        self.addCleanup(self.jobs.close)
        self.folder = self.root / 'assembly'
        self.folder.mkdir()
        self.first = self.folder / 'run.bp.p_ctg.gfa'
        self.first.write_text('S\ta\tACGT\n')
        self.second = self.folder / 'run.bp.a_ctg.gfa.gz'
        with gzip.open(self.second, 'wt') as stream:
            stream.write('S\tb\tTGCA\n')

    def finish(self, identifier):
        job = self.jobs.jobs[identifier]
        job['thread'].join(timeout=8)
        self.assertFalse(job['thread'].is_alive())
        return self.jobs.inspect(identifier)

    def test_discover_folder_multiple_files_deduplicates_and_does_not_read_sequences(self):
        nested = self.folder / 'nested'
        nested.mkdir()
        (nested / 'chromosome.GFA').write_text('S\tc\tA\n')
        (nested / 'ignore.fa').write_text('>seq\nAC\n')
        (nested / 'alias.gfa').symlink_to(self.first)
        result = discover_paths([str(self.folder), str(self.first)])
        self.assertEqual(len(result['files']), 3)
        self.assertEqual(result['total_bytes'], sum(Path(f['path']).stat().st_size for f in result['files']))
        self.assertEqual(sum(f['compressed'] for f in result['files']), 1)
        self.assertTrue(result['warnings'])
        with patch('chromosort._assembly.local_import.MAX_ENTRIES', 1):
            with self.assertRaises(DomainError) as error:
                discover_paths([str(self.folder)])
            self.assertEqual(error.exception.code, 'limit_exceeded')
        for paths in [[], ['relative.gfa'], [str(self.root / 'missing')], [str(nested / 'ignore.fa')], [str(self.first)] * 51]:
            with self.subTest(paths=paths), self.assertRaises(DomainError):
                discover_paths(paths)

    def test_batch_indexes_plain_and_gzip_explicit_context_and_preserves_originals(self):
        originals = [self.first.read_bytes(), self.second.read_bytes()]
        declared = {'sample_id': 'Lee', 'assembly_run_id': 'run-1', 'producer': 'hifiasm'}
        started = self.jobs.start([str(self.first), str(self.second)], 'assembly', declared)
        final = self.finish(started['job_id'])
        self.assertEqual(final['state'], 'ready')
        self.assertEqual(final['completed'], 2)
        sources = self.project.call('inspect_project', {})['sources']
        self.assertEqual(len(sources), 2)
        self.assertTrue(all(s['context'] == declared for s in sources))
        self.assertTrue(all(s['storage'] == 'indexed' for s in sources))
        self.assertEqual([self.first.read_bytes(), self.second.read_bytes()], originals)
        again = self.jobs.start([str(self.first)], 'assembly', {'sample_id': 'incorrect'})
        duplicate = self.finish(again['job_id'])
        self.assertIn('preserved', duplicate['files'][0]['warning'])
        self.assertEqual(len(self.project.call('inspect_project', {})['sources']), 2)
        self.assertTrue(all(s['context'] == declared for s in self.project.call('inspect_project', {})['sources']))

    def test_worker_responsiveness_and_cross_process_lease(self):
        entered, release = threading.Event(), threading.Event()
        self.addCleanup(release.set)
        original = Project.index_gfa
        def blocked(project, *args, **kwargs):
            entered.set()
            self.assertTrue(release.wait(5))
            return original(project, *args, **kwargs)
        with patch.object(Project, 'index_gfa', blocked):
            started = self.jobs.start([str(self.first)], 'assembly')
            self.assertTrue(entered.wait(2))
            before = time.monotonic()
            self.assertEqual(self.project.call('inspect_project', {})['sources'], [])
            self.assertLess(time.monotonic() - before, .5)
            self.assertEqual(self.jobs.inspect()['job_id'], started['job_id'])
            with self.assertRaises(DomainError) as error:
                self.jobs.start([str(self.second)], 'assembly')
            self.assertEqual(error.exception.code, 'import_job_busy')
            other = LocalImportJobs(self.project.directory, Project)
            with self.assertRaises(DomainError) as error:
                other.start([str(self.second)], 'assembly')
            self.assertEqual(error.exception.code, 'import_job_busy')
            other.close()
            release.set()
            self.assertEqual(self.finish(started['job_id'])['state'], 'ready')

    def test_partial_errors_are_per_file_and_folder_never_autoasserts_provenance(self):
        broken = self.folder / 'broken.gfa'
        broken.write_text('S\tx\tA\nS\tx\tC\n')
        started = self.jobs.start([str(broken), str(self.first)], 'pangenome')
        final = self.finish(started['job_id'])
        self.assertEqual(final['state'], 'failed')
        self.assertEqual([f['state'] for f in final['files']], ['failed', 'ready'])
        sources = self.project.call('inspect_project', {})['sources']
        self.assertEqual(len(sources), 1)
        self.assertEqual(sources[0]['context'], {})
        self.assertEqual(list((self.project.directory / 'indexes').glob('.building-*')), [])
        with self.assertRaises(DomainError):
            self.jobs.start([str(self.folder)], 'assembly')
        with self.assertRaises(DomainError):
            self.jobs.start([str(self.first)], 'assembly', {'reference_id': 'not-supported'})
        with self.assertRaises(DomainError):
            self.jobs.inspect('wrong-id')

    def test_cancellation_at_checkpoint_cleans_staging_and_skips_remaining_files(self):
        entered, release = threading.Event(), threading.Event()
        self.addCleanup(release.set)
        original = Project.index_gfa
        def paused(project, path, name, mode, progress=None):
            def checkpoint(update):
                entered.set()
                self.assertTrue(release.wait(5))
                progress(update)
            return original(project, path, name, mode, progress=checkpoint)
        with patch.object(Project, 'index_gfa', paused):
            started = self.jobs.start([str(self.first), str(self.second)], 'assembly')
            self.assertTrue(entered.wait(2))
            stopping = self.jobs.cancel(started['job_id'])
            self.assertEqual(stopping['state'], 'cancelling')
            release.set()
            final = self.finish(started['job_id'])
        self.assertEqual(final['state'], 'cancelled')
        self.assertTrue(all(f['state'] == 'cancelled' for f in final['files']))
        self.assertEqual(self.project.call('inspect_project', {})['sources'], [])
        self.assertEqual(list((self.project.directory / 'indexes').glob('.building-*')), [])
        retried = self.jobs.start([str(self.first)], 'assembly')
        self.assertEqual(self.finish(retried['job_id'])['state'], 'ready')

    def test_stop_after_final_checkpoint_keeps_completed_file_and_reports_cancelled(self):
        entered, release = threading.Event(), threading.Event()
        self.addCleanup(release.set)
        original = Project.index_gfa
        def paused_after_publish(project, *args, **kwargs):
            source = original(project, *args, **kwargs)
            entered.set()
            self.assertTrue(release.wait(5))
            return source
        with patch.object(Project, 'index_gfa', paused_after_publish):
            started = self.jobs.start([str(self.first), str(self.second)], 'assembly')
            self.assertTrue(entered.wait(2))
            self.jobs.cancel(started['job_id'])
            release.set()
            final = self.finish(started['job_id'])
        self.assertEqual(final['state'], 'cancelled')
        self.assertEqual([f['state'] for f in final['files']], ['ready', 'cancelled'])
        self.assertEqual(len(self.project.call('inspect_project', {})['sources']), 1)

    def test_close_interrupts_inside_sqlite_query_index_build_and_cleans_staging(self):
        source = self.folder / 'many.gfa'
        count = 20000
        source.write_text(''.join(f'S\tn{i}\tA\n' for i in range(count)) +
                          ''.join(f'L\tn{i - 1}\t+\tn{i}\t+\t0M\n' for i in range(1, count)))
        entered = threading.Event()
        jobs = self.jobs
        class ObservedConnection(sqlite3.Connection):
            def set_progress_handler(connection, callback, interval):
                if callback is None:
                    return super().set_progress_handler(callback, interval)
                def observed():
                    if jobs.inspect().get('phase') == 'building_query_indexes':
                        entered.set()
                        jobs.jobs[jobs.active]['cancel'].wait(4)
                    return callback()
                return super().set_progress_handler(observed, interval)
        original = sqlite3.connect
        def connect(*args, **kwargs):
            if str(args[0]).endswith('graph.sqlite3'):
                kwargs['factory'] = ObservedConnection
            return original(*args, **kwargs)
        with patch.object(indexed.sqlite3, 'connect', connect):
            started = jobs.start([str(source)], 'assembly')
            self.assertFalse(jobs.jobs[started['job_id']]['thread'].daemon)
            self.assertTrue(entered.wait(5), 'Expected to reach a SQLite VM checkpoint inside index creation')
            before = time.monotonic()
            jobs.close()
            self.assertLess(time.monotonic() - before, 2)
            self.assertFalse(jobs.jobs[started['job_id']]['thread'].is_alive())
        final = jobs.inspect(started['job_id'])
        self.assertEqual(final['state'], 'cancelled')
        self.assertEqual(final['files'][0]['error']['code'], 'import_cancelled')
        self.assertEqual(self.project.call('inspect_project', {})['sources'], [])
        self.assertEqual(list((self.project.directory / 'indexes').glob('.building-*')), [])

    def test_next_batch_recovers_killed_builder_staging_but_preserves_live_and_untagged(self):
        script = """
import sys
from chromosort._assembly.indexed import build_index
def progress(update):
    print('CHECKPOINT', flush=True)
    sys.stdin.read()
build_index(sys.argv[1], sys.argv[2], progress)
"""
        indexes = self.project.directory / 'indexes'
        child = subprocess.Popen([sys.executable, '-c', script, str(self.first), str(indexes)],
                                 stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        try:
            self.assertTrue(select.select([child.stdout], [], [], 5)[0], 'Builder did not reach checkpoint')
            self.assertEqual(child.stdout.readline().strip(), b'CHECKPOINT')
            abandoned = list(indexes.glob('.building-*'))
            self.assertEqual(len(abandoned), 1)
            self.assertEqual((abandoned[0] / '.builder-pid').read_text(), str(child.pid))
        finally:
            child.kill()
            child.wait(timeout=5)
            child.stdin.close()
            child.stdout.close()
            child.stderr.close()
        live = indexes / '.building-live'
        live.mkdir()
        (live / '.builder-pid').write_text(str(os.getpid()))
        unknown = indexes / '.building-legacy'
        unknown.mkdir()
        started = self.jobs.start([str(self.first)], 'assembly')
        self.assertEqual(self.finish(started['job_id'])['state'], 'ready')
        self.assertFalse(abandoned[0].exists())
        self.assertTrue(live.is_dir())
        self.assertTrue(unknown.is_dir())
