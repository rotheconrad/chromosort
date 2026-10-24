"""One cancellable evidence preparation worker per local project.

Workers receive immutable values and open their own evidence SQLite connection;
no worker accesses the Project catalog connection or its operation lock.
"""
import fcntl
import os
from pathlib import Path
import threading
import time
import uuid

from . import evidence
from .gfa import DomainError, fail

ACTIVE = frozenset(('running', 'cancelling'))


class Job:
    def __init__(self, source_id, revision, total_bytes):
        self.lock = threading.RLock()
        self.event = threading.Event()
        self.started = time.monotonic()
        self.finished = None
        self.data = {'source_id': source_id, 'source_revision': revision,
                     'job_id': 'evidence_' + uuid.uuid4().hex, 'state': 'running',
                     'phase': 'waiting_for_cache', 'scanned_bytes': 0, 'total_bytes': total_bytes}
        self.thread = None

    def snapshot(self):
        with self.lock:
            return {**self.data, 'elapsed_seconds': round((self.finished or time.monotonic()) - self.started, 3)}

    def cancelled(self):
        return self.event.is_set()

    def check(self):
        if self.cancelled():
            raise evidence.BuildCancelled()

    def wait(self, seconds):
        self.event.wait(seconds)

    def progress(self, phase, scanned_bytes=None):
        self.check()
        with self.lock:
            self.data['phase'] = phase
            if scanned_bytes is not None:
                self.data['scanned_bytes'] = scanned_bytes

    def cancel(self):
        with self.lock:
            if self.data['state'] in ACTIVE:
                self.event.set()
                self.data['state'] = 'cancelling'

    def publish(self, temporary, path):
        # Linearization point: cancel either wins before rename or observes ready.
        # A cancel accepted while running can never later publish this job's cache.
        with self.lock:
            self.check()
            os.replace(temporary, path)
            self.finish('ready', phase='complete')

    def finish(self, state, **fields):
        with self.lock:
            self.data.update(state=state, **fields)
            self.finished = time.monotonic()


class EvidenceJobs:
    def __init__(self, project_directory):
        self.directory = Path(project_directory)
        self.lock = threading.RLock()
        self.jobs = {}
        self.active = None
        self.closed = False

    def inspect(self, source_id, revision, total_bytes, require_contributions=False):
        with self.lock:
            job = self.jobs.get(source_id)
            if job and job.data['source_revision'] == revision and job.snapshot()['state'] in ACTIVE:
                return job.snapshot()
            cached = evidence.ready(self.directory / 'evidence' / source_id, revision, require_contributions)
            if job and job.data['source_revision'] == revision:
                if not cached and job.snapshot()['state'] != 'ready':
                    return job.snapshot()
                if cached and job.snapshot()['state'] == 'ready':
                    return job.snapshot()
            return {'source_id': source_id, 'source_revision': revision, 'job_id': None,
                    'state': 'ready' if cached else 'not_started', 'phase': 'complete' if cached else None,
                    'scanned_bytes': total_bytes if cached else 0, 'total_bytes': total_bytes,
                    'elapsed_seconds': 0}

    def prepare(self, source_id, revision, total_bytes, source):
        with self.lock:
            if self.closed:
                fail('project_closed', 'Project is closing')
            if self.active and self.active.thread.is_alive():
                if self.active.data['source_id'] == source_id:
                    return self.active.snapshot()
                fail('evidence_job_busy', 'Another source is being prepared; cancel it or wait',
                     source_id=self.active.data['source_id'], job_id=self.active.data['job_id'])
            directory = self.directory / 'evidence' / source_id
            if evidence.ready(directory, revision, source.get("require_contributions", False)):
                # Reuse v5 sidecars, including those built in a previous process.
                self.jobs.pop(source_id, None)
                return self.inspect(source_id, revision, total_bytes, source.get("require_contributions", False))
            lease = open(self.directory / '.evidence-job.lock', 'a+b')
            try:
                fcntl.flock(lease, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                lease.close()
                fail('evidence_job_busy', 'Another process is preparing evidence in this project')
            job = Job(source_id, revision, total_bytes)
            self.jobs[source_id] = self.active = job

            def run():
                try:
                    evidence.prepare(directory, revision, **source, control=job)
                    # A cache may have been built by a synchronous reader while
                    # waiting for the cache lock. Reuse it without modifying it.
                    with job.lock:
                        job.check()
                        job.finish('ready', phase='complete')
                except evidence.BuildCancelled:
                    job.finish('cancelled')
                except DomainError as error:
                    job.finish('failed', error={'code': error.code, 'message': error.message})
                except Exception as error:
                    # Do not leak filesystem paths, sequences or SQLite details.
                    job.finish('failed', error={'code': 'evidence_build_failed',
                                              'message': 'Evidence preparation failed (' + type(error).__name__ + ')'})
                finally:
                    fcntl.flock(lease, fcntl.LOCK_UN)
                    lease.close()

            job.thread = threading.Thread(target=run, name='PanSpy-evidence-' + source_id, daemon=True)
            try:
                job.thread.start()
            except Exception:
                fcntl.flock(lease, fcntl.LOCK_UN)
                lease.close()
                self.jobs.pop(source_id, None)
                self.active = None
                raise
            return job.snapshot()

    def cancel(self, source_id, job_id):
        evidence._identifier(job_id, 'job_id')
        with self.lock:
            job = self.jobs.get(source_id)
            if job is None or job.data['job_id'] != job_id:
                fail('job_not_found', 'Evidence job does not match this source; inspect its current job first')
            job.cancel()
            return job.snapshot()

    def close(self):
        with self.lock:
            self.closed = True
            job = self.active
            if job:
                job.cancel()
        if job and job.thread:
            job.thread.join(timeout=5)
            if job.thread.is_alive():
                # OS-blocked I/O cannot be forcibly interrupted by Python. The
                # worker owns no catalog resources and cannot publish after cancel.
                fail('evidence_shutdown_timeout', 'Evidence worker has not stopped after cancellation')
