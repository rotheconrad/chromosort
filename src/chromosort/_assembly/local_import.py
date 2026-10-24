"""Bounded local GFA discovery and background, immutable batch indexing.

This module is a trusted local-file interface; expose it only to an authenticated
local launcher, never through the default agent operation grants.
"""
import copy
import fcntl
import os
import shutil
from pathlib import Path
import threading
import time
import uuid

from . import context
from .gfa import DomainError, fail

MAX_PATHS = 50
MAX_CANDIDATES = 500
MAX_ENTRIES = 20000
MAX_DEPTH = 8


def _paths(values):
    if not isinstance(values, list) or not 1 <= len(values) <= MAX_PATHS:
        fail('invalid_argument', 'Provide one to 50 absolute local file or folder paths')
    result = []
    for value in values:
        if not isinstance(value, str) or not value or len(value.encode('utf-8')) > 4096 or '\x00' in value:
            fail('invalid_argument', 'Each local path must be a nonempty string up to 4096 bytes')
        path = Path(value).expanduser()
        if not path.is_absolute():
            fail('invalid_argument', 'Local graph paths must be absolute')
        result.append(path.resolve())
    return result


def _is_gfa(path):
    return path.name.lower().endswith(('.gfa', '.gfa.gz'))


def discover_paths(paths):
    """Return a finite candidate inventory, without reading any sequence bytes."""
    found, warnings, visited = {}, [], 0

    def add(path):
        resolved = path.resolve()
        if resolved in found:
            return
        if len(found) >= MAX_CANDIDATES:
            fail('limit_exceeded', 'Folder contains over 500 GFA files; choose a narrower folder')
        info = resolved.stat()
        found[resolved] = {'path': str(resolved), 'name': resolved.name,
                           'size_bytes': info.st_size, 'compressed': resolved.name.lower().endswith('.gz')}

    try:
        for root in _paths(paths):
            if root.is_file():
                if not _is_gfa(root):
                    fail('invalid_argument', 'Select .gfa or .gfa.gz files')
                add(root)
            elif root.is_dir():
                def scan_error(error):
                    raise error
                for current, directories, filenames in os.walk(root, followlinks=False, onerror=scan_error):
                    visited += len(directories) + len(filenames)
                    if visited > MAX_ENTRIES:
                        fail('limit_exceeded', 'Folder scan exceeds 20,000 entries; choose a narrower folder')
                    here = Path(current)
                    directories[:] = sorted(d for d in directories if not (here / d).is_symlink())
                    if len(here.relative_to(root).parts) >= MAX_DEPTH and directories:
                        warnings.append('Nested folders below depth 8 were omitted; scan those folders explicitly if needed.')
                        directories[:] = []
                    for name in sorted(filenames):
                        candidate = here / name
                        if _is_gfa(candidate):
                            if candidate.is_symlink():
                                warnings.append('Symbolic-link GFA files inside folders were omitted; provide their paths explicitly if needed.')
                            elif candidate.is_file():
                                add(candidate)
            else:
                fail('not_found', 'A supplied local path is not an accessible file or folder')
    except OSError as error:
        fail('local_file_error', 'Could not inspect local graph paths', reason=type(error).__name__)
    files = sorted(found.values(), key=lambda entry: entry['path'])
    return {'files': files, 'warnings': sorted(set(warnings)),
            'total_bytes': sum(entry['size_bytes'] for entry in files)}


def _recover_abandoned_staging(directory):
    """Recover only tagged builds whose owning process is demonstrably dead.

    A live or reused PID is retained conservatively. Untagged older directories
    are never removed because an older CLI process might still be using them.
    """
    for staging in (Path(directory) / 'indexes').glob('.building-*'):
        if staging.is_symlink() or not staging.is_dir():
            continue
        try:
            with open(staging / '.builder-pid') as stream:
                identifier = stream.read(32)
            if not identifier.isdecimal() or int(identifier) <= 0:
                continue
            try:
                os.kill(int(identifier), 0)
            except ProcessLookupError:
                shutil.rmtree(staging)
        except (OSError, ValueError):
            # Permission denied also means ownership is not proved; preserve it.
            continue


class LocalImportJobs:
    """One batch per process/project; worker owns a separate catalog connection."""
    def __init__(self, directory, project_factory):
        self.directory = Path(directory)
        self.project_factory = project_factory
        self.lock = threading.RLock()
        self.jobs = {}
        self.active = None
        self.closed = False

    def inspect(self, job_id=None):
        with self.lock:
            if job_id is None:
                job_id = self.active
            if job_id is None:
                return {'job_id': None, 'state': 'not_started', 'files': []}
            if not isinstance(job_id, str) or job_id not in self.jobs:
                fail('job_not_found', 'Local import job is not available in this process')
            job = self.jobs[job_id]
            result = copy.deepcopy(job['data'])
            result['elapsed_seconds'] = round((job.get('finished') or time.monotonic()) - job['started'], 3)
            return result

    def start(self, paths, mode, source_context=None):
        if mode not in ('assembly', 'pangenome'):
            fail('invalid_argument', 'mode must be assembly or pangenome')
        supplied = context.validate(mode, {} if source_context is None else source_context)
        selected = _paths(paths)
        if any(not path.is_file() for path in selected):
            fail('invalid_argument', 'Preview folders first, then select individual GFA files to import')
        files = discover_paths([str(path) for path in selected])['files']
        with self.lock:
            if self.closed:
                fail('project_closed', 'Project is closing')
            if self.active and self.jobs[self.active]['thread'].is_alive():
                fail('import_job_busy', 'A local graph import is already running')
            lease = open(self.directory / '.local-import.lock', 'a+b')
            try:
                fcntl.flock(lease, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                lease.close()
                fail('import_job_busy', 'Another process is importing graphs into this project')
            _recover_abandoned_staging(self.directory)
            identifier = 'import_' + uuid.uuid4().hex
            data = {'job_id': identifier, 'state': 'running', 'mode': mode,
                    'files': [{**entry, 'state': 'pending'} for entry in files],
                    'completed': 0, 'total': len(files), 'current_file': None, 'phase': 'starting'}
            job = {'data': data, 'started': time.monotonic(), 'cancel': threading.Event()}
            self.jobs[identifier] = job
            self.active = identifier
            # Bound process-local history without forgetting the active job.
            for old in list(self.jobs)[:-20]:
                del self.jobs[old]

            def run():
                project = None
                try:
                    project = self.project_factory(self.directory)
                    for index, entry in enumerate(data['files']):
                        if job['cancel'].is_set():
                            break
                        with self.lock:
                            entry['state'] = 'indexing'
                            data.update(current_file=entry['name'], phase='reading', progress={})
                        def check_cancelled():
                            if job['cancel'].is_set():
                                fail('import_cancelled', 'Graph import stopped at an indexing checkpoint')
                        def progress(update):
                            check_cancelled()
                            with self.lock:
                                data['phase'] = update.get('phase', 'indexing')
                                data['progress'] = dict(update)
                        progress.check_cancelled = check_cancelled
                        try:
                            imported = project.index_gfa(entry['path'], entry['name'], mode, progress=progress)
                            with self.lock:
                                entry['source_id'] = imported['id']
                            warning = None
                            if supplied:
                                if imported.get('context') and imported['context'] != supplied:
                                    warning = 'This source already exists; its saved organization was preserved.'
                                elif not imported.get('context'):
                                    imported = project.call('set_source_context', {
                                        'source_id': imported['id'], 'expected_revision': imported.get('context_revision', 0),
                                        'context': supplied})
                            with self.lock:
                                entry.update(state='ready', source_id=imported['id'])
                                if warning:
                                    entry['warning'] = warning
                        except DomainError as error:
                            with self.lock:
                                entry.update(state='cancelled' if error.code == 'import_cancelled' else 'failed',
                                             error={'code': error.code, 'message': error.message})
                        except Exception as error:
                            with self.lock:
                                entry.update(state='failed', error={'code': 'local_import_failed',
                                    'message': 'Graph import failed (' + type(error).__name__ + ')'})
                        with self.lock:
                            data['completed'] = index + 1
                    with self.lock:
                        for entry in data['files']:
                            if entry['state'] == 'pending':
                                entry['state'] = 'cancelled'
                        state = ('cancelled' if job['cancel'].is_set() else
                                 'failed' if any(entry['state'] == 'failed' for entry in data['files']) else 'ready')
                        data.update(state=state, phase='complete', current_file=None)
                except Exception as error:
                    with self.lock:
                        data.update(state='failed', error={'code': 'local_import_failed',
                                    'message': 'Local import worker failed (' + type(error).__name__ + ')'})
                finally:
                    try:
                        if project is not None:
                            project.close()
                    finally:
                        with self.lock:
                            job['finished'] = time.monotonic()
                        fcntl.flock(lease, fcntl.LOCK_UN)
                        lease.close()

            job['thread'] = threading.Thread(target=run, name='PanSpy-local-import', daemon=False)
            try:
                job['thread'].start()
            except Exception:
                fcntl.flock(lease, fcntl.LOCK_UN)
                lease.close()
                del self.jobs[identifier]
                self.active = None
                raise
            return self.inspect(identifier)

    def cancel(self, job_id):
        with self.lock:
            self.inspect(job_id)
            job = self.jobs[job_id]
            if job['data']['state'] in ('running', 'cancelling'):
                job['cancel'].set()
                job['data']['state'] = 'cancelling'
            return self.inspect(job_id)

    def close(self):
        # SQLite and Python loops cooperate with cancellation. An OS-blocked I/O
        # syscall cannot be forcibly interrupted; keep the non-daemon worker alive
        # to clean its staging rather than silently abandoning it on process exit.
        with self.lock:
            self.closed = True
            job = self.jobs.get(self.active)
            if job:
                self.cancel(self.active)
        if job and job['thread'].is_alive():
            job['thread'].join(timeout=5)
            if job['thread'].is_alive():
                fail('import_shutdown_timeout', 'Local graph import is waiting for I/O to stop; the launcher will remain alive until staging cleanup completes')
