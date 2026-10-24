"""Atomic planning checkpoints and run status for ``chromo fix``.

Only pre-guard plans are cached. Input parsing, target selection, guards, read
evidence assessment, and output generation use the current run's inputs.
"""

import hashlib
import json
import os
import signal
import socket
import sys
import threading
import uuid
from contextlib import contextmanager
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

from . import __version__


# These are all parameters consumed by the raw planners, including naming and
# orientation of pieces. Update this contract when adding a planner parameter.
PLAN_PARAMETERS = (
    "mode", "breakpoint_penalty_bp", "min_piece_bp", "min_piece_aligned_bp",
    "min_piece_query_frac", "complex_inversion_min_piece_aligned_bp",
    "complex_inversion_min_overlap_frac", "name_separator", "orient_to_reference",
)


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


@contextmanager
def atomic_text(path):
    """Replace a file only after a successful, flushed write in its directory."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.parent / f".{path.name}.{uuid.uuid4().hex}.tmp"
    # Honour the caller's umask for new outputs, and retain existing output
    # permissions; mkstemp's fixed 0600 would break shared HPC output access.
    fd = os.open(temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666)
    try:
        with os.fdopen(fd, "w") as stream:
            if path.exists():
                os.chmod(temporary, path.stat().st_mode & 0o777)
            yield stream
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


class FixCheckpoint:
    def __init__(self, directory, resume=False):
        self.directory = Path(directory)
        self.resume = resume
        self.written = set()
        self.lock = None
        self.old_sigterm = None
        self.status = {
            "schema": "chromosort-fix-run-v1", "state": "running",
            "pid": os.getpid(), "host": socket.gethostname(),
            "chromosort_version": __version__, "completed_checkpoints": 0,
            "reused_checkpoints": 0,
        }
        self.contract = {
            "schema": "chromosort-fix-plan-v1", "version": __version__,
            "python": list(sys.version_info[:3]),
            "implementation": sys.implementation.name,
            "planner_sha256": hashlib.sha256(
                Path(__file__).with_name("fix_contigs.py").read_bytes()
            ).hexdigest(),
        }

    def __enter__(self):
        if self.resume and not self.directory.is_dir():
            raise ValueError(f"Checkpoint directory does not exist: {self.directory}")
        self.directory.mkdir(parents=True, exist_ok=True)
        self.lock = (self.directory / "run.lock").open("a+b")
        try:
            if os.name == "nt":
                import msvcrt
                self.lock.write(b"\0")
                self.lock.flush()
                self.lock.seek(0)
                msvcrt.locking(self.lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(self.lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            self.lock.close()
            raise ValueError(f"Checkpoint directory is in use: {self.directory}") from exc
        try:
            self.note("Starting run; only state=complete confirms all outputs were written.")
            if threading.current_thread() is threading.main_thread():
                self.old_sigterm = signal.signal(signal.SIGTERM, self._terminate)
        except BaseException:
            self.lock.close()
            raise
        return self

    @staticmethod
    def _terminate(signum, frame):
        raise SystemExit(128 + signum)

    def __exit__(self, exc_type, exc, traceback):
        if self.old_sigterm is not None:
            signal.signal(signal.SIGTERM, self.old_sigterm)
        interrupted = isinstance(exc, KeyboardInterrupt) or (
            isinstance(exc, SystemExit) and exc.code in (130, 143)
        )
        self.status["state"] = "complete" if exc_type is None else (
            "interrupted" if interrupted else "failed"
        )
        self.status["last_progress"] = self.status.get("message")
        try:
            if exc_type is None:
                self.note("All outputs written successfully.")
            else:
                self.status["error"] = f"{exc_type.__name__}: {exc}"
                self.note("Run did not complete; restart with the same arguments and --resume.")
        except OSError as status_error:
            if exc_type is None:
                raise
            sys.stderr.write(f"Could not update checkpoint status: {status_error}\n")
        finally:
            self.lock.close()
        return False

    def note(self, message):
        self.status["message"] = message
        self.status["updated_at"] = datetime.now(timezone.utc).isoformat()
        with atomic_text(self.directory / "status.json") as stream:
            stream.write(encode(self.status) + "\n")

    def key(self, stage, contig, seq_len, blocks, args):
        digest = hashlib.sha256()
        digest.update(encode({
            "contract": self.contract, "stage": stage, "contig": contig,
            "seq_len": seq_len,
            "parameters": {name: getattr(args, name) for name in PLAN_PARAMETERS},
        }).encode())
        # Hash ordered, parsed blocks rather than filenames, mtimes, or a giant
        # serialized copy. These and sequence length fully determine raw plans.
        for block in blocks:
            digest.update(b"\n")
            digest.update(encode(asdict(block)).encode())
        return digest.hexdigest()

    def load(self, key):
        if not self.resume and key not in self.written:
            return None
        path = self.directory / f"{key}.json"
        try:
            record = json.loads(path.read_text())
            payload = record["payload"]
            if record["key"] != key or record["sha256"] != hashlib.sha256(
                encode(payload).encode()
            ).hexdigest():
                raise ValueError("checkpoint checksum mismatch")
        except FileNotFoundError:
            return None
        except (ValueError, KeyError, TypeError) as exc:
            sys.stderr.write(f"Ignoring invalid planning checkpoint {path}: {exc}\n")
            sys.stderr.flush()
            return None
        self.status["reused_checkpoints"] += 1
        return payload

    def save(self, key, payload):
        with atomic_text(self.directory / f"{key}.json") as stream:
            stream.write(encode({
                "key": key, "payload": payload,
                "sha256": hashlib.sha256(encode(payload).encode()).hexdigest(),
            }) + "\n")
        self.written.add(key)
        self.status["completed_checkpoints"] += 1
