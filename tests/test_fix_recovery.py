import io
import json
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from chromosort import fix_contigs as fix
from chromosort.fix_checkpoint import FixCheckpoint, PLAN_PARAMETERS, atomic_text
from test_fix_planner_scaling import make_blocks, planner_args

DATA = ROOT / "tests" / "data" / "chimeric"


def command(directory):
    return ["--assembly-fasta", str(DATA / "assembly.fa"),
            "--coords", str(DATA / "sample.coords"), "--contigs", "contig_04", "contig_12",
            "--output-fasta", str(directory / "fixed.fa"),
            "--report", str(directory / "fixed.tsv"), "--min-segment-bp", "5"]


class CheckpointTests(unittest.TestCase):
    def test_content_fingerprint_and_corrupt_checkpoint(self):
        args, blocks = planner_args(), make_blocks(5)
        with tempfile.TemporaryDirectory() as tmp, FixCheckpoint(tmp) as checkpoint:
            key = checkpoint.key("plan", "synthetic", 5000, blocks, args)
            checkpoint.save(key, {"value": 1})
            self.assertEqual(checkpoint.load(key), {"value": 1})
            self.assertNotEqual(key, checkpoint.key("plan", "synthetic", 5001, blocks, args))
            for parameter in PLAN_PARAMETERS:
                original = getattr(args, parameter)
                setattr(args, parameter, str(original) + "changed")
                self.assertNotEqual(key, checkpoint.key("plan", "synthetic", 5000, blocks, args))
                setattr(args, parameter, original)
            blocks[0].identity_bp += 1
            self.assertNotEqual(key, checkpoint.key("plan", "synthetic", 5000, blocks, args))
            blocks[0].identity_bp -= 1
            self.assertNotEqual(key, checkpoint.key("plan", "synthetic", 5000, blocks[::-1], args))
            (Path(tmp) / f"{key}.json").write_text('{"broken":')
            with patch("sys.stderr", new_callable=io.StringIO) as log:
                self.assertIsNone(checkpoint.load(key))
                self.assertIn("Ignoring invalid", log.getvalue())

    def test_lock_released_and_resume_is_explicit(self):
        with tempfile.TemporaryDirectory() as tmp:
            with FixCheckpoint(tmp) as checkpoint:
                checkpoint.save("example", {"value": 1})
                with self.assertRaisesRegex(ValueError, "in use"):
                    with FixCheckpoint(tmp):
                        pass
            with FixCheckpoint(tmp) as checkpoint:
                self.assertIsNone(checkpoint.load("example"))
            with FixCheckpoint(tmp, resume=True) as checkpoint:
                self.assertEqual(checkpoint.load("example"), {"value": 1})

    def test_failed_write_does_not_replace_previous_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "output.fa"
            output.write_text("previous complete file\n")
            with self.assertRaises(KeyboardInterrupt):
                with atomic_text(output) as stream:
                    stream.write("partial")
                    raise KeyboardInterrupt
            self.assertEqual(output.read_text(), "previous complete file\n")
            self.assertEqual(list(Path(tmp).glob("*.tmp")), [])

    @unittest.skipIf(os.name == "nt", "POSIX permissions")
    def test_atomic_write_preserves_shared_output_permissions(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "output.fa"
            output.write_text("old")
            output.chmod(0o664)
            with atomic_text(output) as stream:
                stream.write("new")
            self.assertEqual(output.stat().st_mode & 0o777, 0o664)

    def test_runtime_options_are_json_serializable(self):
        # Manifest runs include vars(args) in the provenance JSON.
        args = fix.parse_args(["--output-fasta", "unused.fa", "--report", "unused.tsv",
                               "--checkpoint-dir", "checkpoints", "--resume"])
        json.dumps(vars(args))

    def test_changed_blocks_and_sequence_length_recompute_plan(self):
        args = planner_args()
        blocks = make_blocks(5)
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "assembly.fa"
            fasta.write_text(">synthetic\n" + "A" * 5000 + "\n")
            directory = Path(tmp) / "checkpoint"
            with FixCheckpoint(directory) as checkpoint:
                fix.build_plans(fasta, ["synthetic"], {"synthetic": blocks}, args,
                                checkpoint=checkpoint)
            blocks[0].ref = "changed"
            fasta.write_text(">synthetic\n" + "A" * 6000 + "\n")
            with FixCheckpoint(directory, resume=True) as checkpoint:
                with patch.object(fix, "build_smoothed_split_plan", wraps=fix.build_smoothed_split_plan) as planner:
                    actual = fix.build_plans(fasta, ["synthetic"], {"synthetic": blocks}, args,
                                             checkpoint=checkpoint)
                planner.assert_called_once()
            self.assertEqual(actual, fix.build_plans(fasta, ["synthetic"], {"synthetic": blocks}, args))

    def test_resume_rechecks_guard_and_regenerates_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            args = command(directory) + ["--mode", "comprehensive", "--breakpoint-penalty-bp", "0",
                                         "--min-piece-aligned-bp", "0", "--min-piece-query-frac", "0"]
            with patch("sys.stderr", new_callable=io.StringIO):
                fix.main(args)
            expected = (directory / "fixed.tsv").read_bytes()
            with patch.object(fix, "build_smoothed_split_plan", side_effect=AssertionError("replanned")):
                with patch("sys.stderr", new_callable=io.StringIO) as log:
                    fix.main(args + ["--resume"])
                self.assertIn("Reused completed plan", log.getvalue())
                self.assertEqual((directory / "fixed.tsv").read_bytes(), expected)
                with patch("sys.stderr", new_callable=io.StringIO):
                    fix.main(args + ["--resume", "--max-breakpoints-per-contig", "0"])
            self.assertIn("not_split_too_many_breakpoints", (directory / "fixed.tsv").read_text())
            self.assertEqual(json.loads((directory / "fixed.tsv.checkpoints/status.json").read_text())["state"], "complete")

    def test_all_selection_reuses_orientation_pass(self):
        args = planner_args()
        blocks = make_blocks(10, signatures=1)
        with tempfile.TemporaryDirectory() as tmp:
            with FixCheckpoint(tmp) as checkpoint:
                expected = fix.auto_include_orientation(blocks, args, checkpoint=checkpoint)
            with FixCheckpoint(tmp, resume=True) as checkpoint:
                with patch.object(fix, "segment_blocks_for_auto", side_effect=AssertionError("replanned")):
                    self.assertEqual(fix.auto_include_orientation(blocks, args, checkpoint=checkpoint), expected)

    @unittest.skipIf(os.name == "nt", "POSIX SIGTERM recovery")
    def test_sigterm_and_sigkill_resume_completed_contigs(self):
        # Stop deterministically in contig 2, after contig 1's atomic checkpoint.
        # This models a long planner without relying on timing or large fixtures.
        script = '''
import sys, time
from pathlib import Path
from chromosort import fix_contigs as fix
original = fix.build_smoothed_split_plan
def pause(contig, *args, **kwargs):
    if contig == "contig_12":
        Path(sys.argv[1]).write_text("ready")
        time.sleep(30)
    return original(contig, *args, **kwargs)
fix.build_smoothed_split_plan = pause
fix.main(sys.argv[2:])
'''
        env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
        for force in (False, True):
            with self.subTest(force=force), tempfile.TemporaryDirectory() as tmp:
                directory = Path(tmp)
                marker = directory / "ready"
                process = subprocess.Popen([sys.executable, "-c", script, str(marker), *command(directory)],
                                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
                try:
                    deadline = time.monotonic() + 10
                    while not marker.exists() and process.poll() is None and time.monotonic() < deadline:
                        time.sleep(0.02)
                    self.assertTrue(marker.exists(), "worker did not reach second contig")
                    process.kill() if force else process.terminate()
                    process.communicate(timeout=10)
                    self.assertNotEqual(process.returncode, 0)
                finally:
                    if process.poll() is None:
                        process.kill()
                        process.communicate()
                status_path = directory / "fixed.tsv.checkpoints/status.json"
                status = json.loads(status_path.read_text())
                self.assertEqual(status["state"], "running" if force else "interrupted")
                self.assertFalse((directory / "fixed.tsv").exists())
                result = subprocess.run([sys.executable, "-m", "chromosort.fix_contigs",
                                         *command(directory), "--resume"], env=env,
                                        capture_output=True, text=True, check=True)
                self.assertIn("Reused completed plan: contig_04", result.stderr)
                self.assertNotIn("Reused completed plan: contig_12", result.stderr)
                self.assertEqual(json.loads(status_path.read_text())["state"], "complete")
                baseline = directory / "baseline"
                subprocess.run([sys.executable, "-m", "chromosort.fix_contigs", *command(baseline)],
                               env=env, capture_output=True, check=True)
                for filename in ("fixed.fa", "fixed.tsv", "fixed.fa.agp", "fixed.fa.components.tsv"):
                    self.assertEqual((directory / filename).read_bytes(), (baseline / filename).read_bytes())


if __name__ == "__main__":
    unittest.main()
