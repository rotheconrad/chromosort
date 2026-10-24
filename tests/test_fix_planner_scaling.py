"""Differential decisions, floating-point ties, and bounded working memory."""

import io
import random
import sys
import tracemalloc
import unittest
from dataclasses import asdict
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from chromosort import fix_contigs as fix
from planner_reference import legacy_segment_blocks


def planner_args():
    return fix.parse_args(["--output-fasta", "unused.fa", "--report", "unused.tsv"])


def make_blocks(size, signatures=20, seed=42):
    rng = random.Random(seed)
    return [fix.QueryBlock(
        contig="synthetic", ref=f"chr{i % signatures}", ref_start=i * 1000,
        ref_end=i * 1000 + 900, query_start=i * 1000, query_end=i * 1000 + 900,
        orientation="-" if (i // signatures) % 2 else "+", aligned_bp=900,
        identity_bp=900 * rng.uniform(90, 100), segment_count=1,
    ) for i in range(size)]


class PlannerEquivalenceTests(unittest.TestCase):
    def assert_equivalent(self, blocks, args, orientation):
        actual = fix.segment_blocks_for_auto(blocks, args, orientation)
        expected = legacy_segment_blocks(blocks, args, orientation)
        # Exact equality: boundaries, dominant signatures, floats and summaries.
        self.assertEqual([asdict(g) for g in actual], [asdict(g) for g in expected])
        self.assertEqual(fix.auto_plan_score(blocks, actual, args, orientation),
                         fix.auto_plan_score(blocks, expected, args, orientation))

    def test_randomized_and_adversarial_float_intervals(self):
        rng = random.Random(1024)
        args = planner_args()
        for case in range(120):
            size = rng.randrange(0, 30)
            blocks = make_blocks(size, rng.randrange(1, 8), case)
            for block in blocks:
                block.identity_bp = rng.choice([
                    0.0, 100.0, 200.0, 99.99, 100.01, 1e-10, 1e16,
                    rng.uniform(1, 10000),
                ])
                block.ref = f"chr{rng.randrange(5)}"
                block.orientation = rng.choice(["+", "-"])
            args.breakpoint_penalty_bp = rng.choice([0.0, 1.0, 2.0, 99.99, 1e-10, 1e14])
            for orientation in (False, True):
                with self.subTest(case=case, orientation=orientation):
                    self.assert_equivalent(blocks, args, orientation)

    def test_equal_cost_and_signature_ties(self):
        args = planner_args()
        for refs in (("a", "b", "a"), ("a", "b", "b", "a"), ("a",) * 8):
            blocks = make_blocks(len(refs))
            for block, ref in zip(blocks, refs):
                block.ref, block.identity_bp = ref, 100.0
            for penalty in (0.0, 1.0, 2.0, 3.0):
                args.breakpoint_penalty_bp = penalty
                self.assert_equivalent(blocks, args, True)

    def test_complete_plans_match_in_every_mode(self):
        args = planner_args()
        args.min_piece_aligned_bp = 0
        args.min_piece_query_frac = 0
        args.complex_inversion_min_piece_aligned_bp = 0
        for mode in fix.MODE_CHOICES:
            args.mode = mode
            for seed in range(20):
                blocks = make_blocks(18, 1 if seed % 2 else 4, seed)
                args.breakpoint_penalty_bp = seed * 170.1
                planner = fix.build_split_plan if mode == "sensitive" else fix.build_smoothed_split_plan
                actual = planner("synthetic", 18000, blocks, args)
                with patch.object(fix, "segment_blocks_for_auto", legacy_segment_blocks):
                    expected = planner("synthetic", 18000, blocks, args)
                self.assertEqual(asdict(actual), asdict(expected))

    def test_progress_inside_a_single_contig(self):
        stream = io.StringIO()
        progress = fix.ProgressLogger(stream, interval_seconds=0)
        fix.segment_blocks_for_auto(make_blocks(160), planner_args(), True, progress)
        log = stream.getvalue()
        self.assertIn("synthetic (reference/orientation)", log)
        self.assertIn("4,096/12,880 transitions", log)
        self.assertIn("12,880 transitions, elapsed", log)

    def test_auxiliary_memory_scales_linearly(self):
        peaks = []
        for size in (160, 320):
            blocks, args = make_blocks(size), planner_args()
            tracemalloc.start()
            fix.segment_blocks_for_auto(blocks, args, True)
            peaks.append(tracemalloc.get_traced_memory()[1])
            tracemalloc.stop()
        # The old interval cache grows ~4x. Allow headroom for allocator noise.
        self.assertLess(peaks[1], peaks[0] * 3)
        self.assertLess(peaks[1], 320 * 1500)


if __name__ == "__main__":
    unittest.main()
