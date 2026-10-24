#!/usr/bin/env python3
"""Reproducible planner microbenchmark; no external aligner or biological data.

Time and tracemalloc runs are separate so allocation tracing does not distort
timing. Peak allocations exclude construction of input blocks and include DP,
support tables and output groups. This is not whole-process or whole-CLI RSS.
"""

import argparse
import gc
import json
import platform
import statistics
import sys
import time
import tracemalloc
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]
from chromosort.fix_contigs import segment_blocks_for_auto
from planner_reference import legacy_segment_blocks
from test_fix_planner_scaling import make_blocks, planner_args


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[128, 256, 512, 1024, 2048])
    parser.add_argument("--legacy-max", type=int, default=256)
    parser.add_argument("--memory-max", type=int, default=1024)
    parser.add_argument("--signatures", type=int, default=20,
                        help="Number of reference names; orientation is ignored in this benchmark.")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True)
    options = parser.parse_args()
    if min(options.sizes) <= 0 or options.repeats <= 0 or options.signatures <= 0:
        parser.error("sizes, repeats and signatures must be positive")
    rows = []
    print("planner\tblocks\treferences\tmedian_seconds\tpeak_auxiliary_bytes", flush=True)
    for size in options.sizes:
        blocks, args = make_blocks(size, options.signatures), planner_args()
        for name, planner in (("legacy", legacy_segment_blocks), ("incremental", segment_blocks_for_auto)):
            if name == "legacy" and size > options.legacy_max:
                continue
            timings = []
            for _ in range(options.repeats):
                gc.collect()
                began = time.perf_counter()
                groups = planner(blocks, args, False)
                timings.append(time.perf_counter() - began)
                del groups
            peak = None
            if size <= options.memory_max:
                gc.collect()
                tracemalloc.start()
                groups = planner(blocks, args, False)
                peak = tracemalloc.get_traced_memory()[1]
                tracemalloc.stop()
                del groups
            row = dict(planner=name, blocks=size, references=options.signatures,
                       median_seconds=statistics.median(timings), seconds=timings,
                       peak_auxiliary_bytes=peak)
            rows.append(row)
            print(f"{name}\t{size}\t{options.signatures}\t{row['median_seconds']:.6f}\t{peak}", flush=True)
            options.output.parent.mkdir(parents=True, exist_ok=True)
            options.output.write_text(json.dumps({
                "python": sys.version, "platform": platform.platform(),
                "seed": 42, "include_orientation": False, "repeats": options.repeats,
                "scope": "planner only; timings without tracing; peak traced allocations excluding input construction",
                "rows": rows,
            }, indent=2) + "\n")


if __name__ == "__main__":
    main()
