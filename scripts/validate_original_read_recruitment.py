#!/usr/bin/env python3
"""Opt-in replay of PI227687 exact-flank recruitment using the production scanner.

The historical manifest supplies two 25-base anchors and contributor names.
Normal mode verifies the original compressed FASTQ hash. --subset-replay is a
separate regression check on a previously recruited subset, never a whole-input
validation. Input files are read-only; output directories must not exist.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from chromosort.investigation_recruit import scan_fastq


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', required=True, help='Historical recruitment manifest containing anchors and contributor names')
    parser.add_argument('--fastq', help='Original FASTQ; defaults to manifest input_path')
    parser.add_argument('--output', required=True, help='New result directory (never overwritten)')
    parser.add_argument('--subset-replay', action='store_true', help='Explicitly validate a supplied subset, not the original complete FASTQ')
    args = parser.parse_args(argv)
    manifest_path = Path(args.manifest).resolve()
    raw = manifest_path.read_bytes()
    manifest = json.loads(raw)
    provenance = manifest['provenance']
    fastq = Path(args.fastq or provenance['input_path']).resolve()
    output = Path(args.output).resolve()
    if output.exists():
        raise FileExistsError(str(output))
    output.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix='.validate-recruit-', dir=output.parent) as temporary:
        stage = Path(temporary) / 'results'
        stage.mkdir()
        result = scan_fastq(fastq, stage / 'reads.fastq',
            anchors=[provenance['left_anchor'], provenance['right_anchor']],
            names=list(provenance.get('contribution_membership', {})),
            initial_sha=None if args.subset_replay else provenance['input_sha256'],
            progress=lambda value: print(value, file=sys.stderr, flush=True))
        result.update(schema='chromosort-original-read-recruitment-validation-v1',
            input_path=str(fastq), input_bytes=fastq.stat().st_size,
            validation_scope='previously_recruited_subset_only' if args.subset_replay else 'complete_original_fastq',
            elapsed_seconds=time.monotonic() - start,
            original_manifest_sha256=hashlib.sha256(raw).hexdigest(),
            source_module_sha256=hashlib.sha256((Path(__file__).resolve().parents[1] / 'src/chromosort/investigation_recruit.py').read_bytes()).hexdigest(),
            python=sys.version, method='exact_either_25bp_flank_both_orientations_or_construction_name_v1',
            limitations=['Recruitment is not whole-genome coverage, a genotype, or proof of unique origin.'])
        result['matches_historical_read_bytes'] = result['reads_sha256'] == manifest['reads_sha256']
        result['matches_historical_count'] = result['retrieved_records'] == provenance['retrieved_records']
        result['status'] = 'passed' if result['matches_historical_read_bytes'] and result['matches_historical_count'] else 'failed'
        (stage / 'scan-receipt.json').write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
        (stage / 'read_names.txt').write_text(''.join(name + '\n' for name in result['read_names']))
        output.mkdir()
        try:
            os.replace(stage, output)
        except BaseException:
            output.rmdir()
            raise
    print(json.dumps({key: value for key, value in result.items() if key != 'read_names'}, indent=2))
    return 0 if result['status'] == 'passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
