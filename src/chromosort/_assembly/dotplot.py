"""Bounded pairwise alignment of immutable native contig intervals.

Mappings are evidence from minimap2, not validated joins or an exhaustive repeat search.
"""
import os
import re
import shutil
import signal
import subprocess
import tempfile
import time
from pathlib import Path

from . import indexed
from .gfa import fail
from .sequence_view import _integer, _version

MAX_ROWS = 6
MAX_BASES = 250000
MAX_TOTAL = 1000000
MAX_OUTPUT = 4000000
MAX_SECONDS = 20
MAX_BLOCKS = 10000
LIMITATIONS = [
    'Independent native contig intervals are aligned pairwise; graph connectivity is not required or inferred.',
    'Minimap2 asm5 is a heuristic assembly alignment, not an exhaustive repeat search; no alignment does not establish absence of shared sequence.',
    'Identity is matching bases divided by alignment block length, not whole-contig identity.',
    'Coordinates are zero-based half-open native forward coordinates; minus-strand blocks run in reverse query orientation.',
    'Alignment does not establish homology, biological copy identity, scaffolding validity, or the reason a separate pipeline retained a contig.',
]


def _selections(selections):
    if not isinstance(selections, list) or not 2 <= len(selections) <= MAX_ROWS:
        fail('limit_exceeded', 'Select between 2 and 6 contig intervals')
    result = []
    for item in selections:
        if not isinstance(item, dict) or 'segment' not in item or set(item) - {'segment', 'start', 'end'}:
            fail('invalid_argument', 'Each selection requires segment and optional native start and end')
        segment = item['segment']
        if not isinstance(segment, str) or not segment or len(segment) > 256 or any(ord(c) < 32 for c in segment):
            fail('invalid_argument', 'Invalid segment identifier')
        try:
            segment.encode('utf-8')
        except UnicodeError:
            fail('invalid_argument', 'Segment identifier must contain valid Unicode')
        start = _integer(item.get('start', 0), 'start')
        end = _integer(item['end'], 'end') if 'end' in item else None
        if end is not None and not 1 <= end - start <= MAX_BASES:
            fail('limit_exceeded', 'Each interval must contain 1 to 250000 bases')
        result.append((segment, start, end))
    return result


def _fetch(selections, graph, index_path):
    rows, sequences, total = [], [], 0

    def append(segment, start, end, length, available, fetch):
        nonlocal total
        if not available:
            fail('sequence_unavailable', 'Every dotplot row requires stored sequence', segment=segment)
        stop = length if end is None else end
        if length is None or start >= length or stop > length:
            fail('invalid_argument', 'Interval lies outside the node sequence', segment=segment)
        if not 1 <= stop - start <= MAX_BASES:
            fail('limit_exceeded', 'Choose an interval of 1 to 250000 bases', segment=segment)
        total += stop - start
        if total > MAX_TOTAL:
            fail('limit_exceeded', 'Selected intervals exceed 1000000 total bases')
        if any(r['segment'] == segment and r['start'] == start and r['end'] == stop for r in rows):
            fail('invalid_argument', 'Duplicate selected interval')
        sequence = fetch(start, stop - start)
        if len(sequence) != stop - start:
            fail('storage_error', 'Stored sequence length disagrees with source metadata')
        rows.append({'index': len(rows), 'segment': segment, 'start': start, 'end': stop,
                     'node_length': length, 'cropped': start != 0 or stop != length})
        sequences.append(sequence)

    if index_path is not None:
        with indexed.connect(index_path) as db:
            for segment, start, end in selections:
                item = db.execute('SELECT length, sequence IS NOT NULL AS available, length(sequence) AS actual_length FROM segments WHERE name=?', (segment,)).fetchone()
                if item is None:
                    fail('not_found', 'Selected node does not exist', segment=segment)
                if item['available'] and item['actual_length'] != item['length']:
                    fail('storage_error', 'Stored sequence length disagrees with source metadata')
                append(segment, start, end, item['length'], item['available'],
                       lambda first, count: db.execute('SELECT substr(sequence,?,?) FROM segments WHERE name=?', (first + 1, count, segment)).fetchone()[0])
    elif graph is not None:
        for segment, start, end in selections:
            item = graph['segments'].get(segment)
            if item is None:
                fail('not_found', 'Selected node does not exist', segment=segment)
            if item['sequence'] is not None and len(item['sequence']) != item['length']:
                fail('storage_error', 'Stored sequence length disagrees with source metadata')
            append(segment, start, end, item['length'], item['sequence'] is not None,
                   lambda first, count: item['sequence'][first:first + count])
    else:
        fail('storage_error', 'Source storage is unavailable')
    return rows, sequences, total


def _run(command, output_path, error_path, deadline, remaining):
    with open(output_path, 'wb') as output, open(error_path, 'wb') as errors:
        try:
            process = subprocess.Popen(command, stdout=output, stderr=errors, start_new_session=True)
        except OSError:
            fail('aligner_unavailable', 'Minimap2 could not be started')
        problem = None
        while True:
            finished = process.poll() is not None
            if time.monotonic() >= deadline:
                problem = ('alignment_timeout', 'Dotplot exceeded 20 seconds; choose fewer or shorter intervals')
            elif os.fstat(output.fileno()).st_size + os.fstat(errors.fileno()).st_size > remaining:
                problem = ('limit_exceeded', 'Dotplot output exceeds 4 MB; choose shorter intervals')
            if problem or finished:
                break
            time.sleep(.02)
        if problem:
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            process.wait()
            fail(*problem)
        if process.returncode:
            fail('alignment_failed', 'Minimap2 failed for the selected intervals')
    return Path(output_path).read_text(), os.path.getsize(output_path) + os.path.getsize(error_path)


def _parse(output, query, target):
    blocks = []
    for line in output.splitlines():
        fields = line.split('\t')
        try:
            if len(fields) < 12 or fields[0] != 'row_' + str(query['index']) or fields[5] != 'row_' + str(target['index']):
                raise ValueError()
            qlen, qs, qe, tlen, ts, te, matches, length, mapq = [int(fields[i]) for i in (1, 2, 3, 6, 7, 8, 9, 10, 11)]
            if (qlen != query['end'] - query['start'] or tlen != target['end'] - target['start'] or
                    not 0 <= qs < qe <= qlen or not 0 <= ts < te <= tlen or fields[4] not in ('+', '-') or
                    not 0 <= matches <= length or length <= 0 or not 0 <= mapq <= 255):
                raise ValueError()
        except (ValueError, IndexError):
            fail('alignment_failed', 'Minimap2 returned invalid mapping coordinates')
        cigar = next((f[5:] for f in fields[12:] if f.startswith('cg:Z:')), None)
        if cigar is not None:
            operations = re.findall(r'([1-9][0-9]*)([MID=X])', cigar)
            try:
                valid = (''.join(count + op for count, op in operations) == cigar and bool(operations)
                         and sum(int(count) for count, op in operations if op in 'MI=X') == qe - qs
                         and sum(int(count) for count, op in operations if op in 'MD=X') == te - ts)
            except ValueError:
                valid = False
            if not valid:
                fail('alignment_failed', 'Minimap2 CIGAR does not match native alignment extents')
        blocks.append({'query_start': qs + query['start'], 'query_end': qe + query['start'],
                       'target_start': ts + target['start'], 'target_end': te + target['start'],
                       'strand': fields[4], 'matches': matches, 'alignment_length': length,
                       'identity': matches / length, 'mapq': mapq, 'cigar': cigar})
        if len(blocks) > MAX_BLOCKS:
            fail('limit_exceeded', 'Dotplot exceeds 10000 alignment blocks')
    return blocks


def query(row, selections, *, graph=None, index_path=None):
    rows, sequences, total = _fetch(_selections(selections), graph, index_path)
    return {'source_id': row['id'], 'source_revision': row['revision'], **align_rows(rows, sequences, total)}


def align_rows(rows, sequences, total):
    """Align already validated and bounded native rows using opaque row indices."""
    executable = shutil.which('minimap2')
    if not executable:
        fail('aligner_unavailable', 'Install minimap2 to compute sequence dotplots')
    pairs, remaining = [], MAX_OUTPUT
    deadline = time.monotonic() + MAX_SECONDS
    with tempfile.TemporaryDirectory(prefix='panspy-dotplot-') as temporary:
        paths = []
        for index, sequence in enumerate(sequences):
            path = Path(temporary) / ('row_' + str(index) + '.fa')
            path.write_text('>row_' + str(index) + '\n' + sequence + '\n')
            paths.append(str(path))
        for qi in range(1, len(rows)):
            for ti in range(qi):
                output, used = _run([executable, '-x', 'asm5', '-c', '--eqx', '-t', '1', paths[ti], paths[qi]],
                                    Path(temporary) / 'out.paf', Path(temporary) / 'error.txt', deadline, remaining)
                remaining -= used
                blocks = _parse(output, rows[qi], rows[ti])
                pairs.append({'query_index': qi, 'target_index': ti, 'blocks': blocks,
                              'status': 'mapped' if blocks else 'no_alignment'})
    return {'rows': rows, 'pairs': pairs,
            'method': 'minimap2_asm5', 'aligner_version': _version(executable), 'total_bases': total,
            'coordinate_system': 'zero_based_half_open_native_node', 'limitations': LIMITATIONS,
            'limits': {'rows': MAX_ROWS, 'bases_per_row': MAX_BASES, 'total_bases': MAX_TOTAL,
                       'seconds': MAX_SECONDS, 'output_bytes': MAX_OUTPUT}}
