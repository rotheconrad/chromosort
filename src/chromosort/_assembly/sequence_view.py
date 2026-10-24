"""Bounded, independent node sequence inspection and optional MAFFT alignment.

Native intervals always refer to the stored forward strand, before orientation.
Selected graph nodes need not be homologous; alignment does not establish that.
"""
import os
import shutil
import signal
import subprocess
from functools import lru_cache
from . import indexed
from .gfa import fail, reverse_complement

MAX_ROWS = 20
MAX_BASES = 2000
MAX_TOTAL = 20000
LIMITATIONS = [
    'Rows are independent node sequences, not graph walks or overlap-aware path sequences.',
    'Alignment does not establish homology, sample identity, or biological support.',
    'Intervals are zero-based, half-open native node coordinates; reverse complement is applied after cropping.',
    'At most 20 rows, 2000 bases per row and 20000 total bases; cropped alignments may omit biologically important context.',
]


def _integer(value, name):
    if type(value) is not int or not 0 <= value <= 10**15:
        fail('invalid_argument', name + ' must be a nonnegative integer at most 10^15')
    return value


def _validate(selections, align):
    if type(align) is not bool:
        fail('invalid_argument', 'align must be a boolean')
    if not isinstance(selections, list) or not 1 <= len(selections) <= MAX_ROWS:
        fail('limit_exceeded', 'Select between 1 and 20 node sequences')
    result = []
    for item in selections:
        if not isinstance(item, dict) or 'segment' not in item or set(item) - {'segment', 'orientation', 'start', 'end'}:
            fail('invalid_argument', 'Each selection requires segment and optional orientation, start, end')
        segment = item['segment']
        if not isinstance(segment, str) or not segment or len(segment) > 256 or any(ord(c) < 32 for c in segment):
            fail('invalid_argument', 'Invalid segment identifier')
        try:
            segment.encode('utf-8')
        except UnicodeError:
            fail('invalid_argument', 'Segment identifier must contain valid Unicode')
        orientation = item.get('orientation', '+')
        if orientation not in ('+', '-'):
            fail('invalid_argument', 'orientation must be + or -')
        start = _integer(item.get('start', 0), 'start')
        end = _integer(item['end'], 'end') if 'end' in item else None
        if end is not None and (end <= start or end - start > MAX_BASES):
            fail('limit_exceeded', 'Each interval must contain 1 to 2000 bases')
        result.append((segment, orientation, start, end))
    return result


@lru_cache(maxsize=4)
def _version(executable):
    try:
        result = subprocess.run([executable, "--version"], capture_output=True, text=True, timeout=3)
        return (result.stdout or result.stderr).strip()[:120]
    except (OSError, subprocess.SubprocessError):
        return "version unavailable"


def _mafft(sequences):
    executable = shutil.which('mafft')
    if not executable:
        fail('aligner_unavailable', 'MAFFT is not installed. Sequence inspection remains available; install MAFFT to align rows.')
    fasta = ''.join('>row_' + str(i) + '\n' + seq + '\n' for i, seq in enumerate(sequences))
    try:
        process = subprocess.Popen([executable, '--auto', '--thread', '1', '--inputorder', '--preservecase', '--quiet', '-'],
                                   stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                   text=True, start_new_session=True)
    except OSError:
        fail('aligner_unavailable', 'MAFFT could not be started; sequence inspection remains available')
    try:
        output, _ = process.communicate(fasta, timeout=15)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        process.communicate()
        fail('alignment_timeout', 'Alignment exceeded 15 seconds; use fewer or shorter intervals')
    if process.returncode:
        fail('alignment_failed', 'MAFFT failed; sequence inspection remains available')
    rows, current = {}, None
    for line in output.splitlines():
        if line.startswith('>'):
            current = line[1:].strip()
            if current in rows:
                fail('alignment_failed', 'Aligner returned duplicate row identifiers')
            rows[current] = ''
        elif line.strip():
            if current is None:
                fail('alignment_failed', 'Aligner returned malformed FASTA')
            rows[current] += line.strip().upper()
    expected = ['row_' + str(i) for i in range(len(sequences))]
    if set(rows) != set(expected):
        fail('alignment_failed', 'Aligner changed row identities')
    result = [rows[key] for key in expected]
    if len(set(map(len, result))) != 1 or len(result[0]) > sum(map(len, sequences)) or any(row.replace('-', '') != seq for row, seq in zip(result, sequences)):
        fail('alignment_failed', 'Aligner output failed sequence preservation validation')
    return result, _version(executable)


def query(row, selections, align=False, *, graph=None, index_path=None):
    """Receive the immutable source row and exactly one inline graph or index path."""
    selections = _validate(selections, align)
    rows, total = [], 0

    def append(segment, orientation, start, end, length, available, fetch):
        nonlocal total
        if length is not None and start >= length:
            fail('invalid_argument', 'Start lies outside the node sequence', segment=segment)
        stop = min(length, start + MAX_BASES) if end is None and length is not None else end
        if stop is not None and length is not None and stop > length:
            fail('invalid_argument', 'End lies outside the node sequence', segment=segment)
        sequence = None
        if available:
            if stop is None or stop <= start:
                fail('invalid_argument', 'Sequence interval is empty')
            total += stop - start
            if total > MAX_TOTAL:
                fail('limit_exceeded', 'Selected intervals exceed 20000 total bases')
            sequence = fetch(start, stop - start)
            if len(sequence) != stop - start:
                fail('storage_error', 'Stored sequence length disagrees with source metadata')
            if orientation == '-':
                sequence = reverse_complement(sequence)
        rows.append({'segment': segment, 'orientation': orientation, 'start': start, 'end': stop,
                     'node_length': length, 'cropped': length is not None and (start != 0 or stop != length),
                     'status': 'available' if available else 'sequence_unavailable', 'sequence': sequence,
                     'aligned_sequence': None})

    if index_path is not None:
        with indexed.connect(index_path) as db:
            for segment, orientation, start, end in selections:
                # SQL computes length and interval before any sequence enters Python.
                item = db.execute('SELECT length, sequence IS NOT NULL AS available, length(sequence) AS sequence_length FROM segments WHERE name=?', (segment,)).fetchone()
                if item is None:
                    fail('not_found', 'Selected node does not exist', segment=segment)
                if item['available'] and item['sequence_length'] != item['length']:
                    fail('storage_error', 'Stored sequence length disagrees with source metadata')
                append(segment, orientation, start, end, item['length'], item['available'],
                       lambda first, count: db.execute('SELECT substr(sequence,?,?) FROM segments WHERE name=?', (first + 1, count, segment)).fetchone()[0])
    elif graph is not None:
        for segment, orientation, start, end in selections:
            item = graph['segments'].get(segment)
            if item is None:
                fail('not_found', 'Selected node does not exist', segment=segment)
            append(segment, orientation, start, end, item['length'], item['sequence'] is not None,
                   lambda first, count: item['sequence'][first:first + count])
    else:
        fail('storage_error', 'Source storage is unavailable')
    return {'source_id': row['id'], 'source_revision': row['revision'], **align_rows(rows, total, align)}


def align_rows(rows, total, align):
    """Align validated bounded rows without altering their native identities."""
    method, status, columns, aligner_version = 'unaligned', 'inspected', None, None
    if align:
        if any(item['sequence'] is None for item in rows):
            fail('sequence_unavailable', 'Alignment requires sequence for every selected node; inspect rows to locate missing sequences')
        sequences = [item['sequence'] for item in rows]
        if len(rows) > 1:
            aligned, aligner_version = _mafft(sequences)
        else:
            aligned = sequences
        method, status = ('mafft_auto', 'aligned') if len(rows) > 1 else ('single_sequence', 'inspected')
        columns = len(aligned[0])
        for item, sequence in zip(rows, aligned):
            item['aligned_sequence'] = sequence
    fasta = ''.join('>row_' + str(i + 1) + ' segment=' + item['segment'] + ' orientation=' + item['orientation'] +
                    ' native=[' + str(item['start']) + ',' + str(item['end']) + ')\n' +
                    (item['aligned_sequence'] if align else item['sequence']) + '\n'
                    for i, item in enumerate(rows) if item['sequence'] is not None)
    return {'rows': rows, 'method': method,
            'status': status, 'alignment_columns': columns, 'aligner_version': aligner_version, 'total_bases': total, 'fasta': fasta,
            'coordinate_system': 'zero_based_half_open_native_node', 'limitations': LIMITATIONS,
            'limits': {'rows': MAX_ROWS, 'bases_per_row': MAX_BASES, 'total_bases': MAX_TOTAL}}
