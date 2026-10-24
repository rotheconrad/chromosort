"""Bounded, source-bound Chromosort mapping evidence. Never changes source graphs."""
from contextlib import closing, nullcontext
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import sqlite3
import tempfile
from . import indexed
from .gfa import fail, bounded_text

MAX_FILE_BYTES = 512 * 1024 * 1024
MAX_ROWS = 1000000
MAX_NODES = 200000
MAX_REFERENCES = 2000
MAX_FASTA_BYTES = 20 * 1024**3
MAX_LINE_BYTES = 65536
LIMITATIONS = [
    'Mapping blocks are reported PAF extents, not base-level alignments or validated scaffold joins.',
    'Chromosort decisions are processing outcomes, not assessments of biological sequence quality.',
    'A reference-region query can include contigs outside the selected graph component; it adds no graph edges.',
    'The source binding verifies reconstructed GFA FASTA bytes against the recorded source.fa checksum; it does not revalidate remote files.',
    'Absence of reported alternative blocks does not prove unique placement.',
]


def _path(project, source_id):
    return Path(project) / 'reference-evidence' / (source_id + '.sqlite3')


def _text(value, name):
    bounded_text(value, name, 4096)
    if not value or any(ord(c) < 32 for c in value):
        fail('invalid_argument', name + ' must be nonempty and contain no controls')
    return value


def _integer(value, name, minimum=0, maximum=10**15):
    if type(value) is not int or not minimum <= value <= maximum:
        fail('invalid_argument', name + ' is outside supported bounds')
    return value


def _lines(path, provenance):
    """Hash the exact bounded stream parsed; reject mutation during import."""
    before = path.stat()
    if not path.is_file() or before.st_size > MAX_FILE_BYTES:
        fail('limit_exceeded', 'Reference evidence file exceeds import budget', file=path.name)
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        total = 0
        for n in range(MAX_ROWS + 2):
            raw = stream.readline(MAX_LINE_BYTES + 1)
            if not raw:
                break
            total += len(raw)
            if len(raw) > MAX_LINE_BYTES or total > MAX_FILE_BYTES or n > MAX_ROWS:
                fail('limit_exceeded', 'Reference evidence rows exceed import budget', file=path.name)
            digest.update(raw)
            try:
                yield raw.decode('utf-8')
            except UnicodeError:
                fail('invalid_argument', 'Reference evidence must be UTF-8', file=path.name)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
        fail('conflict', 'Reference evidence changed during import', file=path.name)
    provenance[path.name] = {'sha256': digest.hexdigest(), 'bytes': total}


def prepare(project, row, directory, *, graph=None, index_path=None):
    if row['mode'] != 'assembly':
        fail('unsupported_capability', 'Chromosort reference evidence currently supports assembly sources')
    folder = Path(_text(directory, 'directory')).expanduser().resolve()
    output = _path(project, row['id'])
    output.parent.mkdir(parents=True, exist_ok=True)
    provenance = {}
    temporary = None
    try:
        expected = []
        for line in _lines(folder / 'sha256.txt', provenance):
            parts = line.strip().split(maxsplit=1)
            if len(parts) == 2 and Path(parts[1].lstrip('*')).name == 'source.fa':
                if not re.fullmatch('[0-9a-fA-F]{64}', parts[0]):
                    fail('invalid_argument', 'Invalid source.fa checksum')
                expected.append(parts[0].lower())
        if len(expected) != 1:
            fail('invalid_argument', 'sha256.txt must contain exactly one source.fa checksum')
        fd, temporary = tempfile.mkstemp(prefix='reference-', suffix='.sqlite3', dir=output.parent)
        os.close(fd)
        with closing(sqlite3.connect(temporary)) as db, db:
            db.executescript('''
                CREATE TABLE meta (key TEXT PRIMARY KEY,value TEXT);
                CREATE TABLE nodes (name TEXT PRIMARY KEY,length INTEGER,component TEXT,assignment TEXT);
                CREATE TABLE refs (name TEXT PRIMARY KEY,length INTEGER);
                CREATE TABLE blocks (id INTEGER PRIMARY KEY,segment TEXT,query_start INTEGER,query_end INTEGER,
                    reference TEXT,reference_length INTEGER,target_start INTEGER,target_end INTEGER,strand TEXT,
                    mapq INTEGER,matches INTEGER,alignment_length INTEGER,has_base_alignment INTEGER);
                CREATE INDEX blocks_node ON blocks(segment);
                CREATE INDEX blocks_region ON blocks(reference,target_start,target_end);
            ''')
            digest = hashlib.sha256()
            total = 0
            with indexed.connect(index_path) if index_path is not None else nullcontext(None) as source:
                nodes = source.execute('SELECT n,name,length,component,sequence IS NOT NULL AS available FROM segments ORDER BY n') if source else (
                    {'name': name, 'length': value['length'], 'component': None, 'available': value['sequence'] is not None}
                    for name, value in graph['segments'].items())
                for i, node in enumerate(nodes):
                    if i >= MAX_NODES or not node['available']:
                        fail('limit_exceeded', 'Reference binding requires bounded sequence-bearing segments')
                    name, length = node['name'], node['length']
                    total += length + len(name.encode()) + 3
                    if total > MAX_FASTA_BYTES:
                        fail('limit_exceeded', 'Reconstructed FASTA exceeds import budget')
                    digest.update(('>' + name + '\n').encode())
                    if source:
                        for offset in range(0, length, 1024 * 1024):
                            sequence = source.execute('SELECT substr(sequence,?,?) FROM segments WHERE n=?', (offset + 1, 1024 * 1024, node['n'])).fetchone()[0]
                            digest.update(sequence.encode())
                    else:
                        digest.update(graph['segments'][name]['sequence'].encode())
                    digest.update(b'\n')
                    db.execute('INSERT INTO nodes VALUES (?,?,?,NULL)', (name, length, str(node['component']) if node['component'] is not None else None))
            if digest.hexdigest() != expected[0]:
                fail('source_mismatch', 'GFA-derived FASTA does not match the recorded Chromosort source.fa checksum')
            assignments = csv.DictReader(_lines(folder / 'sorted.contig_assignments.tsv', provenance), delimiter='\t')
            if not {'contig', 'length', 'status', 'kept', 'assigned_ref'} <= set(assignments.fieldnames or []):
                fail('invalid_argument', 'Missing required Chromosort assignment columns')
            seen = set()
            for item in assignments:
                name = item['contig']
                match = db.execute('SELECT length FROM nodes WHERE name=?', (name,)).fetchone()
                if not match or name in seen or item['length'] != str(match[0]) or None in item:
                    fail('source_mismatch', 'Assignment identifiers or lengths differ from source')
                seen.add(name)
                payload = json.dumps(item)
                if len(payload.encode()) > 8192:
                    fail('limit_exceeded', 'Assignment record exceeds evidence budget')
                db.execute('UPDATE nodes SET assignment=? WHERE name=?', (payload, name))
            if len(seen) != db.execute('SELECT count(*) FROM nodes').fetchone()[0]:
                fail('source_mismatch', 'Assignment table does not cover the complete source')
            count = 0
            reference_count = 0
            for line in _lines(folder / 'before.paf', provenance):
                fields = line.rstrip('\r\n').split('\t')
                if len(fields) < 12 or fields[4] not in ('+', '-'):
                    fail('invalid_argument', 'Invalid PAF record')
                try:
                    qlen, qs, qe, tlen, ts, te, matches, alen, mapq = [int(fields[i]) for i in (1, 2, 3, 6, 7, 8, 9, 10, 11)]
                except ValueError:
                    fail('invalid_argument', 'Invalid PAF numeric field')
                name, ref = fields[0], _text(fields[5], 'reference')
                node = db.execute('SELECT length FROM nodes WHERE name=?', (name,)).fetchone()
                if not node or node[0] != qlen:
                    fail('source_mismatch', 'PAF query name or length differs from source', segment=name)
                if not (0 <= qs < qe <= qlen <= 10**15 and 0 <= ts < te <= tlen <= 10**15 and 0 <= matches <= alen <= 10**15 and 0 <= mapq <= 255):
                    fail('invalid_argument', 'Invalid PAF coordinate or count bounds')
                previous = db.execute('SELECT length FROM refs WHERE name=?', (ref,)).fetchone()
                if previous and previous[0] != tlen:
                    fail('invalid_argument', 'Inconsistent reference lengths in PAF')
                if not previous:
                    reference_count += 1
                    if reference_count > MAX_REFERENCES:
                        fail('limit_exceeded', 'Reference catalog exceeds evidence budget')
                db.execute('INSERT OR IGNORE INTO refs VALUES (?,?)', (ref, tlen))
                db.execute('INSERT INTO blocks VALUES (NULL,?,?,?,?,?,?,?,?,?,?,?,?)', (name, qs, qe, ref, tlen, ts, te, fields[4], mapq, matches, alen, int(any(f.startswith(('cg:Z:', 'cs:Z:')) for f in fields[12:]))))
                count += 1
                if count > MAX_ROWS:
                    fail('limit_exceeded', 'PAF row budget exceeded')
            if (folder / 'sorted.run_summary.txt').stat().st_size > 65536:
                fail('limit_exceeded', 'Run summary exceeds text budget')
            summary = ''.join(_lines(folder / 'sorted.run_summary.txt', provenance))
            if len(summary) > 65536:
                fail('limit_exceeded', 'Run summary exceeds text budget')
            meta = {'source_id': row['id'], 'source_revision': row['revision'], 'format_version': 1,
                    'fasta_sha256': expected[0], 'files': provenance, 'directory': str(folder),
                    'run_summary': summary, 'block_count': count, 'segment_count': len(seen)}
            db.execute('INSERT INTO meta VALUES (?,?)', ('provenance', json.dumps(meta)))
        os.replace(temporary, output)
        temporary = None
        return query(project, row, [])
    except (OSError, UnicodeError, csv.Error) as error:
        fail('invalid_argument', 'Unable to read reference evidence directory', reason=type(error).__name__)
    finally:
        if temporary is not None:
            Path(temporary).unlink(missing_ok=True)


def query(project, row, node_ids, region=None, limit=500):
    if not isinstance(node_ids, list) or len(node_ids) > 20:
        fail('limit_exceeded', 'Select at most 20 segments for reference evidence')
    selected = list(dict.fromkeys(_text(n, 'node_id') for n in node_ids))
    _integer(limit, 'limit', 1, 1000)
    if region is not None:
        if not isinstance(region, dict) or set(region) != {'reference', 'start', 'end'}:
            fail('invalid_argument', 'region requires reference, start and end')
        _text(region['reference'], 'reference')
        _integer(region['start'], 'start')
        _integer(region['end'], 'end')
        if region['start'] >= region['end']:
            fail('invalid_argument', 'Reference region must be nonempty')
    base = {'source_id': row['id'], 'source_revision': row['revision'], 'nodes': [], 'blocks': [],
            'references': [], 'truncated': False, 'coordinate_system': '0-based half-open', 'limitations': LIMITATIONS}
    path = _path(project, row['id'])
    if not path.is_file():
        return {**base, 'status': 'not_prepared'}
    with indexed.connect(path) as db:
        provenance = json.loads(db.execute("SELECT value FROM meta WHERE key='provenance'").fetchone()[0])
        if provenance['source_revision'] != row['revision']:
            return {**base, 'status': 'stale', 'reason': 'Source revision differs from prepared reference evidence'}
        for name in selected:
            if db.execute('SELECT 1 FROM nodes WHERE name=?', (name,)).fetchone() is None:
                fail('not_found', 'Selected source segment does not exist', segment=name)
        clauses, params = [], []
        if region:
            ref = db.execute('SELECT length FROM refs WHERE name=?', (region['reference'],)).fetchone()
            if ref is None or region['end'] > ref[0]:
                fail('invalid_argument', 'Reference region is outside the indexed reference')
            clauses.append('(reference=? AND target_start<? AND target_end>?)')
            params.extend((region['reference'], region['end'], region['start']))
        elif selected:
            clauses.append('segment IN (' + ','.join('?' for _ in selected) + ')')
            params.extend(selected)
        blocks = [dict(b) for b in db.execute('SELECT * FROM blocks WHERE ' + ' OR '.join(clauses) + ' LIMIT ?', (*params, limit + 1))] if clauses else []
        truncated = len(blocks) > limit
        blocks = blocks[:limit]
        names = list(dict.fromkeys(selected + [b['segment'] for b in blocks]))
        nodes = []
        for name in names:
            node = dict(db.execute('SELECT * FROM nodes WHERE name=?', (name,)).fetchone())
            nodes.append({'segment': node['name'], 'length': node['length'], 'component': node['component'],
                          'selected': name in selected, 'assignment': json.loads(node['assignment'])})
        if provenance.get('adapter') == 'chromosort-input-v1':
            base['limitations'] = [text for text in LIMITATIONS if not text.startswith('The source binding verifies')]
            base['limitations'].append('The manifest adapter verifies exact per-record sequence equality against the checked assembly; reference blocks are converted Segment extents without retained CIGARs.')
        return {**base, 'status': 'ready', 'provenance': provenance, 'nodes': nodes, 'blocks': blocks,
                'references': [dict(name=r['name'], length=r['length']) for r in db.execute('SELECT * FROM refs ORDER BY name')],
                'truncated': truncated, 'limit': limit, 'region': region}
