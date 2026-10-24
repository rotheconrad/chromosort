"""Immutable P/W and coverage evidence with a reusable, bounded-memory disk index.

This index records source assertions. It does not validate walk connectivity or
spell sequence, infer sample identities from P names, or modify source walks.
"""
from contextlib import closing, contextmanager
import fcntl
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import tempfile

from .gfa import fail

VERSION = 6
MAX_LINE = 64 * 1024 * 1024
MAX_VISIBLE_STEPS = 5000
MAX_WALK_STEPS = 1000
MAX_METADATA = 256

LIMITATIONS = [
    'Walks are source assertions; adjacency, overlaps and sequence spelling are not validated by this evidence index.',
    'Sample frequencies use distinct explicit W SampleIds only, across all source W records; arbitrary P names are not sample identities.',
    'Sample frequency does not establish copy number or core biological sequence; samples absent from W records are unknown.',
    'DP reports producer-defined depth; rd follows the documented HiFiASM read-coverage convention. Neither is inferred from KC or RC counts.',
    'Proposed exclusions and joins do not rewrite original source walks or their membership statistics.',
]


def _integer(value, name, low, high):
    if type(value) is not int or not low <= value <= high:
        fail('invalid_argument', name + ' outside supported integer bounds', minimum=low, maximum=high)
    return value


def _identifier(value, name):
    if not isinstance(value, str) or not value or len(value) > MAX_METADATA or any(ord(c) < 33 for c in value):
        fail('invalid_argument', 'Invalid ' + name)
    try:
        value.encode('utf-8')
    except UnicodeError:
        fail('invalid_argument', name + ' must contain valid Unicode')
    return value


def _depth(tags):
    """Never equate counts or invalid/conflicting tags with measured depth."""
    candidates, counts, invalid = {}, {}, False
    for tag in tags:
        parts = tag.split(':', 2)
        if parts[0] not in ('DP', 'rd', 'RC', 'KC'):
            continue
        if len(parts) != 3:
            invalid |= parts[0] in ('DP', 'rd')
            continue
        key, kind, raw = parts
        try:
            if len(raw) > 128 or kind not in ('i', 'f') or (key == 'rd' and kind != 'i') or (kind == 'i' and not re.fullmatch(r'[+-]?[0-9]+', raw)):
                raise ValueError()
            value = float(raw)
            if not math.isfinite(value) or value < 0:
                raise ValueError()
        except ValueError:
            invalid |= key in ('DP', 'rd')
            continue
        if key in ('RC', 'KC'):
            counts[key] = value
        elif key in candidates:
            invalid = True
        else:
            candidates[key] = value
    if invalid or len(candidates) > 1:
        return {'value': None, 'tag': None, 'units': None, 'status': 'ambiguous_or_invalid'}, counts
    if not candidates:
        return None, counts
    tag, value = next(iter(candidates.items()))
    return {'value': value, 'tag': tag, 'units': 'read_coverage' if tag == 'rd' else 'reported_depth',
            'status': 'reported'}, counts


def _reference(fields):
    tags = {}
    for item in fields[3:]:
        parts = item.split(':', 2)
        if parts[0] in ('SN', 'SO', 'SR', 'LN'):
            if len(parts) != 3 or parts[0] in tags:
                return None
            tags[parts[0]] = parts[1:]
    try:
        sn, so, sr = tags['SN'], tags['SO'], tags['SR']
        if sn[0] != 'Z' or not sn[1] or len(sn[1]) > MAX_METADATA or any(ord(c) < 33 for c in sn[1]):
            return None
        if any(t[0] != 'i' or not re.fullmatch(r'[0-9]{1,15}', t[1]) for t in (so, sr)):
            return None
        length = len(fields[2]) if fields[2] != '*' else int(tags['LN'][1])
        if fields[2] == '*' and (tags['LN'][0] != 'i' or not re.fullmatch(r'[0-9]{1,15}', tags['LN'][1])):
            return None
        return {'sequence': sn[1], 'start': str(int(so[1])), 'end': str(int(so[1]) + length), 'rank': int(sr[1])}
    except (KeyError, ValueError):
        return None


def _valid_name(value):
    return bool(value) and len(value) <= MAX_METADATA and value[0] not in '*=' and all(33 <= ord(c) <= 126 for c in value)


def _parse_walk(fields, line):
    kind = fields[0]
    info = {'id': 'walk_' + str(line), 'name': fields[1][:MAX_METADATA] if len(fields) > 1 else 'Record ' + str(line),
            'kind': kind, 'sample_id': None, 'haplotype': None, 'sequence_id': None,
            'start': None, 'end': None, 'status': 'supported'}
    try:
        if kind == 'P':
            if len(fields) < 4 or not _valid_name(fields[1]) or fields[2] in ('', '*'):
                raise ValueError('missing_or_oversized_path')
            if ';' in fields[2]:
                raise ValueError('jump_path_unsupported')
            expression = fields[2]
            def steps():
                for index, match in enumerate(re.finditer(r'[^,]+', expression)):
                    token = match.group()
                    if len(token) < 2 or token[-1] not in '+-' or not _valid_name(token[:-1]):
                        raise ValueError('invalid_path_steps')
                    yield index, token[:-1], token[-1]
            if expression.startswith(',') or expression.endswith(',') or ',,' in expression:
                raise ValueError('invalid_path_steps')
        else:
            if len(fields) < 7 or not _valid_name(fields[1]):
                raise ValueError('invalid_sample_identity')
            info.update(sample_id=fields[1])
            if not re.fullmatch(r'[0-9]+', fields[2]) or len(fields[2]) > 32 or not _valid_name(fields[3]):
                raise ValueError('invalid_walk_metadata')
            if any(v != '*' and (not re.fullmatch(r'[0-9]+', v) or len(v) > 32) for v in fields[4:6]):
                raise ValueError('invalid_walk_coordinates')
            if fields[4] != '*' and fields[5] != '*' and int(fields[5]) < int(fields[4]):
                raise ValueError('invalid_walk_coordinates')
            info.update(haplotype=fields[2], sequence_id=fields[3], start=None if fields[4] == '*' else fields[4],
                        end=None if fields[5] == '*' else fields[5])
            info['name'] = (fields[1] + ' / ' + fields[2] + ' / ' + fields[3])[:MAX_METADATA]
            expression = fields[6]
            def steps():
                end = 0
                for index, match in enumerate(re.finditer(r'([><])([^><]+)', expression)):
                    if match.start() != end or not _valid_name(match[2]):
                        raise ValueError('invalid_walk_steps')
                    end = match.end()
                    yield index, match[2], '+' if match[1] == '>' else '-'
                if not end or end != len(expression):
                    raise ValueError('invalid_walk_steps')
        return info, steps()
    except ValueError as error:
        info['status'] = str(error)
        return info, iter(())


class BuildCancelled(Exception):
    """Cooperative cancellation; an unpublished cache is always discarded."""


def _check(control):
    if control is not None:
        control.check()


def _progress(control, phase, scanned_bytes=None):
    if control is not None:
        control.progress(phase, scanned_bytes)


def _build(path, revision, text=None, snapshot=None, control=None):
    fd, temporary = tempfile.mkstemp(prefix='.' + path.stem + '-', suffix='.tmp', dir=path.parent)
    os.close(fd)
    try:
        with closing(sqlite3.connect(temporary)) as db:
            if control is not None:
                db.set_progress_handler(lambda: int(control.cancelled()), 10000)
            db.executescript('''PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;
                PRAGMA temp_store=FILE; PRAGMA cache_size=-8192;
                CREATE TABLE meta(key TEXT PRIMARY KEY,value TEXT);
                CREATE TABLE nodes(name TEXT PRIMARY KEY,depth TEXT,counts TEXT,reference TEXT);
                CREATE TABLE walks(id TEXT PRIMARY KEY,ordinal INTEGER,info TEXT,step_count INTEGER);
                CREATE TABLE steps(walk TEXT,position INTEGER,node TEXT,orientation TEXT,PRIMARY KEY(walk,position)) WITHOUT ROWID;
                CREATE TABLE contributions(occurrence INTEGER PRIMARY KEY,node TEXT,segment_start INTEGER,strand TEXT,read_name TEXT,read_start INTEGER,read_end INTEGER);
                CREATE TABLE samples(name TEXT PRIMARY KEY);
                CREATE TABLE membership(node TEXT,sample TEXT,PRIMARY KEY(node,sample)) WITHOUT ROWID;
            ''')
            omissions = {'unsupported_walks': 0, 'invalid_w_records': 0, 'unknown_node_steps': 0, 'invalid_a_records': 0}
            digest, ordinal, scanned_bytes = hashlib.sha256(), 0, 0
            _progress(control, 'scanning_source', 0)
            stream = io.BytesIO(text.encode('utf-8')) if text is not None else open(snapshot, 'rb')
            with stream:
                line = 0
                while True:
                    _check(control)
                    raw = stream.readline(MAX_LINE + 1)
                    if not raw:
                        break
                    line += 1
                    if len(raw) > MAX_LINE:
                        fail('limit_exceeded', 'Evidence source record exceeds line budget', maximum=MAX_LINE)
                    digest.update(raw)
                    scanned_bytes += len(raw)
                    _progress(control, 'scanning_source', scanned_bytes)
                    if raw[:1] not in (b'S', b'P', b'W', b'A'):
                        continue
                    kind = raw.split(b'\t', 1)[0].rstrip(b'\r\n')
                    if kind not in (b'S', b'P', b'W', b'A'):
                        continue
                    fields = raw.decode('utf-8').rstrip('\r\n').split('\t')
                    if fields[0] == 'S':
                        if len(fields) < 3 or not fields[1]:
                            fail('invalid_gfa', 'Malformed segment record in evidence snapshot', line=line)
                        depth, counts = _depth(fields[3:])
                        db.execute('INSERT INTO nodes VALUES (?,?,?,?)', (fields[1], json.dumps(depth), json.dumps(counts), json.dumps(_reference(fields))))
                    elif fields[0] == 'A':
                        try:
                            if (len(fields) < 7 or not _valid_name(fields[1]) or not _valid_name(fields[4])
                                    or fields[3] not in ('+', '-') or any(not re.fullmatch(r'[0-9]{1,15}', fields[i]) for i in (2,5,6))):
                                raise ValueError()
                            start, first, last = (int(fields[i]) for i in (2,5,6))
                            if first >= last:
                                raise ValueError()
                            db.execute('INSERT INTO contributions VALUES (?,?,?,?,?,?,?)',
                                       (line, fields[1], start, fields[3], fields[4], first, last))
                        except ValueError:
                            omissions['invalid_a_records'] += 1
                    else:
                        ordinal += 1
                        info, iterator = _parse_walk(fields, line)
                        if info['sample_id']:
                            db.execute('INSERT OR IGNORE INTO samples VALUES (?)', (info['sample_id'],))
                        count = 0
                        try:
                            for position, node, orientation in iterator:
                                if position % 512 == 0:
                                    _check(control)
                                db.execute('INSERT INTO steps VALUES (?,?,?,?)', (info['id'], position, node, orientation))
                                count += 1
                        except ValueError as error:
                            info['status'] = str(error)
                        if info['status'] != 'supported':
                            db.execute('DELETE FROM steps WHERE walk=?', (info['id'],))
                            count = 0
                            omissions['unsupported_walks'] += 1
                            omissions['invalid_w_records'] += fields[0] == 'W'
                        db.execute('INSERT INTO walks VALUES (?,?,?,?)', (info['id'], ordinal, json.dumps(info), count))
                    if line % 100000 == 0:
                        db.commit()
            if digest.hexdigest() != revision:
                fail('revision_mismatch', 'Evidence source differs from its immutable source revision')
            for phase, statement in (
                ('indexing_contributions', 'CREATE INDEX contribution_read ON contributions(read_name,read_start,read_end)'),
                ('indexing_contribution_nodes', 'CREATE INDEX contribution_node ON contributions(node)'),
                ('indexing_steps', 'CREATE INDEX step_node ON steps(node,walk,position)'),
                ('indexing_walks', 'CREATE INDEX walk_ordinal ON walks(ordinal)'),
                ('indexing_reference', "CREATE INDEX node_reference ON nodes(reference) WHERE reference != 'null'"),
                ('building_membership', """INSERT OR IGNORE INTO membership
                  SELECT s.node,json_extract(w.info,'$.sample_id') FROM steps s JOIN walks w ON w.id=s.walk
                  JOIN nodes n ON n.name=s.node WHERE json_extract(w.info,'$.sample_id') IS NOT NULL"""),
            ):
                _check(control)
                _progress(control, phase)
                db.execute(statement)
            _check(control)
            _progress(control, 'checking_walks')
            omissions['unknown_node_steps'] = db.execute('SELECT count(*) FROM steps s LEFT JOIN nodes n ON n.name=s.node WHERE n.name IS NULL').fetchone()[0]
            invalid_walks = db.execute('SELECT DISTINCT s.walk FROM steps s LEFT JOIN nodes n ON n.name=s.node WHERE n.name IS NULL')
            for (identifier,) in invalid_walks:
                _check(control)
                info = json.loads(db.execute('SELECT info FROM walks WHERE id=?', (identifier,)).fetchone()[0])
                info['status'] = 'missing_segment'
                db.execute('UPDATE walks SET info=? WHERE id=?', (json.dumps(info), identifier))
                omissions['invalid_w_records'] += info['kind'] == 'W'
            metadata = {'revision': revision, 'version': VERSION, 'total_walks': ordinal, 'omissions': omissions,
                        'contribution_count': db.execute('SELECT count(*) FROM contributions').fetchone()[0],
                        'sample_count': db.execute('SELECT count(*) FROM samples').fetchone()[0]}
            db.execute('INSERT INTO meta VALUES (?,?)', ('metadata', json.dumps(metadata)))
            db.commit()
        _progress(control, 'publishing')
        if control is None:
            os.replace(temporary, path)
        else:
            control.publish(temporary, path)
    except sqlite3.OperationalError:
        # SQLite's progress handler cannot raise our exception directly.
        _check(control)
        raise
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def cache_path(directory, revision):
    if not isinstance(revision, str) or not re.fullmatch('[a-f0-9]{64}', revision):
        fail('invalid_argument', 'Invalid source revision')
    return Path(directory).resolve() / ('evidence-v' + str(VERSION) + '-' + revision + '.sqlite3')


def existing_cache_path(directory, revision, require_contributions=False):
    current = cache_path(directory, revision)
    legacy = current.with_name(current.name.replace("evidence-v6-", "evidence-v5-"))
    return current if current.is_file() or require_contributions or not legacy.is_file() else legacy


def ready(directory, revision, require_contributions=False):
    """Read metadata only; never build, scan the source, or mutate a ready cache."""
    path = existing_cache_path(directory, revision, require_contributions)
    if not path.is_file():
        return False
    try:
        with closing(sqlite3.connect(path.as_uri() + '?mode=ro', uri=True)) as db:
            row = db.execute("SELECT value FROM meta WHERE key='metadata'").fetchone()
            metadata = json.loads(row[0]) if row else {}
            return metadata.get('version') in ((VERSION,) if require_contributions else (5, VERSION)) and metadata.get('revision') == revision
    except (sqlite3.Error, ValueError, TypeError):
        return False


@contextmanager
def cache_lock(path, control=None):
    """Coordinate direct and background builds, including different processes."""
    # Keep the lock inode: unlinking it would let new callers bypass waiters.
    with open(str(path) + '.lock', 'a+b') as lock:
        while True:
            _check(control)
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                if control is not None:
                    control.wait(.05)
                else:
                    import time
                    time.sleep(.05)
        try:
            yield
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)


def prepare(directory, revision, *, text=None, snapshot=None, control=None, require_contributions=False):
    if (text is None) == (snapshot is None):
        fail('invalid_argument', 'Provide exactly one evidence text or snapshot')
    path = cache_path(directory, revision)
    path.parent.mkdir(parents=True, exist_ok=True)
    if ready(directory, revision, require_contributions):
        return
    _progress(control, 'waiting_for_cache')
    with cache_lock(path, control):
        _check(control)
        if not ready(directory, revision, require_contributions):
            # Only this exact version/revision's temporary files are ours. The
            # cross-process cache lock proves no conforming builder is using
            # them; crash leftovers can therefore be removed before retry.
            for abandoned in path.parent.glob('.' + path.stem + '-*.tmp'):
                abandoned.unlink()
            _build(path, revision, text, snapshot, control=control)


def _connect(directory, revision, text=None, snapshot=None, allow_build=True):
    if (text is None) == (snapshot is None):
        fail('invalid_argument', 'Provide exactly one evidence text or snapshot')
    path = existing_cache_path(directory, revision)
    if not ready(directory, revision):
        if not allow_build:
            fail('evidence_not_ready', 'Prepare graph evidence before querying this indexed source')
        prepare(directory, revision, text=text, snapshot=snapshot)
        path = existing_cache_path(directory, revision)
    db = sqlite3.connect(path.as_uri() + '?mode=ro', uri=True)
    db.row_factory = sqlite3.Row
    db.execute('PRAGMA temp_store=FILE')
    db.execute('PRAGMA cache_size=-8192')
    return db


def query(directory, revision, node_ids, *, text=None, snapshot=None, allow_build=True, walk_offset=0, walk_limit=50, walk_id=None, sample_id=None, sample_offset=0):
    """Return global W membership for bounded nodes and a page of source walks."""
    if not isinstance(node_ids, list) or len(node_ids) > 3000:
        fail('invalid_argument', 'node_ids must be a list of at most 3000 segment identifiers')
    node_ids = list(dict.fromkeys(_identifier(value, 'node_id') for value in node_ids))
    _integer(walk_offset, 'walk_offset', 0, 1000000000)
    _integer(walk_limit, 'walk_limit', 1, 100)
    _integer(sample_offset, 'sample_offset', 0, 1000000000)
    if walk_id is not None:
        _identifier(walk_id, 'walk_id')
    if sample_id is not None:
        _identifier(sample_id, 'sample_id')
    with closing(_connect(directory, revision, text, snapshot, allow_build)) as db:
        metadata = json.loads(db.execute("SELECT value FROM meta WHERE key='metadata'").fetchone()[0])
        complete = metadata['omissions']['invalid_w_records'] == 0
        denominator = metadata['sample_count']
        if sample_id is not None and not db.execute('SELECT 1 FROM samples WHERE name=?', (sample_id,)).fetchone():
            fail('not_found', 'Sample does not exist in W cohort')
        sample_ids = [r[0] for r in db.execute('SELECT name FROM samples ORDER BY name LIMIT 100 OFFSET ?', (sample_offset,))]
        db.execute('CREATE TEMP TABLE selected(node TEXT PRIMARY KEY)')
        db.executemany('INSERT INTO selected VALUES (?)', ((node,) for node in node_ids))
        sample_matches = set() if sample_id is None else {r[0] for r in db.execute(
            'SELECT m.node FROM selected q CROSS JOIN membership m ON m.node=q.node WHERE m.sample=?', (sample_id,))}
        nodes = []
        for row in db.execute('''SELECT n.*, (SELECT count(*) FROM membership m WHERE m.node=n.name) AS samples,
                                 (SELECT count(*) FROM nodes r WHERE r.reference != 'null' AND r.reference=n.reference) AS reference_multiplicity
                                 FROM selected q JOIN nodes n ON n.name=q.node'''):
            nodes.append({'id': row['name'], 'sample_count': row['samples'] if denominator else None,
                          'sample_ratio': row['samples'] / denominator if denominator and complete else None,
                          'depth': json.loads(row['depth']), 'counts': json.loads(row['counts']),
                          'reference': json.loads(row['reference']), 'reference_multiplicity': row['reference_multiplicity'],
                          'sample_present': (True if row['name'] in sample_matches else False if complete else None) if sample_id else None})
        known = {node['id'] for node in nodes}
        walks, remaining = [], MAX_VISIBLE_STEPS
        rows = db.execute('SELECT * FROM walks WHERE id=?', (walk_id,)) if walk_id is not None else db.execute(
            'SELECT * FROM walks ORDER BY ordinal LIMIT ? OFFSET ?', (walk_limit, walk_offset))
        for row in rows:
            info = json.loads(row['info'])
            visible_count = db.execute('SELECT count(*) FROM selected q CROSS JOIN steps s INDEXED BY step_node ON s.node=q.node WHERE s.walk=?', (row['id'],)).fetchone()[0]
            allowed = min(MAX_WALK_STEPS, remaining)
            visible = [dict(index=step['position'], segment=step['node'], orientation=step['orientation']) for step in
                       db.execute('''SELECT s.* FROM selected q CROSS JOIN steps s INDEXED BY step_node ON q.node=s.node
                                     WHERE s.walk=? ORDER BY s.position LIMIT ?''', (row['id'], allowed))]
            remaining -= len(visible)
            info.update(step_count=row['step_count'], visible_steps=visible, visible_step_count=visible_count,
                        steps_complete=len(visible) == row['step_count'] and info['status'] == 'supported',
                        clipped=len(visible) < row['step_count'], visible_steps_complete=len(visible) == visible_count)
            walks.append(info)
        if walk_id is not None and not walks:
            fail('not_found', 'Walk does not exist')
        return {'sample_ids': sample_ids, 'sample_id': sample_id, 'sample_offset': sample_offset,
                'samples_truncated': sample_offset > 0 or sample_offset + len(sample_ids) < denominator,
                'next_sample_offset': sample_offset + len(sample_ids) if sample_offset + len(sample_ids) < denominator else None,
                'nodes': nodes, 'walks': walks, 'total_walks': metadata['total_walks'],
                'walk_offset': walk_offset, 'next_offset': walk_offset + len(walks) if walk_id is None and walk_offset + len(walks) < metadata['total_walks'] else None,
                'sample_universe': {'count': denominator, 'complete': complete, 'basis': 'distinct_explicit_W_sample_ids',
                                    'membership_complete': complete},
                'omissions': {**metadata['omissions'], 'unknown_requested_nodes': len(set(node_ids) - known),
                              'visible_step_budget': MAX_VISIBLE_STEPS, 'per_walk_step_budget': MAX_WALK_STEPS},
                'limitations': LIMITATIONS}


def walk(directory, revision, walk_id, *, text=None, snapshot=None, allow_build=True, offset=0, limit=1000):
    """Seek source occurrence indexes without asserting connectivity or base coordinates."""
    _identifier(walk_id, 'walk_id')
    _integer(offset, 'offset', 0, 1000000000)
    _integer(limit, 'limit', 1, MAX_WALK_STEPS)
    with closing(_connect(directory, revision, text, snapshot, allow_build)) as db:
        row = db.execute('SELECT * FROM walks WHERE id=?', (walk_id,)).fetchone()
        if row is None:
            fail('not_found', 'Walk does not exist')
        info = json.loads(row['info'])
        steps = [dict(index=s['position'], segment=s['node'], orientation=s['orientation']) for s in
                 db.execute('SELECT * FROM steps WHERE walk=? AND position>=? ORDER BY position LIMIT ?', (walk_id, offset, limit))]
        return {**info, 'steps': steps, 'step_count': row['step_count'], 'offset': offset,
                'previous_offset': max(0, offset - limit) if offset > 0 else None,
                'next_offset': offset + len(steps) if offset + len(steps) < row['step_count'] else None,
                'complete': offset == 0 and len(steps) == row['step_count'] and info['status'] == 'supported',
                'limitations': LIMITATIONS}
