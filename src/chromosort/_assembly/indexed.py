"""Streaming immutable GFA snapshots and bounded queries on disk-backed topology.

Only S and L semantics are interpreted. P/W records remain in the exact snapshot;
components are undirected L-connected sets, never inferred chromosomes/contigs.
"""
from array import array
from collections import deque
from contextlib import contextmanager
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import tempfile

from .gfa import BASES, fail
from .topology import port_fields

MAX_LINE_BYTES = 64 * 1024 * 1024
# Keep a MiB for envelope fields, omissions and serialization overhead.
MAX_TOPOLOGY_RESPONSE_BYTES = 8 * 1024 * 1024
MAX_TOPOLOGY_ITEMS_BYTES = 7 * 1024 * 1024
MAX_DISPLAY_OVERLAP_BYTES = 128
NODE_HYDRATION_SQL = ('SELECT s.n,s.name,s.length,s.sequence IS NOT NULL AS available,s.component,s.degree '
                      'FROM selected q CROSS JOIN segments s ON s.n=q.n')
# UNION deduplicates reciprocal/parallel records by both physical endpoints.
# The selected table is always the outer loop: both arms seek indexed incident
# edges, and only bounded aggregate counts cross into Python. No source names,
# sequences, tags or overlap strings are hydrated by this query.
PORT_COUNTS_SQL = '''
    SELECT n, port, count(*) AS degree FROM (
        SELECT q.n AS n, CASE e.ao WHEN '+' THEN 'R' ELSE 'L' END AS port,
               e.b AS neighbor, CASE e.bo WHEN '+' THEN 'L' ELSE 'R' END AS neighbor_port
        FROM selected q CROSS JOIN edges e ON e.a=q.n
        UNION
        SELECT q.n AS n, CASE e.bo WHEN '+' THEN 'L' ELSE 'R' END AS port,
               e.a AS neighbor, CASE e.ao WHEN '+' THEN 'R' ELSE 'L' END AS neighbor_port
        FROM selected q CROSS JOIN edges e ON e.b=q.n
    ) GROUP BY n, port
'''
LIMITATIONS = [
    'Components are undirected connected sets of supported L links, not inferred chromosomes or contigs.',
    'Degree counts link incidences (including parallel links and two incidences for a self-loop).',
    'Port degrees count unique full-source physical neighbor endpoints; reciprocal and parallel L records with the same endpoints are deduplicated. Component tip_count and branch_count remain link-incidence metrics.',
    'P paths, W walks and other unsupported records are retained but not interpreted by this index.',
    'Topology motifs do not establish variants, biological identity or assembly errors.',
]


def build_index(path, directory, progress=None):
    """Build privately and return staging directory and metadata; caller publishes."""
    path = Path(path).expanduser().resolve()
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix='.building-', dir=directory))
    db = None
    cancelled = None
    check_cancelled = getattr(progress, 'check_cancelled', None)
    def checkpoint():
        if check_cancelled is not None:
            check_cancelled()
    def sqlite_checkpoint():
        nonlocal cancelled
        try:
            checkpoint()
            return 0
        except BaseException as error:
            # SQLite converts callback exceptions into OperationalError. Retain
            # the original cancellation so the job reports stopped, not failed.
            cancelled = error
            return 1
    try:
        (staging / '.builder-pid').write_text(str(os.getpid()))
        checkpoint()
        db = sqlite3.connect(str(staging / 'graph.sqlite3'))
        if check_cancelled is not None:
            db.set_progress_handler(sqlite_checkpoint, 10000)
        db.executescript('''
            PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA temp_store=FILE;
            PRAGMA cache_size=-65536;
            CREATE TABLE segments(n INTEGER PRIMARY KEY, name TEXT UNIQUE NOT NULL,
                length INTEGER, sequence TEXT, tags TEXT, component INTEGER, degree INTEGER DEFAULT 0);
            CREATE TABLE raw_links(a TEXT,b TEXT,ao TEXT,bo TEXT,overlap TEXT,tags TEXT);
            CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
        ''')
        counts = {'segment_count': 0, 'link_count': 0, 'path_count': 0, 'sequence_bases': 0,
                  'total_bases': 0, 'unknown_length_count': 0, 'missing_sequence_count': 0}
        unsupported, revision, normalized = {}, hashlib.sha256(), False
        opener = gzip.open if path.suffix.lower() == '.gz' else open
        with opener(path, 'rb') as stream, open(staging / 'source.gfa', 'wb') as snapshot:
            line_number = 0
            while True:
                checkpoint()
                raw = stream.readline(MAX_LINE_BYTES + 1)
                if not raw:
                    break
                line_number += 1
                if len(raw) > MAX_LINE_BYTES:
                    fail('limit_exceeded', 'GFA record exceeds streaming line budget', line=line_number, maximum=MAX_LINE_BYTES)
                revision.update(raw)
                snapshot.write(raw)
                try:
                    line = raw.decode('utf-8').rstrip('\r\n')
                except UnicodeError:
                    fail('invalid_gfa', 'GFA must be UTF-8', line=line_number)
                if '\x00' in line:
                    fail('invalid_gfa', 'NUL in GFA', line=line_number)
                if not line or line.startswith('#'):
                    continue
                fields = line.split('\t')
                kind = fields[0]
                if len(kind) != 1 or not kind.isascii() or not kind.isalpha():
                    fail('invalid_gfa', 'Record type must be one ASCII letter', line=line_number)
                if kind == 'S':
                    if len(fields) < 3 or not fields[1] or fields[1] == '*' or len(fields[1]) > 256:
                        fail('invalid_gfa', 'Invalid segment record', line=line_number)
                    name, raw_seq = fields[1:3]
                    seq = None if raw_seq == '*' else raw_seq.upper()
                    if seq is not None and (not seq or set(seq) - BASES):
                        fail('invalid_gfa', 'Unsupported sequence symbols', segment=name)
                    ln = [x[5:] for x in fields[3:] if x.startswith('LN:i:')]
                    if len(ln) > 1 or (ln and not re.fullmatch(r'[0-9]{1,15}', ln[0])):
                        fail('invalid_gfa', 'Invalid LN length', segment=name)
                    length = len(seq) if seq is not None else (int(ln[0]) if ln else None)
                    if seq is not None and ln and int(ln[0]) != length:
                        fail('invalid_gfa', 'LN disagrees with sequence length', segment=name)
                    counts['segment_count'] += 1
                    try:
                        db.execute('INSERT INTO segments(n,name,length,sequence,tags) VALUES (?,?,?,?,?)',
                                   (counts['segment_count'], name, length, seq, json.dumps(fields[3:])))
                    except sqlite3.IntegrityError:
                        fail('invalid_gfa', 'Duplicate segment identifier', segment=name)
                    counts['sequence_bases'] += len(seq) if seq is not None else 0
                    counts['total_bases'] += length or 0
                    if counts['total_bases'] > 9223372036854775807:
                        fail('limit_exceeded', 'Summed segment lengths exceed index integer capacity')
                    counts['unknown_length_count'] += length is None
                    counts['missing_sequence_count'] += seq is None
                    normalized |= seq is not None and raw_seq != seq
                elif kind == 'L':
                    if len(fields) < 6 or fields[2] not in ('+', '-') or fields[4] not in ('+', '-'):
                        fail('invalid_gfa', 'Invalid link record', line=line_number)
                    db.execute('INSERT INTO raw_links VALUES (?,?,?,?,?,?)',
                               (fields[1], fields[3], fields[2], fields[4], fields[5], json.dumps(fields[6:])))
                    counts['link_count'] += 1
                elif kind == 'H':
                    if any(not f[5:].startswith('1.') for f in fields[1:] if f.startswith('VN:Z:')):
                        fail('unsupported_format', 'Only GFA1 input is supported')
                else:
                    unsupported[kind] = unsupported.get(kind, 0) + 1
                    counts['path_count'] += kind == 'P'
                if line_number % 100000 == 0:
                    db.commit()
                    if progress:
                        progress({'phase': 'reading', 'records': line_number, **counts})
            snapshot.flush()
            os.fsync(snapshot.fileno())
        if not counts['segment_count']:
            fail('invalid_gfa', 'GFA contains no segments')
        if progress:
            progress({'phase': 'resolving_links', **counts})
        db.executescript('''
            CREATE TABLE edges(e INTEGER PRIMARY KEY,a INTEGER NOT NULL,b INTEGER NOT NULL,
                ao TEXT,bo TEXT,overlap TEXT,tags TEXT);
            INSERT INTO edges(a,b,ao,bo,overlap,tags)
                SELECT s.n,t.n,r.ao,r.bo,r.overlap,r.tags FROM raw_links r
                JOIN segments s ON s.name=r.a JOIN segments t ON t.name=r.b;
        ''')
        if db.execute('SELECT count(*) FROM edges').fetchone()[0] != counts['link_count']:
            fail('invalid_gfa', 'Link references a missing segment')
        db.execute('DROP TABLE raw_links')
        n = counts['segment_count']
        parent, sizes, degrees = array('I', range(n + 1)), array('I', [1]) * (n + 1), array('I', [0]) * (n + 1)
        def root(a, parents=parent):
            while parents[a] != a:
                parents[a] = parents[parents[a]]
                a = parents[a]
            return a
        for index, (a, b) in enumerate(db.execute('SELECT a,b FROM edges'), 1):
            if index % 4096 == 0:
                checkpoint()
            degrees[a] += 1
            degrees[b] += 1
            ra, rb = root(a), root(b)
            if ra != rb:
                if sizes[ra] < sizes[rb]:
                    ra, rb = rb, ra
                parent[rb] = ra
                sizes[ra] += sizes[rb]
            if progress and index % 1000000 == 0:
                progress({'phase': 'components', 'processed_links': index, **counts})
        # Name components by their earliest source segment, independent of union order.
        sizes = array('I', range(n + 1))
        for i in range(1, n + 1):
            if i % 4096 == 0:
                checkpoint()
            r = root(i)
            sizes[r] = min(sizes[r], i)
        db.executemany('UPDATE segments SET component=?,degree=? WHERE n=?',
                       ((sizes[root(i)], degrees[i], i) for i in range(1, n + 1)))
        if progress:
            progress({'phase': 'building_query_indexes', **counts})
        del root, parent, sizes, degrees
        db.executescript('''
            CREATE INDEX edge_a ON edges(a,b); CREATE INDEX edge_b ON edges(b,a);
            CREATE INDEX segment_component ON segments(component,n);
            CREATE TABLE components(c INTEGER PRIMARY KEY,seed TEXT,node_count INTEGER,
                edge_count INTEGER,total_bases INTEGER,tip_count INTEGER,branch_count INTEGER,
                unknown_length_count INTEGER);
            INSERT INTO components
                SELECT component, min(n), count(*),sum(degree)/2,coalesce(sum(length),0),
                sum(degree=1),sum(degree>2),sum(length IS NULL)
                FROM segments GROUP BY component;
            UPDATE components SET seed=(SELECT name FROM segments WHERE n=CAST(components.seed AS INTEGER));
            CREATE INDEX component_size ON components(node_count DESC,c);
        ''')
        counts['component_count'] = db.execute('SELECT count(*) FROM components').fetchone()[0]
        metadata = {**counts, 'revision': revision.hexdigest(), 'unsupported_records': unsupported,
                    'sequence_case_normalized': normalized, 'index_version': 1}
        db.executemany('INSERT INTO meta VALUES (?,?)', ((key, json.dumps(value)) for key, value in metadata.items()))
        db.commit()
        db.close()
        db = None
        with open(staging / 'graph.sqlite3', 'rb') as handle:
            os.fsync(handle.fileno())
        checkpoint()
        return staging, metadata
    except BaseException:
        if db is not None:
            db.set_progress_handler(None, 0)
            db.close()
        shutil.rmtree(staging, ignore_errors=True)
        if cancelled is not None:
            raise cancelled
        raise


@contextmanager
def connect(path):
    db = sqlite3.connect(Path(path).as_uri() + '?mode=ro', uri=True)
    db.row_factory = sqlite3.Row
    try:
        # High-degree port deduplication may spill; keep that working set on disk.
        db.execute('PRAGMA temp_store=FILE')
        db.execute('PRAGMA temp.cache_size=-8192')
        yield db
    finally:
        db.close()


def component_id(number):
    return 'component_' + str(number)


def components(path, offset, limit):
    with connect(path) as db:
        rows = db.execute('SELECT * FROM components ORDER BY node_count DESC,c LIMIT ? OFFSET ?', (limit, offset))
        result = []
        for row in rows:
            item = dict(row)
            item['id'] = component_id(item.pop('c'))
            item['total_bases'] = str(item['total_bases'])
            result.append(item)
        return result


def neighborhood(path, metadata, seed, component, max_nodes, max_edges):
    with connect(path) as db:
        selected_component = None
        if component is not None:
            if not isinstance(component, str) or not re.fullmatch(r'component_[0-9]{1,15}', component):
                fail('invalid_argument', 'Invalid component_id')
            selected_component = int(component[10:])
            comp = db.execute('SELECT * FROM components WHERE c=?', (selected_component,)).fetchone()
            if comp is None:
                fail('not_found', 'Component does not exist')
            if seed is None:
                seed = comp['seed']
        if seed is not None:
            first = db.execute('SELECT n,component FROM segments WHERE name=?', (seed,)).fetchone()
            if first is None:
                fail('not_found', 'Seed segment not found')
            if selected_component is not None and first['component'] != selected_component:
                fail('invalid_argument', 'Seed is outside the selected component')
            queue, scheduled, selected = deque([first['n']]), {first['n']}, []
            while queue and len(selected) < max_nodes:
                current = queue.popleft()
                selected.append(current)
                # At most max_nodes candidates per side suffice to fill the display.
                for sql in ('SELECT DISTINCT b FROM edges WHERE a=? LIMIT ?', 'SELECT DISTINCT a FROM edges WHERE b=? LIMIT ?'):
                    for neighbor, in db.execute(sql, (current, max_nodes)):
                        if neighbor not in scheduled and len(scheduled) < max_nodes:
                            scheduled.add(neighbor)
                            queue.append(neighbor)
        else:
            selected = [r[0] for r in db.execute('SELECT n FROM segments ORDER BY n LIMIT ?', (max_nodes,))]
        db.execute('CREATE TEMP TABLE selected(n INTEGER PRIMARY KEY)')
        db.executemany('INSERT INTO selected VALUES (?)', ((n,) for n in selected))
        port_counts = {}
        for row in db.execute(PORT_COUNTS_SQL):
            port_counts.setdefault(row['n'], {})[row['port']] = row['degree']
        nodes, retained, bytes_used = [], [], 0
        metadata_omissions = {'edge_tags_omitted': 0, 'edge_overlaps_omitted': 0}
        for row in db.execute(NODE_HYDRATION_SQL):
            degree = row['degree']
            node = {'id': row['name'], 'length': str(row['length']) if row['length'] is not None else None,
                    'sequence_available': bool(row['available']), 'component_id': component_id(row['component']),
                    'degree': degree, 'is_tip': degree == 1, 'is_branch': degree > 2, 'is_isolated': degree == 0}
            counts = port_counts.get(row['n'], {})
            node.update(port_fields(counts.get('L', 0), counts.get('R', 0)))
            size = len(json.dumps(node, ensure_ascii=True)) + 2
            if bytes_used + size > MAX_TOPOLOGY_ITEMS_BYTES:
                break
            nodes.append(node)
            retained.append(row['n'])
            bytes_used += size
        if len(retained) < len(selected):
            # Edges/boundaries must describe the actual byte-bounded displayed set.
            db.execute('DELETE FROM selected')
            db.executemany('INSERT INTO selected VALUES (?)', ((n,) for n in retained))
            metadata_omissions['node_response_byte_limit'] = len(selected) - len(retained)
        internal = ' FROM selected q CROSS JOIN edges e ON e.a=q.n JOIN selected t ON e.b=t.n'
        outward = ' FROM selected q CROSS JOIN edges e ON e.a=q.n LEFT JOIN selected t ON e.b=t.n WHERE t.n IS NULL'
        inward = ' FROM selected q CROSS JOIN edges e ON e.b=q.n LEFT JOIN selected t ON e.a=t.n WHERE t.n IS NULL'
        internal_count = db.execute('SELECT count(*)' + internal).fetchone()[0]
        boundary_count = sum(db.execute('SELECT count(*)' + clause).fetchone()[0] for clause in (outward, inward))
        def links(selection):
            nonlocal bytes_used
            result = []
            # Select only integer edge IDs before hydration. Neither tags nor large
            # overlap strings cross into Python or a materialized result subquery.
            sql = ("SELECT a.name AS an,b.name AS bn,e.ao,e.bo,"
                   "CASE WHEN length(CAST(e.overlap AS BLOB))<=? THEN e.overlap ELSE NULL END AS overlap,"
                   "length(CAST(e.tags AS BLOB))>2 AS tags_omitted "
                   "FROM (" + selection + ") chosen CROSS JOIN edges e ON e.e=chosen.e "
                   "CROSS JOIN segments a ON a.n=e.a CROSS JOIN segments b ON b.n=e.b")
            for row in db.execute(sql, (MAX_DISPLAY_OVERLAP_BYTES, max_edges)):
                edge = {'from': row['an'], 'to': row['bn'], 'from_orient': row['ao'], 'to_orient': row['bo'],
                        'overlap': row['overlap'], 'tags': []}
                if row['tags_omitted']:
                    edge['tags_omitted'] = True
                if row['overlap'] is None:
                    edge['overlap_omitted'] = True
                size = len(json.dumps(edge, ensure_ascii=True)) + 2
                if bytes_used + size > MAX_TOPOLOGY_ITEMS_BYTES:
                    metadata_omissions['edge_response_byte_limit'] = True
                    break
                result.append(edge)
                bytes_used += size
                metadata_omissions['edge_tags_omitted'] += bool(row['tags_omitted'])
                metadata_omissions['edge_overlaps_omitted'] += row['overlap'] is None
            return result
        internal_links = links('SELECT e.e' + internal + ' LIMIT ?')
        boundary_links = links('SELECT e.e' + outward + ' UNION ALL SELECT e.e' + inward + ' LIMIT ?')
        return nodes, internal_links, boundary_links, internal_count, boundary_count, seed, metadata_omissions
