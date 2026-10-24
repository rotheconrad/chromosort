"""Read-only, bounded interrogation of source L records and sequence end overlaps.

A physical connection is an unordered pair of native sequence ends. Reciprocal
records are claims about the same connection, not independent supporting reads.
"""
import hashlib
import json
import re
from contextlib import nullcontext
from . import indexed
from .gfa import fail, reverse_complement

MAX_NODES = 20
MAX_RECORDS = 2000
MAX_CONTEXT_RECORDS = 10000
MAX_OVERLAP = 100000
MAX_TOTAL_BASES = 1000000
LIMITATIONS = [
    'Connections are source GFA assertions, not validated scaffolding decisions or biological copy identity.',
    'Reciprocal L records describe the same physical connection; record counts are not independent read support.',
    'Degrees use full-source adjacent records when complete; incomplete degrees are unavailable, with observed lower bounds.',
    'Verification compares oriented suffix/prefix positions literally. It is not realignment, homology inference, or join validation.',
    'M describes alignment operations and does not itself assert exact nucleotide identity. Ambiguous bases are reported separately.',
    'overlap_conflict flags differing literal CIGAR declarations; reciprocal equivalence of general CIGARs is not assessed.',
    'Producer-specific circular closure records can retain read-overlap lengths; unequal exported sequence ends alone do not establish an assembly error.',
]


def _ends(record):
    return ((record['from'], 'R' if record['from_orient'] == '+' else 'L'),
            (record['to'], 'L' if record['to_orient'] == '+' else 'R'))


def _overlap_info(cigar):
    if cigar == '*':
        return {'kind': 'unknown', 'bases': None}
    match = re.fullmatch(r'([0-9]{1,15})M', cigar)
    return {'kind': 'simple_M' if match else 'unsupported_cigar',
            'bases': int(match[1]) if match else None}


def query(row, node_ids, limit=100, verify=False, *, graph=None, index_path=None):
    if not isinstance(node_ids, list) or not 1 <= len(node_ids) <= MAX_NODES:
        fail('limit_exceeded', 'Select between 1 and 20 segments')
    if any(not isinstance(n, str) or not n or len(n) > 256 or any(ord(c) < 32 for c in n) for n in node_ids):
        fail('invalid_argument', 'Invalid segment identifier')
    try:
        for name in node_ids:
            name.encode('utf-8')
    except UnicodeError:
        fail('invalid_argument', 'Segment identifier must contain valid Unicode')
    if type(limit) is not int or not 1 <= limit <= 200 or type(verify) is not bool:
        fail('invalid_argument', 'limit must be 1 to 200 and verify must be boolean')
    selected = list(dict.fromkeys(node_ids))
    if graph is None and index_path is None:
        fail('storage_error', 'Source storage is unavailable')
    with indexed.connect(index_path) if index_path is not None else nullcontext(None) as db:
        meta_cache, adjacency_cache = {}, {}
        context_remaining = MAX_CONTEXT_RECORDS

        def metadata(name):
            if name not in meta_cache:
                if db is not None:
                    value = db.execute('SELECT n,length,sequence IS NOT NULL AS available FROM segments WHERE name=?', (name,)).fetchone()
                    if value is not None:
                        value = dict(value)
                else:
                    segment = graph['segments'].get(name)
                    value = None if segment is None else {'length': segment['length'], 'available': segment['sequence'] is not None}
                if value is None:
                    fail('not_found', 'Selected node does not exist', segment=name)
                meta_cache[name] = value
            return meta_cache[name]

        def adjacent(name, budget):
            if name in adjacency_cache:
                return adjacency_cache[name]
            item = metadata(name)
            if db is not None:
                # Separate indexed endpoint probes avoid whole-edge-table scans and
                # sorting all incident edges on hubs. Self links occur only once.
                columns = ('SELECT e,a,b,ao,bo,CASE WHEN length(CAST(overlap AS BLOB))<=128 THEN overlap ELSE NULL END AS overlap, '
                           'length(CAST(overlap AS BLOB)) AS overlap_bytes FROM edges ')
                rows = db.execute(columns + 'WHERE a=? LIMIT ?', (item['n'], budget + 1)).fetchall()
                if len(rows) <= budget:
                    rows += db.execute(columns + 'WHERE b=? AND a!=? LIMIT ?',
                                       (item['n'], item['n'], budget + 1 - len(rows))).fetchall()
                records = []
                for edge in rows[:budget]:
                    names = [db.execute('SELECT name FROM segments WHERE n=?', (edge[key],)).fetchone()[0] for key in ('a', 'b')]
                    records.append({'record_id': edge['e'], 'from': names[0], 'from_orient': edge['ao'],
                                    'to': names[1], 'to_orient': edge['bo'], 'overlap': edge['overlap'] if edge['overlap'] is not None else '*',
                                    'overlap_omitted': edge['overlap'] is None, 'overlap_bytes': edge['overlap_bytes']})
                complete = len(rows) <= budget
            else:
                rows = [(i, e) for i, e in enumerate(graph['links'], 1) if e['from'] == name or e['to'] == name]
                records = [{'record_id': i, **{k: e[k] for k in ('from', 'from_orient', 'to', 'to_orient', 'overlap')}} for i, e in rows[:budget]]
                for record in records:
                    size = len(record['overlap'].encode('utf-8'))
                    record['overlap_bytes'] = size
                    record['overlap_omitted'] = size > indexed.MAX_DISPLAY_OVERLAP_BYTES
                    if record['overlap_omitted']:
                        record['overlap'] = '*'
                complete = len(rows) <= budget
            adjacency_cache[name] = records, complete
            return records, complete

        records, truncated = {}, False
        for name in selected:
            found, complete = adjacent(name, max(0, MAX_RECORDS - len(records)))
            truncated |= not complete
            for record in found:
                records[record['record_id']] = record
        groups = {}
        for record in records.values():
            ends = tuple(sorted(_ends(record)))
            groups.setdefault(ends, []).append(record)
        truncated |= len(groups) > limit
        connections = []
        for ends, claims in sorted(groups.items())[:limit]:
            for claim in claims:
                claim['overlap_info'] = {'kind': 'omitted', 'bases': None} if claim['overlap_omitted'] else _overlap_info(claim['overlap'])
            connections.append({'id': 'connection_' + hashlib.sha256(json.dumps(ends).encode()).hexdigest()[:20],
                                'endpoints': [{'segment': n, 'side': side} for n, side in ends],
                                'self_link': ends[0][0] == ends[1][0], 'record_count': len(claims),
                                'records': claims, 'declared_overlap_bp': claims[0]['overlap_info']['bases'] if len({c['overlap'] for c in claims}) == 1 else None, 'overlap_conflict': len({c['overlap'] for c in claims}) > 1,
                                'verification': {'status': 'not_requested'}})
        context_names = list(dict.fromkeys(selected + [e['segment'] for c in connections for e in c['endpoints']]))
        nodes = []
        for name in context_names:
            if name in adjacency_cache:
                found, complete = adjacency_cache[name]
            else:
                found, complete = adjacent(name, context_remaining)
                context_remaining -= len(found)
            ports = {'L': set(), 'R': set()}
            for record in found:
                a, b = _ends(record)
                if a[0] == name:
                    ports[a[1]].add(b)
                if b[0] == name:
                    ports[b[1]].add(a)
            nodes.append({'segment': name, 'length': metadata(name)['length'], 'complete': complete,
                          'left_degree': len(ports['L']) if complete else None, 'right_degree': len(ports['R']) if complete else None,
                          'left_observed': len(ports['L']), 'right_observed': len(ports['R'])})
        total_bases = 0

        def fetch(name, orientation, suffix, count):
            item = metadata(name)
            if not item['available']:
                return None, 'Sequence is absent from at least one endpoint.'
            if item['length'] is None or count > item['length']:
                return None, 'Reported overlap exceeds an endpoint length or its length is unknown.'
            # Native interval then orientation, without loading the whole segment.
            start = item['length'] - count if suffix == (orientation == '+') else 0
            sequence = (db.execute('SELECT substr(sequence,?,?) FROM segments WHERE name=?', (start + 1, count, name)).fetchone()[0]
                        if db is not None else graph['segments'][name]['sequence'][start:start + count])
            if len(sequence) != count:
                return None, 'Stored sequence interval is shorter than reported.'
            return reverse_complement(sequence) if orientation == '-' else sequence, None

        if verify:
            for connection in connections:
                claim = connection['records'][0]
                count = claim['overlap_info']['bases']
                reason = None
                if any(c['overlap_omitted'] for c in connection['records']):
                    reason = 'An overlap CIGAR exceeds the 128-byte display limit and was omitted.'
                elif connection['overlap_conflict']:
                    reason = 'Source records assert differing overlap CIGARs; inspect each claim.'
                elif count is None:
                    reason = 'Only a simple kM overlap can be compared position by position.'
                elif count > MAX_OVERLAP:
                    reason = 'Overlap exceeds the 100000 bp comparison cap.'
                elif total_bases + 2 * count > MAX_TOTAL_BASES:
                    reason = 'Request exceeds the 1000000 fetched-base budget.'
                if reason is None:
                    left, reason = fetch(claim['from'], claim['from_orient'], True, count)
                    if reason is None:
                        right, reason = fetch(claim['to'], claim['to_orient'], False, count)
                    # Charge both attempted intervals conservatively.
                    total_bases += 2 * count
                if reason is not None:
                    connection['verification'] = {'status': 'unavailable', 'reason': reason}
                else:
                    matches = sum(a == b for a, b in zip(left, right))
                    intervals = []
                    for name, orientation, suffix in ((claim['from'], claim['from_orient'], True), (claim['to'], claim['to_orient'], False)):
                        start = metadata(name)['length'] - count if suffix == (orientation == '+') else 0
                        intervals.append({'segment': name, 'orientation': orientation, 'start': start, 'end': start + count})
                    connection['verification'] = {'status': 'checked', 'bases': count, 'matches': matches,
                        'intervals': intervals, 'coordinate_system': 'zero_based_half_open_native_node',
                        'mismatches': count - matches, 'ambiguous_positions': sum(a not in 'ACGT' or b not in 'ACGT' for a, b in zip(left, right)),
                        'literal_equal': left == right}
        return {'source_id': row['id'], 'source_revision': row['revision'], 'selected_node_ids': selected,
                'connections': connections, 'nodes': nodes, 'truncated': truncated,
                'records_examined': len(records), 'total_fetched_bases': total_bases,
                'record_counts_complete': not any(not adjacency_cache[n][1] for n in selected),
                'limitations': LIMITATIONS, 'limits': {'selected_nodes': MAX_NODES, 'connections': limit,
                'source_records': MAX_RECORDS, 'context_records': MAX_CONTEXT_RECORDS,
                'bases_per_overlap': MAX_OVERLAP, 'total_fetched_bases': MAX_TOTAL_BASES}}
