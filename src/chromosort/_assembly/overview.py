"""Whole-source component totals with bounded, explicitly scoped reference labels.

Only component rows are aggregated. Large graphs never hydrate their full node
or edge inventories. Reference labels describe observed evidence, not a claim
that every base in a component belongs exclusively to that chromosome.
"""
from collections import defaultdict
from contextlib import closing
import json
import sqlite3

from . import indexed, topology, reference_view, evidence
from .gfa import fail

MAX_ANCHOR_SEGMENTS = 65536
ANCHORS_PER_COMPONENT = 2048
MAX_REFERENCE_GROUPS = 512
LIMITATIONS = [
    'Every supported-link component contributes exactly once to these totals; the component list is paginated, not the aggregate inventory.',
    'Component base counts sum segment lengths, including overlaps and alternate sequence; they are not chromosome lengths.',
    'A reference label means observed reference evidence in a component, not exclusive chromosome identity or complete placement of its nodes.',
    'Unplaced / unassigned means no reference label was established here; it does not prove biological absence from a chromosome.',
    'Graph links and component membership do not establish scaffold joins. Drill-down remains bounded by the detailed-view segment budget.',
]


def _reference_assignments(directory, row, assignment):
    """Use producer assignments only from the exact-source bound cache."""
    path = reference_view._path(directory, row['id'])
    labels = defaultdict(set)
    if not path.is_file():
        return labels, 'not_prepared'
    with indexed.connect(path) as db:
        meta = json.loads(db.execute("SELECT value FROM meta WHERE key='provenance'").fetchone()[0])
        if meta['source_revision'] != row['revision']:
            return labels, 'stale'
        for item in db.execute('SELECT name,component,assignment FROM nodes WHERE assignment IS NOT NULL'):
            value = json.loads(item['assignment']).get('assigned_ref', '')
            # These are producer missing-value spellings, not chromosome labels.
            if not isinstance(value, str) or value.strip().lower() in ('', '.', '*', '-', 'na', 'n/a', 'none', 'unplaced', 'unassigned'):
                continue
            component = int(item['component']) if item['component'] is not None else int(assignment[item['name']][10:])
            labels[component].add(value)
    return labels, 'chromosort_assignments'


def _anchor_labels(db, graph, assignment):
    labels = defaultdict(set)
    inline_nodes = defaultdict(list)
    if graph is not None:
        # Inline sources are already bounded by the import budget. Group once,
        # rather than re-scan every node for every disconnected component.
        for name, node in graph['segments'].items():
            inline_nodes[int(assignment[name][10:])].append({'name': name, 'length': node['length'], 'tags': node['tags']})
    examined = 0
    fully_examined = 0
    for component in db.execute('SELECT c,node_count FROM components ORDER BY node_count DESC,c'):
        remaining = min(ANCHORS_PER_COMPONENT, MAX_ANCHOR_SEGMENTS - examined)
        if remaining <= 0:
            break
        if graph is None:
            nodes = db.execute('SELECT name,length,tags FROM segments WHERE component=? ORDER BY n LIMIT ?', (component['c'], remaining))
        else:
            nodes = inline_nodes[component['c']]
        seen = 0
        for node in nodes:
            if seen >= remaining:
                break
            seen += 1
            tags = json.loads(node['tags']) if isinstance(node['tags'], str) else node['tags']
            # Reuse the validated rGFA tag semantics without loading sequence.
            fields = ['S', node['name'], '*', *tags]
            if not any(tag.startswith('LN:') for tag in tags) and node['length'] is not None:
                fields.append('LN:i:' + str(node['length']))
            anchor = evidence._reference(fields)
            if anchor is not None and anchor['rank'] == 0:
                labels[component['c']].add(anchor['sequence'])
        examined += seen
        fully_examined += seen == component['node_count']
    return labels, {'segments_examined': examined, 'max_segments': MAX_ANCHOR_SEGMENTS,
                    'per_component_limit': ANCHORS_PER_COMPONENT, 'fully_examined_components': fully_examined,
                    'complete': fully_examined == db.execute('SELECT count(*) FROM components').fetchone()[0]}


def query(directory, row, group_id=None, offset=0, limit=100, *, index_path=None, graph=None):
    if group_id is not None and (not isinstance(group_id, str) or not group_id or len(group_id) > 8192):
        fail('invalid_argument', 'Invalid overview group_id')
    assignment = {}
    manager = indexed.connect(index_path) if index_path is not None else closing(sqlite3.connect(':memory:'))
    with manager as db:
        db.row_factory = sqlite3.Row
        if graph is not None:
            components, assignment, _ = topology.inventory(graph)
            db.execute('CREATE TABLE components(c INTEGER PRIMARY KEY,seed TEXT,node_count INTEGER,edge_count INTEGER,total_bases INTEGER,tip_count INTEGER,branch_count INTEGER,unknown_length_count INTEGER)')
            db.executemany('INSERT INTO components VALUES (?,?,?,?,?,?,?,?)', ((int(c['id'][10:]), c['seed'], c['node_count'], c['edge_count'], int(c['total_bases']), c['tip_count'], c['branch_count'], c['unknown_length_count']) for c in components))
        labels, status = _reference_assignments(directory, row, assignment)
        scan = None
        if status != 'chromosort_assignments' and row['mode'] == 'pangenome':
            labels, scan = _anchor_labels(db, graph, assignment)
            status = 'bounded_rgfa_anchors'
        basis = 'Chromosort assigned_ref (source-bound processing assignment)' if status == 'chromosort_assignments' else 'Observed rank-zero rGFA SN anchor; reference membership may be incomplete'
        names = {'unplaced': ('Unplaced / unassigned', 'unplaced'), 'multi-reference': ('Multiple observed references', 'multi-reference'),
                 'other-references': ('Additional observed references', 'multi-reference')}
        db.execute('CREATE TEMP TABLE overview_groups(c INTEGER PRIMARY KEY,g TEXT NOT NULL)')
        for component, references in labels.items():
            if len(references) == 1:
                name = next(iter(references))
                identifier = 'reference:' + name
                if identifier not in names and len(names) >= MAX_REFERENCE_GROUPS + 3:
                    identifier = 'other-references'
                else:
                    names[identifier] = (name[:512], 'reference')
            else:
                identifier = 'multi-reference'
            db.execute('INSERT INTO overview_groups VALUES (?,?)', (component, identifier))
        counts = 'count(*) AS component_count,coalesce(sum(node_count),0) AS node_count,coalesce(sum(edge_count),0) AS edge_count,coalesce(sum(total_bases),0) AS total_bases,coalesce(sum(unknown_length_count),0) AS unknown_length_count'
        groups = []
        for item in db.execute("SELECT coalesce(g,'unplaced') AS id," + counts + " FROM components LEFT JOIN overview_groups USING(c) GROUP BY coalesce(g,'unplaced') ORDER BY id"):
            result = dict(item)
            result['label'], result['kind'] = names[result['id']]
            result['total_bases'] = str(result['total_bases'])
            result['evidence_basis'] = basis if result['kind'] != 'unplaced' else 'No reference label established by the available evidence'
            groups.append(result)
        if group_id is not None and group_id not in {g['id'] for g in groups}:
            fail('not_found', 'Unknown overview group')
        totals = dict(db.execute('SELECT ' + counts + ' FROM components').fetchone())
        total_components = totals.pop('component_count')
        totals['total_bases'] = str(totals['total_bases'])
        matching = total_components if group_id is None else next(g['component_count'] for g in groups if g['id'] == group_id)
        where, params = ("WHERE coalesce(g,'unplaced')=?", [group_id]) if group_id is not None else ('', [])
        rows = db.execute("SELECT components.*,coalesce(g,'unplaced') AS group_id FROM components LEFT JOIN overview_groups USING(c) " + where + ' ORDER BY node_count DESC,c LIMIT ? OFFSET ?', [*params, limit, offset])
        page = []
        for item in rows:
            value = dict(item)
            value['id'] = indexed.component_id(value.pop('c'))
            value['total_bases'] = str(value['total_bases'])
            references = sorted(labels.get(int(value['id'][10:]), []))
            value['observed_references'] = [name[:512] for name in references[:8]]
            value['observed_references_truncated'] = len(references) > 8 or any(len(name) > 512 for name in references[:8])
            page.append(value)
        limitations = list(LIMITATIONS)
        if scan is not None:
            limitations.append('Reference anchor discovery examines at most 2,048 segments per component and 65,536 per source; additional references may be undiscovered. Topology totals remain complete.')
        if any(group['id'] == 'other-references' for group in groups):
            limitations.append('More than 512 distinct reference labels were observed; additional labels are aggregated without dropping any components.')
        return {'source_id': row['id'], 'source_revision': row['revision'], 'inventory_complete': True,
                'total_components': total_components, 'totals': totals, 'groups': groups, 'group_id': group_id,
                'components': page, 'matching_components': matching, 'offset': offset, 'limit': limit,
                'next_offset': offset + len(page) if offset + len(page) < matching else None,
                'reference_status': status, 'reference_anchor_scan': scan, 'limitations': limitations}
