"""Editable organization and explicitly asserted comparison correspondence.

Source bytes/revisions remain immutable. Context revisions deliberately invalidate
anchor activation so reassigning a sample never silently reuses an old mapping.
"""
import json
import re

from .gfa import fail, bounded_text
from . import indexed

MAX_ANCHORS = 256
CONTEXT_FIELDS = {
    'assembly': {'sample_id', 'assembly_run_id', 'producer', 'product'},
    'pangenome': {'collection_id', 'reference_id', 'reference_digest'},
}
SCHEMA = '''
CREATE TABLE IF NOT EXISTS source_contexts(
 source_id TEXT PRIMARY KEY REFERENCES sources(id), revision INTEGER NOT NULL,
 document TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS comparison_anchors(
 primary_source_id TEXT NOT NULL REFERENCES sources(id),
 secondary_source_id TEXT NOT NULL REFERENCES sources(id), revision INTEGER NOT NULL,
 document TEXT NOT NULL, PRIMARY KEY(primary_source_id, secondary_source_id));
'''


def validate(mode, value):
    if not isinstance(value, dict) or set(value) - CONTEXT_FIELDS[mode]:
        fail('invalid_argument', 'Context contains fields unsupported for source mode')
    result = {}
    for key, item in value.items():
        bounded_text(item, key, 256)
        if not item or any(ord(c) < 32 for c in item):
            fail('invalid_argument', 'Context fields must be nonempty strings up to 256 bytes', field=key)
        if item != item.strip():
            fail('invalid_argument', 'Context fields must not have surrounding whitespace', field=key)
        if key == 'reference_digest' and not re.fullmatch('[0-9a-f]{64}', item):
            fail('invalid_argument', 'reference_digest must be lowercase SHA256 hex for the exact shared reference')
        result[key] = item
    return result


def card(project, row):
    saved = project.connection.execute('SELECT revision,document FROM source_contexts WHERE source_id=?', (row['id'],)).fetchone()
    return {'context': json.loads(saved['document']) if saved else {},
            'context_revision': saved['revision'] if saved else 0}


def set_context(project, args):
    from .core import encode, integer
    row = project._source(args['source_id'])
    value = validate(row['mode'], args['context'])
    expected = integer(args['expected_revision'], 'expected_revision', 0, 1000000000)
    with project.transaction():
        previous = card(project, row)
        if previous['context_revision'] != expected:
            fail('revision_conflict', 'Source context changed', expected_revision=expected,
                 actual_revision=previous['context_revision'])
        # Idempotent assignment should not invalidate correspondence.
        if previous['context'] != value:
            project.connection.execute('INSERT OR REPLACE INTO source_contexts VALUES (?,?,?)',
                                       (row['id'], expected + 1, encode(value)))
    return project._card(row)


def eligibility(left, right, lc, rc):
    reasons = []
    if left['id'] == right['id']:
        reasons.append('Choose two different source snapshots.')
    if left['mode'] != right['mode']:
        reasons.append('Assembly and pangenome sources cannot be overlaid together.')
    elif left['mode'] == 'assembly':
        if lc.get('producer') != 'hifiasm' or rc.get('producer') != 'hifiasm':
            reasons.append('Both sources must explicitly identify HiFiASM as their producer.')
        if not lc.get('sample_id') or lc.get('sample_id') != rc.get('sample_id'):
            reasons.append('Both sources must belong to the same explicit sample.')
        if not lc.get('assembly_run_id') or lc.get('assembly_run_id') != rc.get('assembly_run_id'):
            reasons.append('Both sources must belong to the same HiFiASM assembly run.')
    else:
        if not lc.get('reference_digest') or lc.get('reference_digest') != rc.get('reference_digest'):
            reasons.append('Pangenome overlays require the same exact reference SHA256; names and collections alone do not establish correspondence.')
    return reasons


def validate_anchors(project, left, right, anchors):
    if not isinstance(anchors, list) or len(anchors) > MAX_ANCHORS:
        fail('invalid_argument', 'anchors must be a list of at most 256 pairs')
    seen_left, seen_right = set(), set()
    for anchor in anchors:
        if not isinstance(anchor, dict) or set(anchor) != {'primary', 'secondary'}:
            fail('invalid_argument', 'Every anchor must contain primary and secondary segment IDs')
        a, b = anchor['primary'], anchor['secondary']
        bounded_text(a, 'primary anchor', 1024)
        bounded_text(b, 'secondary anchor', 1024)
        if not a or not b:
            fail('invalid_argument', 'Anchor segment IDs must be nonempty bounded strings')
        if a in seen_left or b in seen_right:
            fail('invalid_argument', 'Anchor pairs must be one-to-one; duplicate segment IDs are not supported')
        seen_left.add(a)
        seen_right.add(b)
    for row, ids in ((left, seen_left), (right, seen_right)):
        if project._index_metadata(row):
            with indexed.connect(project._index_path(row)) as db:
                found = {r[0] for r in db.execute('SELECT name FROM segments WHERE name IN (' + ','.join('?' for _ in ids) + ')', tuple(ids))} if ids else set()
        else:
            found = set(project._graph(row)['segments']) & ids
        if found != ids:
            fail('not_found', 'Anchor segment does not exist in source snapshot', source_id=row['id'], segments=sorted(ids - found))
    return anchors


def query(project, args):
    left, right = (project._source(args[k]) for k in ('primary_source_id', 'secondary_source_id'))
    lc, rc = card(project, left), card(project, right)
    reasons = eligibility(left, right, lc['context'], rc['context'])
    saved = project.connection.execute('SELECT revision,document FROM comparison_anchors WHERE primary_source_id=? AND secondary_source_id=?',
                                       (left['id'], right['id'])).fetchone()
    binding = {'primary_source_revision': left['revision'], 'secondary_source_revision': right['revision'],
               'primary_context_revision': lc['context_revision'], 'secondary_context_revision': rc['context_revision']}
    doc = json.loads(saved['document']) if saved else None
    current = bool(doc and all(doc.get(k) == v for k, v in binding.items()))
    return {'primary_source_id': left['id'], 'secondary_source_id': right['id'], **binding,
            'eligible': not reasons, 'reasons': reasons,
            'anchors': doc['anchors'] if current and not reasons else [],
            'saved_anchors': doc['anchors'] if doc else [],
            'anchors_current': current, 'revision': saved['revision'] if saved else 0,
            'anchor_kind': 'user_asserted_segment_correspondence', 'sequence_validated': False,
            'limitations': ['Anchors assert segment correspondence, not sequence alignment or biological identity.',
                            'Context changes require confirming and saving anchors again.']}


def save(project, args):
    from .core import encode, integer
    expected = integer(args['expected_revision'], 'expected_revision', 0, 1000000000)
    with project.transaction():
        result = query(project, args)
        if not result['eligible']:
            fail('ineligible_comparison', 'Overlay provenance requirements are not satisfied', reasons=result['reasons'])
        if result['revision'] != expected:
            fail('revision_conflict', 'Comparison anchors changed', expected_revision=expected, actual_revision=result['revision'])
        for prefix in ('primary', 'secondary'):
            expected_context = integer(args['expected_' + prefix + '_context_revision'], 'expected context revision', 0, 1000000000)
            if result[prefix + '_context_revision'] != expected_context:
                fail('revision_conflict', 'Comparison source organization changed; review anchors again', source=prefix)
        left, right = (project._source(args[k]) for k in ('primary_source_id', 'secondary_source_id'))
        anchors = validate_anchors(project, left, right, args['anchors'])
        doc = {key: result[key] for key in ('primary_source_revision', 'secondary_source_revision', 'primary_context_revision', 'secondary_context_revision')}
        doc['anchors'] = anchors
        project.connection.execute('INSERT OR REPLACE INTO comparison_anchors VALUES (?,?,?,?)',
                                   (left['id'], right['id'], expected + 1, encode(doc)))
    return query(project, args)


def export_metadata(project):
    return {'source_contexts': [dict(r) for r in project.connection.execute('SELECT * FROM source_contexts ORDER BY source_id')],
            'comparison_anchors': [dict(r) for r in project.connection.execute('SELECT * FROM comparison_anchors ORDER BY primary_source_id,secondary_source_id')]}


def import_metadata(project, capsule, source_ids):
    """Caller owns transaction; reject conflicts instead of overwriting organization."""
    from .core import encode, integer
    capsule_context_revisions = {}
    for table, max_count, keys in (
        ('source_contexts', 50, {'source_id', 'revision', 'document'}),
        ('comparison_anchors', 2450, {'primary_source_id', 'secondary_source_id', 'revision', 'document'})):
        rows = capsule.get(table, [])
        if not isinstance(rows, list) or len(rows) > max_count:
            fail('invalid_capsule', 'Invalid context collection', collection=table)
        seen = set()
        for row in rows:
            if not isinstance(row, dict) or set(row) != keys or not isinstance(row['document'], str):
                fail('invalid_capsule', 'Malformed context record')
            revision = integer(row['revision'], 'context revision', 1, 1000000000)
            try:
                doc = json.loads(row['document'])
            except (ValueError, RecursionError):
                fail('invalid_capsule', 'Malformed context document')
            if table == 'source_contexts':
                ids = (row['source_id'],)
                id_keys = ('source_id',)
                if not isinstance(ids[0], str) or ids[0] not in source_ids:
                    fail('invalid_capsule', 'Context source is missing')
                validate(project._source(ids[0])['mode'], doc)
                capsule_context_revisions[ids[0]] = revision
            else:
                ids = (row['primary_source_id'], row['secondary_source_id'])
                id_keys = ('primary_source_id', 'secondary_source_id')
                if any(not isinstance(i, str) or i not in source_ids for i in ids) or ids[0] == ids[1]:
                    fail('invalid_capsule', 'Comparison source is missing or duplicated')
                left, right = (project._source(i) for i in ids)
                if not isinstance(doc, dict) or set(doc) != {'primary_source_revision', 'secondary_source_revision', 'primary_context_revision', 'secondary_context_revision', 'anchors'}:
                    fail('invalid_capsule', 'Malformed comparison document')
                for prefix, source in (('primary', left), ('secondary', right)):
                    if doc[prefix + '_source_revision'] != source['revision']:
                        fail('invalid_capsule', 'Comparison source revision mismatch')
                    bound_revision = integer(doc[prefix + '_context_revision'], 'context revision', 0, 1000000000)
                    supplied_revision = capsule_context_revisions.get(source['id'], 0)
                    if bound_revision > supplied_revision:
                        fail('invalid_capsule', 'Comparison anchor binding refers to a future context revision')
                validate_anchors(project, left, right, doc['anchors'])
                # Stale/ineligible mappings are retained as inactive evidence.
            if ids in seen:
                fail('invalid_capsule', 'Duplicate context record')
            seen.add(ids)
            where = ' AND '.join(k + '=?' for k in id_keys)
            existing = project.connection.execute('SELECT revision,document FROM ' + table + ' WHERE ' + where, ids).fetchone()
            if existing and (existing['revision'] != revision or json.loads(existing['document']) != doc):
                fail('context_conflict', 'Existing context or anchors differ from capsule; no organization was overwritten')
            if not existing:
                project.connection.execute('INSERT INTO ' + table + ' VALUES (' + ','.join('?' for _ in range(len(ids) + 2)) + ')', ids + (revision, encode(doc)))


def suggest(project, args):
    result = query(project, args)
    left = project._source(args['primary_source_id'])
    if not result['eligible'] or left['mode'] != 'pangenome':
        fail('ineligible_comparison', 'Reference anchor suggestions require eligible pangenomes with the same exact reference digest', reasons=result['reasons'])
    candidates = []
    duplicate_count = 0
    for prefix in ('primary', 'secondary'):
        data = project._query_graph_evidence({'source_id': args[prefix + '_source_id'], 'node_ids': args[prefix + '_node_ids'], 'walk_limit': 1})
        by_interval = {}
        for node in data['nodes']:
            ref = node.get('reference')
            if not ref or ref['rank'] != 0:
                continue
            if node.get('reference_multiplicity') != 1:
                duplicate_count += 1
                continue
            key = (ref['sequence'], ref['start'], ref['end'])
            by_interval.setdefault(key, []).append(node['id'])
        candidates.append({key: ids[0] for key, ids in by_interval.items() if len(ids) == 1})
    shared = sorted(set(candidates[0]) & set(candidates[1]))
    return {**result,
            'suggested_anchors': [{'primary': candidates[0][key], 'secondary': candidates[1][key]} for key in shared[:MAX_ANCHORS]],
            'suggestion_basis': 'unique_exact_rank0_reference_intervals',
            'suggestion_omissions': {'ambiguous_reference_nodes': duplicate_count, 'anchor_limit': max(0, len(shared) - MAX_ANCHORS)},
            'limitations': result['limitations'] + ['Suggestions use source-asserted rGFA coordinates and the user-declared exact reference digest; reference sequence was not verified.',
                'Only requested nodes with globally unique, exactly equal rank-zero reference intervals match. Split/merged or non-reference segments require another correspondence method.']}
