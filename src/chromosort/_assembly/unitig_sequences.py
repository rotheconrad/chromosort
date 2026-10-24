"""Bounded source-qualified CTG/UTG sequence comparisons.

The linked view supplies coordinates, never sequence. Both source and context
revisions are checked before immutable native sequences are fetched. Eligibility
permits comparison; it does not assert incorporation or a validated join.
"""
from . import dotplot, sequence_view, unitig_intervals
from .gfa import fail

BINDINGS = ('source_revision', 'unitig_source_revision', 'context_revision', 'unitig_context_revision')
LIMITATIONS = [
    'Rows come from distinct, explicitly declared same-run HiFiASM sources. Shared names do not identify the same sequence.',
    'A selected interval comparison is independent evidence, not proof of unique unitig incorporation, biological copy identity or scaffolding validity.',
]


def _inputs(project, row):
    return {'index_path': project._index_path(row)} if project._index_metadata(row) else {'graph': project._graph(row)}


def query(project, args, *, alignment=False):
    ctg, utg, cc, uc = unitig_intervals.sources(project, args)
    binding = {'source_id': ctg['id'], 'unitig_source_id': utg['id'],
               'source_revision': ctg['revision'], 'unitig_source_revision': utg['revision'],
               'context_revision': cc['context_revision'], 'unitig_context_revision': uc['context_revision']}
    for key in BINDINGS:
        expected = args['expected_' + key]
        if type(expected) is not type(binding[key]):
            fail('invalid_argument', 'Expected revision has invalid type', field='expected_' + key)
        if expected != binding[key]:
            fail('revision_conflict', 'Contig/unitig evidence binding changed; reopen the interval overlay', field=key)
    selections = args['selections']
    if not isinstance(selections, list) or len(selections) != 2:
        fail('invalid_argument', 'Choose exactly one contig interval and one unitig interval')
    stripped, seen = [], []
    for item in selections:
        if not isinstance(item, dict) or item.get('source_id') not in (ctg['id'], utg['id']):
            fail('invalid_argument', 'Every interval must identify one of the bound sources')
        if item['source_id'] in seen:
            fail('invalid_argument', 'Choose one interval from each bound source')
        seen.append(item['source_id'])
        stripped.append({key: value for key, value in item.items() if key != 'source_id'})
    align = args.get('align', True)
    # Validate all rows before reading sequence or invoking a subprocess.
    if alignment:
        validated = sequence_view._validate(stripped, align)
    else:
        validated = dotplot._selections(stripped)
    rows, sequences, total = [], [], 0
    for source_id, selected, spec in zip(seen, stripped, validated):
        source = ctg if source_id == ctg['id'] else utg
        if alignment:
            fetched = sequence_view.query(source, [selected], False, **_inputs(project, source))
            row, bases = fetched['rows'][0], fetched['total_bases']
        else:
            inputs = _inputs(project, source)
            fetched_rows, fetched_sequences, bases = dotplot._fetch([spec], inputs.get('graph'), inputs.get('index_path'))
            row = fetched_rows[0]
            sequences.extend(fetched_sequences)
        total += bases
        row.update(index=len(rows), source_id=source['id'], source_revision=source['revision'],
                   role='contig' if source_id == ctg['id'] else 'unitig')
        rows.append(row)
    # Exactly two rows make the aggregate limits independent of per-source fetch.
    maximum = (sequence_view.MAX_BASES if alignment else dotplot.MAX_BASES) * 2
    if total > maximum:
        fail('limit_exceeded', 'Combined sequence intervals exceed the comparison budget')
    if alignment:
        result = sequence_view.align_rows(rows, total, align)
        result['fasta'] = ''.join('>row_' + str(i+1) + ' source_id=' + row['source_id'] +
            ' source_revision=' + row['source_revision'] + ' segment=' + row['segment'] +
            ' orientation=' + row['orientation'] + ' native=[' + str(row['start']) + ',' + str(row['end']) + ')\n' +
            (row['aligned_sequence'] if align else row['sequence']) + '\n'
            for i, row in enumerate(rows) if row['sequence'] is not None)
    else:
        result = dotplot.align_rows(rows, sequences, total)
    result.update(binding)
    result['limitations'] = result['limitations'] + LIMITATIONS
    result['limits'] = {**result['limits'], 'rows': 2, 'total_bases': maximum}
    return result
