"""Source-bound HiFiASM contribution candidates and bounded sequence interval evidence.

A records nominate associations only. Minimap2 blocks are independent evidence,
never accepted scaffolding joins or proof of unique biological incorporation.
"""
from contextlib import closing
from pathlib import Path
import json
import shutil
import sqlite3
import tempfile
import time

from . import context, dotplot, evidence, indexed
from .gfa import fail
from .sequence_view import _version

MAX_CONTIGS = 3
MAX_CANDIDATES = 32
MAX_PAIRS = 50000
MAX_BASES = 2000000
MAX_TOTAL = 8000000
MAX_OCCURRENCES = 256
LIMITATIONS = [
    'A records nominate construction associations from shared read names and positively overlapping read subregions; they are not nucleotide alignments.',
    'Each A-record occurrence is retained; counts are record pairs, not distinct reads or measured depth. Conflicting orientations remain explicit.',
    'Minimap2 asm5 aligns full available candidate sequences. All reported primary, secondary and split blocks are retained; this heuristic search is not exhaustive.',
    'Covered bases are the union of reported alignment extents, including indels within those extents, not proof that a unitig was uniquely incorporated.',
    'Native coordinates are zero-based half-open. Minus-strand unitigs run right-to-left along the forward contig.',
    'No alignment, missing sequence or a resource limit cannot establish absence of contribution. No graph, source sequence, walk or manual overlay anchor is modified.',
]


def _union(intervals, length):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    uncovered, cursor = [], 0
    for start, end in merged:
        if cursor < start:
            uncovered.append({'start': cursor, 'end': start})
        cursor = end
    if cursor < length:
        uncovered.append({'start': cursor, 'end': length})
    return sum(end - start for start, end in merged), uncovered


def _node(project, row, name, fetch=False):
    if project._index_metadata(row):
        with indexed.connect(project._index_path(row)) as db:
            item = db.execute('SELECT length, sequence IS NOT NULL AS available FROM segments WHERE name=?', (name,)).fetchone()
            if item is None:
                fail('not_found', 'Segment is absent from source', segment=name)
            sequence = db.execute('SELECT sequence FROM segments WHERE name=?', (name,)).fetchone()[0] if fetch else None
            return item['length'], bool(item['available']), sequence
    item = project._graph(row)['segments'].get(name)
    if item is None:
        fail('not_found', 'Segment is absent from source', segment=name)
    return item['length'], item['sequence'] is not None, item['sequence'] if fetch else None


def _candidates(project, ctg, utg, ids, deadline):
    paths = []
    for row in (ctg, utg):
        directory = project.directory / 'evidence' / row['id']
        if not evidence.ready(directory, row['revision'], require_contributions=True):
            fail('evidence_not_ready', 'Prepare graph evidence for both contig and unitig sources', source_id=row['id'])
        paths.append(evidence.cache_path(directory, row['revision']))
    result = {name: {} for name in ids}
    with closing(sqlite3.connect(paths[0].as_uri() + '?mode=ro', uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute('ATTACH DATABASE ? AS utg', (paths[1].as_uri() + '?mode=ro',))
        db.set_progress_handler(lambda: int(time.monotonic() > deadline), 10000)
        marks = ','.join('?' for _ in ids)
        try:
            rows = db.execute('''SELECT c.node AS ctg,u.node AS utg,c.occurrence AS co,u.occurrence AS uo,
                c.segment_start AS cs,u.segment_start AS us,c.strand AS cd,u.strand AS ud,
                max(c.read_start,u.read_start) AS rs,min(c.read_end,u.read_end) AS re
                FROM contributions c JOIN utg.contributions u ON c.read_name=u.read_name
                JOIN nodes cn ON cn.name=c.node JOIN utg.nodes un ON un.name=u.node
                WHERE c.node IN (''' + marks + ''') AND c.read_start<u.read_end AND u.read_start<c.read_end LIMIT ?''', (*ids, MAX_PAIRS + 1))
            for count, item in enumerate(rows):
                if count == MAX_PAIRS:
                    fail('limit_exceeded', 'More than 50000 contribution pairs; choose fewer contigs')
                bucket = result[item['ctg']]
                if item['utg'] not in bucket:
                    bucket[item['utg']] = {'unitig': item['utg'], 'shared_record_pairs': 0, 'orientations': {'+': 0, '-': 0}, 'occurrences': []}
                candidate = bucket[item['utg']]
                candidate['shared_record_pairs'] += 1
                strand = '+' if item['cd'] == item['ud'] else '-'
                candidate['orientations'][strand] += 1
                if len(candidate['occurrences']) < MAX_OCCURRENCES:
                    candidate['occurrences'].append({'contig_occurrence': item['co'], 'unitig_occurrence': item['uo'],
                        'contig_segment_start': item['cs'], 'unitig_segment_start': item['us'],
                        'contig_read_strand': item['cd'], 'unitig_read_strand': item['ud'],
                        'shared_read_start': item['rs'], 'shared_read_end': item['re'], 'strand': strand})
        except sqlite3.OperationalError as error:
            if 'interrupted' in str(error):
                fail('alignment_timeout', 'Contribution query exceeded its time budget')
            raise
        omissions, counts = {}, {}
        contig_counts = {name: db.execute("SELECT count(*) FROM contributions WHERE node=?", (name,)).fetchone()[0] for name in ids}
        for label, prefix in (('contig', ''), ('unitig', 'utg.')):
            metadata = json.loads(db.execute("SELECT value FROM " + prefix + "meta WHERE key='metadata'").fetchone()[0])
            omissions[label] = metadata['omissions'].get('invalid_a_records', 0)
            counts[label] = metadata.get('contribution_count', 0)
    return result, omissions, counts, contig_counts


def sources(project, args):
    """Resolve the explicitly declared same-run contig/unitig pair."""
    ctg, utg = project._source(args['source_id']), project._source(args['unitig_source_id'])
    cc, uc = context.card(project, ctg), context.card(project, utg)
    reasons = context.eligibility(ctg, utg, cc['context'], uc['context'])
    if ctg['mode'] != 'assembly':
        reasons.append('Unitig intervals require assembly sources.')
    if cc['context'].get('product') not in ('p_ctg', 'a_ctg', 'hap1.p_ctg', 'hap2.p_ctg') or uc['context'].get('product') not in ('p_utg', 'r_utg'):
        reasons.append('Declare a contig product and a p_utg or r_utg product.')
    if reasons:
        fail('comparison_ineligible', ' '.join(reasons))
    return ctg, utg, cc, uc


def query(project, args):
    ids = args['node_ids']
    if not isinstance(ids, list) or not 1 <= len(ids) <= MAX_CONTIGS:
        fail('invalid_argument', 'Choose one to three contigs')
    ids = [evidence._identifier(name, 'node_id') for name in ids]
    if len(set(ids)) != len(ids):
        fail('invalid_argument', 'Contigs must be distinct')
    ctg, utg, cc, uc = sources(project, args)
    lengths = {name: _node(project, ctg, name) for name in ids}
    deadline = time.monotonic() + dotplot.MAX_SECONDS
    candidates, omissions, counts, contig_counts = _candidates(project, ctg, utg, ids, deadline)
    executable = shutil.which('minimap2')
    if not executable:
        fail('aligner_unavailable', 'Install minimap2 to validate unitig intervals')
    total, remaining, contigs, fetched = 0, dotplot.MAX_OUTPUT, [], {}
    with tempfile.TemporaryDirectory(prefix='panspy-unitigs-') as temporary:
        def sequence_file(row, name, length):
            nonlocal total
            key = (row['id'], name)
            if key not in fetched:
                if total + length > MAX_TOTAL:
                    return None
                sequence = _node(project, row, name, True)[2]
                if sequence is None or len(sequence) != length:
                    fail('storage_error', 'Stored sequence length disagrees with source metadata')
                index = len(fetched)
                path = Path(temporary) / ('row_' + str(index) + '.fa')
                path.write_text('>row_' + str(index) + '\n' + sequence + '\n')
                fetched[key] = (path, {'index': index, 'start': 0, 'end': length})
                total += length
            return fetched[key]
        for name in ids:
            length, available, _ = lengths[name]
            if length is None:
                fail('sequence_unavailable', 'Contig length is unknown', segment=name)
            selected = sorted(candidates[name].values(), key=lambda c: (-c['shared_record_pairs'], c['unitig']))
            count = len(selected)
            item = {'segment': name, 'length': length, 'candidate_count': count, 'contribution_count': contig_counts[name],
                    'candidate_evidence_status': ('no_contig_contributions' if not contig_counts[name] else 'no_unitig_contributions' if not counts['unitig'] else 'shared_contributions' if count else 'no_shared_contributions'),
                    'candidates_truncated': count > MAX_CANDIDATES, 'omitted_candidates': max(0, count-MAX_CANDIDATES), 'candidates': []}
            all_intervals = []
            for candidate in selected[:MAX_CANDIDATES]:
                ulen, uavailable, _ = _node(project, utg, candidate['unitig'])
                candidate.update(length=ulen, blocks=[], aligned_bases=0, coverage=0,
                    orientation_conflict=all(candidate['orientations'].values()),
                    occurrences_truncated=candidate['shared_record_pairs'] > MAX_OCCURRENCES)
                if not available or not uavailable or ulen is None:
                    candidate['status'] = 'sequence_unavailable'
                elif length > MAX_BASES or ulen > MAX_BASES:
                    candidate['status'] = 'sequence_limit'
                else:
                    target, query = sequence_file(ctg, name, length), sequence_file(utg, candidate['unitig'], ulen)
                    if target is None or query is None:
                        candidate['status'] = 'sequence_limit'
                    else:
                        output, used = dotplot._run([executable, '-x', 'asm5', '-c', '--eqx', '-N', '20', '-t', '1', str(target[0]), str(query[0])],
                            Path(temporary)/'out.paf', Path(temporary)/'error.txt', deadline, remaining)
                        remaining -= used
                        blocks = dotplot._parse(output, query[1], target[1])
                        for block, line in zip(blocks, output.splitlines()):
                            block['alignment_type'] = 'secondary' if '\ttp:A:S' in line else 'primary'
                            if block['cigar'] is None:
                                fail('alignment_failed', 'Unitig alignment requires CIGAR')
                        candidate['blocks'] = blocks
                        candidate['status'] = 'aligned' if blocks else 'no_alignment'
                        intervals = [(b['target_start'], b['target_end']) for b in blocks]
                        candidate['aligned_bases'] = _union(intervals, length)[0]
                        candidate['coverage'] = candidate['aligned_bases'] / length if length else 0
                        candidate['sequence_orientation_conflict'] = any(not candidate['orientations'][b['strand']] for b in blocks)
                        all_intervals += intervals
                item['candidates'].append(candidate)
            item['aligned_bases'], item['uncovered'] = _union(all_intervals, length)
            item['coverage'] = item['aligned_bases'] / length if length else 0
            contigs.append(item)
    return {'source_id': ctg['id'], 'source_revision': ctg['revision'], 'unitig_source_id': utg['id'],
            'unitig_source_revision': utg['revision'], 'context_revision': cc['context_revision'],
            'unitig_context_revision': uc['context_revision'], 'contigs': contigs, 'invalid_a_records': omissions, 'contribution_counts': counts,
            'method': 'hifiasm_A_candidates_minimap2_asm5', 'aligner_version': _version(executable),
            'total_bases': total, 'coordinate_system': 'zero_based_half_open_native_node', 'limitations': LIMITATIONS,
            'limits': {'contigs': MAX_CONTIGS, 'candidates_per_contig': MAX_CANDIDATES, 'record_pairs': MAX_PAIRS,
                       'bases_per_sequence': MAX_BASES, 'total_bases': MAX_TOTAL, 'seconds': dotplot.MAX_SECONDS,
                       'output_bytes': dotplot.MAX_OUTPUT, 'occurrences_per_candidate': MAX_OCCURRENCES}}
