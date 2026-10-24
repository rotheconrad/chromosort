"""Source-bound base inspection of existing pairwise flank markers.

Anchor correspondence and a display alignment are evidence, not an error model,
copy assignment, or an assembly-correction recommendation.
"""
from contextlib import closing
import json
import sqlite3

from . import read_support, sequence_view, unitig_intervals
from .gfa import DomainError, fail, reverse_complement

LOCATOR = ('reference_start', 'reference_end', 'read_start', 'read_end')
MAX_OFFSET = 300
LIMITATIONS = [
    'Marker inspection uses the same imported read subset and verified marker rule as the flank tracks. It does not add independent reads or change flank labels.',
    'Other-contig correspondence requires shared 25-base anchors unique in both complete contigs on both strands, the core orientation, and core-relative offsets within 300 bp. It does not establish genome-wide uniqueness.',
    'MAFFT is a display alignment. Gap placement in repeated sequence can be ambiguous; gaps and unknown bases are counted separately from ACGT comparisons.',
    'High-quality matches to different contigs are compatible with shared or mosaic sequence. Quality scores and these two contigs alone cannot distinguish sequencing error, true variation, chimeric reads, or another repeat copy.',
]


def _oriented(row, sequence):
    return sequence if row['orientation'] == '+' else reverse_complement(sequence)


def _coords(row, start, end, length):
    return (start, end) if row['orientation'] == '+' else (length-end, length-start)


def _window(row, sequence, start, end, marker=None, quality=None):
    """Crop an oriented sequence, then report native half-open coordinates."""
    a, b = _coords(row, start, end, len(sequence))
    value = {key: row[key] for key in ('role', 'segment', 'orientation')}
    for key in ('source_id', 'source_revision'):
        if key in row:
            value[key] = row[key]
    value.update(start=a, end=b, node_length=len(sequence), sequence=_oriented(row, sequence)[start:end],
                 aligned_sequence=None, native_positions=[], marker_mask=[], aligned_qualities=[], qualities=None)
    value['marker_start'], value['marker_end'] = marker if marker else (None, None)
    if quality is not None:
        value['qualities'] = [ord(q)-33 for q in (quality if row['orientation'] == '+' else quality[::-1])[start:end]]
    return value


def locate(target, other, target_sequence, other_sequence, marker, padding):
    """Choose shared anchor boundaries inside the requested target context.

    Both anchors must independently be unique on both strands of both complete
    contigs. Never infer an opposite-contig interval from coordinates alone.
    """
    seq, alt = _oriented(target, target_sequence), _oriented(other, other_sequence)
    a, b = _coords(target, marker['reference_start'], marker['reference_end'], len(seq))
    start, end = max(0, a-padding), min(len(seq), b+padding)
    ta, tb = _coords(target, target['start'], target['end'], len(seq))
    oa, ob = _coords(other, other['start'], other['end'], len(alt))
    side = 'left' if b <= ta else 'right'
    target_edge, other_edge = (ta,oa) if side == 'left' else (tb,ob)
    def candidates(positions):
        out = []
        for pos in positions:
            word = seq[pos:pos+25]
            if len(word) == 25 and read_support._unique(word, seq) and read_support._unique(word, alt):
                at = alt.find(word)
                error = (at-other_edge)-(pos-target_edge)
                if abs(error) <= MAX_OFFSET:
                    out.append((pos,at,error))
        return out
    left = candidates(range(start,a-24))
    right = candidates(range(end-25,b-1,-1))
    for l,ol,le in left:
        for r,orr,re in right:
            if ol+25 <= orr and orr+25-ol <= 1000:
                return dict(target_start=l,target_end=r+25,other_start=ol,other_end=orr+25,
                            left_offset_error=le,right_offset_error=re,anchor_bases=25,
                            offset_tolerance=MAX_OFFSET,orientation=other['orientation'])
    return None


def annotate(rows, aligned):
    for row, sequence in zip(rows, aligned):
        row['aligned_sequence'] = sequence
        positions, mask, qualities = [], [], []
        index = 0
        for base in sequence:
            if base == '-':
                positions.append(None); mask.append(False); qualities.append(None)
                continue
            pos = row['start']+index if row['orientation'] == '+' else row['end']-1-index
            positions.append(pos)
            mask.append(row['marker_start'] is not None and row['marker_start'] <= pos < row['marker_end'])
            qualities.append(row['qualities'][index] if row['qualities'] is not None else None)
            index += 1
        row.update(native_positions=positions, marker_mask=mask, aligned_qualities=qualities)
    if len(rows) != 3:
        return None
    counts = dict(shared_reference_columns=0,reference_difference_columns=0,read_matches_contig=0,
                  read_matches_comparison=0,read_matches_neither=0,gap_columns=0,ambiguous_columns=0,
                  shared_read_matches=0,shared_read_mismatches=0)
    for c,p,r in zip(*aligned):
        if '-' in (c,p,r):
            counts['gap_columns'] += 1
        elif any(base not in 'ACGT' for base in (c,p,r)):
            counts['ambiguous_columns'] += 1
        elif c == p:
            counts['shared_reference_columns'] += 1
            counts['shared_read_matches' if r == c else 'shared_read_mismatches'] += 1
        else:
            counts['reference_difference_columns'] += 1
            counts['read_matches_contig' if r == c else 'read_matches_comparison' if r == p else 'read_matches_neither'] += 1
    return counts


def query(project, args):
    name = read_support._text(args['read_name'], 'read name', 512)
    role, marker, padding = args['marker_role'], args['marker'], args.get('padding',50)
    expected = args['expected_reads_sha256']
    if role not in ('contig','comparison') or type(padding) is not int or padding not in (50,100,250):
        fail('invalid_argument', 'Invalid marker role or padding')
    if not isinstance(expected,str) or len(expected) != 64 or any(c not in '0123456789abcdef' for c in expected):
        fail('invalid_argument','Expected read checksum must be a SHA256 digest')
    if not isinstance(marker,dict) or set(marker) != set(LOCATOR) or any(type(marker[k]) is not int or marker[k] < 0 for k in LOCATOR):
        fail('invalid_argument','Marker must contain four nonnegative integer native coordinates')
    if any(marker[end]-marker[start] != 31 for start,end in [('reference_start','reference_end'),('read_start','read_end')]):
        fail('invalid_argument','Expected an existing 31-base flank marker')
    clean = {key:value for key,value in args.items() if key not in ('read_name','marker_role','marker','padding','expected_reads_sha256')}
    evidence = read_support.query(project,{**clean,'align':False},inspect_read=name)
    if evidence['status'] != 'ready' or (evidence.get('flank_analysis') or {}).get('status') != 'ready':
        fail('evidence_unavailable','Current source-bound flank evidence could not be recomputed',status=evidence['status'])
    if evidence['readset']['reads_sha256'] != expected:
        fail('revision_conflict','Imported reads changed since the marker was selected')
    reads = evidence['read_rows']
    if len(reads) != 1:
        fail('not_found','Read is not in this imported evidence set')
    read = reads[0]
    markers = ((read.get('flank_support') or {}).get('evidence',{}).get(role) or {}).get('markers',[])
    verified = next((m for m in markers if all(m[k] == marker[k] for k in LOCATOR)),None)
    if verified is None:
        fail('invalid_argument','Marker does not match recomputed flank evidence for this read')
    binding = evidence['readset']['binding']
    with closing(sqlite3.connect(read_support._path(project,binding).as_uri()+'?mode=ro',uri=True)) as db:
        # One read transaction pins metadata and bases to the same import snapshot.
        db.execute('BEGIN')
        current = json.loads(db.execute('SELECT value FROM meta').fetchone()[0])
        if current['id'] != evidence['readset']['id'] or current['reads_sha256'] != expected:
            fail('revision_conflict','Read evidence changed during marker inspection')
        raw = db.execute('SELECT sequence,quality FROM reads WHERE name=?',(name,)).fetchone()
    if raw is None:
        fail('revision_conflict','Read disappeared during marker inspection')
    references = [evidence['hypotheses']['rows'][0],evidence['hypotheses']['rows'][2]]
    target = next(row for row in references if row['role'] == role)
    other = next(row for row in references if row['role'] != role)
    source = project._source(args['source_id'])
    sequences = {row['role']:unitig_intervals._node(project,source,row['segment'],True)[2] for row in references}
    correspondence = locate(target,other,sequences[role],sequences[other['role']],marker,padding)
    a,b = _coords(target,marker['reference_start'],marker['reference_end'],len(sequences[role]))
    target_start,target_end = max(0,a-padding),min(len(sequences[role]),b+padding)
    if correspondence:
        target_start,target_end = correspondence['target_start'],correspondence['target_end']
    rows = [_window(target,sequences[role],target_start,target_end,(marker['reference_start'],marker['reference_end']))]
    if correspondence:
        rows.append(_window(other,sequences[other['role']],correspondence['other_start'],correspondence['other_end']))
    read_ref = dict(role='read',segment=name,orientation=read['orientation'])
    ra,rb = _coords(read_ref,marker['read_start'],marker['read_end'],len(raw[0]))
    rows.append(_window(read_ref,raw[0],max(0,ra-padding),min(len(raw[0]),rb+padding),(marker['read_start'],marker['read_end']),raw[1]))
    rows.sort(key=lambda row: ('contig','comparison','read').index(row['role']))
    result = dict(**binding,status='ready' if correspondence else 'unresolved_comparison',rows=rows,
                  requested_selections=args['selections'],requested_comparison_contig=args['comparison_contig'],
                  requested_flank_bases=args.get('flank_bases',20000),requested_padding=padding,
                  requested_read_name=name,requested_marker_role=role,requested_marker=marker,
                  reads_sha256=expected,readset_id=current['id'],verified_marker=verified,
                  flank_classification=read['flank_support']['classification'],local_classification=read['classification'],
                  correspondence=correspondence,summary=None,limitations=LIMITATIONS,
                  alignment=dict(status='alignment_unavailable',columns=None,aligner_version=None))
    if not correspondence:
        result['missing_reference'] = dict(role=other['role'],segment=other['segment'],message='No unique ordered shared 25-base anchors in the requested context and expected core-relative locus. Target and read bases remain available; try a wider context.')
    try:
        aligned,version = sequence_view._mafft([row['sequence'] for row in rows])
    except DomainError as error:
        result['alignment'].update(message=error.message,error_code=error.code)
    else:
        result['summary'] = annotate(rows,aligned)
        result['alignment'].update(status='aligned',columns=len(aligned[0]),aligner_version=version)
    return result
