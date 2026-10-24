"""Bounded pairwise flank concordance, independent of the focal allele.

Exact words outside the core are unique in the two complete reference segments,
not necessarily in the genome. These are deterministic evidence labels, not
probabilities, genotypes, or assignments of a read to a unique biological copy.
"""
from collections import Counter

from . import unitig_intervals
from .gfa import reverse_complement

K = 31
MIN_Q = 20
OFFSET = 100
MAX_REFERENCE_BASES = 500000
MAX_READS = 500
MAX_READ_BASES = 10000000
CLASSES = ('primary', 'comparison', 'conflicting', 'insufficient', 'unlocalized')
LIMITATIONS = [
    'Flank labels compare these two contigs only; marker uniqueness is checked in both complete contigs and both strands, not the whole genome.',
    'Both sides must contain qualifying nonoverlapping markers for one contig, with no qualifying marker for the other. Missing evidence does not support the other contig.',
    'The focal anchor-to-anchor sequence is excluded. Local exact sequence class, assembler membership and whole-read mapper placement do not decide flank concordance.',
    'Exact 31-base matches require every base to have Phred+33 Q20 or higher, a unique occurrence in the core-oriented read, the expected side and an offset within 100 bp of the corresponding core edge.',
    'Overlapping matches are collapsed into an ordered nonoverlapping chain in reference and read. Marker counts are not independent statistical votes or posterior probabilities.',
    'Read length, errors, repeats, divergent sequence and structural differences can leave evidence insufficient or conflicting. This is not a genotype or an assembly-correction decision.',
]


def canonical(word):
    return min(word, reverse_complement(word))


def _empty(status, flank_bases, message=None):
    value = dict(status=status, method='pairwise_unique_exact_flank_words_v1', k=K,
                 flank_bases=flank_bases, min_base_quality=MIN_Q,
                 offset_tolerance=OFFSET, counts={key:0 for key in CLASSES},
                 targets=[], cross_tab={}, limitations=LIMITATIONS)
    if message:
        value['message'] = message
    return value


def analyze(project, source, hypotheses, raw_reads, classified, flank_bases):
    references = [hypotheses['rows'][0], hypotheses['rows'][2]]
    lengths = [unitig_intervals._node(project, source, row['segment'])[0] for row in references]
    if sum(lengths) > MAX_REFERENCE_BASES:
        return _empty('limit_exceeded', flank_bases, 'Longer-flank comparison is bounded to 500,000 total reference bases.'), {}
    targets = [dict(row, sequence=unitig_intervals._node(project, source, row['segment'], True)[2]) for row in references]
    return compare(targets, raw_reads, classified, flank_bases)


def compare(targets, raw_reads, classified, flank_bases):
    """Pure comparison entrypoint; target sequences are complete native strings."""
    result = _empty('ready', flank_bases)
    if len(raw_reads) > MAX_READS or sum(len(row[1]) for row in raw_reads) > MAX_READ_BASES:
        return _empty('limit_exceeded', flank_bases, 'Longer-flank comparison is bounded to 500 reads and 10 million read bases; local sequence counts remain available.'), {}
    if sum(len(row['sequence']) for row in targets) > MAX_REFERENCE_BASES:
        return _empty('limit_exceeded', flank_bases, 'Longer-flank comparison is bounded to 500,000 total reference bases.'), {}
    oriented = []
    candidates = []
    for index, row in enumerate(targets):
        seq = row['sequence'] if row['orientation'] == '+' else reverse_complement(row['sequence'])
        a,b = (row['start'],row['end']) if row['orientation'] == '+' else (len(seq)-row['end'],len(seq)-row['start'])
        oriented.append((seq,a,b))
        for start,end,side in ((max(0,a-flank_bases),a,'left'), (b,min(len(seq),b+flank_bases),'right')):
            for pos in range(start,end-K+1):
                word = seq[pos:pos+K]
                if set(word) <= set('ACGT'):
                    candidates.append((index,pos,word,side,canonical(word)))
    # Count only candidate words, but scan every base of both complete references.
    keys = {row[4] for row in candidates}
    occurrences = Counter()
    for seq,_,_ in oriented:
        for i in range(len(seq)-K+1):
            key = canonical(seq[i:i+K])
            if key in keys:
                occurrences[key] += 1
    markers = {word:(index,pos,side) for index,pos,word,side,key in candidates if occurrences[key] == 1}
    for index,row in enumerate(targets):
        counts = Counter(side for target,_,side in markers.values() if target == index)
        result['targets'].append(dict(role=row['role'], segment=row['segment'],
            source_id=row['source_id'], source_revision=row['source_revision'],
            orientation=row['orientation'], core_start=row['start'], core_end=row['end'],
            marker_counts={side:counts[side] for side in ('left','right')}))
    by_read = {}
    for name, sequence, quality in raw_reads:
        core = classified[name]
        evidence = {role:dict(left=0,right=0,markers=[],omitted_markers=0) for role in ('contig','comparison')}
        item = dict(classification='unlocalized', evidence=evidence)
        if core['orientation'] is not None:
            forward = core['orientation'] == '+'
            read = sequence if forward else reverse_complement(sequence)
            quals = quality if forward else quality[::-1]
            a,b = (core['start'],core['end']) if forward else (len(read)-core['end'],len(read)-core['start'])
            positions = {}
            for j in range(len(read)-K+1):
                word = read[j:j+K]
                if word in markers:
                    if word in positions:
                        positions[word] = None  # repeated anywhere, including the core
                    else:
                        positions[word] = j
            low_quality = [0]
            for q in quals:
                low_quality.append(low_quality[-1]+int(ord(q)-33 < MIN_Q))
            hits = [[],[]]
            for word,j in positions.items():
                if j is None or low_quality[j+K] != low_quality[j]:
                    continue
                index,pos,side = markers[word]
                _,ca,cb = oriented[index]
                if (side == 'left' and j+K > a) or (side == 'right' and j < b):
                    continue
                delta = (j-a)-(pos-ca) if side == 'left' else (j-b)-(pos-cb)
                if abs(delta) <= OFFSET:
                    hits[index].append((pos,j,side,delta,min(ord(q)-33 for q in quals[j:j+K])))
            for index,items in enumerate(hits):
                accepted = []
                for hit in sorted(items):
                    if not accepted or (hit[0] >= accepted[-1][0]+K and hit[1] >= accepted[-1][1]+K):
                        accepted.append(hit)
                detail = evidence[targets[index]['role']]
                side_counts = Counter(hit[2] for hit in accepted)
                detail.update(left=side_counts['left'],right=side_counts['right'])
                shown = Counter()
                for pos,j,side,delta,q in accepted:
                    if shown[side] >= 8:
                        detail['omitted_markers'] += 1
                        continue
                    shown[side] += 1
                    ref = targets[index]
                    rs,re = (pos,pos+K) if ref['orientation'] == '+' else (len(ref['sequence'])-pos-K,len(ref['sequence'])-pos)
                    qs,qe = (j,j+K) if forward else (len(read)-j-K,len(read)-j)
                    detail['markers'].append(dict(reference_start=rs,reference_end=re,read_start=qs,read_end=qe,
                        side=side,minimum_quality=q,offset_error=delta))
            present = [role for role,detail in evidence.items() if detail['left']+detail['right']]
            if len(present) > 1:
                item['classification'] = 'conflicting'
            elif len(present) == 1 and all(evidence[present[0]][side] for side in ('left','right')):
                item['classification'] = 'primary' if present[0] == 'contig' else 'comparison'
            else:
                item['classification'] = 'insufficient'
        by_read[name] = item
        result['counts'][item['classification']] += 1
        cross = result['cross_tab'].setdefault(core['classification'], {key:0 for key in CLASSES})
        cross[item['classification']] += 1
    return result, by_read
