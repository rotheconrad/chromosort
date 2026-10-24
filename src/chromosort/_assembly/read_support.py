"""Bounded HiFi read snapshots and exact shared-flank allele inspection.

Recruitment is supplied provenance, not a mapping claim. Exact classification
uses the whole anchor-to-anchor sequence and never votes on a CIGAR coordinate.
"""
from contextlib import closing
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import tempfile

from . import sequence_view, unitig_intervals, unitig_sequences, read_flanks
from .gfa import DomainError, fail, reverse_complement

FORMAT = 'panspy-hifi-read-evidence-v1'
MAX_FILE = 128 * 1024 * 1024
MAX_READS = 10000
MAX_READ_LENGTH = 100000
MAX_BASES = 50000000
MAX_WINDOW = 1000
ANCHOR = 25
BINDINGS = ('source_id', 'unitig_source_id', *unitig_sequences.BINDINGS)
CLASSES = ('contig_exact', 'unitig_exact', 'other', 'ambiguous', 'not_spanning')
COMPARISON_CLASSES = ('contig_exact', 'unitig_exact', 'comparison_exact', 'shared_exact', 'other', 'ambiguous', 'not_spanning')
LIMITATIONS = [
    'Counts describe this imported read subset and its declared recruitment scope, not whole-genome coverage or a genotype.',
    'Exact matching requires both shared 25-base anchors in one orientation and the complete intervening sequence. Errors can prevent classification; other sequences are not forced to the nearest allele.',
    'Anchor uniqueness is checked only in the complete selected contig and unitig, on both strands. It does not prove a unique genomic locus.',
    'Read names are counted once. A-record membership describes assembly construction association, not independent read mapping or locus evidence.',
    'FASTQ Phred+33 qualities are displayed without quality-weighted voting. No posterior probability or assembly-correction recommendation is calculated.',
    'Mapping summaries, when supplied, are producer-reported evidence separate from the exact allele counts. Read matches can originate from repeated copies.',
    'MAFFT is a display alignment only; exact support counts are calculated before alignment. Gaps can shift within repeats.',
]


def _binding(project, args):
    ctg, utg, cc, uc = unitig_intervals.sources(project, args)
    value = dict(source_id=ctg['id'], unitig_source_id=utg['id'], source_revision=ctg['revision'],
                 unitig_source_revision=utg['revision'], context_revision=cc['context_revision'],
                 unitig_context_revision=uc['context_revision'])
    for key in unitig_sequences.BINDINGS:
        expected = args['expected_' + key]
        if type(expected) is not type(value[key]):
            fail('invalid_argument', 'Invalid expected revision type', field=key)
        if expected != value[key]:
            fail('revision_conflict', 'Read evidence source or context changed', field=key)
    return value, cc['context'], (ctg, utg)


def _path(project, binding):
    key = hashlib.sha256(json.dumps(binding, sort_keys=True).encode()).hexdigest()
    return project.directory / 'read-evidence' / (key + '.sqlite3')


def _text(value, field, maximum=4096):
    if not isinstance(value, str) or not value or len(value) > maximum or any(ord(c) < 32 for c in value):
        fail('invalid_argument', 'Invalid ' + field)
    return value


def prepare(project, args):
    binding, context, _ = _binding(project, args)
    folder = Path(_text(args['directory'], 'directory')).expanduser().resolve()
    temporary = None
    try:
        with (folder / 'manifest.json').open('rb') as manifest_stream:
            manifest_bytes = manifest_stream.read(262145)
        if len(manifest_bytes) > 262144:
            fail('limit_exceeded', 'Read manifest exceeds 256 KiB')
        manifest = json.loads(manifest_bytes)
        json.dumps(manifest, allow_nan=False)
        if not isinstance(manifest, dict) or manifest.get('format') != FORMAT:
            fail('invalid_argument', 'Unsupported read evidence manifest')
        for key, value in binding.items():
            if type(manifest.get(key)) is not type(value) or manifest.get(key) != value:
                fail('revision_conflict', 'Read manifest does not match current source binding', field=key)
        for key in ('sample_id', 'assembly_run_id'):
            if manifest.get(key) != context.get(key):
                fail('comparison_ineligible', 'Read manifest sample/run differs from graph context', field=key)
        if manifest.get('technology') != 'HiFi':
            fail('invalid_argument', 'This read inspector requires declared HiFi reads')
        _text(manifest.get('scope'), 'recruitment scope')
        if not isinstance(manifest.get('provenance'), dict):
            fail('invalid_argument', 'Read provenance must be an object')
        _validate_provenance(manifest['provenance'], binding)
        expected = manifest.get('reads_sha256')
        if not isinstance(expected, str) or len(expected) != 64 or any(c not in '0123456789abcdef' for c in expected):
            fail('invalid_argument', 'Invalid reads.fastq SHA256')
        source = folder / 'reads.fastq'
        before = source.stat()
        if not source.is_file() or before.st_size > MAX_FILE:
            fail('limit_exceeded', 'FASTQ exceeds 128 MiB')
        output = _path(project, binding)
        output.parent.mkdir(parents=True, exist_ok=True)
        fd, temporary = tempfile.mkstemp(prefix='read-', suffix='.sqlite3', dir=output.parent)
        os.close(fd)
        digest, total, records, duplicates = hashlib.sha256(), 0, 0, 0
        with closing(sqlite3.connect(temporary)) as db, db, source.open('rb') as stream:
            db.executescript('CREATE TABLE reads(name TEXT PRIMARY KEY, sequence TEXT NOT NULL, quality TEXT NOT NULL); CREATE TABLE meta(value TEXT NOT NULL);')
            while True:
                raw = stream.readline(MAX_READ_LENGTH + 2)
                if not raw:
                    break
                lines = [raw] + [stream.readline(MAX_READ_LENGTH + 2) for _ in range(3)]
                records += 1
                if records > MAX_READS or any(not line or len(line) > MAX_READ_LENGTH + 1 for line in lines):
                    fail('limit_exceeded', 'FASTQ record count or line length exceeds budget')
                for line in lines:
                    digest.update(line)
                try:
                    header, seq, plus, qual = [line.rstrip(b'\r\n').decode('ascii') for line in lines]
                except UnicodeError:
                    fail('invalid_argument', 'FASTQ must contain ASCII records')
                if not header.startswith('@') or not plus.startswith('+'):
                    fail('invalid_argument', 'Expected four-line FASTQ records')
                name = _text(header[1:].split()[0] if header[1:].split() else '', 'read name', 512)
                seq = seq.upper()
                if not seq or len(seq) != len(qual) or set(seq) - set('ACGTN') or any(not 33 <= ord(c) <= 126 for c in qual):
                    fail('invalid_argument', 'Invalid FASTQ bases or Phred+33 qualities')
                total += len(seq)
                if total > MAX_BASES:
                    fail('limit_exceeded', 'FASTQ exceeds 50 million bases')
                existing = db.execute('SELECT sequence,quality FROM reads WHERE name=?', (name,)).fetchone()
                if existing:
                    if existing != (seq, qual):
                        fail('conflict', 'Repeated read name has conflicting sequence or quality', read=name)
                    duplicates += 1
                else:
                    db.execute('INSERT INTO reads VALUES(?,?,?)', (name, seq, qual))
            after = source.stat()
            if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
                fail('conflict', 'FASTQ changed during import')
            if not records:
                fail('invalid_argument', 'FASTQ contains no reads')
            if digest.hexdigest() != expected:
                fail('conflict', 'reads.fastq checksum differs from manifest')
            readset = dict(id=hashlib.sha256(manifest_bytes + digest.digest()).hexdigest(), reads_sha256=expected,
                           unique_reads=records-duplicates, duplicate_records=duplicates,
                           technology='HiFi', scope=manifest['scope'], provenance=manifest['provenance'],
                           manifest_sha256=hashlib.sha256(manifest_bytes).hexdigest(), binding=binding)
            db.execute('INSERT INTO meta VALUES(?)', (json.dumps(readset),))
        os.replace(temporary, output)
        temporary = None
        return dict(status='ready', readset=readset, **binding)
    except (OSError, UnicodeError, ValueError, RecursionError) as exc:
        fail('invalid_argument', 'Cannot read the local FASTQ evidence bundle', reason=type(exc).__name__)
    finally:
        if temporary is not None:
            Path(temporary).unlink(missing_ok=True)


def _unique(anchor, sequence):
    return set(anchor) <= set('ACGT') and sequence.find(anchor) >= 0 and sequence.find(anchor) == sequence.rfind(anchor) and reverse_complement(anchor) not in sequence


def hypotheses(project, args):
    inspected = unitig_sequences.query(project, {**args, 'align': False}, alignment=True)
    original = sorted(inspected['rows'], key=lambda row: row['role'] != 'contig')
    full = []
    for row in original:
        source = project._source(row['source_id'])
        length, available, _ = unitig_intervals._node(project, source, row['segment'])
        if not available:
            fail('sequence_unavailable', 'Both allele sequences must be available')
        if length > 2000000:
            fail('limit_exceeded', 'Read-support anchor uniqueness currently supports segments up to 2 Mb')
        sequence = unitig_intervals._node(project, source, row['segment'], True)[2]
        full.append(sequence if row['orientation'] == '+' else reverse_complement(sequence))
    positions = [(row['start'], row['end']) if row['orientation'] == '+' else
                 (row['node_length']-row['end'], row['node_length']-row['start']) for row in original]
    for delta in range(0, MAX_WINDOW, 25):
        if any(end-start+2*delta > MAX_WINDOW or start < delta or end+delta > len(seq) for (start,end), seq in zip(positions,full)):
            break
        strings = [seq[start-delta:end+delta] for seq,(start,end) in zip(full,positions)]
        if any(len(seq) < 2*ANCHOR for seq in strings) or strings[0] == strings[1]:
            continue
        left, right = strings[0][:ANCHOR], strings[0][-ANCHOR:]
        if left != strings[1][:ANCHOR] or right != strings[1][-ANCHOR:] or left == right:
            continue
        if not all(_unique(anchor, seq) for anchor in (left,right) for seq in full):
            continue
        rows = [dict(row, start=row['start']-delta, end=row['end']+delta,
                     sequence=seq, aligned_sequence=None) for row,seq in zip(original,strings)]
        return dict(rows=rows, left_anchor=left, right_anchor=right, anchor_bases=ANCHOR,
                    expanded_by=delta, uniqueness_scope='both complete selected segments, both strands')
    return None


def _occurrences(sequence, motif):
    result, offset = [], 0
    while len(result) < 2:
        index = sequence.find(motif, offset)
        if index < 0:
            break
        result.append(index)
        offset = index + 1
    return result


def comparison_hypothesis(project, args, allele, segment):
    """Find a comparison interval without choosing among repeated anchor copies."""
    source = project._source(args['source_id'])
    length, available, _ = unitig_intervals._node(project, source, segment)
    if not available:
        fail('sequence_unavailable', 'Comparison contig sequence is unavailable')
    if length > 2000000:
        fail('limit_exceeded', 'Read-support anchor uniqueness currently supports segments up to 2 Mb')
    sequence = unitig_intervals._node(project, source, segment, True)[2]
    candidates = []
    for orientation, seq in (('+', sequence), ('-', reverse_complement(sequence))):
        left, right = allele['left_anchor'], allele['right_anchor']
        if not _unique(left, seq) or not _unique(right, seq):
            continue
        start, end = seq.find(left), seq.find(right) + ANCHOR
        if start + ANCHOR > end - ANCHOR or end - start > MAX_WINDOW:
            continue
        candidates.append(dict(index=2, role='comparison', source_id=source['id'], source_revision=source['revision'],
            segment=segment, orientation=orientation, start=start if orientation == '+' else length-end,
            end=end if orientation == '+' else length-start, node_length=length,
            cropped=start != 0 or end != length, status='available', sequence=seq[start:end], aligned_sequence=None))
    return candidates[0] if len(candidates) == 1 else None


def classify(name, sequence, quality, allele):
    candidates, repeated = [], False
    for orientation, seq, quals in (('+', sequence, quality), ('-', reverse_complement(sequence), quality[::-1])):
        left = _occurrences(seq, allele['left_anchor'])
        right = _occurrences(seq, allele['right_anchor'])
        if len(left) > 1 or len(right) > 1:
            repeated = True
        if len(left) == len(right) == 1 and left[0]+ANCHOR <= right[0]:
            start, end = left[0], right[0]+ANCHOR
            candidates.append((orientation,start,end,seq[start:end],quals[start:end]))
    result = dict(name=name, classification='not_spanning', read_length=len(sequence), orientation=None,
                  start=None, end=None, sequence=None, qualities=None, quality_min=None, quality_mean=None,
                  aligned_sequence=None)
    if len(allele['rows']) > 2:
        result['matching_hypotheses'] = []
    if repeated or len(candidates) > 1:
        result['classification'] = 'ambiguous'
    elif candidates:
        direction,start,end,seq,quals = candidates[0]
        matches = [row['role'] for row in allele['rows'] if seq == row['sequence']]
        category = 'shared_exact' if len(matches) > 1 else matches[0] + '_exact' if matches else 'other'
        if len(allele['rows']) > 2:
            result['matching_hypotheses'] = matches
        result.update(classification=category, orientation=direction,
                      start=start if direction == '+' else len(sequence)-end,
                      end=end if direction == '+' else len(sequence)-start,
                      quality_min=min(ord(c)-33 for c in quals), quality_mean=sum(ord(c)-33 for c in quals)/len(quals))
        if len(seq) <= MAX_WINDOW:
            result.update(sequence=seq, qualities=quals)
        else:
            result['display_omission'] = 'Spanning interval exceeds 1000 bp; still counted as other.'
    return result


def _validate_scope(windows, binding):
    if not isinstance(windows, list) or len(windows) not in (1, 2):
        fail('invalid_argument', 'Recruitment windows must identify the primary source and optionally the unitig source')
    seen = set()
    for row in windows:
        if not isinstance(row, dict) or row.get('source_id') not in (binding['source_id'], binding['unitig_source_id']):
            fail('invalid_argument', 'Invalid recruitment source')
        seen.add(row['source_id'])
        if row.get('orientation') not in ('+', '-'):
            fail('invalid_argument', 'Recruitment window orientation must be + or -')
        _text(row.get('segment'), 'recruitment segment', 256)
        if type(row.get('start')) is not int or type(row.get('end')) is not int or not 0 <= row['start'] < row['end'] <= 10**15:
            fail('invalid_argument', 'Invalid recruitment interval')
    if len(seen) != len(windows) or binding['source_id'] not in seen:
        fail('invalid_argument', 'Recruitment windows must identify the primary source once and each source at most once')


def _validate_provenance(provenance, binding):
    windows = provenance.get('recruitment_windows')
    if windows is not None:
        _validate_scope(windows, binding)
    elif provenance.get('recruitment_scope') != 'whole_source':
        fail('invalid_argument', 'Declare recruitment_windows or explicit recruitment_scope whole_source')
    membership = provenance.get('contribution_membership', {})
    if not isinstance(membership, dict):
        fail('invalid_argument', 'Contribution membership must map read names to role arrays')
    for name, roles in membership.items():
        _text(name, 'membership read name', 512)
        if not isinstance(roles, list) or len(roles) > 2 or any(role not in ('contig', 'unitig') for role in roles) or len(set(roles)) != len(roles):
            fail('invalid_argument', 'Contribution membership roles must be distinct contig/unitig strings')
    mappings = provenance.get('mapping_summary_by_read', {})
    if not isinstance(mappings, dict):
        fail('invalid_argument', 'Mapping summaries must map read names to summary objects')
    for name, summary in mappings.items():
        _text(name, 'mapping read name', 512)
        if not isinstance(summary, dict):
            fail('invalid_argument', 'Each mapping summary must be an object')
        for key in ('primary_targets', 'alternative_targets'):
            if key in summary:
                values = summary[key]
                if not isinstance(values, list) or len(values) > 1000:
                    fail('invalid_argument', 'Mapping targets must be bounded string arrays', field=key)
                for target in values:
                    _text(target, 'mapping target', 256)
        for key in ('alignment_count', 'secondary_count', 'supplementary_count'):
            if key in summary and (type(summary[key]) is not int or not 0 <= summary[key] <= MAX_READS):
                fail('invalid_argument', 'Mapping counts must be nonnegative integers', field=key)
        if 'primary_mapq' in summary and summary['primary_mapq'] is not None and (type(summary['primary_mapq']) is not int or not 0 <= summary['primary_mapq'] <= 255):
            fail('invalid_argument', 'Primary MAPQ must be null or an integer from 0 to 255')
        for key in ('reference_span_contains_event', 'aligns_to_contig_event'):
            if key in summary and type(summary[key]) is not bool:
                fail('invalid_argument', 'Mapping event-span flags must be boolean', field=key)


def query(project, args, *, inspect_read=None):
    binding, _, _ = _binding(project, args)
    limit, align = args.get('display_limit',20), args.get('align',True)
    if type(limit) is not int or not 1 <= limit <= 40 or type(align) is not bool:
        fail('invalid_argument', 'display_limit must be 1–40 and align must be boolean')
    comparison = _text(args['comparison_contig'], 'comparison contig', 256) if 'comparison_contig' in args else None
    flank_filter, offset = args.get('flank_filter', 'all'), args.get('display_offset', 0)
    if not isinstance(flank_filter, str) or flank_filter not in ('all', *read_flanks.CLASSES):
        fail('invalid_argument', 'Unknown flank_filter')
    if flank_filter != 'all' and comparison is None:
        fail('invalid_argument', 'A flank filter requires a comparison contig')
    if type(offset) is not int or not 0 <= offset <= MAX_READS:
        fail('invalid_argument', 'display_offset must be an integer from 0 to 10000')
    flank_bases = args.get('flank_bases', 20000)
    if type(flank_bases) is not int or flank_bases not in (5000,20000) or ('flank_bases' in args and comparison is None):
        fail('invalid_argument', 'flank_bases requires a comparison contig and must be 5000 or 20000')
    clean = {key:value for key,value in args.items() if key not in ('display_limit','display_offset','align','comparison_contig','flank_bases','flank_filter')}
    allele = hypotheses(project, clean)
    classes = COMPARISON_CLASSES if comparison is not None else CLASSES
    result = dict(**binding, status='unresolved_hypotheses', hypotheses=allele, readset=None,
                  counts={key:0 for key in classes}, read_rows=[], alignment=None, requested_selections=args['selections'],
                  requested_comparison_contig=comparison, requested_flank_bases=flank_bases if comparison else None,
                  requested_flank_filter=flank_filter, requested_display_offset=offset, display_limit=limit,
                  matching_reads=None, filtered_out_reads=None, remaining_reads=None,
                  displayed_reads=0, omitted_reads=0, limitations=LIMITATIONS)
    if allele is None:
        result['message'] = 'No distinct alleles enclosed by shared unique 25-base flanks within the 1000-base window budget. Choose matching intervals around one difference.'
        return result
    if comparison is not None:
        row = comparison_hypothesis(project, args, allele, comparison)
        if row is None:
            result.update(status='unresolved_comparison', message='Comparison contig requires one ordered pair of shared anchors, unique on both strands, enclosing at most 1000 bases. Repeated, missing or incompatible anchors are not resolved automatically.')
            return result
        allele['rows'].append(row)
        allele['uniqueness_scope'] = 'all three complete selected segments, both strands'
        result['limitations'] = LIMITATIONS + ['The comparison contig is a sequence hypothesis within the original recruited read subset; adding it does not establish read coverage or unique origin at that contig.']
    path = _path(project,binding)
    if not path.exists():
        result.update(status='evidence_unavailable', message='Import a source-bound HiFi FASTQ evidence bundle for this contig/unitig pair.')
        return result
    with closing(sqlite3.connect(path.as_uri()+'?mode=ro',uri=True)) as db:
        readset = json.loads(db.execute('SELECT value FROM meta').fetchone()[0])
        if readset['binding'] != binding:
            fail('revision_conflict','Stored read evidence has stale source bindings')
        _validate_provenance(readset['provenance'], binding)
        scope = readset['provenance'].get('recruitment_windows')
        if scope is not None:
            _validate_scope(scope, binding)
            for row in allele['rows'][:2]:
                window = next((item for item in scope if item['source_id'] == row['source_id']), None)
                if window is None:
                    result['limitations'] = result['limitations'] + ['The unitig is a sequence hypothesis within a primary-contig-recruited subset; these reads do not establish unitig coverage or unique origin.']
                    continue
                if row['segment'] != window['segment'] or row['orientation'] != window['orientation'] or row['start'] < window['start'] or row['end'] > window['end']:
                    result.update(status='outside_recruitment_scope', readset=readset, message='The complete expanded hypothesis interval is outside the declared recruitment window or orientation. Import reads covering this region before interpreting support.')
                    return result
        counts, reads = result['counts'], []
        raw_reads, raw_bases = [], 0
        mapping = readset['provenance'].get('mapping_summary_by_read', {})
        membership = readset['provenance'].get('contribution_membership', {})
        for name,seq,quality in db.execute('SELECT name,sequence,quality FROM reads ORDER BY name'):
            # Keep at most one record past the flank budget; never analyze a truncated subset.
            if comparison is not None and len(raw_reads) <= read_flanks.MAX_READS and raw_bases <= read_flanks.MAX_READ_BASES:
                raw_reads.append((name,seq,quality))
                raw_bases += len(seq)
            item = classify(name,seq,quality,allele)
            item['contribution_membership'] = membership.get(name) if isinstance(membership,dict) else None
            item['mapping_summary'] = mapping.get(name) if isinstance(mapping,dict) else None
            counts[item['classification']] += 1
            reads.append(item)
    if comparison is not None:
        analysis, by_read = read_flanks.analyze(project, project._source(args['source_id']), allele, raw_reads, {row['name']:row for row in reads}, flank_bases)
        result['flank_analysis'] = analysis
        for row in reads:
            row['flank_support'] = by_read.get(row['name'])
    if flank_filter != 'all':
        if result['flank_analysis']['status'] != 'ready':
            result.update(status='flank_filter_unavailable', readset=readset, omitted_reads=len(reads),
                          message='The requested flank filter cannot be evaluated because longer-flank analysis is unavailable. No unfiltered reads are displayed.')
            return result
        eligible = [row for row in reads if (row.get('flank_support') or {}).get('classification') == flank_filter]
    else:
        eligible = reads
    # Interleave classes so a large majority cannot hide the alternate allele.
    buckets = {key: [row for row in eligible if row['classification'] == key] for key in classes}
    ordered = []
    for index in range(max(map(len, buckets.values()), default=0)):
        ordered.extend(buckets[key][index] for key in classes if index < len(buckets[key]))
    selected = ordered[offset:offset+limit] if inspect_read is None else [row for row in reads if row["name"] == inspect_read]
    rows = [dict(row) for row in allele['rows']] + [dict(row, role='read', segment=row['name']) for row in selected if row['sequence'] is not None]
    total = sum(len(row['sequence']) for row in rows)
    alignment = dict(status='inspected', method='unaligned', rows=rows, columns=None, aligner_version=None)
    if align:
        try:
            sequences, version = sequence_view._mafft([row['sequence'] for row in rows])
        except DomainError as error:
            alignment.update(status='alignment_unavailable', message=error.message, error_code=error.code)
        else:
            for row,seq in zip(rows,sequences):
                row['aligned_sequence'] = seq
            alignment.update(status='aligned', method='mafft_auto', columns=len(sequences[0]), aligner_version=version)
    result.update(status='ready', readset=readset, read_rows=selected, alignment=alignment,
                  displayed_reads=len(selected), omitted_reads=len(reads)-len(selected), total_alignment_bases=total,
                  matching_reads=len(eligible), filtered_out_reads=len(reads)-len(eligible),
                  remaining_reads=max(0,len(eligible)-offset-len(selected)),
                  display_order='Filter all imported reads by flank evidence, then round-robin across local sequence classes in read-name order, then paginate; counts use all imported reads.')
    return result
