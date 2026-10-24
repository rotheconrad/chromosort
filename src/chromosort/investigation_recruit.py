"""Stream immutable original FASTQ into bounded, source-qualified read evidence.

Recruitment is a reproducible search, never an allele count or a locus assignment.
A focal bundle can precede graph attachment; attach_recruited_reads binds it to a
subsequent unitig comparison without inventing recruitment at that unitig.
"""
import gzip
import hashlib
import io
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import tempfile

from ._assembly import context, read_support, unitig_intervals
from ._assembly.gfa import reverse_complement

FORMAT = 'chromosort-recruited-reads-v1'
LIMITATIONS = [
    'This selected read subset is not whole-genome coverage, allele frequency, or proof of a unique locus.',
    'Mapping is against the declared windows only, not whole-assembly competition; low MAPQ and alternative hits are retained by default.',
    'Exact-anchor recruitment can miss reads with errors in every supplied anchor; named construction contributors are associations, not independent mapping evidence.',
]


def _sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _stamp(path):
    value = Path(path).stat()
    return value.st_size, value.st_mtime_ns, value.st_ino


class _HashReader(io.RawIOBase):
    def __init__(self, raw, digest):
        self.raw, self.digest = raw, digest

    def readable(self):
        return True

    def readinto(self, buffer):
        data = self.raw.read(len(buffer))
        buffer[:len(data)] = data
        self.digest.update(data)
        return len(data)


def _records(path, digest):
    """Four-line FASTQ, bounded per record; hash compressed input bytes as read."""
    with Path(path).open('rb') as raw:
        with io.BufferedReader(_HashReader(raw, digest)) as hashed:
            stream = gzip.GzipFile(fileobj=hashed) if hashed.peek(2)[:2] == b'\x1f\x8b' else hashed
            try:
                while True:
                    header = stream.readline(1000002)
                    if not header:
                        break
                    lines = [header] + [stream.readline(1000002) for _ in range(3)]
                    if any(not line or len(line) > 1000001 for line in lines):
                        raise ValueError('Expected complete four-line FASTQ records of at most one million bases')
                    try:
                        h, seq, plus, qual = [line.rstrip(b'\r\n').decode('ascii') for line in lines]
                    except UnicodeError as exc:
                        raise ValueError('FASTQ must be ASCII') from exc
                    if not h.startswith('@') or not h[1:].split() or not plus.startswith('+'):
                        raise ValueError('Expected four-line FASTQ headers')
                    name = h[1:].split()[0]
                    if len(name) > 512 or not seq or len(seq) != len(qual) or re.search('[^ACGTNacgtn]', seq) or re.search('[^!-~]', qual):
                        raise ValueError('Invalid FASTQ sequence, read name, or Phred+33 qualities')
                    yield name, seq, qual, b''.join(lines)
            finally:
                if stream is not hashed:
                    stream.close()


def _windows(investigation, windows):
    if not isinstance(windows, list) or not 1 <= len(windows) <= 2:
        raise ValueError('Choose one focal contig window and optionally one unitig window')
    engine = investigation.engine
    clean, sequences = [], []
    for value in windows:
        if not isinstance(value, dict):
            raise ValueError('Recruitment windows must be objects')
        source = engine._source(value['source_id'])
        card = context.card(engine, source)
        if source['mode'] != 'assembly' or not card['context'].get('sample_id') or not card['context'].get('assembly_run_id'):
            raise ValueError('Recruitment requires an assembly source with sample and run context')
        for key, current in [('source_revision', source['revision']), ('context_revision', card['context_revision'])]:
            if key in value and (type(value[key]) is not type(current) or value[key] != current):
                raise ValueError('Recruitment window source or context changed')
        length, available, sequence = unitig_intervals._node(engine, source, value['segment'], True)
        start, end, direction = value['start'], value['end'], value.get('orientation', '+')
        if not available or type(start) is not int or type(end) is not int or not 0 <= start < end <= length or direction not in ('+', '-'):
            raise ValueError('Recruitment requires available sequence and a valid native interval')
        if end - start > 2000000:
            raise ValueError('Recruitment window exceeds two million bases')
        clean.append(dict(source_id=source['id'], segment=value['segment'], start=start, end=end,
                          orientation=direction, source_revision=source['revision'],
                          context_revision=card['context_revision'], context=card['context']))
        sequences.append(sequence[start:end])
    if len(clean) == 2:
        unitig_intervals.sources(engine, {'source_id': clean[0]['source_id'], 'unitig_source_id': clean[1]['source_id']})
    return clean, sequences


def _paf_names(path, lengths, min_mapq, min_overlap, maximum):
    names = {}
    with Path(path).open() as stream:
        for number, line in enumerate(stream, 1):
            fields = line.rstrip('\n').split('\t')
            try:
                name, qlen, qs, qe, strand, target, tlen, ts, te, matches, block, mapq = fields[:12]
                qlen, qs, qe, tlen, ts, te, matches, block, mapq = map(int, (qlen, qs, qe, tlen, ts, te, matches, block, mapq))
                valid = (target in lengths and tlen == lengths[target] and 0 <= qs < qe <= qlen and
                         0 <= ts < te <= tlen and strand in ('+', '-') and block > 0 and 0 <= matches <= block and 0 <= mapq <= 255)
            except (ValueError, TypeError):
                valid = False
            if not valid:
                raise ValueError('Invalid or foreign recruitment PAF row %s' % number)
            if mapq >= min_mapq and te - ts >= min_overlap:
                if name in names and names[name] != qlen:
                    raise ValueError('PAF contains conflicting lengths for one read name')
                names[name] = qlen
                if len(names) > maximum:
                    raise ValueError('Recruitment exceeds max_reads; narrow the windows, no truncated subset was written')
    return names


def scan_fastq(fastq, output_fastq, *, selected=None, anchors=None, names=None,
               max_reads=10000, max_bases=50000000, initial_sha=None, progress=None):
    """Shared streaming scanner for CLI recruitment and compute-node validation.

    Writes exclusively to output_fastq. Callers should use a temporary directory
    and publish only on successful return. Hashes the actual supplied file bytes.
    """
    fastq = Path(fastq)
    before = _stamp(fastq)
    selected, requested = selected or {}, set(names or [])
    words = sorted(set((anchors or []) + [reverse_complement(a) for a in anchors or []]))
    seen, found, scanned, bases, retained_bases, records = {}, set(), 0, 0, 0, 0
    input_digest, retained_digest = hashlib.sha256(), hashlib.sha256()
    with Path(output_fastq).open('xb') as out:
        for name, sequence, quality, raw in _records(fastq, input_digest):
            scanned += 1
            if progress and scanned % 100000 == 0:
                progress('Scanned %s reads; retained %s records' % (scanned, records))
            bases += len(sequence)
            upper = sequence.upper() if words else ''
            keep = name in requested or name in selected or any(word in upper for word in words)
            if not keep:
                continue
            if name in selected and selected[name] != len(sequence):
                raise ValueError('PAF read length differs from original FASTQ')
            digest = hashlib.sha256((sequence + '\n' + quality).encode()).hexdigest()
            if name in seen and seen[name] != digest:
                raise ValueError('Repeated selected read name has conflicting bases or qualities')
            seen[name] = digest
            found.add(name)
            records += 1
            retained_bases += len(sequence)
            if records > max_reads or retained_bases > max_bases or len(sequence) > read_support.MAX_READ_LENGTH or out.tell() + len(raw) > read_support.MAX_FILE:
                raise ValueError('Recruited FASTQ exceeds read/base/size budget; narrow recruitment, no truncated subset was written')
            out.write(raw)
            retained_digest.update(raw)
    if _stamp(fastq) != before or (initial_sha and initial_sha != input_digest.hexdigest()):
        raise ValueError('Original FASTQ changed during recruitment')
    if set(selected) - found:
        raise ValueError('PAF references reads missing from original FASTQ')
    if not records:
        raise ValueError('No original reads recruited; no evidence bundle was written')
    return dict(input_sha256=input_digest.hexdigest(), scanned_reads=scanned, scanned_bases=bases,
                retrieved_records=records, unique_reads=len(seen), retrieved_bases=retained_bases,
                reads_sha256=retained_digest.hexdigest(), named_reads_found=sorted(requested & found),
                named_reads_missing=sorted(requested - found), read_names=sorted(found))


def recruit_reads(investigation, fastq, output, windows, *, method='map-hifi', anchors=None,
                  names=None, threads=1, max_reads=10000, max_bases=50000000,
                  min_mapq=0, min_overlap=1, read_paf=None, paf_manifest=None,
                  unitig_source_id=None, timeout=86400, progress=None):
    """Create a no-clobber evidence bundle, optionally attach to a unitig pair.

    Exact-anchor mode accepts 25-base words within the selected windows. The
    optional names list is OR'ed with recruitment, retaining construction
    contributors without treating their membership as mapping support.
    Reusing PAF requires a prior bundle manifest pinning FASTQ, target and PAF.
    """
    if method not in ('map-hifi', 'exact-anchors'):
        raise ValueError('Choose map-hifi or exact-anchors recruitment')
    for value, lo, hi, label in [(threads, 1, 256, 'threads'), (max_reads, 1, read_support.MAX_READS, 'max_reads'),
                                 (max_bases, 1, read_support.MAX_BASES, 'max_bases'), (min_mapq, 0, 255, 'min_mapq'),
                                 (min_overlap, 1, 2000000, 'min_overlap'), (timeout, 1, 604800, 'timeout')]:
        if type(value) is not int or not lo <= value <= hi:
            raise ValueError('Invalid ' + label)
    windows, sequences = _windows(investigation, windows)
    fastq, output = Path(fastq).expanduser().resolve(), Path(output).expanduser().resolve()
    before = _stamp(fastq)
    if output.exists():
        raise FileExistsError(str(output))
    if not isinstance(names or [], list) or len(names or []) > max_reads or any(not isinstance(n, str) or not n or len(n) > 512 or any(c.isspace() for c in n) for n in names or []):
        raise ValueError('Expected a bounded list of original read names')
    requested = set(names or [])
    if method == 'exact-anchors':
        if read_paf or paf_manifest or not isinstance(anchors, list) or not 1 <= len(anchors) <= 32:
            raise ValueError('Exact-anchor mode requires 1–32 anchors and no PAF')
        if any(not isinstance(a, str) or len(a) != 25 or set(a.upper()) - set('ACGT') for a in anchors):
            raise ValueError('Anchors must be exact 25-base A/C/G/T words')
        anchors = sorted(set(a.upper() for a in anchors))
        if any(not any(a in s.upper() or reverse_complement(a) in s.upper() for s in sequences) for a in anchors):
            raise ValueError('Every anchor must occur in a declared recruitment window')
    elif anchors:
        raise ValueError('Anchors require exact-anchors mode')
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.recruit-', dir=output.parent) as temporary:
        stage = Path(temporary) / 'bundle'
        stage.mkdir()
        targets = stage / 'targets.fa'
        targets.write_text(''.join('>window_%s\n%s\n' % (i, seq) for i, seq in enumerate(sequences)))
        target_sha = _sha(targets)
        provenance = dict(input_path=str(fastq), input_bytes=before[0], recruitment_method=method,
                          recruitment_windows=windows, target_fasta_sha256=target_sha,
                          target_names=['window_' + str(i) for i in range(len(windows))],
                          min_mapq=min_mapq, min_overlap=min_overlap, max_reads=max_reads, max_bases=max_bases,
                          named_reads_requested_count=len(requested), limitations=LIMITATIONS)
        selected = {}
        initial_sha = None
        if method == 'map-hifi':
            initial_sha = _sha(fastq)
            paf = stage / 'recruitment.paf'
            if read_paf:
                if not paf_manifest:
                    raise ValueError('Existing PAF requires a recruitment manifest with exact input checksums')
                prior = json.loads(Path(paf_manifest).read_text())
                pinned = prior['provenance']
                if (prior.get('format') != FORMAT or pinned['input_sha256'] != initial_sha or
                        pinned['target_fasta_sha256'] != target_sha or pinned['paf_sha256'] != _sha(read_paf)):
                    raise ValueError('Existing PAF does not match FASTQ and recruitment targets')
                shutil.copyfile(read_paf, paf)
                provenance['mapping'] = pinned.get('mapping')
                provenance['reused_paf_manifest'] = str(Path(paf_manifest).resolve())
            else:
                if paf_manifest:
                    raise ValueError('paf_manifest requires read_paf')
                executable = shutil.which('minimap2')
                if not executable:
                    raise ValueError('Install minimap2 for map-hifi recruitment')
                version = subprocess.run([executable, '--version'], check=True, capture_output=True, text=True, timeout=30).stdout.strip()
                command = [executable, '-x', 'map-hifi', '-c', '--secondary=yes', '-N', '20', '-t', str(threads), str(targets), str(fastq)]
                if progress:
                    progress('Mapping original FASTQ against the declared recruitment windows')
                with paf.open('wb') as out, (stage / 'minimap2.stderr').open('wb') as err:
                    subprocess.run(command, stdout=out, stderr=err, check=True, timeout=timeout)
                provenance['mapping'] = dict(command=command, version=version, scope='declared_windows_only')
            selected = _paf_names(paf, {'window_' + str(i): len(seq) for i, seq in enumerate(sequences)}, min_mapq, min_overlap, max_reads)
            provenance['paf_sha256'] = _sha(paf)
        else:
            provenance['anchors'] = anchors
        if progress:
            progress('Streaming original FASTQ; retaining complete original records')
        scanned = scan_fastq(fastq, stage / 'reads.fastq', selected=selected,
                             anchors=anchors if method == 'exact-anchors' else None,
                             names=list(requested), max_reads=max_reads, max_bases=max_bases,
                             initial_sha=initial_sha, progress=progress)
        if _stamp(fastq) != before:
            raise ValueError('Original FASTQ changed during recruitment')
        _windows(investigation, windows)
        read_names = scanned.pop('read_names')
        reads_sha = scanned.pop('reads_sha256')
        for label, values in [('names_requested', sorted(requested)),
                              ('names_found', scanned.pop('named_reads_found')),
                              ('names_missing', scanned.pop('named_reads_missing'))]:
            path = stage / (label + '.txt')
            path.write_text(''.join(name + '\n' for name in values))
            provenance[label] = {'count': len(values), 'file': path.name, 'sha256': _sha(path)}
        provenance.update(scanned)
        scope = 'Complete supplied FASTQ scanned; selected original records by %s in declared native windows. Supplied FASTQ may itself be a subset. No whole-genome coverage or unique-origin claim.' % method
        manifest = dict(format=FORMAT, technology='HiFi', scope=scope, reads_sha256=reads_sha, provenance=provenance)
        (stage / 'read_names.txt').write_text(''.join(name + '\n' for name in read_names))
        provenance['artifacts'] = {path.name: {'sha256': _sha(path), 'bytes': path.stat().st_size}
                                   for path in sorted(stage.iterdir()) if path.name != 'reads.fastq'}
        (stage / 'manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True) + '\n')
        output.mkdir()  # Exclusive reservation: existing output is never replaced.
        try:
            os.replace(stage, output)
        except BaseException:
            output.rmdir()
            raise
    result = dict(status='ready', directory=str(output), manifest=manifest, limitations=LIMITATIONS)
    if len(windows) == 2 or unitig_source_id:
        result['attachment'] = attach_recruited_reads(investigation, output, unitig_source_id or windows[1]['source_id'])
    return result


def attach_recruited_reads(investigation, directory, unitig_source_id, source_id=None):
    """Reuse a focal FASTQ snapshot after a compatible unitig source is attached."""
    directory = Path(directory).expanduser().resolve()
    manifest_bytes = (directory / 'manifest.json').read_bytes()
    manifest = json.loads(manifest_bytes)
    if manifest.get('format') != FORMAT or manifest.get('technology') != 'HiFi':
        raise ValueError('Expected a ChromoSort recruited-read bundle')
    for filename, expected in manifest['provenance'].get('artifacts', {}).items():
        if Path(filename).name != filename or filename in ('.', '..'):
            raise ValueError('Invalid recruitment artifact path')
        if _sha(directory / filename) != expected['sha256']:
            raise ValueError('Recruitment artifact checksum changed: ' + filename)
    manifest = {**manifest, 'provenance': {**manifest['provenance'],
        'original_bundle': {'directory': str(directory),
                            'manifest_sha256': hashlib.sha256(manifest_bytes).hexdigest()}}}
    windows, _ = _windows(investigation, manifest['provenance']['recruitment_windows'])
    if len(windows) == 2 and windows[1]['source_id'] != unitig_source_id:
        raise ValueError('Requested unitig differs from original recruitment source')
    original_windows = windows
    original_source_id = windows[0]['source_id']
    if source_id is None:
        active = investigation.directory / 'active-source.json'
        source_id = json.loads(active.read_text())['source_id'] if active.exists() else original_source_id
    if source_id != original_source_id:
        old = investigation.engine._source(original_source_id)
        new = investigation.engine._source(source_id)
        old_context = context.card(investigation.engine, old)['context']
        new_context = context.card(investigation.engine, new)['context']
        if any(old_context.get(key) != new_context.get(key) for key in ('sample_id', 'assembly_run_id', 'product')):
            raise ValueError('Cannot transfer recruited reads across sample, run, or assembly product')
        old_sequence = unitig_intervals._node(investigation.engine, old, windows[0]['segment'], True)[2]
        new_sequence = unitig_intervals._node(investigation.engine, new, windows[0]['segment'], True)[2]
        if old_sequence is None or new_sequence is None or old_sequence.upper() != new_sequence.upper():
            raise ValueError('Rebinding recruitment requires an exactly matching complete contig sequence')
        replacement = {key: value for key, value in windows[0].items() if key not in ('source_revision', 'context_revision', 'context')}
        replacement['source_id'] = source_id
        windows, _ = _windows(investigation, [replacement] + windows[1:])
        manifest = {**manifest, 'provenance': {**manifest['provenance'],
            'original_recruitment_windows': original_windows, 'recruitment_windows': windows,
            'source_correspondence': {'method': 'exact_complete_contig_sequence',
                'previous_source_id': original_source_id, 'source_id': source_id,
                'segment': windows[0]['segment'],
                'sequence_sha256': hashlib.sha256(new_sequence.upper().encode()).hexdigest()}}}
    ctg, utg, cc, uc = unitig_intervals.sources(investigation.engine, {'source_id': source_id, 'unitig_source_id': unitig_source_id})
    binding = dict(source_id=ctg['id'], unitig_source_id=utg['id'], source_revision=ctg['revision'],
                   unitig_source_revision=utg['revision'], context_revision=cc['context_revision'], unitig_context_revision=uc['context_revision'])
    if _sha(directory / 'reads.fastq') != manifest['reads_sha256']:
        raise ValueError('Recruited FASTQ checksum changed')
    prepared = dict(manifest, format=read_support.FORMAT, **binding,
                    sample_id=cc['context']['sample_id'], assembly_run_id=cc['context']['assembly_run_id'])
    with tempfile.TemporaryDirectory(prefix='attach-reads-', dir=investigation.directory) as temporary:
        folder = Path(temporary)
        shutil.copyfile(directory / 'reads.fastq', folder / 'reads.fastq')
        (folder / 'manifest.json').write_text(json.dumps(prepared))
        args = {key if key.endswith('_id') else 'expected_' + key: value for key, value in binding.items()}
        return investigation.call('import_read_evidence', dict(args, directory=str(folder)))
