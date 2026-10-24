"""Bounded GFA1 parser and exact, finite route spelling (no inferred joins)."""
import hashlib
import re

MAX_TEXT_BYTES = 4 * 1024 * 1024
MAX_SEGMENTS = 20000
MAX_LINKS = 60000
MAX_STEPS = 100000
MAX_ROUTE = 1000
BASES = frozenset('ACGTRYSWKMBDHVN')
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')


class DomainError(Exception):
    def __init__(self, code, message, details=None):
        super().__init__(message)
        self.code, self.message, self.details = code, message, details or {}


def fail(code, message, **details):
    raise DomainError(code, message, details)


def bounded_text(value, name='text', maximum=MAX_TEXT_BYTES):
    if not isinstance(value, str):
        fail('invalid_argument', name + ' must be text')
    try:
        size = len(value.encode('utf-8'))
    except UnicodeError:
        fail('invalid_argument', name + ' must contain valid Unicode')
    if len(value) > maximum or size > maximum:
        fail('limit_exceeded', name + ' exceeds byte budget', maximum=maximum)
    if '\x00' in value:
        fail('invalid_argument', name + ' contains NUL')
    return value


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def parse_gfa(text):
    bounded_text(text)
    segments, links, paths, unsupported = {}, [], [], {}
    step_count = 0
    for line_number, line in enumerate(text.splitlines(), 1):
        if not line or line.startswith('#'):
            continue
        fields = line.split('\t')
        kind = fields[0]
        if kind == 'S':
            if len(fields) < 3 or not fields[1] or fields[1] == '*' or len(fields[1]) > 256:
                fail('invalid_gfa', 'Invalid segment record', line=line_number)
            identifier, seq = fields[1:3]
            if identifier in segments:
                fail('invalid_gfa', 'Duplicate segment identifier', segment=identifier)
            sequence = None if seq == '*' else seq.upper()
            if sequence is not None and (not sequence or set(sequence) - BASES):
                fail('invalid_gfa', 'Unsupported sequence symbols', segment=identifier)
            ln_tags = [x[5:] for x in fields[3:] if x.startswith('LN:i:')]
            if len(ln_tags) > 1 or (ln_tags and not re.fullmatch(r'[0-9]{1,15}', ln_tags[0])):
                fail('invalid_gfa', 'Invalid LN length', segment=identifier)
            length = len(sequence) if sequence is not None else (int(ln_tags[0]) if ln_tags else None)
            if sequence is not None and ln_tags and int(ln_tags[0]) != length:
                fail('invalid_gfa', 'LN disagrees with sequence length', segment=identifier)
            segments[identifier] = {'id': identifier, 'sequence': sequence, 'length': length, 'tags': fields[3:], 'case_normalized': sequence is not None and seq != sequence}
            if len(segments) > MAX_SEGMENTS:
                fail('limit_exceeded', 'Too many segments', maximum=MAX_SEGMENTS)
        elif kind == 'L':
            if len(fields) < 6 or fields[2] not in ('+', '-') or fields[4] not in ('+', '-'):
                fail('invalid_gfa', 'Invalid link record', line=line_number)
            links.append({'from': fields[1], 'from_orient': fields[2], 'to': fields[3], 'to_orient': fields[4], 'overlap': fields[5], 'tags': fields[6:]})
            if len(links) > MAX_LINKS:
                fail('limit_exceeded', 'Too many links', maximum=MAX_LINKS)
        elif kind == 'P':
            if len(fields) < 4 or not fields[1] or any(p['id'] == fields[1] for p in paths):
                fail('invalid_gfa', 'Invalid or duplicate path', line=line_number)
            steps = []
            if fields[2] != '*':
                for item in fields[2].split(','):
                    if len(item) < 2 or item[-1] not in ('+', '-'):
                        fail('invalid_gfa', 'Invalid oriented path step', line=line_number)
                    steps.append({'segment': item[:-1], 'orientation': item[-1]})
            step_count += len(steps)
            if step_count > MAX_STEPS or len(paths) >= 2000:
                fail('limit_exceeded', 'Too many path records or occurrences')
            overlaps = fields[3].split(',') if fields[3] != '*' else None
            if overlaps is not None and len(overlaps) != max(0, len(steps) - 1):
                fail('invalid_gfa', 'Path overlap count disagrees with steps', line=line_number)
            paths.append({'id': fields[1], 'steps': steps, 'overlaps': overlaps, 'tags': fields[4:]})
        elif kind == 'H':
            versions = [f[5:] for f in fields[1:] if f.startswith('VN:Z:')]
            if versions and any(not v.startswith('1.') for v in versions):
                fail('unsupported_format', 'Only GFA1 input is supported')
        else:
            unsupported[kind] = unsupported.get(kind, 0) + 1
    if not segments:
        fail('invalid_gfa', 'GFA contains no segments')
    for link in links:
        if link['from'] not in segments or link['to'] not in segments:
            fail('invalid_gfa', 'Link references a missing segment')
    for path in paths:
        if any(step['segment'] not in segments for step in path['steps']):
            fail('invalid_gfa', 'Path references a missing segment', path=path['id'])
    return {'segments': segments, 'links': links, 'paths': paths, 'unsupported_records': unsupported,
            'revision': hashlib.sha256(text.encode('utf-8')).hexdigest()}


def validate_route(route):
    if not isinstance(route, list) or not route or len(route) > MAX_ROUTE:
        fail('invalid_argument', 'route must contain 1–1000 oriented steps')
    for step in route:
        if not isinstance(step, dict) or set(step) != {'segment', 'orientation'} or not isinstance(step['segment'], str) or step['orientation'] not in ('+', '-'):
            fail('invalid_argument', 'Each route step needs segment and + or - orientation')
    return route


def spell(graph, route, max_bases=100000):
    validate_route(route)
    link_index = {}
    for link in graph['links']:
        key = (link['from'], link['from_orient'], link['to'], link['to_orient'])
        link_index.setdefault(key, set()).add(link['overlap'])
        opposite = {'+': '-', '-': '+'}
        reverse_key = (link['to'], opposite[link['to_orient']], link['from'], opposite[link['from_orient']])
        link_index.setdefault(reverse_key, set()).add(link['overlap'])
    result, contributions, joins = '', [], []
    previous_sequence = None
    for index, step in enumerate(route):
        segment = graph['segments'].get(step['segment'])
        if segment is None:
            fail('not_found', 'Unknown route segment', segment=step['segment'])
        seq = segment['sequence']
        if seq is None:
            fail('sequence_unavailable', 'Route contains unresolved sequence', segment=step['segment'])
        # Every full segment contributes a span in the child, even with overlap.
        # Reject before reverse-complement allocation; process occurrences lazily.
        if len(seq) > max_bases:
            fail('limit_exceeded', 'Route segment exceeds max_bases', maximum=max_bases)
        if step['orientation'] == '-':
            seq = reverse_complement(seq)
        overlap = 0
        if index:
            previous = route[index - 1]
            key = (previous['segment'], previous['orientation'], step['segment'], step['orientation'])
            overlaps = link_index.get(key, set())
            if not overlaps:
                fail('unsupported_join', 'No source link supports this oriented join', step=index)
            if len(overlaps) != 1:
                fail('ambiguous_join', 'Parallel links disagree on overlap', step=index)
            cigar = next(iter(overlaps))
            match = re.fullmatch(r'([0-9]{1,12})M', cigar)
            if match is None:
                fail('unsupported_overlap', 'Only 0M or verified simple kM can be spelled', overlap=cigar)
            overlap = int(match[1])
            if overlap:
                prev = previous_sequence
                if overlap >= min(len(prev), len(seq)):
                    fail('unsupported_overlap', 'Whole-segment and containment overlaps are unsupported')
                suffix, prefix = prev[-overlap:], seq[:overlap]
                if set(suffix + prefix) - set('ACGT') or suffix != prefix:
                    fail('overlap_mismatch', 'Overlap must be identical known ACGT bases')
            joins.append({'from_step': index - 1, 'to_step': index, 'overlap': cigar})
        child_start = len(result) - overlap
        if len(result) + len(seq) - overlap > max_bases:
            fail('limit_exceeded', 'Route sequence exceeds max_bases', maximum=max_bases)
        result += seq[overlap:]
        contributions.append({'occurrence': index, 'segment': step['segment'], 'orientation': step['orientation'],
                              'source_start': '0', 'source_end': str(len(seq)), 'child_start': str(child_start), 'child_end': str(child_start + len(seq))})
        previous_sequence = seq
    observed_paths = []
    for path in graph['paths']:
        steps = path['steps']
        for i in range(max(0, len(steps) - len(route) + 1)):
            if steps[i:i + len(route)] != route:
                continue
            declared = path['overlaps']
            used = [join['overlap'] for join in joins]
            # A P record with incompatible overlap semantics cannot certify this spelling.
            if declared is None or declared[i:i + len(route) - 1] == used:
                observed_paths.append(path['id'])
                break
    return {'sequence': result, 'length': str(len(result)), 'contributions': contributions, 'joins': joins,
            'route': route, 'route_origin': 'source_observed' if observed_paths else 'user_proposed',
            'observed_paths': observed_paths, 'max_bases': max_bases,
            'sequence_normalization': 'uppercase; original letter case retained only in source snapshot',
            'exclusion_scope': 'Segments not selected by this finite route are excluded from the derivative; full selected segment intervals are retained per occurrence',
            'limitations': ['Finite route spelling is not biological validation.', 'Shared overlap bases retain both source contributions.']}
