"""ChromoSort's assembly-only investigation boundary and explicit saved findings.

Scientific calculations live in the private migrated engine. No operation here
applies a curation decision or modifies an input graph, FASTA, or read bundle.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import secrets
import re
import time
import sys
import uuid

from ._assembly.core import Project, encode
from ._assembly import context, indexed
from ._assembly.gfa import DomainError, fail
from .provenance import file_record, check_digest

ENGINE_OPERATIONS = frozenset('''inspect_project inspect_source query_components
query_neighborhood query_overview query_overlaps query_reference_evidence
query_sequence_dotplot query_selection_alignment query_utg_intervals
query_unitig_dotplot query_unitig_alignment query_read_support
query_read_marker_alignment query_read_copies query_read_copy_alignment
query_unitig_neighbors query_unitig_neighbor_alignment query_graph_evidence
prepare_graph_evidence inspect_graph_evidence cancel_graph_evidence
discover_local_graphs start_local_graph_import inspect_local_graph_import
cancel_local_graph_import set_source_context import_reference_evidence
import_read_evidence'''.split())
ADAPTER_OPERATIONS = frozenset(('capabilities', 'inspect_curation', 'save_finding',
                               'list_findings', 'update_finding', 'review_findings'))
LIMITATIONS = [
    'Graph connections are source assertions, not validated scaffold joins.',
    'Sequence identity and exact uniqueness within searched products do not establish genomic locus identity.',
    'ChromoSort retention/filtering decisions are processing outcomes, not biological correctness.',
    'Saved proposals are reversible review records; use existing reviewed ChromoSort commands for explicit application.',
    'Native graph intervals are 0-based half-open; legacy ChromoSort review coordinates remain labeled 1-based closed.',
]


def validate_project_path(path):
    path = Path(path).expanduser().resolve()
    if any(part in ('CloudStorage', 'Mobile Documents', 'OneDrive', 'Dropbox') for part in path.parts):
        raise ValueError('Active investigation databases must be outside cloud sync')
    if any((parent / '.git').exists() for parent in (path, *path.parents)):
        raise ValueError('Active investigation databases must be outside Git checkouts')
    return path


def read_table(path):
    path = Path(path)
    if path.stat().st_size > 32 * 1024 * 1024:
        raise ValueError('Curation table exceeds 32 MiB')
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


class Investigation:
    def __init__(self, directory):
        self.engine = Project(validate_project_path(directory))
        self.directory = self.engine.directory
        self.engine.connection.execute('''CREATE TABLE IF NOT EXISTS chromosort_findings
            (id TEXT PRIMARY KEY, revision INTEGER NOT NULL, document TEXT NOT NULL)''')
        self.engine.connection.commit()

    def close(self):
        self.engine.close()

    def call(self, operation, arguments):
        if not isinstance(arguments, dict) or len(encode(arguments)) > 4 * 1024 * 1024:
            fail('invalid_argument', 'Expected a bounded argument object (4 MiB maximum)')
        if operation in ENGINE_OPERATIONS:
            if operation == 'start_local_graph_import':
                if arguments.get('mode') != 'assembly':
                    fail('invalid_argument', 'ChromoSort imports assembly graphs only')
                declared = arguments.get('context', {})
                if not declared.get('sample_id') or not declared.get('assembly_run_id'):
                    fail('invalid_argument', 'Declare sample_id and assembly_run_id before import')
            # Existing source IDs are scoped to assembly mode even if a foreign
            # catalog was deliberately opened through the local launcher.
            with self.engine._lock:
                for key in ('source_id', 'unitig_source_id'):
                    if key in arguments and self.engine._source(arguments[key])['mode'] != 'assembly':
                        fail('invalid_argument', 'This workbench accepts assembly sources only')
                if operation in ('query_reference_evidence', 'query_overview', 'query_unitig_neighbors'):
                    curation_path = self.directory / 'curation.json'
                    if curation_path.exists():
                        binding = json.loads(curation_path.read_text())
                        if binding.get('source_id') == arguments.get('source_id') and self._inspect_curation({})['status'] != 'ready':
                            fail('stale_curation', 'Bound curation inputs/context changed; bind current evidence again')
                result = self.engine.call(operation, arguments)
                if operation == 'inspect_local_graph_import' and result.get('state') == 'ready':
                    for entry in result.get('files', []):
                        if not entry.get('source_id'):
                            continue
                        source = self.engine._source(entry['source_id'])
                        saved = context.card(self.engine, source)
                        match = re.search(r'(?:^|[.])(p_ctg|a_ctg|p_utg|r_utg|hap1\.p_ctg|hap2\.p_ctg)(?:[.]|$)', entry['name'])
                        if match and not saved['context'].get('product'):
                            self.engine.call('set_source_context', {'source_id': source['id'],
                                'expected_revision': saved['context_revision'],
                                'context': {**saved['context'], 'product': match.group(1)}})
                if operation == 'inspect_project':
                    result['sources'] = [s for s in result['sources'] if s['mode'] == 'assembly']
                    for source in result['sources']:
                        self._decorate_source(source)
                if operation == 'inspect_source':
                    self._decorate_source(result)
                return result
        if operation not in ADAPTER_OPERATIONS:
            fail('unknown_operation', 'Unsupported assembly investigation operation')
        with self.engine._lock:
            if operation == 'capabilities':
                return {'profile': 'chromosort-assembly-investigation-v1',
                        'operations': sorted(ENGINE_OPERATIONS | ADAPTER_OPERATIONS),
                        'coordinate_convention': '0-based half-open native intervals',
                        'limitations': LIMITATIONS}
            return getattr(self, '_' + operation)(arguments)

    def _decorate_source(self, source):
        initial = self.directory / 'initialization.json'
        if initial.exists():
            receipt = json.loads(initial.read_text())
            if source.get('id', source.get('source_id')) == receipt['source_id']:
                source['source_kind'] = receipt['source_kind']
                source['topology_available'] = receipt['topology_available']
                if not receipt['topology_available']:
                    source.setdefault('capabilities', {})['topology'] = False

    def _review_findings(self, arguments):
        from .investigation_review import export_review
        allowed = {'output_dir', 'finding_ids', 'reviewer', 'decision', 'scan_dir',
                   'event_id', 'position', 'notes', 'decisions'}
        if set(arguments) - allowed:
            fail('invalid_argument', 'Unknown review handoff fields')
        return export_review(self, **arguments)

    def bind_curation(self, source_id, manifest, scan=None, assignments=None, decisions=None):
        """Bind checked existing curation results to the exact graph sequences.

        Compare per-record sequence digests, not names/lengths alone. FASTA line
        wrapping/order may differ from GFA; sequence bytes may not.
        """
        from .manifest import InputBundle
        from .reference_order import iter_fasta_records
        manifest_path = Path(manifest).resolve()
        pinned = {str(manifest_path): file_record(manifest_path)}
        manifest_document = json.loads(manifest_path.read_text())
        for field in ('references', 'reference_sequences'):
            value = manifest_document.get(field)
            if isinstance(value, str):
                table_path = (manifest_path.parent / value).resolve()
                pinned[str(table_path)] = file_record(table_path)
        bundle = InputBundle(manifest)
        # Preserve the hashes against which InputBundle validated sequence and
        # alignment inputs, instead of blessing whatever bytes exist afterward.
        expected_inputs = {str(bundle.assembly): bundle.assembly_digest,
                           **{str(path): bundle.reference_digests[rid]
                              for rid, path in bundle.reference_files.items()}}
        for entry in bundle.evidence:
            expected_inputs[str(bundle.resolve(entry['path']))] = entry['sha256']
            if entry.get('index_path'):
                expected_inputs[str(bundle.resolve(entry['index_path']))] = entry['index_sha256']
        for path, digest in expected_inputs.items():
            pinned[path] = {'path': path, 'sha256': digest}
        for entry in pinned.values():
            check_digest(entry['path'], entry['sha256'])
        row = self.engine._source(source_id)
        if row['mode'] != 'assembly':
            fail('invalid_argument', 'Curation binding requires an assembly source')
        inputs = list(pinned.values())
        expected = {}
        for name, _, sequence in iter_fasta_records(bundle.assembly):
            expected[name] = hashlib.sha256(sequence.upper().encode()).hexdigest()
        observed = {}
        if self.engine._index_metadata(row):
            with indexed.connect(self.engine._index_path(row)) as db:
                for node in db.execute('SELECT n,name,length,sequence IS NOT NULL AS available FROM segments'):
                    if not node['available']:
                        fail('source_mismatch', 'Curation binding requires sequence-bearing graph segments')
                    digest = hashlib.sha256()
                    for offset in range(0, node['length'], 1024 * 1024):
                        seq = db.execute('SELECT substr(sequence,?,?) FROM segments WHERE n=?',
                                         (offset + 1, 1024 * 1024, node['n'])).fetchone()[0]
                        digest.update(seq.encode())
                    observed[node['name']] = digest.hexdigest()
        else:
            for name, node in self.engine._graph(row)['segments'].items():
                if node['sequence'] is None:
                    fail('source_mismatch', 'Curation binding requires sequence-bearing graph segments')
                observed[name] = hashlib.sha256(node['sequence'].encode()).hexdigest()
        if observed != expected:
            fail('source_mismatch', 'Manifest assembly sequences do not exactly match this graph representation')
        if scan:
            from .workflow import load_scan
            _, record, scan_bundle = load_scan(scan)
            if scan_bundle.assembly_digest != bundle.assembly_digest:
                fail('source_mismatch', 'Workflow scan uses another assembly')
            assignments = assignments or str(Path(scan) / 'placement.contig_assignments.tsv')
            decisions = decisions or str(Path(scan) / 'decisions.tsv')
        inputs += [file_record(p) for p in (assignments, decisions) if p]
        assignment_rows = read_table(assignments) if assignments else []
        decision_rows = read_table(decisions) if decisions else []
        for item in assignment_rows + decision_rows:
            if item.get('assembly_sha256') != bundle.assembly_digest:
                fail('source_mismatch', 'Every attached curation row must bind the manifest assembly SHA-256')
        # Recheck after sequence comparison/table parsing to reject changed inputs.
        for entry in inputs:
            check_digest(entry['path'], entry['sha256'])
        document = {'schema': 'chromosort-investigation-curation-v1',
                    'source_id': source_id, 'source_revision': row['revision'],
                    'context_revision': context.card(self.engine, row)['context_revision'],
                    'manifest': str(bundle.path), 'assembly_sha256': bundle.assembly_digest,
                    'scan_dir': str(Path(scan).resolve()) if scan else None,
                    'assignments': assignment_rows, 'decisions': decision_rows,
                    'inputs': inputs, 'coordinate_convention': '1-based closed ChromoSort review intervals',
                    'limitations': LIMITATIONS}
        from .investigation_reference import prepare
        prepare(self.engine, row, bundle, assignment_rows, inputs)
        target = self.directory / 'curation.json'
        temporary = target.with_suffix('.tmp')
        temporary.write_text(encode(document) + '\n')
        temporary.replace(target)
        return document

    def _inspect_curation(self, args):
        if args:
            fail('invalid_argument', 'inspect_curation takes no arguments')
        path = self.directory / 'curation.json'
        if not path.exists():
            return {'status': 'not_bound', 'assignments': [], 'decisions': [], 'limitations': LIMITATIONS}
        document = json.loads(path.read_text())
        try:
            for item in document['inputs']:
                check_digest(item['path'], item['sha256'])
            row = self.engine._source(document['source_id'])
            if (row['revision'] != document['source_revision'] or
                    context.card(self.engine, row)['context_revision'] != document['context_revision']):
                raise ValueError('Source organization changed')
        except (OSError, ValueError, DomainError):
            return {'status': 'stale', 'assignments': [], 'decisions': [],
                    'limitations': LIMITATIONS + ['Curation inputs changed; bind the current inputs again.']}
        return {'status': 'ready', **document}

    def _validate_selection(self, selection):
        if not isinstance(selection, dict):
            fail('invalid_argument', 'A source-qualified selection is required')
        row = self.engine._source(selection.get('source_id'))
        if row['mode'] != 'assembly':
            fail('invalid_argument', 'Findings require an assembly source')
        card = context.card(self.engine, row)
        if (selection.get('source_revision') != row['revision'] or
                selection.get('context_revision') != card['context_revision']):
            fail('revision_conflict', 'Selection source or context changed; select again')
        ids = selection.get('node_ids')
        if not isinstance(ids, list) or not ids or len(ids) > 20:
            fail('invalid_argument', 'Select between one and 20 nodes')
        self.engine.call('query_overlaps', {'source_id': row['id'], 'node_ids': ids, 'limit': 1})
        intervals = selection.get('intervals', [])
        if intervals:
            if not isinstance(intervals, list) or len(intervals) > 20:
                fail('invalid_argument', 'At most 20 native intervals')
            for interval in intervals:
                interval_source = interval.get('source_id', row['id'])
                interval_row = self.engine._source(interval_source)
                if interval_source == row['id']:
                    if interval.get('segment') not in ids:
                        fail('invalid_argument', 'Primary interval must belong to a selected node')
                else:
                    interval_context = context.card(self.engine, interval_row)
                    if (interval.get('source_revision') != interval_row['revision'] or
                            interval.get('context_revision') != interval_context['context_revision']):
                        fail('revision_conflict', 'Comparison interval source/context changed')
                    if context.eligibility(row, interval_row, card['context'], interval_context['context']):
                        fail('source_mismatch', 'Comparison intervals require matching declared sample/run')
                # Validate/extract only a boundary base; never request an unbounded window.
                start, end = interval['start'], interval['end']
                if type(start) is not int or type(end) is not int:
                    fail('invalid_argument', 'Native coordinates must be integers')
                if not 0 <= start < end or interval.get('orientation', '+') not in ('+', '-'):
                    fail('invalid_argument', 'Invalid native half-open interval')
                self.engine.call('query_selection_alignment', {'source_id': interval_source,
                    'selections': [{'segment': interval['segment'], 'start': end - 1,
                                    'end': end, 'orientation': '+'}]})
        if selection.get('event_id'):
            curation = self._inspect_curation({})
            if curation.get('source_id') != row['id'] or not any(
                    item['event_id'] == selection['event_id'] and item.get('target') in ids
                    for item in curation['decisions']):
                fail('source_mismatch', 'Decision does not belong to this source and selection')

    def _save_finding(self, args):
        if set(args) - {'title', 'notes', 'kind', 'selection', 'evidence', 'proposal'}:
            fail('invalid_argument', 'Unknown finding fields')
        if args.get('kind') not in ('finding', 'landmark', 'proposal'):
            fail('invalid_argument', 'Choose finding, landmark or proposal')
        if not isinstance(args.get('title'), str) or not 1 <= len(args['title']) <= 256:
            fail('invalid_argument', 'A title of 1 to 256 characters is required')
        self._validate_selection(args.get('selection'))
        if args['kind'] == 'proposal' and not isinstance(args.get('proposal'), dict):
            fail('invalid_argument', 'Proposal details are required')
        if args.get('proposal', {}).get('decision', 'pending') != 'pending':
            fail('invalid_argument', 'New proposals must remain pending explicit review')
        identifier = 'finding_' + uuid.uuid4().hex
        document = {'schema': 'chromosort-investigation-finding-v1', **args,
                    'id': identifier, 'revision': 1, 'status': 'pending',
                    'created_at': time.time(), 'sequence_changed': False,
                    'evidence_authority': 'user-saved snapshot; claims are not automatically validated',
                    'limitations': LIMITATIONS}
        with self.engine.transaction():
            self.engine.connection.execute('INSERT INTO chromosort_findings VALUES (?,?,?)',
                                           (identifier, 1, encode(document)))
        return document

    def _list_findings(self, args):
        if set(args) - {'offset', 'limit'}:
            fail('invalid_argument', 'list_findings accepts offset and limit')
        offset, limit = args.get('offset', 0), args.get('limit', 100)
        if type(offset) is not int or not 0 <= offset <= 1000000 or type(limit) is not int or not 1 <= limit <= 100:
            fail('invalid_argument', 'Invalid findings page')
        rows = self.engine.connection.execute('SELECT document FROM chromosort_findings ORDER BY rowid DESC LIMIT ? OFFSET ?', (limit + 1, offset)).fetchall()
        return {'findings': [json.loads(r[0]) for r in rows[:limit]], 'truncated': len(rows) > limit,
                'offset': offset, 'next_offset': offset + limit if len(rows) > limit else None}

    def _update_finding(self, args):
        if set(args) != {'id', 'expected_revision', 'status'} or args['status'] not in ('withdrawn', 'pending'):
            fail('invalid_argument', 'Only reversible pending/withdrawn status changes are supported')
        with self.engine.transaction():
            row = self.engine.connection.execute('SELECT * FROM chromosort_findings WHERE id=?', (args['id'],)).fetchone()
            if row is None:
                fail('not_found', 'Finding does not exist')
            if row['revision'] != args['expected_revision']:
                fail('revision_conflict', 'Finding changed; reload before updating')
            document = json.loads(row['document'])
            document.setdefault('history', []).append({'revision': row['revision'], 'status': document['status']})
            document.update(status=args['status'], revision=row['revision'] + 1)
            self.engine.connection.execute('UPDATE chromosort_findings SET revision=?,document=? WHERE id=?',
                                           (document['revision'], encode(document), args['id']))
        return document


def main(argv=None, prog=None):
    parser = argparse.ArgumentParser(prog=prog, description='Investigate assembly evidence without changing sequences.')
    parser.add_argument('--project', required=True, help='New/local cache directory outside Git and cloud sync')
    sub = parser.add_subparsers(dest='command', required=True)
    sub.add_parser('inspect')
    init = sub.add_parser('init', help='Start from an assembly evaluation, manifest or original FASTA')
    entry = init.add_mutually_exclusive_group(required=True)
    entry.add_argument('--evaluation')
    entry.add_argument('--manifest')
    entry.add_argument('--assembly-fasta')
    init.add_argument('--graph', help='Optional exact sequence-bearing contig graph')
    init.add_argument('--sample', required=True)
    init.add_argument('--run', required=True)
    init.add_argument('--product', default='p_ctg')
    init.add_argument('--producer', help='Declare hifiasm for a FASTA derived from hifiasm')
    attach = sub.add_parser('attach-graph', help='Attach exact contig topology to a FASTA-first project')
    attach.add_argument('--graph', required=True)
    attach.add_argument('--producer', default='hifiasm')
    recruit = sub.add_parser('recruit', help='Recruit bounded original FASTQ records with provenance')
    recruit.add_argument('--fastq', required=True)
    recruit.add_argument('--windows', required=True, help='JSON list of source-qualified native intervals')
    recruit.add_argument('--output', required=True, help='New bundle directory')
    recruit.add_argument('--method', choices=['map-hifi', 'exact-anchors'], default='map-hifi')
    recruit.add_argument('--anchors', help='JSON list of exact 25-base anchor words')
    recruit.add_argument('--names', help='JSON list of additional original read names')
    recruit.add_argument('--threads', type=int, default=1)
    recruit.add_argument('--max-reads', type=int, default=10000)
    recruit.add_argument('--max-bases', type=int, default=50000000)
    recruit.add_argument('--min-mapq', type=int, default=0)
    recruit.add_argument('--min-overlap', type=int, default=1)
    recruit.add_argument('--timeout', type=int, default=86400)
    recruit.add_argument('--read-paf')
    recruit.add_argument('--paf-manifest', help='Prior recruitment manifest binding reused PAF/FASTQ/targets')
    recruit.add_argument('--unitig-source', help='Attach evidence immediately to this compatible unitig source')
    reads = sub.add_parser('attach-reads', help='Attach a recruited bundle after adding a unitig source')
    reads.add_argument('--bundle', required=True)
    reads.add_argument('--unitig-source', required=True)
    reads.add_argument('--source', help='Explicit exact contig source after verified graph attachment')
    review = sub.add_parser('review', help='Export findings and explicit decisions for reviewed curation')
    review.add_argument('--findings', nargs='+', required=True)
    review.add_argument('--reviewer', required=True)
    review.add_argument('--notes', required=True)
    review.add_argument('--decision', choices=['defer', 'reject', 'accept', 'refine'], default='defer')
    review.add_argument('--event-id')
    review.add_argument('--position', type=int)
    review.add_argument('--scan-dir')
    review.add_argument('--decisions', help='Previously reviewed decision table to accumulate decisions')
    review.add_argument('--output-dir', required=True)
    imp = sub.add_parser('import', help='Index HiFiASM files/folders under explicit sample/run identity')
    imp.add_argument('paths', nargs='+')
    imp.add_argument('--sample', required=True)
    imp.add_argument('--run', required=True)
    imp.add_argument('--product', help='Use only for a single declared product; otherwise inferred from filenames')
    query = sub.add_parser('query', help='Run bounded operations with a JSON argument file')
    query.add_argument('operation', choices=sorted(ENGINE_OPERATIONS | ADAPTER_OPERATIONS))
    query.add_argument('--arguments', help='JSON file (default empty object)')
    serve = sub.add_parser('serve', help='Launch the local linked browser workbench')
    serve.add_argument('--port', type=int, default=0)
    serve.add_argument('--source')
    serve.add_argument('--contig')
    serve.add_argument('--event')
    bind = sub.add_parser('bind-curation', help='Bind a checked ChromoSort manifest and existing review decisions')
    bind.add_argument('--source', required=True)
    bind.add_argument('--manifest', required=True)
    bind.add_argument('--scan-dir')
    bind.add_argument('--assignments')
    bind.add_argument('--decisions')
    export = sub.add_parser('export', help='Export saved findings/proposals as explicit JSON')
    export.add_argument('--output', required=True)
    args = parser.parse_args(argv)
    project = Investigation(args.project)
    def progress(value):
        print(json.dumps({'progress': value}), file=sys.stderr, flush=True)
    try:
        if args.command == 'serve':
            from .investigation_server import make_server
            from urllib.parse import urlencode
            token = secrets.token_urlsafe(32)
            server = make_server(project, token, args.port)
            if not args.source:
                for name in ('active-source.json', 'initialization.json'):
                    path = project.directory / name
                    if path.exists():
                        args.source = json.loads(path.read_text())['source_id']
                        break
            fragment = {'token': token, **{k: getattr(args, k) for k in ('source', 'contig', 'event') if getattr(args, k)}}
            print('http://127.0.0.1:%d/#%s' % (server.server_port, urlencode(fragment)), flush=True)
            try:
                server.serve_forever()
            except KeyboardInterrupt:
                pass
            finally:
                server.server_close()
            return
        if args.command == 'init':
            from .investigation_setup import initialize
            result = initialize(project, evaluation=args.evaluation, manifest=args.manifest,
                assembly_fasta=args.assembly_fasta, graph=args.graph, sample=args.sample,
                run=args.run, product=args.product, producer=args.producer, progress=progress)
        elif args.command == 'attach-graph':
            from .investigation_setup import attach_graph
            result = attach_graph(project, args.graph, producer=args.producer, progress=progress)
        elif args.command == 'recruit':
            from .investigation_recruit import recruit_reads
            result = recruit_reads(project, args.fastq, args.output, json.loads(Path(args.windows).read_text()),
                method=args.method, anchors=json.loads(Path(args.anchors).read_text()) if args.anchors else None,
                names=json.loads(Path(args.names).read_text()) if args.names else None,
                threads=args.threads, max_reads=args.max_reads, max_bases=args.max_bases,
                min_mapq=args.min_mapq, min_overlap=args.min_overlap, read_paf=args.read_paf,
                paf_manifest=args.paf_manifest, unitig_source_id=args.unitig_source, timeout=args.timeout, progress=progress)
        elif args.command == 'attach-reads':
            from .investigation_recruit import attach_recruited_reads
            result = attach_recruited_reads(project, args.bundle, args.unitig_source, source_id=args.source)
        elif args.command == 'review':
            result = project.call('review_findings', dict(output_dir=args.output_dir, finding_ids=args.findings,
                reviewer=args.reviewer, notes=args.notes, decision=args.decision, scan_dir=args.scan_dir,
                event_id=args.event_id, position=args.position, decisions=args.decisions))
        elif args.command == 'import':
            declared = {'sample_id': args.sample, 'assembly_run_id': args.run, 'producer': 'hifiasm'}
            if args.product:
                declared['product'] = args.product
            paths = project.call('discover_local_graphs', {'paths': [str(Path(p).expanduser().resolve()) for p in args.paths]})
            result = project.call('start_local_graph_import', {'paths': [f['path'] for f in paths['files']],
                                   'mode': 'assembly', 'context': declared})
            while result.get('state') in ('queued', 'running'):
                time.sleep(.2)
                result = project.call('inspect_local_graph_import', {'job_id': result['job_id']})
        elif args.command == 'inspect':
            result = project.call('inspect_project', {})
        elif args.command == 'query':
            result = project.call(args.operation, json.loads(Path(args.arguments).read_text()) if args.arguments else {})
        elif args.command == 'bind-curation':
            result = project.bind_curation(args.source, args.manifest, args.scan_dir, args.assignments, args.decisions)
        else:
            # Stream every finding, including records beyond the UI's first page.
            count = 0
            with Path(args.output).open('x') as stream:
                stream.write('{\"findings\":[')
                for row in project.engine.connection.execute('SELECT document FROM chromosort_findings ORDER BY rowid'):
                    stream.write((',' if count else '') + row[0])
                    count += 1
                stream.write('],\"truncated\":false}\n')
            result = {'output': str(Path(args.output).resolve()), 'findings': count}
        print(json.dumps(result, indent=2))
        if args.command == 'import' and result.get('state') != 'ready':
            raise SystemExit(1)
    finally:
        project.close()


def serve_main(argv=None, prog=None):
    """Top-level serve convenience; shares the investigation server and storage."""
    parser = argparse.ArgumentParser(prog=prog, description='Serve an initialized local assembly investigation.')
    parser.add_argument('--project', required=True)
    parser.add_argument('--port', type=int, default=0)
    parser.add_argument('--source')
    parser.add_argument('--contig')
    parser.add_argument('--event')
    args = parser.parse_args(argv)
    command = ['--project', args.project, 'serve', '--port', str(args.port)]
    for key in ('source', 'contig', 'event'):
        if getattr(args, key):
            command += ['--' + key, getattr(args, key)]
    return main(command, prog='chromo investigate')
