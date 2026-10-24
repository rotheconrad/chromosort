"""FASTA-first, identity-checked investigation initialization.

A sequence-only source contains no asserted graph connections. An optional
sequence-bearing graph must represent every FASTA record exactly before any
curation evidence is bound. Initialization never changes assembly inputs.
"""
from contextlib import contextmanager
import fcntl
import json
from pathlib import Path
import tempfile

from ._assembly import context
from .manifest import InputBundle
from .provenance import check_digest, file_record, sha256_file
from .reference_order import open_text, scan_fasta_lengths

SCHEMA = 'chromosort-investigation-initialization-v1'


@contextmanager
def _lease(directory):
    with (directory / '.initialization.lock').open('a+b') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError('Another process is initializing this investigation') from None
        yield


def _publish_unchanged(path, temporary):
    """Keep deterministic artifacts immutable, including after interrupted runs."""
    if path.exists():
        if sha256_file(path) != sha256_file(temporary):
            raise ValueError('Initialization artifact already exists with different content: ' + str(path))
    else:
        # Link is exclusive: do not replace an artifact published by another writer.
        import os
        os.link(temporary, path)


def _write_document(path, document):
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        json.dump(document, handle, indent=2, sort_keys=True)
        handle.write('\n')
    try:
        _publish_unchanged(path, temporary)
    finally:
        temporary.unlink(missing_ok=True)


def _sequence_source(assembly, destination):
    """Stream FASTA lines to S records; never collect a genome in memory."""
    records, names = scan_fasta_lengths(assembly)
    if not records or len(records) != len(names) or any(r.length < 1 for r in records):
        raise ValueError('Assembly FASTA must contain unique, nonempty records')
    with tempfile.NamedTemporaryFile(mode='w', dir=destination.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            handle.write('H\tVN:Z:1.0\n')
            active = False
            with open_text(assembly) as source:
                for line in source:
                    if line.startswith('>'):
                        if active:
                            handle.write('\n')
                        name = line[1:].strip().split()[0]
                        handle.write('S\t' + name + '\t')
                        active = True
                    elif line.strip():
                        if not active:
                            raise ValueError('FASTA sequence appears before its first header')
                        handle.write(line.strip().upper())
            handle.write('\n')
            handle.flush()
            _publish_unchanged(destination, temporary)
        finally:
            temporary.unlink(missing_ok=True)
    return destination


def initialize(project, *, evaluation=None, manifest=None, assembly_fasta=None,
               graph=None, sample, run, product='p_ctg', producer=None,
               assignments=None, decisions=None, progress=None):
    """Initialize an Investigation instance or directory and return its receipt.

    Choose exactly one of evaluation, manifest, or assembly_fasta. Evaluation
    directories use the ordinary checked workflow scan contract. Repeating an
    identical initialization verifies and returns its immutable receipt; changing
    the request requires a new project (ordinary graph imports remain available).
    """
    from .investigation import Investigation, validate_project_path
    owned = not isinstance(project, Investigation)
    if owned:
        project = Investigation(validate_project_path(project))
    try:
        with _lease(project.directory):
            return _initialize(project, evaluation=evaluation, manifest=manifest,
                               assembly_fasta=assembly_fasta, graph=graph,
                               sample=sample, run=run, product=product, producer=producer,
                               assignments=assignments, decisions=decisions, progress=progress)
    finally:
        if owned:
            project.close()


def _initialize(project, *, evaluation, manifest, assembly_fasta, graph,
                sample, run, product, producer, assignments, decisions, progress):
    if sum(value is not None for value in (evaluation, manifest, assembly_fasta)) != 1:
        raise ValueError('Choose exactly one of evaluation, manifest, or assembly_fasta')
    declared = context.validate('assembly', {'sample_id': sample, 'assembly_run_id': run,
        'product': product, 'producer': producer or ('hifiasm' if graph else 'fasta')})
    request = {'evaluation': str(Path(evaluation).resolve()) if evaluation else None,
        'manifest': str(Path(manifest).resolve()) if manifest else None,
        'assembly_fasta': str(Path(assembly_fasta).resolve()) if assembly_fasta else None,
        'graph': str(Path(graph).resolve()) if graph else None,
        'assignments': str(Path(assignments).resolve()) if assignments else None,
        'decisions': str(Path(decisions).resolve()) if decisions else None, 'context': declared}
    receipt_path = project.directory / 'initialization.json'
    if receipt_path.exists():
        receipt = json.loads(receipt_path.read_text())
        if receipt.get('schema') != SCHEMA or receipt.get('request') != request:
            raise ValueError('This investigation was initialized from another request; use a new project')
        for item in receipt['inputs'] + receipt['artifacts']:
            check_digest(item['path'], item['sha256'])
        row = project.engine._source(receipt['source_id'])
        if row['revision'] != receipt['source_revision'] or context.card(project.engine, row) != {
                'context': declared, 'context_revision': receipt['context_revision']}:
            raise ValueError('Initialized source context changed; use a new project')
        binding = project.call('inspect_curation', {})
        active = project.directory / 'active-source.json'
        active_id = json.loads(active.read_text())['source_id'] if active.exists() else receipt['source_id']
        if binding['status'] != 'ready' or binding['source_id'] != active_id:
            raise ValueError('Initialized curation binding is stale or changed')
        return {**receipt, **({'active_source_id': active_id} if active_id != receipt['source_id'] else {})}
    # Do not overwrite a previous manually prepared curation binding.
    if (project.directory / 'curation.json').exists():
        raise ValueError('Project already has a curation binding; initialize a new project')
    extra_inputs = []
    artifacts = []
    if evaluation:
        from .workflow import load_scan
        scan_path, _, bundle = load_scan(evaluation)
        extra_inputs.append(file_record(scan_path))
        manifest = bundle.path
        assignments = assignments or Path(evaluation) / 'placement.contig_assignments.tsv'
        decisions = decisions or Path(evaluation) / 'decisions.tsv'
    elif manifest:
        bundle = InputBundle(manifest)
    else:
        assembly = file_record(assembly_fasta)
        manifest = project.directory / 'initialization-input.json'
        _write_document(manifest, {'schema': 'chromosort-input-v1',
            'assembly': {'path': assembly['path'], 'sha256': assembly['sha256'],
                         'sample_id': sample, 'stage': 'input'},
            'references': [], 'reference_sequences': [], 'evidence': []})
        artifacts.append(file_record(manifest))
        bundle = InputBundle(manifest)
    inputs = bundle.input_records() + extra_inputs
    inputs.extend(file_record(p) for p in (graph, assignments, decisions) if p)
    # Pin the exact initial snapshots before expensive indexing starts.
    for item in inputs:
        check_digest(item['path'], item['sha256'])
    if graph:
        source_path = Path(graph).resolve()
        source_kind = 'assembly_graph'
    else:
        source_path = _sequence_source(bundle.assembly, project.directory / 'assembly-sequences.gfa')
        source_kind = 'fasta_sequence_only'
        artifacts.append(file_record(source_path))
    source = project.engine.index_gfa(source_path,
        source_path.name if graph else bundle.assembly.name + ' (FASTA sequences; no topology)',
        'assembly', progress=progress)
    saved_context = context.card(project.engine, project.engine._source(source['id']))
    if saved_context['context'] and saved_context['context'] != declared:
        raise ValueError('Existing source belongs to another sample/run context')
    source = project.call('set_source_context', {'source_id': source['id'],
        'expected_revision': saved_context['context_revision'], 'context': declared})
    for item in inputs:
        check_digest(item['path'], item['sha256'])
    # bind_curation compares every native graph segment against FASTA sequence
    # digests and rejects missing, extra, sequence-less, or changed segments.
    binding = project.bind_curation(source['id'], manifest, scan=evaluation, assignments=assignments, decisions=decisions)
    receipt = {'schema': SCHEMA, 'request': request, 'source_id': source['id'],
        'source_revision': source['revision'], 'context_revision': source['context_revision'],
        'source_kind': source_kind, 'topology_available': bool(graph),
        'assembly_sha256': bundle.assembly_digest, 'manifest': str(bundle.path),
        'evaluation': request['evaluation'], 'inputs': inputs, 'artifacts': artifacts,
        'curation_status': 'ready', 'assignment_count': len(binding['assignments']),
        'decision_count': len(binding['decisions']),
        'limitations': ['No graph connections are inferred from FASTA sequence.',
            'Sequence equality binds this assembly stage; reference placement does not establish biological correctness.',
            'Changed FASTA requires fresh reference alignment and a new investigation stage.']}
    _write_document(receipt_path, receipt)
    return receipt


def attach_graph(project, graph, *, producer='hifiasm', progress=None):
    """Attach exact assembly topology later without rewriting saved findings.

    The original sequence-only source and initialization receipt remain intact.
    A separately stored receipt records the transition, and active-source.json
    selects the source used for subsequent investigation/curation handoffs.
    """
    from .investigation import Investigation, validate_project_path
    owned = not isinstance(project, Investigation)
    if owned:
        project = Investigation(validate_project_path(project))
    try:
        with _lease(project.directory):
            return _attach_graph(project, graph, producer=producer, progress=progress)
    finally:
        if owned:
            project.close()


def _attach_graph(project, graph, *, producer, progress):
    initialization = project.directory / 'initialization.json'
    if not initialization.exists():
        raise ValueError('Initialize this project from FASTA, manifest, or evaluation before attaching a graph')
    initial = json.loads(initialization.read_text())
    if initial.get('schema') != SCHEMA:
        raise ValueError('Unsupported investigation initialization receipt')
    for item in initial['inputs'] + initial['artifacts']:
        check_digest(item['path'], item['sha256'])
    graph_record = file_record(graph)
    declared = context.validate('assembly', {**initial['request']['context'], 'producer': producer})
    folder = project.directory / 'graph-attachments'
    folder.mkdir(exist_ok=True)
    target = folder / (graph_record['sha256'] + '.json')
    if target.exists():
        receipt = json.loads(target.read_text())
        if receipt['graph'] != graph_record or receipt['context'] != declared:
            raise ValueError('This graph already has another attachment request')
        current = project.call('inspect_curation', {})
        if current['status'] != 'ready' or current['source_id'] != receipt['source_id']:
            raise ValueError('Another curation source is active; use a new project to revisit this stage')
        for item in (receipt['initialization'], receipt['prior_curation']):
            check_digest(item['path'], item['sha256'])
        _activate(project.directory, receipt, target)
        return receipt
    current = project.call('inspect_curation', {})
    if current['status'] != 'ready':
        raise ValueError('Current curation binding is not ready; restore checked inputs before attaching a graph')
    source = project.engine.index_gfa(graph, Path(graph).name, 'assembly', progress=progress)
    saved_context = context.card(project.engine, project.engine._source(source['id']))
    if saved_context['context'] and saved_context['context'] != declared:
        raise ValueError('Existing source belongs to another sample/run context')
    source = project.call('set_source_context', {'source_id': source['id'],
        'expected_revision': saved_context['context_revision'], 'context': declared})
    check_digest(graph, graph_record['sha256'])
    # Keep the prior binding as historical evidence before selecting new topology.
    prior_binding = folder / (graph_record['sha256'] + '.prior-curation.json')
    if not prior_binding.exists():
        _write_document(prior_binding, {k: v for k, v in current.items() if k != 'status'})
    previous = json.loads(prior_binding.read_text())
    if previous['assembly_sha256'] != initial['assembly_sha256']:
        raise ValueError('Prior attachment binding uses another assembly stage')
    request = initial['request']
    assignments = request['assignments']
    decisions = request['decisions']
    if request['evaluation']:
        assignments = assignments or str(Path(request['evaluation']) / 'placement.contig_assignments.tsv')
        decisions = decisions or str(Path(request['evaluation']) / 'decisions.tsv')
    project.bind_curation(source['id'], initial['manifest'], scan=request['evaluation'],
                          assignments=assignments, decisions=decisions)
    receipt = {'schema': 'chromosort-investigation-graph-attachment-v1',
        'source_id': source['id'], 'source_revision': source['revision'],
        'context_revision': source['context_revision'], 'context': declared,
        'previous_source_id': previous['source_id'], 'graph': graph_record,
        'initialization': file_record(initialization), 'prior_curation': file_record(prior_binding),
        'assembly_sha256': initial['assembly_sha256'], 'source_kind': 'assembly_graph',
        'topology_available': True,
        'limitations': ['Previous findings retain their original source IDs and are not silently transferred.',
                       'Graph connections remain assembler assertions, not validated scaffold joins.']}
    _write_document(target, receipt)
    _activate(project.directory, receipt, target)
    return receipt


def _activate(directory, receipt, target):
    pointer = directory / 'active-source.json'
    with tempfile.NamedTemporaryFile(mode='w', dir=directory, delete=False) as handle:
        temporary = Path(handle.name)
        json.dump({'source_id': receipt['source_id'], 'source_kind': 'assembly_graph',
                   'topology_available': True, 'attachment': file_record(target)}, handle, indent=2)
        handle.write('\n')
    try:
        temporary.replace(pointer)
    finally:
        temporary.unlink(missing_ok=True)

