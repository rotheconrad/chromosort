"""Local, bounded scientific operations shared by UI, CLI and MCP."""
import copy
from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import shutil
import threading
import uuid
from urllib.parse import unquote

from .gfa import (DomainError, bounded_text, fail, parse_gfa, reverse_complement,
                  spell, MAX_TEXT_BYTES)

from . import indexed, topology, context, evidence, evidence_jobs, local_import, sequence_view, overlaps, reference_view, dotplot, overview, unitig_intervals, unitig_sequences, read_support, read_marker_alignment, read_copies, unitig_neighbors

MAX_REQUEST = 40 * 1024 * 1024
MAX_CATALOG = 32 * 1024 * 1024
MAX_STATE = 1024 * 1024
LIMITATIONS = ['Disk-indexed topology uses bounded views; no whole-genome alignment.',
               'Graph topology and exact sequence equality do not establish biological copy identity.']
OPERATIONS = ('query_unitig_neighbors', 'query_unitig_neighbor_alignment', 'query_read_copies', 'query_read_copy_alignment', 'query_read_marker_alignment', 'import_read_evidence', 'query_read_support', 'query_unitig_dotplot', 'query_unitig_alignment', 'query_utg_intervals', 'query_overview', 'query_sequence_dotplot', 'import_reference_evidence', 'query_reference_evidence', 'query_overlaps', 'query_selection_alignment', 'discover_local_graphs', 'start_local_graph_import', 'inspect_local_graph_import', 'cancel_local_graph_import', 'capabilities', 'inspect_project', 'import_gfa', 'inspect_source',
              'set_source_context', 'query_comparison_anchors', 'save_comparison_anchors',
              'query_graph_evidence', 'query_walk', 'suggest_comparison_anchors',
              'prepare_graph_evidence', 'inspect_graph_evidence', 'cancel_graph_evidence',
              'query_components', 'query_neighborhood', 'extract_sequence', 'project_selection',
              'compare_sequences', 'import_annotations', 'fetch_features',
              'preview_proposal', 'materialize_proposal', 'save_observation',
              'read_investigation', 'export_investigation', 'import_investigation')
ARGUMENTS = {
    'query_unitig_neighbors': ({'source_id', 'unitig_source_id', 'selections', 'expected_source_revision', 'expected_unitig_source_revision', 'expected_context_revision', 'expected_unitig_context_revision', 'comparison_contig', 'expected_reads_sha256', 'sites', 'seed_unitig'}, {'flank_bases', 'cohort_flank_bases'}),
    'query_unitig_neighbor_alignment': ({'source_id', 'unitig_source_id', 'selections', 'expected_source_revision', 'expected_unitig_source_revision', 'expected_context_revision', 'expected_unitig_context_revision', 'comparison_contig', 'expected_reads_sha256', 'sites', 'seed_unitig'} | {'segment', 'position', 'read_name'}, {'flank_bases', 'cohort_flank_bases', 'padding'}),
    'query_read_copies': ({'source_id', 'unitig_source_id', 'selections', 'expected_source_revision', 'expected_unitig_source_revision', 'expected_context_revision', 'expected_unitig_context_revision', 'comparison_contig', 'expected_reads_sha256', 'sites'}, {'flank_bases', 'cohort_flank_bases'}),
    'query_read_copy_alignment': ({'source_id', 'unitig_source_id', 'selections', 'expected_source_revision', 'expected_unitig_source_revision', 'expected_context_revision', 'expected_unitig_context_revision', 'comparison_contig', 'expected_reads_sha256', 'sites'} | {'candidate_id', 'read_name', 'site_index'}, {'flank_bases', 'cohort_flank_bases', 'padding'}),
    'query_read_marker_alignment': ({'source_id', 'unitig_source_id', 'selections', 'expected_source_revision', 'expected_unitig_source_revision', 'expected_context_revision', 'expected_unitig_context_revision', 'comparison_contig', 'expected_reads_sha256', 'read_name', 'marker_role', 'marker'}, {'flank_bases', 'padding'}),
    'import_read_evidence': ({'source_id', 'unitig_source_id', 'directory', 'expected_source_revision', 'expected_unitig_source_revision', 'expected_context_revision', 'expected_unitig_context_revision'}, set()),
    'query_read_support': ({'source_id', 'unitig_source_id', 'selections', 'expected_source_revision', 'expected_unitig_source_revision', 'expected_context_revision', 'expected_unitig_context_revision'}, {'display_limit', 'display_offset', 'align', 'comparison_contig', 'flank_bases', 'flank_filter'}),
    'query_unitig_dotplot': ({'source_id', 'unitig_source_id', 'selections', 'expected_source_revision', 'expected_unitig_source_revision', 'expected_context_revision', 'expected_unitig_context_revision'}, set()),
    'query_unitig_alignment': ({'source_id', 'unitig_source_id', 'selections', 'expected_source_revision', 'expected_unitig_source_revision', 'expected_context_revision', 'expected_unitig_context_revision'}, {'align'}),
    'query_overview': ({'source_id'}, {'group_id', 'offset', 'limit'}),
    'import_reference_evidence': ({'source_id', 'directory'}, set()),
    'query_reference_evidence': ({'source_id', 'node_ids'}, {'region', 'limit'}),
    'query_overlaps': ({'source_id', 'node_ids'}, {'limit', 'verify'}),
    'query_utg_intervals': ({'source_id', 'unitig_source_id', 'node_ids'}, set()),
    'query_sequence_dotplot': ({'source_id', 'selections'}, set()),
    'query_selection_alignment': ({'source_id', 'selections'}, {'align'}),
    'discover_local_graphs': ({'paths'}, set()),
    'start_local_graph_import': ({'paths', 'mode'}, {'context'}),
    'inspect_local_graph_import': (set(), {'job_id'}),
    'cancel_local_graph_import': ({'job_id'}, set()),
    'capabilities': (set(), set()), 'inspect_project': (set(), set()),
    'import_gfa': ({'name', 'mode', 'text'}, set()), 'inspect_source': ({'source_id'}, set()),
    'prepare_graph_evidence': ({'source_id'}, set()),
    'inspect_graph_evidence': ({'source_id'}, set()),
    'cancel_graph_evidence': ({'source_id', 'job_id'}, set()),
    'query_graph_evidence': ({'source_id', 'node_ids'}, {'walk_offset', 'walk_limit', 'walk_id', 'sample_id', 'sample_offset'}),
    'query_walk': ({'source_id', 'walk_id'}, {'offset', 'limit'}),
    'suggest_comparison_anchors': ({'primary_source_id', 'secondary_source_id', 'primary_node_ids', 'secondary_node_ids'}, set()),
    'set_source_context': ({'source_id', 'expected_revision', 'context'}, set()),
    'query_comparison_anchors': ({'primary_source_id', 'secondary_source_id'}, set()),
    'save_comparison_anchors': ({'primary_source_id', 'secondary_source_id', 'anchors', 'expected_revision', 'expected_primary_context_revision', 'expected_secondary_context_revision'}, set()),
    'query_components': ({'source_id'}, {'offset', 'limit'}),
    'query_neighborhood': ({'source_id'}, {'seed', 'component_id', 'max_nodes', 'max_edges'}),
    'extract_sequence': ({'source_id', 'route'}, {'max_bases'}),
    'project_selection': ({'source_id', 'segment', 'start', 'end', 'target_source_id'}, {'max_candidates', 'max_bases'}),
    'compare_sequences': ({'left', 'right'}, set()), 'import_annotations': ({'source_id', 'text'}, set()),
    'fetch_features': ({'source_id', 'segment', 'start', 'end'}, set()),
    'preview_proposal': ({'source_id', 'route'}, set()),
    'materialize_proposal': ({'source_id', 'route', 'preview_digest', 'idempotency_key'}, set()),
    'save_observation': ({'title', 'question', 'state'}, {'id', 'expected_revision'}),
    'read_investigation': ({'id'}, set()), 'export_investigation': ({'id'}, set()),
    'import_investigation': ({'capsule'}, set()),
}


def encode(value):
    try:
        return json.dumps(value, ensure_ascii=True, sort_keys=True, separators=(',', ':'), allow_nan=False)
    except (TypeError, ValueError, RecursionError):
        fail('invalid_argument', 'Payload must be finite JSON with bounded nesting')


def digest(value):
    return hashlib.sha256(encode(value).encode('utf-8')).hexdigest()


def integer(value, name, minimum=0, maximum=1000000):
    if type(value) is int:
        result = value
    elif isinstance(value, str) and re.fullmatch(r'[0-9]{1,15}', value):
        result = int(value)
    else:
        fail('invalid_argument', name + ' must be a nonnegative integer or decimal string')
    if not minimum <= result <= maximum:
        fail('invalid_argument', name + ' outside supported bounds', minimum=minimum, maximum=maximum)
    return result


def label(value, name, maximum=256):
    bounded_text(value, name, maximum)
    if not value or any(ord(c) < 32 for c in value):
        fail('invalid_argument', name + ' must be nonempty and contain no controls')
    return value


def source_id(mode, revision):
    return 'src_' + hashlib.sha256((mode + ':' + revision).encode()).hexdigest()[:24]


class Project:
    def __init__(self, directory):
        self.directory = Path(directory).expanduser().resolve()
        self.directory.mkdir(parents=True, exist_ok=True)
        self.database = self.directory / 'catalog.sqlite3'
        self._lock = threading.RLock()
        self.connection = sqlite3.connect(str(self.database), timeout=30, check_same_thread=False)
        self.connection.row_factory = sqlite3.Row
        self.connection.execute('PRAGMA foreign_keys=ON')
        self.connection.execute('PRAGMA journal_mode=WAL')
        self.connection.executescript('''
            CREATE TABLE IF NOT EXISTS sources(id TEXT PRIMARY KEY, name TEXT NOT NULL,
                mode TEXT NOT NULL, revision TEXT NOT NULL, text TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS indexed_sources(id TEXT PRIMARY KEY REFERENCES sources(id),
                metadata TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS annotations(source_id TEXT PRIMARY KEY REFERENCES sources(id),
                revision TEXT NOT NULL, text TEXT NOT NULL, features TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS investigations(id TEXT PRIMARY KEY, revision INTEGER NOT NULL,
                document TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS artifacts(id TEXT PRIMARY KEY, idempotency_key TEXT UNIQUE NOT NULL,
                request_digest TEXT NOT NULL, document TEXT NOT NULL);
        ''')
        self.connection.executescript(context.SCHEMA)
        self.connection.commit()
        self._local_import_jobs = local_import.LocalImportJobs(self.directory, Project)
        self._graphs = {}
        self._evidence_jobs = evidence_jobs.EvidenceJobs(self.directory)

    def close(self):
        self._local_import_jobs.close()
        with self._lock:
            try:
                self._evidence_jobs.close()
            finally:
                self.connection.close()

    @contextmanager
    def transaction(self):
        """Compose domain writes with one commit, including demo preparation."""
        with self._lock:
            if self.connection.in_transaction:
                yield
            else:
                with self.connection:
                    self.connection.execute('BEGIN IMMEDIATE')
                    yield

    def call(self, operation, arguments):
        if not isinstance(operation, str) or operation not in OPERATIONS:
            fail('unknown_operation', 'Unsupported operation')
        if not isinstance(arguments, dict):
            fail('invalid_argument', 'arguments must be an object')
        required, optional = ARGUMENTS[operation]
        if not required <= set(arguments) or set(arguments) - required - optional:
            fail('invalid_argument', 'Unexpected or missing argument keys', required=sorted(required), optional=sorted(optional))
        raw = encode(arguments)
        if len(raw.encode('utf-8')) > MAX_REQUEST:
            fail('limit_exceeded', 'Request exceeds byte budget')
        with self._lock:
            try:
                # Public responses must never expose mutable cached graph objects.
                return copy.deepcopy(getattr(self, '_' + operation)(arguments))
            except sqlite3.Error as error:
                self.connection.rollback()
                fail('storage_error', 'Local catalog operation failed', reason=type(error).__name__)

    def _discover_local_graphs(self, args):
        return local_import.discover_paths(args['paths'])

    def _start_local_graph_import(self, args):
        return self._local_import_jobs.start(args['paths'], args['mode'], args.get('context'))

    def _inspect_local_graph_import(self, args):
        return self._local_import_jobs.inspect(args.get('job_id'))

    def _cancel_local_graph_import(self, args):
        return self._local_import_jobs.cancel(args['job_id'])

    def _import_reference_evidence(self, args):
        row = self._source(args['source_id'])
        inputs = {'index_path': self._index_path(row)} if self._index_metadata(row) else {'graph': self._graph(row)}
        return reference_view.prepare(self.directory, row, args['directory'], **inputs)

    def _query_reference_evidence(self, args):
        row = self._source(args['source_id'])
        return reference_view.query(self.directory, row, args['node_ids'], args.get('region'), args.get('limit', 500))

    def _query_overlaps(self, args):
        row = self._source(args['source_id'])
        inputs = {'index_path': self._index_path(row)} if self._index_metadata(row) else {'graph': self._graph(row)}
        return overlaps.query(row, args['node_ids'], args.get('limit', 100), args.get('verify', False), **inputs)

    def _import_read_evidence(self, args):
        return read_support.prepare(self, args)

    def _query_unitig_neighbors(self, args):
        return unitig_neighbors.query(self, args)

    def _query_unitig_neighbor_alignment(self, args):
        return unitig_neighbors.alignment(self, args)

    def _query_read_copies(self, args):
        return read_copies.query(self, args)

    def _query_read_copy_alignment(self, args):
        return read_copies.alignment(self, args)

    def _query_read_marker_alignment(self, args):
        return read_marker_alignment.query(self, args)

    def _query_read_support(self, args):
        return read_support.query(self, args)

    def _query_unitig_dotplot(self, args):
        return unitig_sequences.query(self, args)

    def _query_unitig_alignment(self, args):
        return unitig_sequences.query(self, args, alignment=True)

    def _query_utg_intervals(self, args):
        return unitig_intervals.query(self, args)

    def _query_sequence_dotplot(self, args):
        row = self._source(args['source_id'])
        inputs = {'index_path': self._index_path(row)} if self._index_metadata(row) else {'graph': self._graph(row)}
        return dotplot.query(row, args['selections'], **inputs)

    def _query_selection_alignment(self, args):
        row = self._source(args['source_id'])
        inputs = {'index_path': self._index_path(row)} if self._index_metadata(row) else {'graph': self._graph(row)}
        return sequence_view.query(row, args['selections'], args.get('align', False), **inputs)

    def _source(self, identifier):
        label(identifier, 'source_id')
        row = self.connection.execute('SELECT * FROM sources WHERE id=?', (identifier,)).fetchone()
        if row is None:
            fail('not_found', 'Source does not exist', source_id=identifier)
        return row

    def _graph(self, row):
        if self._index_metadata(row):
            fail('unsupported_capability', 'This operation is not available for disk-indexed sources', source_id=row['id'])
        if row['id'] not in self._graphs:
            if len(self._graphs) >= 4:
                self._graphs.pop(next(iter(self._graphs)))
            self._graphs[row['id']] = parse_gfa(row['text'])
        return self._graphs[row['id']]

    def _evidence_source(self, row):
        return {'snapshot': self._index_path(row).parent / 'source.gfa', 'allow_build': False} if self._index_metadata(row) else {'text': row['text']}

    def _evidence_job_source(self, row):
        source = self._evidence_source(row)
        source.pop('allow_build', None)
        total_bytes = source['snapshot'].stat().st_size if 'snapshot' in source else len(source['text'].encode('utf-8'))
        return source, total_bytes

    def _prepare_graph_evidence(self, args):
        row = self._source(args['source_id'])
        source, total_bytes = self._evidence_job_source(row)
        source['require_contributions'] = row['mode'] == 'assembly'
        return self._evidence_jobs.prepare(row['id'], row['revision'], total_bytes, source)

    def _inspect_graph_evidence(self, args):
        row = self._source(args['source_id'])
        _, total_bytes = self._evidence_job_source(row)
        return self._evidence_jobs.inspect(row['id'], row['revision'], total_bytes, require_contributions=row['mode'] == 'assembly')

    def _cancel_graph_evidence(self, args):
        row = self._source(args['source_id'])
        return self._evidence_jobs.cancel(row['id'], args['job_id'])

    def _query_graph_evidence(self, args):
        row = self._source(args['source_id'])
        result = evidence.query(self.directory / 'evidence' / row['id'], row['revision'], args['node_ids'],
                                **self._evidence_source(row),
                                **{k: args[k] for k in ('walk_offset', 'walk_limit', 'walk_id', 'sample_id', 'sample_offset') if k in args})
        return {'source_id': row['id'], 'source_revision': row['revision'], **result}

    def _query_walk(self, args):
        row = self._source(args['source_id'])
        result = evidence.walk(self.directory / 'evidence' / row['id'], row['revision'], args['walk_id'],
                               **self._evidence_source(row), **{k: args[k] for k in ('offset', 'limit') if k in args})
        return {'source_id': row['id'], 'source_revision': row['revision'], **result}

    def _suggest_comparison_anchors(self, args):
        return context.suggest(self, args)

    def _set_source_context(self, args):
        return context.set_context(self, args)

    def _query_comparison_anchors(self, args):
        return context.query(self, args)

    def _save_comparison_anchors(self, args):
        return context.save(self, args)

    def _card(self, row):
        metadata = self._index_metadata(row)
        if metadata:
            return self._indexed_card(row, metadata)
        graph = self._graph(row)
        return {'id': row['id'], 'name': row['name'], 'mode': row['mode'], 'revision': row['revision'],
                **context.card(self, row), 'storage': 'inline', 'component_count': len(topology.inventory(graph)[0]),
                'segment_count': len(graph['segments']), 'link_count': len(graph['links']), 'path_count': len(graph['paths']),
                'sequence_bases': str(sum(s['length'] or 0 for s in graph['segments'].values() if s['sequence'] is not None)),
                'capabilities': {'topology': True, 'bounded_node_sequence_intervals': True, 'native_segment_coordinates': True,
                                 'path_coordinates': False, 'exact_route_spelling': True,
                                 'complete_sequence': all(s['sequence'] is not None for s in graph['segments'].values())},
                'losses': {'uninterpreted_records': graph['unsupported_records'], 'raw_source_retained': True,
                           'sequence_case_normalized': any(s['case_normalized'] for s in graph['segments'].values())},
                'limitations': LIMITATIONS + ['P paths retain oriented steps; path overlap semantics and W walks are not native coordinate providers.']}

    def _capabilities(self, args):
        return {'profile': 'PanSpy-prototype-0.7', 'operations': list(OPERATIONS),
                'coordinate_convention': 'zero-based half-open decimal strings',
                'limits': {'gfa_bytes': MAX_TEXT_BYTES, 'catalog_source_bytes': MAX_CATALOG,
                           'indexed_topology_response_bytes': indexed.MAX_TOPOLOGY_RESPONSE_BYTES,
                           'indexed_display_overlap_bytes': indexed.MAX_DISPLAY_OVERLAP_BYTES,
                           'component_page_size': 200, 'component_max_offset': 1000000000,
                           'reference_import_file_bytes': reference_view.MAX_FILE_BYTES,
                           'reference_import_rows': reference_view.MAX_ROWS,
                           'reference_import_source_segments': reference_view.MAX_NODES,
                           'reference_import_fasta_bytes': reference_view.MAX_FASTA_BYTES,
                           'reference_query_segments': 20, 'reference_query_blocks': 1000,
                           'route_steps': 1000, 'sequence_bases': 100000, 'search_bases': 1000000},
                'limitations': LIMITATIONS}

    def _inspect_project(self, args):
        return {'sources': [self._card(row) for row in self.connection.execute('SELECT * FROM sources ORDER BY rowid')],
                'investigations': [{**{key: doc[key] for key in ('id', 'revision', 'title', 'question')},
                    'kind': 'landmark' if doc.get('state', {}).get('schema') in ('panspy.landmark/0.3', 'panspy.landmark/0.6') else 'exploration',
                    'mode': doc.get('state', {}).get('mode') if doc.get('state', {}).get('mode') in ('assembly', 'pangenome') else None} for doc in
                                   (json.loads(row['document']) for row in self.connection.execute('SELECT document FROM investigations ORDER BY rowid'))],
                'artifacts': [{key: doc[key] for key in ('id', 'source_id', 'source_revision', 'status', 'length', 'preview_digest')} for doc in
                              (json.loads(row['document']) for row in self.connection.execute('SELECT document FROM artifacts ORDER BY rowid'))],
                'limitations': LIMITATIONS}

    def _import_gfa(self, args):
        name = label(args['name'], 'name')
        if args['mode'] not in ('assembly', 'pangenome'):
            fail('invalid_argument', 'mode must be assembly or pangenome')
        graph = parse_gfa(args['text'])
        identifier = source_id(args['mode'], graph['revision'])
        with self.transaction():
            existing = self.connection.execute('SELECT * FROM sources WHERE id=?', (identifier,)).fetchone()
            if existing is None:
                count, size = self.connection.execute('SELECT COUNT(*), COALESCE(SUM(length(CAST(text AS BLOB))),0) FROM sources').fetchone()
                if count >= 50 or size + len(args['text'].encode('utf-8')) > MAX_CATALOG:
                    fail('limit_exceeded', 'Project source catalog budget exceeded')
                self.connection.execute('INSERT INTO sources VALUES (?,?,?,?,?)', (identifier, name, args['mode'], graph['revision'], args['text']))
        self._graphs.clear()
        return self._card(self._source(identifier))

    def _inspect_source(self, args):
        row = self._source(args['source_id'])
        result = self._card(row)
        result.update({'source_id': row['id'], 'source_revision': row['revision'],
                       'paths': [] if self._index_metadata(row) else self._graph(row)['paths']})
        return result

    def _index_metadata(self, row):
        item = self.connection.execute('SELECT metadata FROM indexed_sources WHERE id=?', (row['id'],)).fetchone()
        return json.loads(item['metadata']) if item else None

    def _index_path(self, row):
        return self.directory / 'indexes' / row['id'] / 'graph.sqlite3'

    def index_gfa(self, path, name, mode, progress=None):
        """Trusted file indexer; transport batch imports require a local-file grant."""
        with self._lock:
            if self.connection.in_transaction:
                fail('invalid_state', 'File indexing must run outside a caller-managed catalog transaction')
        name = label(name, 'name')
        if mode not in ('assembly', 'pangenome'):
            fail('invalid_argument', 'mode must be assembly or pangenome')
        staging, metadata = indexed.build_index(path, self.directory / 'indexes', progress)
        identifier = source_id(mode, metadata['revision'])
        destination = self.directory / 'indexes' / identifier
        published = False
        try:
            with self.transaction():
                existing = self.connection.execute('SELECT * FROM sources WHERE id=?', (identifier,)).fetchone()
                if existing is None:
                    if self.connection.execute('SELECT count(*) FROM sources').fetchone()[0] >= 50:
                        fail('limit_exceeded', 'Project source count exceeds 50')
                    if destination.exists():
                        # Only an unpublished orphan from an interrupted import can be here.
                        shutil.rmtree(destination)
                    staging.rename(destination)
                    published = True
                    self.connection.execute('INSERT INTO sources VALUES (?,?,?,?,?)',
                        (identifier, name, mode, metadata['revision'], ''))
                    self.connection.execute('INSERT INTO indexed_sources VALUES (?,?)', (identifier, encode(metadata)))
            published = False  # Catalog commit now owns the published directory.
            return self._card(self._source(identifier))
        finally:
            if published:
                shutil.rmtree(destination, ignore_errors=True)
            shutil.rmtree(staging, ignore_errors=True)

    def _indexed_card(self, row, metadata):
        return {'id': row['id'], 'name': row['name'], 'mode': row['mode'], 'revision': row['revision'],
                **context.card(self, row), 'storage': 'indexed', **{key: metadata[key] for key in
                    ('segment_count', 'link_count', 'path_count', 'component_count')},
                'sequence_bases': str(metadata['sequence_bases']), 'total_bases': str(metadata['total_bases']),
                'capabilities': {'topology': True, 'bounded_node_sequence_intervals': True, 'native_segment_coordinates': False,
                    'path_coordinates': False, 'exact_route_spelling': False,
                    'complete_sequence': metadata['missing_sequence_count'] == 0},
                'losses': {'uninterpreted_records': metadata['unsupported_records'], 'raw_source_retained': True,
                    'sequence_case_normalized': metadata['sequence_case_normalized']},
                'limitations': LIMITATIONS + indexed.LIMITATIONS}

    def _query_overview(self, args):
        row = self._source(args['source_id'])
        offset = integer(args.get('offset', 0), 'offset', 0, 1000000000)
        limit = integer(args.get('limit', 100), 'limit', 1, 100)
        inputs = {'index_path': self._index_path(row)} if self._index_metadata(row) else {'graph': self._graph(row)}
        return overview.query(self.directory, row, args.get('group_id'), offset, limit, **inputs)

    def _query_components(self, args):
        row = self._source(args['source_id'])
        offset = integer(args.get('offset', 0), 'offset', 0, 1000000000)
        limit = integer(args.get('limit', 100), 'limit', 1, 200)
        metadata = self._index_metadata(row)
        if metadata:
            components = indexed.components(self._index_path(row), offset, limit)
            count = metadata['component_count']
            totals = {'node_count': metadata['segment_count'], 'edge_count': metadata['link_count'],
                      'total_bases': str(metadata['total_bases']), 'unknown_length_count': metadata['unknown_length_count']}
        else:
            all_components, _, _ = topology.inventory(self._graph(row))
            components, count = all_components[offset:offset + limit], len(all_components)
            totals = {key: sum(int(c[key]) for c in all_components) for key in
                      ('node_count', 'edge_count', 'total_bases', 'unknown_length_count')}
            totals['total_bases'] = str(totals['total_bases'])
        return {'source_id': row['id'], 'source_revision': row['revision'], 'components': components,
                'total_components': count, 'totals': totals, 'offset': offset, 'limit': limit,
                'next_offset': offset + len(components) if offset + len(components) < count else None,
                'inventory_complete': True, 'topology_scope': 'supported_L_links_undirected',
                'limitations': indexed.LIMITATIONS}

    def _query_neighborhood(self, args):
        row = self._source(args['source_id'])
        max_nodes = integer(args.get('max_nodes', 120), 'max_nodes', 1, 3000)
        max_edges = integer(args.get('max_edges', 240), 'max_edges', 0, 10000)
        seed, component = args.get('seed'), args.get('component_id')
        if seed is not None:
            label(seed, 'seed', 1024)
        if component is not None:
            label(component, 'component_id')
        metadata = self._index_metadata(row)
        if metadata:
            nodes, edges, boundary, internal_count, boundary_count, seed, metadata_omissions = indexed.neighborhood(
                self._index_path(row), metadata, seed, component, max_nodes, max_edges)
            total, unsupported, paths = metadata['segment_count'], metadata['unsupported_records'], []
        else:
            metadata_omissions = {}
            graph = self._graph(row)
            components, assignment, adjacency = topology.inventory(graph)
            if component is not None:
                matched = next((c for c in components if c['id'] == component), None)
                if matched is None:
                    fail('not_found', 'Component does not exist')
                if seed is None:
                    seed = matched['seed']
                elif assignment.get(seed) != component:
                    fail('invalid_argument', 'Seed is outside the selected component')
            if seed is not None and seed not in graph['segments']:
                fail('not_found', 'Seed segment not found')
            queue = [seed] if seed is not None else list(graph['segments'])
            scheduled, seen, nodes, index = set(queue), set(), [], 0
            while index < len(queue) and len(nodes) < max_nodes:
                key = queue[index]
                index += 1
                seen.add(key)
                segment, degree = graph['segments'][key], len(adjacency[key])
                nodes.append({'id': key, 'length': str(segment['length']) if segment['length'] is not None else None,
                    'sequence_available': segment['sequence'] is not None, 'degree': degree,
                    'is_tip': degree == 1, 'is_branch': degree > 2, 'is_isolated': degree == 0,
                    'component_id': assignment[key]})
                if seed is not None:
                    for neighbor in adjacency[key]:
                        if neighbor not in scheduled:
                            scheduled.add(neighbor)
                            queue.append(neighbor)
            port_counts = topology.physical_ports(graph, seen)
            for node in nodes:
                node.update(port_counts[node['id']])
            internal = [e for e in graph['links'] if e['from'] in seen and e['to'] in seen]
            boundary = [e for e in graph['links'] if (e['from'] in seen) != (e['to'] in seen)]
            internal_count, boundary_count = len(internal), len(boundary)
            edges, boundary = internal[:max_edges], boundary[:max_edges]
            total, unsupported = len(graph['segments']), graph['unsupported_records']
            paths = [{'id': p['id'], 'step_count': len(p['steps'])} for p in graph['paths']]
        omitted_nodes, omissions = total - len(nodes), []
        if any(metadata_omissions.values()):
            omissions.append({'kind': 'topology_metadata_omitted', **metadata_omissions,
                              'raw_source_retained': True})
        if unsupported:
            omissions.append({'kind': 'uninterpreted_source_records', 'record_counts': unsupported})
        if omitted_nodes:
            omissions.append({'kind': 'outside_display', 'node_count': omitted_nodes})
        if internal_count > len(edges):
            omissions.append({'kind': 'edge_limit', 'edge_count': internal_count - len(edges)})
        if boundary_count:
            omissions.append({'kind': 'boundary_connections', 'edge_count': boundary_count})
        return {'source_id': row['id'], 'source_revision': row['revision'], 'nodes': nodes, 'edges': edges,
                'paths': paths, 'boundary_connections': boundary,
                'boundary_connections_complete': boundary_count == len(boundary),
                'completeness': 'complete' if not omissions else 'partial', 'omissions': omissions,
                'resolved_bounds': {'max_nodes': max_nodes, 'max_edges': max_edges, 'seed': seed, 'component_id': component},
                'continuation': {'available': bool(omitted_nodes), 'method': 'query another seed or component'},
                'biological_assessability': 'not_assessed', 'limitations': LIMITATIONS + indexed.LIMITATIONS}

    def _extract_sequence(self, args):
        row = self._source(args['source_id'])
        result = spell(self._graph(row), args['route'], integer(args.get('max_bases', 100000), 'max_bases', 1, 100000))
        result.update({'source_id': row['id'], 'source_revision': row['revision']})
        return result

    def _interval(self, graph, args):
        segment_id = label(args['segment'], 'segment', 1024)
        segment = graph['segments'].get(segment_id)
        if segment is None:
            fail('not_found', 'Segment does not exist')
        if segment['length'] is None:
            fail('coordinate_unavailable', 'Segment length is unknown')
        start = integer(args['start'], 'start', 0, segment['length'])
        end = integer(args['end'], 'end', start + 1, segment['length'])
        return segment, start, end

    def _project_selection(self, args):
        source, target = self._source(args['source_id']), self._source(args['target_source_id'])
        segment, start, end = self._interval(self._graph(source), args)
        if segment['sequence'] is None:
            fail('sequence_unavailable', 'Source selection has no sequence')
        query = segment['sequence'][start:end]
        if set(query) - set('ACGT'):
            fail('ambiguous_sequence', 'Literal candidate matching requires known ACGT query bases')
        if len(query) > 100000:
            fail('limit_exceeded', 'Query sequence exceeds 100000 bases')
        max_candidates = integer(args.get('max_candidates', 100), 'max_candidates', 1, 500)
        max_bases = integer(args.get('max_bases', 1000000), 'max_bases', 1, 1000000)
        candidates, searched, unavailable, stopped, unsearched = [], 0, [], False, []
        reverse = reverse_complement(query)
        for node in self._graph(target)['segments'].values():
            sequence = node['sequence']
            if sequence is None:
                unavailable.append(node['id'])
                continue
            if stopped or searched + len(sequence) > max_bases:
                unsearched.append(node['id'])
                continue
            searched += len(sequence)
            for strand, needle in (('+', query), ('-', reverse)):
                offset = sequence.find(needle)
                while offset >= 0:
                    if len(candidates) >= max_candidates:
                        stopped = True
                        break
                    candidates.append({'source_id': target['id'], 'source_revision': target['revision'],
                                       'segment': node['id'], 'start': str(offset), 'end': str(offset + len(query)), 'strand': strand,
                                       'method': 'exact_segment_substring', 'copy_identity': 'unresolved'})
                    offset = sequence.find(needle, offset + 1)
                if stopped:
                    break
            if stopped:
                unsearched.append(node['id'])
        complete = not (unavailable or unsearched or stopped)
        cardinality = 'unresolved' if not complete else ('none' if not candidates else 'one_candidate' if len(candidates) == 1 else 'multiple_candidates')
        return {'source_id': source['id'], 'source_revision': source['revision'], 'target_source_id': target['id'],
                'target_source_revision': target['revision'], 'original_anchor': {'source_id': source['id'], 'source_revision': source['revision'],
                    'segment': segment['id'], 'start': str(start), 'end': str(end), 'strand': '+'},
                'query_sequence': query, 'candidates': candidates, 'candidate_count': len(candidates),
                'search_complete': complete, 'completeness': 'complete' if complete else 'partial', 'cardinality': cardinality,
                'scope': 'individual target segments, both orientations; no cross-link or path-spanning search',
                'searched_bases': str(searched), 'unsearched_segments': unsearched, 'sequence_unavailable_segments': unavailable,
                'candidate_limit_reached': stopped,
                'limitations': LIMITATIONS + ['One complete segment-scope candidate is not a unique biological copy.',
                                              'Palindromic matches retain both strand alternatives.']}

    def _compare_sequences(self, args):
        for side in ('left', 'right'):
            if not isinstance(args[side], dict) or set(args[side]) != {'source_id', 'route'}:
                fail('invalid_argument', side + ' must contain source_id and route')
        left, right = self._extract_sequence(args['left']), self._extract_sequence(args['right'])
        equal = left['sequence'] == right['sequence']
        return {'left': left, 'right': right, 'equal': equal, 'identity': 1.0 if equal else None,
                'method': 'exact_sequence_equality', 'limitations': ['No alignment is performed; differing sequences have no percent-identity estimate.']}

    def _parse_annotations(self, row, text):
        bounded_text(text)
        graph, features = self._graph(row), []
        for number, line in enumerate(text.splitlines(), 1):
            if line == '##FASTA':
                fail('unsupported_annotation', 'Embedded FASTA is unsupported; supply a feature-only GFF3')
            if not line or line.startswith('#'):
                continue
            fields = line.split('\t')
            if len(fields) != 9:
                fail('invalid_annotation', 'GFF3 requires nine columns', line=number)
            seqid, provider, kind, first, last, score, strand, phase, raw_attrs = fields
            seqid = unquote(seqid)
            if seqid not in graph['segments']:
                fail('invalid_annotation', 'GFF3 seqid is not a source segment', segment=seqid, line=number)
            if not re.fullmatch(r'[0-9]{1,15}', first) or not re.fullmatch(r'[0-9]{1,15}', last):
                fail('invalid_annotation', 'GFF3 coordinates must be positive decimal integers', line=number)
            start, end = int(first) - 1, int(last)
            length = graph['segments'][seqid]['length']
            if start < 0 or end <= start or length is None or end > length:
                fail('invalid_annotation', 'GFF3 coordinates outside known segment bounds', line=number)
            if strand not in ('+', '-', '.', '?') or phase not in ('0', '1', '2', '.'):
                fail('invalid_annotation', 'Invalid GFF3 strand or phase', line=number)
            attributes = {}
            if raw_attrs != '.':
                for item in raw_attrs.rstrip(';').split(';'):
                    if '=' not in item:
                        fail('invalid_annotation', 'Invalid GFF3 attribute', line=number)
                    key, value = item.split('=', 1)
                    key = unquote(key)
                    if not key or key in attributes:
                        fail('invalid_annotation', 'Duplicate or empty GFF3 attribute', line=number)
                    attributes[key] = [unquote(piece) for piece in value.split(',')]
            features.append({'segment': seqid, 'start': str(start), 'end': str(end), 'strand': strand,
                             'type': kind, 'provider': provider, 'score': score, 'phase': phase,
                             'id': attributes.get('ID', [None])[0], 'parents': attributes.get('Parent', []),
                             'attributes': attributes, 'original_record': line, 'line': number})
            if len(features) > 10000:
                fail('limit_exceeded', 'Annotation feature count exceeds 10000')
        return features

    def _import_annotations(self, args):
        row = self._source(args['source_id'])
        features = self._parse_annotations(row, args['text'])
        revision = hashlib.sha256(args['text'].encode('utf-8')).hexdigest()
        with self.transaction():
            existing = self.connection.execute('SELECT revision FROM annotations WHERE source_id=?', (row['id'],)).fetchone()
            if existing and existing['revision'] != revision:
                fail('immutable_annotation', 'This source already has an immutable annotation collection; create a separate project for another release')
            if not existing:
                size = self.connection.execute('SELECT COALESCE(SUM(length(CAST(text AS BLOB))),0) FROM annotations').fetchone()[0]
                if size + len(args['text'].encode('utf-8')) > MAX_CATALOG:
                    fail('limit_exceeded', 'Annotation catalog budget exceeded')
                self.connection.execute('INSERT INTO annotations VALUES (?,?,?,?)', (row['id'], revision, args['text'], encode(features)))
        return {'source_id': row['id'], 'source_revision': row['revision'], 'annotation_revision': revision,
                'feature_count': len(features), 'status': 'native', 'limitations': ['One immutable native GFF3 collection per source in this prototype.']}

    def _fetch_features(self, args):
        row = self._source(args['source_id'])
        segment, start, end = self._interval(self._graph(row), args)
        annotation = self.connection.execute('SELECT * FROM annotations WHERE source_id=?', (row['id'],)).fetchone()
        features = [] if annotation is None else [feature for feature in json.loads(annotation['features'])
            if feature['segment'] == segment['id'] and int(feature['start']) < end and int(feature['end']) > start]
        return {'source_id': row['id'], 'source_revision': row['revision'], 'annotation_revision': annotation['revision'] if annotation else None,
                'segment': segment['id'], 'start': str(start), 'end': str(end), 'features': features[:1000],
                'status': 'annotation_unavailable' if annotation is None else 'features_found' if features else 'no_feature_in_annotation',
                'completeness': 'partial' if len(features) > 1000 else 'complete', 'omitted_feature_count': max(0, len(features) - 1000),
                'limitations': ['Native segment coordinates only; no projected annotation or inferred transcript completion.']}

    def _preview_proposal(self, args):
        extracted = self._extract_sequence(args)
        extracted.update({'status': 'draft', 'validation': {'sequence': 'passed', 'continuity': 'passed',
                          'source_accounting': 'passed', 'biological_support': 'not_assessed', 'phase': 'not_assessed'}})
        extracted['preview_digest'] = digest(extracted)
        return extracted

    def _materialize_proposal(self, args):
        key = label(args['idempotency_key'], 'idempotency_key', 128)
        label(args['preview_digest'], 'preview_digest', 64)
        preview = self._preview_proposal({'source_id': args['source_id'], 'route': args['route']})
        if preview['preview_digest'] != args['preview_digest']:
            fail('stale_preview', 'Preview digest does not match the exact current proposal')
        request_digest = digest({'source_id': args['source_id'], 'route': args['route'], 'preview_digest': args['preview_digest']})
        with self.transaction():
            existing = self.connection.execute('SELECT * FROM artifacts WHERE idempotency_key=?', (key,)).fetchone()
            if existing:
                if existing['request_digest'] != request_digest:
                    fail('idempotency_conflict', 'This idempotency key belongs to a different proposal')
                return json.loads(existing['document'])
            size, count = self.connection.execute('SELECT COALESCE(SUM(length(CAST(document AS BLOB))),0), COUNT(*) FROM artifacts').fetchone()
            artifact = dict(preview)
            artifact['id'] = 'artifact_' + request_digest[:24]
            artifact['idempotency_key'] = key
            artifact['fasta'] = '>' + artifact['id'] + ' PanSpy sequence-valid draft\n' + '\n'.join(preview['sequence'][i:i+80] for i in range(0, len(preview['sequence']), 80)) + '\n'
            document = encode(artifact)
            if count >= 100 or size + len(document.encode('utf-8')) > MAX_CATALOG:
                fail('limit_exceeded', 'Artifact catalog budget exceeded')
            duplicate = self.connection.execute('SELECT document FROM artifacts WHERE id=?', (artifact['id'],)).fetchone()
            if duplicate:
                fail('proposal_exists', 'This exact proposal was already materialized with another key', artifact_id=artifact['id'])
            self.connection.execute('INSERT INTO artifacts VALUES (?,?,?,?)', (artifact['id'], key, request_digest, document))
        return artifact

    def _validate_observation(self, args):
        title = label(args['title'], 'title', 512)
        bounded_text(args['question'], 'question', 10000)
        if not isinstance(args['state'], dict):
            fail('invalid_argument', 'state must be an object')
        state_text = encode(args['state'])
        if len(state_text.encode('utf-8')) > MAX_STATE:
            fail('limit_exceeded', 'Investigation state exceeds 1 MiB')
        return title

    def _save_observation(self, args):
        title = self._validate_observation(args)
        identifier = label(args['id'], 'id', 128) if 'id' in args else 'inv_' + uuid.uuid4().hex
        expected = integer(args.get('expected_revision', 0), 'expected_revision', 0, 1000000000)
        with self.transaction():
            existing = self.connection.execute('SELECT revision FROM investigations WHERE id=?', (identifier,)).fetchone()
            actual = existing['revision'] if existing else 0
            if expected != actual:
                fail('revision_conflict', 'Investigation revision changed', expected_revision=expected, actual_revision=actual)
            if existing is None and self.connection.execute('SELECT COUNT(*) FROM investigations').fetchone()[0] >= 100:
                fail('limit_exceeded', 'Investigation count exceeds 100')
            document = {'id': identifier, 'revision': actual + 1, 'title': title, 'question': args['question'], 'state': args['state']}
            self.connection.execute('INSERT OR REPLACE INTO investigations VALUES (?,?,?)', (identifier, actual + 1, encode(document)))
        return document

    def _read_investigation(self, args):
        identifier = label(args['id'], 'id', 128)
        row = self.connection.execute('SELECT document FROM investigations WHERE id=?', (identifier,)).fetchone()
        if row is None:
            fail('not_found', 'Investigation does not exist')
        return json.loads(row['document'])

    def _export_investigation(self, args):
        if self.connection.execute('SELECT 1 FROM indexed_sources LIMIT 1').fetchone():
            fail('limit_exceeded', 'Portable capsules cannot include disk-indexed source snapshots; keep the local project directory', capability='indexed_capsule_export')
        with self.transaction():
            investigation = self._read_investigation(args)
            capsule = {'schema': 'panspy.investigation/0.2', **context.export_metadata(self), 'investigation': investigation,
                       'sources': [dict(row) for row in self.connection.execute('SELECT * FROM sources ORDER BY id')],
                       'annotations': [{'source_id': row['source_id'], 'revision': row['revision'], 'text': row['text']}
                                       for row in self.connection.execute('SELECT * FROM annotations ORDER BY source_id')],
                       'artifacts': [json.loads(row['document']) for row in self.connection.execute('SELECT document FROM artifacts ORDER BY id')],
                       'scope': 'All project sources, annotations and draft artifacts included to retain opaque state dependencies.',
                       'limitations': LIMITATIONS}
        capsule['digest'] = digest(capsule)
        if len(encode(capsule).encode('utf-8')) > MAX_REQUEST - 1024:
            fail('limit_exceeded', 'Portable capsule exceeds 40 MiB; use a smaller project')
        return {'capsule': capsule, 'digest': capsule['digest'], 'included_sources': len(capsule['sources'])}

    def _import_investigation(self, args):
        capsule = args['capsule']
        expected_keys = {'schema', 'investigation', 'sources', 'annotations', 'artifacts', 'scope', 'limitations', 'digest'}
        if isinstance(capsule, dict) and capsule.get('schema') == 'panspy.investigation/0.2':
            expected_keys |= {'source_contexts', 'comparison_anchors'}
        if not isinstance(capsule, dict) or set(capsule) != expected_keys or capsule['schema'] not in ('panspy.investigation/0.1', 'panspy.investigation/0.2'):
            fail('invalid_capsule', 'Unsupported or malformed capsule schema')
        if capsule['digest'] != digest({key: value for key, value in capsule.items() if key != 'digest'}):
            fail('invalid_capsule', 'Capsule digest verification failed')
        for key, maximum in (('sources', 50), ('annotations', 50), ('artifacts', 100)):
            if not isinstance(capsule[key], list) or len(capsule[key]) > maximum:
                fail('invalid_capsule', 'Capsule collection exceeds supported limits', collection=key)
        sources, annotations, artifacts = {}, {}, {}
        for row in capsule['sources']:
            if not isinstance(row, dict) or set(row) != {'id', 'name', 'mode', 'revision', 'text'}:
                fail('invalid_capsule', 'Malformed source snapshot')
            label(row['name'], 'source name')
            if row['mode'] not in ('assembly', 'pangenome'):
                fail('invalid_capsule', 'Unknown source mode')
            graph = parse_gfa(row['text'])
            identifier = source_id(row['mode'], graph['revision'])
            if row['revision'] != graph['revision'] or row['id'] != identifier or identifier in sources:
                fail('invalid_capsule', 'Source identity or checksum mismatch')
            sources[identifier] = row
        # Parsing annotation data only uses its source snapshot, not external files.
        old_graphs = self._graphs
        self._graphs = {}
        try:
            for annotation in capsule['annotations']:
                if not isinstance(annotation, dict) or set(annotation) != {'source_id', 'revision', 'text'}:
                    fail('invalid_capsule', 'Malformed annotation snapshot')
                identifier = annotation['source_id']
                if not isinstance(identifier, str) or identifier not in sources or identifier in annotations:
                    fail('invalid_capsule', 'Missing or duplicate annotation parent')
                features = self._parse_annotations(sources[identifier], annotation['text'])
                if hashlib.sha256(annotation['text'].encode('utf-8')).hexdigest() != annotation['revision']:
                    fail('invalid_capsule', 'Annotation checksum mismatch')
                annotations[identifier] = (annotation, features)
            for artifact in capsule['artifacts']:
                if not isinstance(artifact, dict) or not isinstance(artifact.get('source_id'), str) or artifact['source_id'] not in sources:
                    fail('invalid_capsule', 'Malformed artifact or missing source')
                row = sources[artifact['source_id']]
                actual = spell(self._graph(row), artifact.get('route'))
                actual.update({'source_id': row['id'], 'source_revision': row['revision'], 'status': 'draft',
                               'validation': {'sequence': 'passed', 'continuity': 'passed', 'source_accounting': 'passed',
                                              'biological_support': 'not_assessed', 'phase': 'not_assessed'}})
                actual['preview_digest'] = digest(actual)
                request_digest = digest({'source_id': row['id'], 'route': actual['route'], 'preview_digest': actual['preview_digest']})
                actual['id'] = 'artifact_' + request_digest[:24]
                actual['idempotency_key'] = label(artifact.get('idempotency_key'), 'idempotency_key', 128)
                actual['fasta'] = '>' + actual['id'] + ' PanSpy sequence-valid draft\n' + '\n'.join(actual['sequence'][i:i+80] for i in range(0, len(actual['sequence']), 80)) + '\n'
                if artifact != actual or actual['id'] in artifacts:
                    fail('invalid_capsule', 'Artifact semantic validation failed')
                artifacts[actual['id']] = (actual, request_digest)
        finally:
            self._graphs = old_graphs
        investigation = capsule['investigation']
        if not isinstance(investigation, dict) or set(investigation) != {'id', 'revision', 'title', 'question', 'state'}:
            fail('invalid_capsule', 'Malformed investigation')
        self._validate_observation(investigation)
        label(investigation['id'], 'investigation id', 128)
        integer(investigation['revision'], 'revision', 1, 1000000000)
        if sum(len(row['text'].encode('utf-8')) for row in sources.values()) > MAX_CATALOG:
            fail('limit_exceeded', 'Capsule sources exceed catalog budget')
        restored = dict(investigation)
        with self.transaction():
            for row in sources.values():
                existing = self.connection.execute('SELECT * FROM sources WHERE id=?', (row['id'],)).fetchone()
                if existing:
                    if existing['text'] != row['text'] or existing['revision'] != row['revision'] or existing['mode'] != row['mode']:
                        fail('source_conflict', 'Existing source has conflicting content')
                else:
                    self.connection.execute('INSERT INTO sources VALUES (?,?,?,?,?)', tuple(row[k] for k in ('id', 'name', 'mode', 'revision', 'text')))
            context.import_metadata(self, capsule, sources)
            for identifier, (annotation, features) in annotations.items():
                existing = self.connection.execute('SELECT revision FROM annotations WHERE source_id=?', (identifier,)).fetchone()
                if existing and existing['revision'] != annotation['revision']:
                    fail('annotation_conflict', 'Existing native annotations differ from capsule')
                if not existing:
                    self.connection.execute('INSERT INTO annotations VALUES (?,?,?,?)', (identifier, annotation['revision'], annotation['text'], encode(features)))
            for identifier, (artifact, request_digest) in artifacts.items():
                existing = self.connection.execute('SELECT document FROM artifacts WHERE id=? OR idempotency_key=?', (identifier, artifact['idempotency_key'])).fetchall()
                if existing and any(json.loads(item['document']) != artifact for item in existing):
                    fail('artifact_conflict', 'Existing draft artifact differs from capsule')
                if not existing:
                    self.connection.execute('INSERT INTO artifacts VALUES (?,?,?,?)', (identifier, artifact['idempotency_key'], request_digest, encode(artifact)))
            for table, column, maximum in (('sources', 'text', 50), ('annotations', 'text', 50), ('artifacts', 'document', 100)):
                count, size = self.connection.execute('SELECT COUNT(*), COALESCE(SUM(length(CAST(' + column + ' AS BLOB))),0) FROM ' + table).fetchone()
                if count > maximum or size > MAX_CATALOG:
                    fail('limit_exceeded', 'Restored catalog exceeds resource budget', collection=table)
            existing = self.connection.execute('SELECT document FROM investigations WHERE id=?', (investigation['id'],)).fetchone()
            if existing and json.loads(existing['document']) != investigation:
                restored['id'] = 'inv_' + uuid.uuid4().hex
                restored['revision'] = 1
            if not existing or restored['id'] != investigation['id']:
                if self.connection.execute('SELECT COUNT(*) FROM investigations').fetchone()[0] >= 100:
                    fail('limit_exceeded', 'Investigation count exceeds 100')
                self.connection.execute('INSERT INTO investigations VALUES (?,?,?)', (restored['id'], restored['revision'], encode(restored)))
        self._graphs.clear()
        return {'investigation': restored, 'restored_sources': len(sources), 'restored_artifacts': len(artifacts),
                'limitations': LIMITATIONS + ['Scientific state is retained; exact renderer camera replay may depend on renderer version.']}
