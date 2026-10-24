"""Publish checked ChromoSort manifest placements into the investigation cache.

The existing Segment model uses 1-based closed coordinates. This explicit
adapter stores 0-based half-open extents; it does not fabricate base alignments,
match counts, identity or MAPQ values discarded by that model.
"""
from contextlib import closing
import json
from pathlib import Path
import sqlite3
import tempfile

from ._assembly import indexed, reference_view
from ._assembly.gfa import fail
from .provenance import check_digest


def prepare(project, row, bundle, assignments, inputs):
    folder = project.directory / 'reference-evidence'
    folder.mkdir(exist_ok=True)
    target = reference_view._path(project.directory, row['id'])
    assignment_map = {item['contig']: item for item in assignments}
    if len(assignment_map) != len(assignments):
        fail('invalid_argument', 'Duplicate curation assignment rows')
    if set(assignment_map) - set(bundle.query_by_name):
        fail('source_mismatch', 'Assignment contig absent from the bound assembly')
    if len(bundle.query_records) > reference_view.MAX_NODES or len(bundle.ref_records) > reference_view.MAX_REFERENCES:
        fail('limit_exceeded', 'Manifest reference catalog exceeds investigation budget')
    with tempfile.NamedTemporaryFile(dir=folder, suffix='.sqlite3', delete=False) as handle:
        temporary = Path(handle.name)
    try:
        with closing(sqlite3.connect(temporary)) as db, db:
            db.executescript('''
                CREATE TABLE meta(key TEXT PRIMARY KEY,value TEXT);
                CREATE TABLE nodes(name TEXT PRIMARY KEY,length INTEGER,component TEXT,assignment TEXT);
                CREATE TABLE refs(name TEXT PRIMARY KEY,length INTEGER);
                CREATE TABLE blocks(id INTEGER PRIMARY KEY,segment TEXT,query_start INTEGER,query_end INTEGER,
                    reference TEXT,reference_length INTEGER,target_start INTEGER,target_end INTEGER,strand TEXT,
                    mapq INTEGER,matches INTEGER,alignment_length INTEGER,has_base_alignment INTEGER);
                CREATE INDEX blocks_node ON blocks(segment);
                CREATE INDEX blocks_region ON blocks(reference,target_start,target_end);
            ''')
            components = {}
            if project._index_metadata(row):
                with indexed.connect(project._index_path(row)) as source:
                    components = {r['name']: str(r['component']) for r in source.execute('SELECT name,component FROM segments')}
            for record in bundle.query_records:
                assignment = assignment_map.get(record.name, {'contig': record.name, 'length': record.length,
                    'status': 'not_supplied', 'assigned_ref': '', 'assembly_sha256': bundle.assembly_digest})
                if 'length' in assignment and str(assignment['length']) != str(record.length):
                    fail('source_mismatch', 'Assignment length differs from bound assembly')
                db.execute('INSERT INTO nodes VALUES (?,?,?,?)',
                           (record.name, record.length, components.get(record.name), json.dumps(assignment)))
            db.executemany('INSERT INTO refs VALUES (?,?)', ((r.name, r.length) for r in bundle.ref_records))
            count = 0
            for segment in bundle.iter_segments(include_secondary_paf=True):
                count += 1
                if count > reference_view.MAX_ROWS:
                    fail('limit_exceeded', 'Manifest alignment block budget exceeded')
                qs, qe = min(segment.query_start, segment.query_end) - 1, max(segment.query_start, segment.query_end)
                ts, te = min(segment.ref_start, segment.ref_end) - 1, max(segment.ref_start, segment.ref_end)
                db.execute('INSERT INTO blocks VALUES (NULL,?,?,?,?,?,?,?,?,?,?,?,?)',
                           (segment.query, qs, qe, segment.ref, segment.ref_length, ts, te,
                            segment.orientation, segment.mapq, None, None, 0))
            provenance = {'source_id': row['id'], 'source_revision': row['revision'], 'format_version': 1,
                'adapter': 'chromosort-input-v1', 'manifest': str(bundle.path),
                'assembly_sha256': bundle.assembly_digest, 'input_records': inputs,
                'reference_labels': {name: vars(value) for name, value in bundle.sequences.items()},
                'block_count': count, 'segment_count': len(bundle.query_records),
                'coordinate_conversion': '1-based closed Segment to 0-based half-open extents',
                'projection': 'alignment block extents only; original CIGAR not retained by Segment adapter',
                'run_summary': 'Existing manifest alignments and supplied decisions; no assignment was recomputed.'}
            db.execute('INSERT INTO meta VALUES (?,?)', ('provenance', json.dumps(provenance)))
            for item in inputs:
                check_digest(item['path'], item['sha256'])
        temporary.replace(target)
    finally:
        temporary.unlink(missing_ok=True)
    return {'source_id': row['id'], 'block_count': count, 'status': 'ready'}
