"""Explicit evidence handoff to the existing supervised workflow executor.

Findings are snapshots, never executable graph edits. A review can decide only
an existing scan event; new sequence edits still need workflow edit and review.
"""
import json
import shlex
from pathlib import Path

from . import __version__
from .multireference import write_tsv
from .provenance import check_digest, file_record, sha256_file, write_json

SCHEMA = 'chromosort-investigation-review-v1'


def export_review(project, output_dir, finding_ids, reviewer, decision='defer',
                  scan_dir=None, event_id=None, position=None, notes='', decisions=None):
    """Export evidence and one explicit decision without changing sequence.

Unlinked investigations can record defer only. With a checked scan, an existing
decision table may be carried forward, preserving its other explicit reviews.
Unreviewed events remain pending and therefore block workflow apply.
"""
    from . import workflow
    if not isinstance(reviewer, str) or not reviewer.strip() or any(ord(c) < 32 for c in reviewer):
        raise ValueError('A nonempty reviewer label without control characters is required')
    if not isinstance(notes, str) or not notes.strip():
        raise ValueError('Explicit review rationale is required in notes')
    if decision not in {'accept', 'reject', 'defer', 'refine'}:
        raise ValueError('Choose accept, reject, defer or refine')
    if not finding_ids or len(finding_ids) > 100 or len(set(finding_ids)) != len(finding_ids):
        raise ValueError('Select between one and 100 distinct finding IDs')
    findings, sources = [], {}
    with project.engine._lock:
        for identifier in finding_ids:
            row = project.engine.connection.execute(
                'SELECT document FROM chromosort_findings WHERE id=?', (identifier,)).fetchone()
            if row is None:
                raise ValueError('Unknown finding: ' + identifier)
            finding = json.loads(row['document'])
            if finding['status'] != 'pending':
                raise ValueError('Withdrawn findings cannot support a new review')
            project._validate_selection(finding['selection'])
            findings.append(finding)
            selection = finding['selection']
            source_ids = {selection['source_id']} | {
                interval.get('source_id', selection['source_id'])
                for interval in selection.get('intervals', [])}
            for source_id in source_ids:
                sources[source_id] = project.engine._card(project.engine._source(source_id))
        binding = project._inspect_curation({})
        if binding['status'] == 'stale':
            raise ValueError('Curation inputs changed; bind current evidence before review')
        rows, selected, scan_record, input_records = [], None, None, []
        if scan_dir:
            if binding.get('scan_dir') and Path(binding['scan_dir']).resolve() != Path(scan_dir).resolve():
                raise ValueError('Review must use the currently bound scan; bind another scan explicitly first')
            scan_path, record, bundle = workflow.load_scan(scan_dir)
            if (binding['status'] != 'ready' or
                    binding['assembly_sha256'] != bundle.assembly_digest or
                    Path(binding['manifest']).resolve() != bundle.path or
                    any(f['selection']['source_id'] != binding['source_id'] for f in findings)):
                raise ValueError('Review requires this exact scan manifest and assembly source binding')
            if event_id is None:
                events = {f['selection'].get('event_id') for f in findings}
                if len(events) != 1 or None in events:
                    raise ValueError('Choose one existing scan event with event_id')
                event_id = events.pop()
            proposals = {r['event_id']: r for r in record['proposals']}
            if event_id not in proposals:
                raise ValueError('Review must link to an existing scan event')
            selected = proposals[event_id]
            if any(selected['target'] not in f['selection']['node_ids'] or
                   f['selection'].get('event_id', event_id) != event_id for f in findings):
                raise ValueError('Every finding must select the event target and same event')
            if selected['action'] not in {'cut', 'keep', 'inspect'}:
                raise ValueError('Unsupported scan action; graph findings cannot synthesize joins')
            if decision == 'refine' and selected['action'] != 'cut':
                raise ValueError('Only an existing cut can be refined; use workflow edit for new edits')
            proposed_position = int(selected['position'])
            if position is not None and (type(position) is not int or decision != 'refine'):
                raise ValueError('A new integer position requires decision=refine')
            position = proposed_position if position is None else position
            if selected['action'] == 'cut' and decision in {'accept', 'refine'}:
                if not 0 < position < bundle.query_by_name[selected['target']].length:
                    raise ValueError('Reviewed cut must be inside the native contig')
            rows = workflow.read_decisions(decisions) if decisions else [dict(r) for r in record['proposals']]
            if {r['event_id'] for r in rows} != set(proposals):
                raise ValueError('Every scan event must appear exactly once in the decision table')
            for row in rows:
                proposal = proposals[row['event_id']]
                for key in ('schema', 'event_id', 'target', 'action', 'proposed_position', 'assembly_sha256'):
                    if str(row[key]) != str(proposal[key]):
                        raise ValueError('Changed immutable decision field: ' + key)
                if row['event_id'] == event_id:
                    row.update(decision=decision, position=position, reviewer=reviewer.strip(), notes=notes)
            scan_record = file_record(scan_path)
            input_records = binding['inputs']
        elif decision != 'defer' or any(v is not None for v in (event_id, position, decisions)):
            raise ValueError('Without a bound scan, only an unresolved defer review is supported')

        out = Path(output_dir).expanduser().resolve()
        if out.exists():
            raise ValueError('Choose a new review directory to preserve the audit record')
        out.mkdir(parents=True)
        write_json(out / 'findings.json', {'findings': findings, 'sources': list(sources.values())})
        decision_record, commands = None, []
        pending = 0
        if scan_record:
            write_tsv(out / 'decisions.tsv', rows, workflow.DECISION_COLUMNS)
            decision_record = file_record(out / 'decisions.tsv')
            pending = sum(row['decision'] == 'pending' for row in rows)
            base = ['chromo', 'workflow', 'apply', '--scan-dir', str(Path(scan_dir).resolve()),
                    '--decisions', str(out / 'decisions.tsv'), '--investigation-review', str(out / 'handoff.json')]
            commands = [base + ['--plan-only', '--output-dir', str(out / 'plan')],
                        base + ['--output-dir', str(out / 'applied')]]
        document = {'schema': SCHEMA, 'chromosort_version': __version__,
                    'project': str(project.directory), 'reviewer': reviewer.strip(), 'notes': notes,
                    'decision': decision, 'event_id': event_id, 'scan': scan_record,
                    'assembly_sha256': binding.get('assembly_sha256') if scan_record else None,
                    'inputs': input_records, 'findings': file_record(out / 'findings.json'),
                    'decisions': decision_record, 'sequence_changed': False,
                    'pending_event_count': pending, 'commands': commands,
                    'state': ('unresolved_no_curation_action' if not scan_record else
                              'awaiting_remaining_reviews' if pending else 'ready_for_explicit_plan_review'),
                    'limitations': ['Saved evidence claims are not automatically biologically validated.',
                                    'Accepting inspect acknowledges review and makes no sequence edit.',
                                    'Changed FASTA requires fresh alignments before subsequent analysis.']}
        write_json(out / 'handoff.json', document)
        instructions = ['# Investigation review', '', 'Decision: ' + decision, '', notes, '',
                        'No sequence has been changed.']
        if pending:
            instructions += ['', str(pending) + ' scan events remain pending. Review them explicitly and export a new handoff before apply.']
        if commands:
            instructions += ['', 'Review the plan before running the apply command:', '', '```bash',
                             *[shlex.join(command) for command in commands], '```']
        else:
            instructions += ['', 'Origin or interpretation remains unresolved. No executable curation decision was exported.']
        (out / 'README.md').write_text('\n'.join(instructions) + '\n')
        return document


def validate_handoff(path, scan_path, decisions_path):
    """Validate the frozen evidence/decision link before existing workflow apply."""
    document = json.loads(Path(path).read_text())
    if document.get('schema') != SCHEMA or not document.get('scan') or not document.get('decisions'):
        raise ValueError('Expected a scan-bound investigation review handoff')
    if (document['scan']['sha256'] != sha256_file(scan_path) or
            document['decisions']['sha256'] != sha256_file(decisions_path)):
        raise ValueError('Investigation handoff scan or decisions changed; export a new review')
    for entry in [document['findings'], *document['inputs']]:
        check_digest(entry['path'], entry['sha256'], 'investigation review evidence')
    return file_record(path)
