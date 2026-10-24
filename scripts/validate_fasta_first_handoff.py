#!/usr/bin/env python3
"""Opt-in PI227687 verification of an initialized FASTA-first project.

Run eval/init/attach/recruit first as documented. This checks the actual new
project and subset provenance without claiming to rescan the original FASTQ.
No assembly edit is applied; output must be a new directory outside Git.
"""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from chromosort.investigation import Investigation
from chromosort.investigation_review import export_review
from chromosort.provenance import check_digest, file_record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', required=True)
    parser.add_argument('--recruited-bundle', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args(argv)
    output = Path(args.output).resolve()
    if output.exists():
        raise ValueError('Choose a new validation output directory')
    output.mkdir(parents=True)
    project = Investigation(args.project)
    report = {'status': 'running', 'checks': [], 'queries': [], 'sequence_changed': False,
              'original_fastq_rescanned': False}
    def check(name, condition):
        if not condition:
            raise AssertionError(name)
        report['checks'].append({'name': name, 'passed': True})
        print(name, flush=True)
    def query(operation, arguments, name=None):
        result = project.call(operation, arguments)
        path = output / ((name or operation) + '.json')
        path.write_text(json.dumps(result, indent=2) + '\n')
        report['queries'].append({'operation': operation, 'arguments': arguments, 'result': file_record(path)})
        return result
    try:
        initial = json.loads((project.directory / 'initialization.json').read_text())
        check('Started from FASTA without topology', initial['source_kind'] == 'fasta_sequence_only')
        bound = project.call('inspect_curation', {})
        check('Exact current assembly binding', bound['status'] == 'ready' and bool(bound['scan_dir']))
        ev = json.loads((Path(bound['scan_dir']) / 'eval.json').read_text())
        check('Every PI227687 record retained', ev['all_input_records_retained'] and not ev['sequence_changed'] and
              ev['input_contigs'] == 2572 and ev['input_bases'] == 1096050566)
        sources = project.call('inspect_project', {})['sources']
        primary = next(s for s in sources if s['id'] == bound['source_id'])
        unitig = next(s for s in sources if s['context'].get('product') == 'p_utg' and
                      s['context']['sample_id'] == primary['context']['sample_id'] and
                      s['context']['assembly_run_id'] == primary['context']['assembly_run_id'])
        report['sources'] = [primary, unitig]
        read_bundle = Path(args.recruited_bundle).resolve()
        manifest = json.loads((read_bundle / 'manifest.json').read_text())
        check_digest(read_bundle / 'reads.fastq', manifest['reads_sha256'])
        report['recruitment'] = file_record(read_bundle / 'manifest.json')
        report['recruitment_input_sha256'] = manifest['provenance']['input_sha256']
        report['recruitment_input_scope'] = ('historical_213_read_subset' if manifest['provenance']['input_sha256'] ==
            'e0fdaab9f34ce23b2dfcd673e89f22d15215d7e347ca6ad646d2a03d6899136b' else
            'original_PI227687_FASTQ' if manifest['provenance']['input_sha256'] ==
            '6b59345ab63d5a6ff8249a63d9fcdf75f53c7452b01df1dd9f2c03424d9cddb3' else 'other_input')
        check('Original retained read bytes preserved', manifest['reads_sha256'] ==
              'e0fdaab9f34ce23b2dfcd673e89f22d15215d7e347ca6ad646d2a03d6899136b')
        binding = {'source_id': primary['id'], 'unitig_source_id': unitig['id'],
            'expected_source_revision': primary['revision'], 'expected_unitig_source_revision': unitig['revision'],
            'expected_context_revision': primary['context_revision'],
            'expected_unitig_context_revision': unitig['context_revision']}
        windows = [{'source_id': primary['id'], 'segment': 'ptg000117l', 'start': 74599, 'end': 74699, 'orientation': '+'},
                   {'source_id': unitig['id'], 'segment': 'utg005335l', 'start': 31551, 'end': 31652, 'orientation': '-'}]
        base = dict(binding, selections=windows)
        graph = query('query_neighborhood', {'source_id': primary['id'], 'seed': 'ptg000031l', 'max_nodes': 20})
        check('Four-contig neighborhood', {n['id'] for n in graph['nodes']} ==
              {'ptg000031l', 'ptg000034l', 'ptg000117l', 'ptg000243l'})
        alignment = query('query_unitig_alignment', dict(base, align=True))
        rows = alignment['rows']
        check('One-base reverse-unitig insertion', [(a, b) for a, b in zip(rows[0]['aligned_sequence'], rows[1]['aligned_sequence']) if a != b] == [('-', 'T')])
        support = query('query_read_support', dict(base, comparison_contig='ptg000225l', flank_bases=20000,
                                                  flank_filter='conflicting', display_limit=40, align=False))
        check('Exactly15 conflicting reads without truncation', support['matching_reads'] == 15 and support['remaining_reads'] == 0)
        copies_args = dict(base, comparison_contig='ptg000225l', expected_reads_sha256=manifest['reads_sha256'],
                           sites=[{'position': 66421, 'base': 'C'}, {'position': 75512, 'base': 'T'}], flank_bases=20000)
        copies = query('query_read_copies', copies_args)
        candidate = next(c for c in copies['candidates'] if c['segment'] == 'utg001076l')
        check('Complete-source signature search', copies['scan']['complete'] and copies['scan']['segments_scanned'] == 9460)
        check('1076 C/T signature', candidate['site_positions'] == [20242, 29335] and candidate['site_bases'] == ['C', 'T'])
        neighbor_args = dict(copies_args, seed_unitig='utg001076l')
        neighbors = query('query_unitig_neighbors', neighbor_args)
        check('No C/T molecule bridges a conservative neighbor boundary',
              all(not r['in_conflicting_group'] for c in neighbors['connections'] for r in c['neighbor_boundary_reads']))
        anchor = next(a for a in neighbors['anchors'] if a['segment'] == 'utg001101l' and a['start'] == 29500 and a['end'] == 30000)
        check('Three reads share unique searched500-base context', anchor['counts_complete'] and
              anchor['source_occurrences'] == {'contig': 1, 'unitig': 1} and len(anchor['reads']) == 3)
        left = next(s for s in neighbors['segments'] if s['segment'] == 'utg001101l')
        strongest = max((r for r in left['read_alignments'] if '/33490082/' in r['name']), key=lambda r: r['alignment_score'])
        check('8674-base phase gap remains unresolved', 20242 - (strongest['target_end'] - 43271) == 8674)
        event = next(r for r in bound['decisions'] if r['target'] == 'ptg000117l')
        finding = project.call('save_finding', {'kind': 'finding', 'title': 'PI227687 origin remains unresolved',
            'notes': 'Software acceptance replay: no C/T read bridges neighbor-only sequence;8674-base phase gap remains. No biological curation approval.',
            'selection': {'source_id': primary['id'], 'source_revision': primary['revision'],
                'context_revision': primary['context_revision'], 'node_ids': ['ptg000117l'],
                'intervals': [windows[0], dict(windows[1], source_revision=unitig['revision'],
                    context_revision=unitig['context_revision'])], 'event_id': event['event_id']},
            'evidence': [{'operation': 'query_unitig_neighbors', 'arguments': neighbor_args, 'result': neighbors}]})
        review = export_review(project, output / 'review', [finding['id']], 'Codex software acceptance',
            scan_dir=bound['scan_dir'], event_id=event['event_id'], decision='defer',
            notes='Genomic origin unresolved; retain native assembly. Software handoff validation only.')
        check('Explicit deferred handoff keeps other events pending', review['decision'] == 'defer' and
              review['pending_event_count'] > 0 and not review['sequence_changed'])
        report['handoff'] = file_record(output / 'review/handoff.json')
        report['status'] = 'passed'
    finally:
        project.close()
        (output / 'summary.json').write_text(json.dumps(report, indent=2) + '\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
