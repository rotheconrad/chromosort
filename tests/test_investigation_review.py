"""Evidence export must preserve the supervised curation boundary."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from chromosort import workflow
from chromosort.investigation import Investigation
from chromosort.investigation_review import export_review, validate_handoff
from chromosort.multireference import write_tsv
from chromosort.reference_order import iter_fasta_records
from test_manifest import make_bundle


class InvestigationReviewTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name).resolve()
        self.manifest = make_bundle(self.root)
        self.scan = self.root / 'scan'
        workflow.main(['scan', '--manifest', str(self.manifest), '--output-dir', str(self.scan),
                       '--mode', 'sensitive', '--min-segment-bp', '1', '--min-piece-bp', '1',
                       '--read-window-bp', '50', '--read-min-anchor-bp', '10'])
        self.project = Investigation(self.root / 'project')
        source_text = ''.join('S\t%s\t%s\n' % (name, sequence)
                              for name, _, sequence in iter_fasta_records(self.root / 'assembly.fa'))
        self.source = self.project.engine.call('import_gfa',
            {'mode': 'assembly', 'name': 'fixture', 'text': source_text})
        self.project.bind_curation(self.source['id'], self.manifest, self.scan)
        self.event = workflow.read_decisions(self.scan / 'decisions.tsv')[0]
        self.finding = self.project.call('save_finding', {'title': 'Unresolved breakpoint', 'kind': 'finding',
            'selection': {'source_id': self.source['id'], 'source_revision': self.source['revision'],
                          'context_revision': 0, 'node_ids': [self.event['target']],
                          'event_id': self.event['event_id']},
            'evidence': {'claim': 'neighbor overlap alone does not establish a join'}})

    def tearDown(self):
        self.project.close()
        self.temp.cleanup()

    def export(self, suffix='review', **kwargs):
        return export_review(self.project, self.root / suffix, [self.finding['id']],
                             reviewer='review test', notes='Inspect reads before altering sequence.',
                             scan_dir=self.scan, **kwargs)

    def apply(self, suffix='review', output='applied', plan_only=False):
        args = ['apply', '--scan-dir', str(self.scan), '--decisions', str(self.root / suffix / 'decisions.tsv'),
                '--investigation-review', str(self.root / suffix / 'handoff.json'),
                '--output-dir', str(self.root / output)]
        return workflow.main(args + (['--plan-only'] if plan_only else []))

    def test_deferred_evidence_replays_without_sequence_loss(self):
        result = self.export()
        self.assertFalse(result['sequence_changed'])
        self.assertEqual(result['decision'], 'defer')
        output = self.apply()
        original = {n: s for n, _, s in iter_fasta_records(self.root / 'assembly.fa')}
        self.assertEqual({n: s for n, _, s in iter_fasta_records(output)}, original)
        audit = json.loads((output.parent / 'apply.json').read_text())
        self.assertEqual(audit['investigation_review']['path'], str(self.root / 'review' / 'handoff.json'))

    def test_accept_existing_cut_exports_plan_then_explicit_apply(self):
        self.export(decision='accept')
        recipe = self.apply(output='plan', plan_only=True)
        self.assertTrue(recipe.exists())
        self.assertFalse((recipe.parent / 'reviewed.fa').exists())
        output = self.apply()
        self.assertEqual(sum(len(s) for _, _, s in iter_fasta_records(output)), 580)
        self.assertEqual(len(list(iter_fasta_records(output))), 6)

    def test_tampered_evidence_or_decisions_rejected(self):
        self.export()
        decisions = self.root / 'review' / 'decisions.tsv'
        original = decisions.read_text()
        decisions.write_text(original.replace('\tdefer\t', '\taccept\t'))
        with self.assertRaisesRegex(ValueError, 'decisions changed'):
            self.apply()
        decisions.write_text(original)
        (self.root / 'review' / 'findings.json').write_text('{}')
        with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
            self.apply()

    def test_unlinked_graph_proposal_cannot_create_join(self):
        selection = dict(self.finding['selection'])
        selection.pop('event_id')
        proposal = self.project.call('save_finding', {'title': 'Graph route', 'kind': 'proposal',
            'selection': selection, 'proposal': {'action': 'join', 'route': ['chimera+', 'other+']}})
        result = export_review(self.project, self.root / 'deferred', [proposal['id']], 'review test',
                               notes='Graph adjacency is unresolved.')
        self.assertIsNone(result['decisions'])
        self.assertFalse(result['commands'])
        self.assertEqual(result['state'], 'unresolved_no_curation_action')
        with self.assertRaisesRegex(ValueError, 'only an unresolved defer'):
            export_review(self.project, self.root / 'invalid', [proposal['id']], 'review test',
                          decision='accept', notes='Proposed graph route.')
        with self.assertRaisesRegex(ValueError, 'scan-bound'):
            validate_handoff(self.root / 'deferred' / 'handoff.json', self.scan / 'scan.json', self.scan / 'decisions.tsv')

    def test_accept_inspect_acknowledges_without_cut(self):
        record_path = self.scan / 'scan.json'
        record = json.loads(record_path.read_text())
        record['proposals'][0].update(action='inspect', proposed_position=0, position=0)
        record_path.write_text(json.dumps(record))
        write_tsv(self.scan / 'decisions.tsv', record['proposals'], workflow.DECISION_COLUMNS)
        self.project.bind_curation(self.source['id'], self.manifest, self.scan)
        self.export(decision='accept')
        output = self.apply()
        original = {n: s for n, _, s in iter_fasta_records(self.root / 'assembly.fa')}
        self.assertEqual({n: s for n, _, s in iter_fasta_records(output)}, original)
        with self.assertRaisesRegex(ValueError, 'Only an existing cut'):
            self.export(suffix='invalid', decision='refine', position=90)

    def test_stale_input_withdrawal_and_wrong_target_are_rejected(self):
        self.project.call('update_finding', {'id': self.finding['id'], 'expected_revision': 1, 'status': 'withdrawn'})
        with self.assertRaisesRegex(ValueError, 'Withdrawn'):
            self.export()
        self.project.call('update_finding', {'id': self.finding['id'], 'expected_revision': 2, 'status': 'pending'})
        (self.root / 'A.paf').write_text('stale')
        with self.assertRaises(Exception):
            self.export()
        self.assertFalse((self.root / 'review').exists())

    def test_refine_requires_explicit_valid_native_boundary(self):
        with self.assertRaisesRegex(ValueError, 'requires decision=refine'):
            self.export(position=90)
        self.export(decision='refine', position=90)
        rows = workflow.read_decisions(self.root / 'review' / 'decisions.tsv')
        self.assertEqual(rows[0]['position'], '90')
        self.assertEqual(rows[0]['proposed_position'], self.event['proposed_position'])
        self.apply()

    def test_review_output_is_exclusive(self):
        self.export()
        with self.assertRaisesRegex(ValueError, 'new review directory'):
            self.export()


if __name__ == '__main__':
    unittest.main()
