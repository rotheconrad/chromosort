"""Independent review of frozen handoffs and the supervised execution boundary."""
import json
from pathlib import Path
import shutil
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from chromosort import workflow
from chromosort.multireference import write_tsv
import test_investigation_review as fixtures


class InvestigationReviewSafetyTests(unittest.TestCase):
    # Reuse real scan/project setup without duplicating its existing test cases.
    setUp = fixtures.InvestigationReviewTests.setUp
    tearDown = fixtures.InvestigationReviewTests.tearDown
    export = fixtures.InvestigationReviewTests.export
    apply = fixtures.InvestigationReviewTests.apply
    def add_unrelated_event(self):
        path = self.scan / 'scan.json'
        record = json.loads(path.read_text())
        other = {**record['proposals'][0], 'event_id': 'unrelated-inspect', 'target': 'copyA',
                 'action': 'inspect', 'proposed_position': 0, 'position': 0,
                 'decision': 'pending', 'reviewer': '', 'notes': ''}
        record['proposals'].append(other)
        path.write_text(json.dumps(record))
        write_tsv(self.scan / 'decisions.tsv', record['proposals'], workflow.DECISION_COLUMNS)
        self.project.bind_curation(self.source['id'], self.manifest, self.scan)
        return other

    def test_unrelated_pending_event_is_preserved_and_blocks_apply(self):
        other = self.add_unrelated_event()
        original_source = (self.root / 'assembly.fa').read_bytes()
        result = self.export(decision='accept')
        self.assertEqual(result['pending_event_count'], 1)
        rows = workflow.read_decisions(self.root / 'review' / 'decisions.tsv')
        exported = next(r for r in rows if r['event_id'] == other['event_id'])
        self.assertEqual(exported, {k: str(v) for k, v in other.items()})
        with self.assertRaisesRegex(ValueError, 'Explicit decision required'):
            self.apply()
        self.assertFalse((self.root / 'applied').exists())
        self.assertEqual((self.root / 'assembly.fa').read_bytes(), original_source)

    def test_explicit_prior_reviews_are_preserved_and_immutable_fields_rejected(self):
        other = self.add_unrelated_event()
        rows = workflow.read_decisions(self.scan / 'decisions.tsv')
        previous = next(r for r in rows if r['event_id'] == other['event_id'])
        previous.update(decision='defer', reviewer='Previous reviewer', notes='Origin unresolved.')
        path = self.root / 'prior-decisions.tsv'
        write_tsv(path, rows, workflow.DECISION_COLUMNS)
        self.export(decisions=path)
        exported = workflow.read_decisions(self.root / 'review' / 'decisions.tsv')
        self.assertEqual(next(r for r in exported if r['event_id'] == other['event_id']), previous)
        previous['target'] = 'copyB'
        write_tsv(path, rows, workflow.DECISION_COLUMNS)
        with self.assertRaisesRegex(ValueError, 'immutable decision field'):
            self.export(suffix='invalid', decisions=path)
        self.assertFalse((self.root / 'invalid').exists())

    def test_decisions_replaced_between_handoff_check_and_read_cannot_execute(self):
        self.export(decision='defer')
        original = workflow.read_decisions
        def replace_then_read(path):
            path = Path(path)
            path.write_text(path.read_text().replace('\tdefer\t', '\taccept\t'))
            return original(path)
        with patch.object(workflow, 'read_decisions', side_effect=replace_then_read):
            with self.assertRaisesRegex(ValueError, 'decisions changed'):
                self.apply()
        self.assertFalse((self.root / 'applied' / 'reviewed.fa').exists())
        self.assertFalse((self.root / 'applied' / 'plan.json').exists())

    def test_evidence_changed_after_plan_publication_blocks_sequence_application(self):
        self.export(decision='accept')
        original = workflow.write_json
        def mutate_after_plan(path, value):
            original(path, value)
            if Path(path).name == 'plan.json':
                (self.root / 'review' / 'findings.json').write_text('{}')
        with patch.object(workflow, 'write_json', side_effect=mutate_after_plan):
            with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
                self.apply()
        self.assertTrue((self.root / 'applied' / 'plan.json').exists())
        self.assertFalse((self.root / 'applied' / 'reviewed.fa').exists())

    def test_other_scan_cannot_reinterpret_a_finding_bound_to_original_scan(self):
        other = self.root / 'other-scan'
        shutil.copytree(self.scan, other)
        with self.assertRaisesRegex(ValueError, 'bound scan'):
            from chromosort.investigation_review import export_review
            export_review(self.project, self.root / 'wrong-scan', [self.finding['id']],
                          reviewer='Reviewer', decision='accept', scan_dir=other,
                          notes='Another scan must not reinterpret this saved finding.')
        self.assertFalse((self.root / 'wrong-scan').exists())
