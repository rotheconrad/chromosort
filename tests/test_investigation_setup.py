"""FASTA-first source identity and repeatability at the public setup boundary."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from chromosort.investigation import Investigation
from chromosort.investigation_setup import initialize, attach_graph
from chromosort._assembly.gfa import DomainError
from chromosort.provenance import file_record, sha256_file
from chromosort.reference_order import iter_fasta_records
from test_manifest import make_bundle


class InvestigationSetupTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.fasta = self.root / 'assembly.fa'
        self.fasta.write_text('>a original header\nacgt\nNN\n>b\nTTAA\n')
        self.project = self.root / 'project'

    def tearDown(self):
        self.temp.cleanup()

    def initialize(self, **kwargs):
        return initialize(self.project, sample='sample', run='run', **kwargs)

    def test_fasta_only_native_names_sequences_no_topology_and_safe_repeat(self):
        before = self.fasta.read_bytes()
        receipt = self.initialize(assembly_fasta=self.fasta)
        self.assertEqual(receipt['source_kind'], 'fasta_sequence_only')
        self.assertFalse(receipt['topology_available'])
        self.assertEqual(receipt['assembly_sha256'], sha256_file(self.fasta))
        with (self.project / 'assembly-sequences.gfa').open() as stream:
            self.assertEqual(stream.read(), 'H\tVN:Z:1.0\nS\ta\tACGTNN\nS\tb\tTTAA\n')
        self.assertEqual(self.fasta.read_bytes(), before)
        with (self.project / 'initialization.json').open() as stream:
            saved = stream.read()
        self.assertEqual(receipt, self.initialize(assembly_fasta=self.fasta))
        self.assertEqual((self.project / 'initialization.json').read_text(), saved)
        project = Investigation(self.project)
        try:
            nodes = project.call('query_overlaps', {'source_id': receipt['source_id'], 'node_ids': ['a', 'b']})
            self.assertEqual(nodes['connections'], [])
            self.assertEqual(project.call('inspect_curation', {})['status'], 'ready')
        finally:
            project.close()
        self.fasta.write_text(before.decode().replace('acgt', 'aagt'))
        with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
            self.initialize(assembly_fasta=self.fasta)
        self.assertEqual((self.project / 'initialization.json').read_text(), saved)

    def test_graph_attachment_requires_exact_sequence_catalog_not_names_lengths(self):
        graph = self.root / 'input.p_ctg.gfa'
        graph.write_text('S\tb\tTTAA\nS\ta\tACGTNN\nL\ta\t+\tb\t+\t0M\n')
        receipt = self.initialize(assembly_fasta=self.fasta, graph=graph)
        self.assertTrue(receipt['topology_available'])
        self.assertEqual(receipt['source_kind'], 'assembly_graph')
        self.assertEqual(receipt['request']['context']['producer'], 'hifiasm')
        self.assertEqual(self.initialize(assembly_fasta=self.fasta, graph=graph), receipt)
        for number, text in enumerate(('S\ta\tAAGTNN\nS\tb\tTTAA\n',
                'S\ta\tACGTNN\n', 'S\ta\tACGTNN\nS\tb\tTTAA\nS\textra\tA\n',
                'S\ta\t*\tLN:i:6\nS\tb\tTTAA\n')):
            graph.write_text(text)
            directory = self.root / ('bad-' + str(number))
            with self.subTest(text=text), self.assertRaises(DomainError):
                initialize(directory, sample='sample', run='run', assembly_fasta=self.fasta, graph=graph)
            self.assertFalse((directory / 'initialization.json').exists())
            self.assertFalse((directory / 'curation.json').exists())

    def test_manifest_reference_context_and_checked_evaluation(self):
        manifest = make_bundle(self.root)
        digest = json.loads(manifest.read_text())['assembly']['sha256']
        evaluation = self.root / 'evaluation'
        evaluation.mkdir()
        assignments = evaluation / 'placement.contig_assignments.tsv'
        assignments.write_text('contig\tassembly_sha256\tstatus\ncopyA\t' + digest + '\tkept\n')
        decisions = evaluation / 'decisions.tsv'
        decisions.write_text('event_id\tassembly_sha256\ttarget\nreview1\t' + digest + '\tcopyA\n')
        scan = {'schema': 'chromosort-scan-v1', 'manifest': file_record(manifest),
                'inputs': [file_record(self.fasta)], 'proposals': []}
        (evaluation / 'scan.json').write_text(json.dumps(scan))
        receipt = self.initialize(evaluation=evaluation)
        self.assertEqual(receipt['assignment_count'], 1)
        self.assertEqual(receipt['decision_count'], 1)
        project = Investigation(self.project)
        try:
            reference = project.call('query_reference_evidence', {'source_id': receipt['source_id'], 'node_ids': ['chimera']})
            self.assertEqual(reference['status'], 'ready')
            self.assertTrue(reference['blocks'])
        finally:
            project.close()
        decisions.write_text(decisions.read_text().replace('review1', 'review2'))
        with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
            self.initialize(evaluation=evaluation)

    def test_conflicting_request_and_existing_binding_are_not_overwritten(self):
        receipt = self.initialize(assembly_fasta=self.fasta)
        before = (self.project / 'initialization.json').read_bytes()
        with self.assertRaisesRegex(ValueError, 'another request'):
            initialize(self.project, sample='another', run='run', assembly_fasta=self.fasta)
        self.assertEqual((self.project / 'initialization.json').read_bytes(), before)
        project = Investigation(self.root / 'existing')
        try:
            manifest = make_bundle(self.root)
            text = ''.join('S\t%s\t%s\n' % (name, seq) for name, _, seq in iter_fasta_records(self.fasta))
            source = project.engine.call('import_gfa', {'mode': 'assembly', 'name': 'existing', 'text': text})
            project.bind_curation(source['id'], manifest)
            original = (project.directory / 'curation.json').read_bytes()
            with self.assertRaisesRegex(ValueError, 'already has a curation'):
                initialize(project, manifest=manifest, sample='sample', run='run')
            self.assertEqual((project.directory / 'curation.json').read_bytes(), original)
        finally:
            project.close()
        self.assertEqual(receipt['source_kind'], 'fasta_sequence_only')

    def test_later_topology_attachment_preserves_fasta_findings_and_receipts(self):
        initial = self.initialize(assembly_fasta=self.fasta)
        original_receipt = (self.project / 'initialization.json').read_bytes()
        project = Investigation(self.project)
        try:
            finding = project.call('save_finding', {'title': 'Review native a', 'kind': 'landmark',
                'selection': {'source_id': initial['source_id'], 'source_revision': initial['source_revision'],
                              'context_revision': initial['context_revision'], 'node_ids': ['a']}})
        finally:
            project.close()
        graph = self.root / 'assembly.p_ctg.gfa'
        graph.write_text('S\ta\tACGTNN\nS\tb\tTTAA\nL\ta\t+\tb\t+\t0M\n')
        attached = attach_graph(self.project, graph)
        self.assertNotEqual(attached['source_id'], initial['source_id'])
        self.assertEqual(attached['previous_source_id'], initial['source_id'])
        self.assertEqual((self.project / 'initialization.json').read_bytes(), original_receipt)
        self.assertEqual(attach_graph(self.project, graph), attached)
        self.assertEqual(self.initialize(assembly_fasta=self.fasta)['active_source_id'], attached['source_id'])
        project = Investigation(self.project)
        try:
            self.assertEqual(project.call('inspect_curation', {})['source_id'], attached['source_id'])
            saved = project.call('list_findings', {})['findings']
            self.assertEqual(saved[0]['id'], finding['id'])
            self.assertEqual(saved[0]['selection']['source_id'], initial['source_id'])
            links = project.call('query_overlaps', {'source_id': attached['source_id'], 'node_ids': ['a']})
            self.assertEqual(len(links['connections']), 1)
        finally:
            project.close()
        # An interrupted final pointer publication is recoverable without touching receipts.
        (self.project / 'active-source.json').unlink()
        self.assertEqual(attach_graph(self.project, graph), attached)
        self.assertEqual(json.loads((self.project / 'active-source.json').read_text())['source_id'], attached['source_id'])

    def test_wrong_later_graph_preserves_current_binding(self):
        self.initialize(assembly_fasta=self.fasta)
        before = (self.project / 'curation.json').read_bytes()
        graph = self.root / 'wrong.gfa'
        graph.write_text('S\ta\tAAGTNN\nS\tb\tTTAA\n')
        with self.assertRaises(DomainError):
            attach_graph(self.project, graph)
        self.assertEqual((self.project / 'curation.json').read_bytes(), before)
        self.assertFalse((self.project / 'active-source.json').exists())

    def test_fasta_rejects_duplicates_empty_records_and_sequence_before_header(self):
        for number, text in enumerate(('>a\nA\n>a\nC\n', '>a\n>b\nC\n', 'AAAA\n>a\nA\n')):
            self.fasta.write_text(text)
            directory = self.root / ('invalid-' + str(number))
            with self.subTest(text=text), self.assertRaises(ValueError):
                initialize(directory, assembly_fasta=self.fasta, sample='sample', run='run')
            self.assertFalse((directory / 'initialization.json').exists())


if __name__ == '__main__':
    unittest.main()
