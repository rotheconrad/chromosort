"""Integration invariants at the ChromoSort-owned evidence boundary."""
import http.client
import json
from pathlib import Path
import sys
import subprocess
import tempfile
import threading
import time
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from chromosort.investigation import Investigation, validate_project_path
from chromosort.investigation_server import make_server
from chromosort._assembly.gfa import DomainError
from chromosort.reference_order import iter_fasta_records
from test_manifest import make_bundle


class InvestigationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.project = Investigation(self.root / 'project')
        self.source = self.project.engine.call('import_gfa', {'mode': 'assembly', 'name': 'fixture',
            'text': 'S\ta\tACGT\nS\tb\tACGT\nL\ta\t+\tb\t+\t2M\nL\tb\t-\ta\t-\t2M\n'})
        self.selection = {'source_id': self.source['id'], 'source_revision': self.source['revision'],
                          'context_revision': 0, 'node_ids': ['a'],
                          'intervals': [{'segment': 'a', 'start': 0, 'end': 4, 'orientation': '-'}]}

    def tearDown(self):
        self.project.close()
        self.temp.cleanup()

    def save(self, **changes):
        return self.project.call('save_finding', {'title': 'Review connection', 'kind': 'proposal',
            'selection': self.selection, 'proposal': {'action': 'inspect_join', 'decision': 'pending'}, **changes})

    def test_pending_proposals_reversible_no_source_changes(self):
        before = self.project.engine._source(self.source['id'])['text']
        saved = self.save()
        self.assertFalse(saved['sequence_changed'])
        withdrawn = self.project.call('update_finding', {'id': saved['id'], 'expected_revision': 1, 'status': 'withdrawn'})
        self.assertEqual(withdrawn['revision'], 2)
        self.assertEqual(withdrawn['history'][0]['status'], 'pending')
        with self.assertRaises(DomainError):
            self.project.call('update_finding', {'id': saved['id'], 'expected_revision': 1, 'status': 'pending'})
        self.project.call('update_finding', {'id': saved['id'], 'expected_revision': 2, 'status': 'pending'})
        self.assertEqual(self.project.engine._source(self.source['id'])['text'], before)
        for operation in ('materialize_proposal', 'import_investigation', 'load_demo'):
            with self.assertRaises(DomainError):
                self.project.call(operation, {})

    def test_stale_selection_missing_node_invalid_interval(self):
        for change in ({'source_revision': 'stale'}, {'context_revision': 20},
                       {'node_ids': ['missing']},
                       {'intervals': [{'segment': 'a', 'start': 0, 'end': 5}]},
                       {'event_id': 'unbound'}):
            with self.subTest(change=change), self.assertRaises(DomainError):
                self.save(selection={**self.selection, **change})
        self.project.call('set_source_context', {'source_id': self.source['id'], 'expected_revision': 0,
             'context': {'sample_id': 's', 'assembly_run_id': 'r', 'producer': 'hifiasm', 'product': 'p_ctg'}})
        with self.assertRaises(DomainError):
            self.save()

    def test_graph_reciprocal_claims_not_independent_support(self):
        result = self.project.call('query_overlaps', {'source_id': self.source['id'], 'node_ids': ['a'], 'verify': True})
        self.assertEqual(len(result['connections']), 1)
        self.assertEqual(len(result['connections'][0]['records']), 2)
        self.assertEqual(self.project.call('query_reference_evidence', {'source_id': self.source['id'], 'node_ids': ['a']})['status'], 'not_prepared')

    def test_curation_binding_requires_exact_sequences_and_tracks_staleness(self):
        manifest = make_bundle(self.root)
        text = ''.join('S\t%s\t%s\n' % (n, s) for n, _, s in iter_fasta_records(self.root / 'assembly.fa'))
        matching = self.project.engine.call('import_gfa', {'mode': 'assembly', 'name': 'assembly', 'text': text})
        with self.assertRaises(DomainError):
            self.project.bind_curation(self.source['id'], manifest)
        self.project.bind_curation(matching['id'], manifest)
        self.assertEqual(self.project.call('inspect_curation', {})['status'], 'ready')
        placement = self.project.call('query_reference_evidence', {'source_id': matching['id'], 'node_ids': ['chimera']})
        self.assertEqual(placement['status'], 'ready')
        self.assertEqual({(b['query_start'], b['query_end']) for b in placement['blocks']}, {(0, 100), (100, 200)})
        self.assertTrue(all(b['has_base_alignment'] == 0 and b['matches'] is None for b in placement['blocks']))
        self.assertIn('reference_labels', placement['provenance'])
        (self.root / 'A.paf').write_text('changed')
        self.assertEqual(self.project.call('inspect_curation', {})['status'], 'stale')
        for operation, arguments in [('query_reference_evidence', {'node_ids': ['chimera']}), ('query_overview', {})]:
            with self.assertRaises(DomainError) as stale:
                self.project.call(operation, {'source_id': matching['id'], **arguments})
            self.assertEqual(stale.exception.code, 'stale_curation')

    def test_findings_and_curation_refuse_foreign_pangenome_source(self):
        source = self.project.engine.call('import_gfa', {'mode': 'pangenome', 'name': 'foreign', 'text': 'S\ta\tACGT\n'})
        with self.assertRaises(DomainError):
            self.save(selection={**self.selection, 'source_id': source['id'], 'source_revision': source['revision']})
        manifest = make_bundle(self.root)
        with self.assertRaises(DomainError):
            self.project.bind_curation(source['id'], manifest)

    def test_project_storage_and_import_scope(self):
        for path in ('/tmp/CloudStorage/database', str(Path(__file__).resolve().parents[1] / 'cache')):
            with self.assertRaises(ValueError):
                validate_project_path(path)
        with self.assertRaises(DomainError):
            self.project.call('start_local_graph_import', {'paths': ['/tmp/no.gfa'], 'mode': 'pangenome'})
        with self.assertRaises(DomainError):
            self.project.call('start_local_graph_import', {'paths': ['/tmp/no.gfa'], 'mode': 'assembly'})

    def test_saved_native_coordinates_reject_fractional_and_boolean_values(self):
        for start, end in ((0.9, 3.9), (False, 4), (0, True), ("0", 4), (0, 4.0)):
            with self.subTest(start=start, end=end), self.assertRaises(DomainError):
                self.save(selection={**self.selection, 'intervals': [
                    {'segment': 'a', 'start': start, 'end': end}]})
        self.assertEqual(self.project.call('list_findings', {})['findings'], [])
        saved = self.save()
        self.assertEqual(saved['selection']['intervals'], self.selection['intervals'])

    def test_binding_rejects_table_replacement_after_read_and_preserves_old_binding(self):
        from chromosort import investigation
        manifest = make_bundle(self.root)
        text = ''.join('S\t%s\t%s\n' % (n, s) for n, _, s in
                       iter_fasta_records(self.root / 'assembly.fa'))
        matching = self.project.engine.call('import_gfa',
            {'mode': 'assembly', 'name': 'assembly', 'text': text})
        digest = json.loads(manifest.read_text())['assembly']['sha256']
        assignments = self.root / 'assignments.tsv'
        assignments.write_text('contig\tassembly_sha256\tstatus\ncopyA\t' + digest + '\told\n')
        self.project.bind_curation(matching['id'], manifest, assignments=assignments)
        old_binding = (self.project.directory / 'curation.json').read_bytes()
        original = investigation.read_table
        def replace_after_read(path):
            rows = original(path)
            Path(path).write_text(Path(path).read_text().replace('\told\n', '\tnew\n'))
            return rows
        with patch.object(investigation, 'read_table', side_effect=replace_after_read):
            with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
                self.project.bind_curation(matching['id'], manifest, assignments=assignments)
        self.assertEqual((self.project.directory / 'curation.json').read_bytes(), old_binding)
        self.assertEqual(self.project.call('inspect_curation', {})['status'], 'stale')
        for operation, arguments in [('query_reference_evidence', {'node_ids': ['chimera']}), ('query_overview', {})]:
            with self.assertRaises(DomainError) as stale:
                self.project.call(operation, {'source_id': matching['id'], **arguments})
            self.assertEqual(stale.exception.code, 'stale_curation')

    def test_binding_rejects_manifest_replacement_after_bundle_validation(self):
        from chromosort import manifest as manifest_module
        manifest = make_bundle(self.root)
        text = ''.join('S\t%s\t%s\n' % (n, s) for n, _, s in
                       iter_fasta_records(self.root / 'assembly.fa'))
        matching = self.project.engine.call('import_gfa',
            {'mode': 'assembly', 'name': 'assembly', 'text': text})
        original = manifest_module.InputBundle
        def replace_after_validation(path):
            bundle = original(path)
            document = json.loads(Path(path).read_text())
            document['assembly']['sha256'] = '0' * 64
            Path(path).write_text(json.dumps(document))
            return bundle
        with patch.object(manifest_module, 'InputBundle', side_effect=replace_after_validation):
            with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
                self.project.bind_curation(matching['id'], manifest)
        self.assertFalse((self.project.directory / 'curation.json').exists())

    def test_cli_export_includes_all_findings_beyond_display_page(self):
        identifiers = {self.save(title='Evidence %d' % n)['id'] for n in range(101)}
        listed = self.project.call('list_findings', {})
        self.assertEqual(len(listed['findings']), 100)
        self.assertTrue(listed['truncated'])
        target = self.root / 'all-findings.json'
        command = [sys.executable, '-m', 'chromosort', 'investigate', '--project',
                   str(self.project.directory), 'export', '--output', str(target)]
        result = subprocess.run(command, text=True, capture_output=True, timeout=10)
        self.assertEqual(result.returncode, 0, result.stderr)
        exported = json.loads(target.read_text())
        self.assertFalse(exported['truncated'])
        self.assertEqual({finding['id'] for finding in exported['findings']}, identifiers)
        before = target.read_bytes()
        repeated = subprocess.run(command, text=True, capture_output=True, timeout=10)
        self.assertNotEqual(repeated.returncode, 0)
        self.assertEqual(target.read_bytes(), before)

    def test_cli_import_failure_returns_nonzero_and_success_returns_zero(self):
        for name, text, expected in (
                ('good.p_ctg.gfa', 'S\ta\tACGT\n', 'ready'),
                ('bad.p_ctg.gfa', 'S\ta\tINVALIDSEQ\n', 'failed')):
            with self.subTest(state=expected):
                graph = self.root / name
                graph.write_text(text)
                result = subprocess.run([sys.executable, '-m', 'chromosort', 'investigate',
                    '--project', str(self.root / ('import-' + expected)), 'import', str(graph),
                    '--sample', 'sample', '--run', 'run'], text=True, capture_output=True, timeout=10)
                self.assertEqual(json.loads(result.stdout)['state'], expected, result.stderr)
                if expected == 'ready':
                    self.assertEqual(result.returncode, 0, result.stderr)
                else:
                    self.assertNotEqual(result.returncode, 0)
                self.assertEqual(graph.read_text(), text)

    def test_authenticated_async_server(self):
        server = make_server(self.project, 'secret')
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        connection = http.client.HTTPConnection('127.0.0.1', server.server_port, timeout=5)
        def request(method, path, body=None, auth=True, extra=None):
            headers = {'Content-Type': 'application/json', **({'Authorization': 'Bearer secret'} if auth else {}), **(extra or {})}
            connection.request(method, path, json.dumps(body) if body else None, headers)
            response = connection.getresponse()
            return response.status, json.loads(response.read())
        try:
            payload = {'operation': 'inspect_project', 'arguments': {}}
            self.assertEqual(request('POST', '/api/call', payload, False)[0], 401)
            self.assertEqual(request('POST', '/api/call', payload, extra={'Origin': 'https://other.example'})[0], 403)
            status, result = request('POST', '/api/call', payload)
            self.assertEqual(status, 202)
            path = '/api/jobs/' + result['job_id']
            for _ in range(50):
                status, result = request('GET', path)
                if not result.get('pending'):
                    break
                time.sleep(.01)
            self.assertTrue(result['ok'])
            self.assertEqual(result['result']['sources'][0]['id'], self.source['id'])
            self.assertEqual(request('GET', path)[0], 404)
        finally:
            connection.close()
            server.shutdown()
            thread.join()
            server.server_close()


if __name__ == '__main__':
    unittest.main()
