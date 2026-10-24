"""Evaluation preserves sequence and emits checked, replayable review targets."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from chromosort import assembly_eval
from chromosort.investigation import Investigation
from chromosort.investigation_setup import initialize, attach_graph
from chromosort.provenance import sha256_file
from chromosort.workflow import load_scan
from test_manifest import make_bundle


class AssemblyEvaluationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.manifest = make_bundle(self.root)

    def tearDown(self):
        self.temp.cleanup()

    def evaluate(self, name='evaluation', *extra):
        return assembly_eval.main(['--manifest', str(self.manifest), '--output-dir', str(self.root / name),
                                   '--min-aligned-bp', '1', '--min-query-cov', '.4', *extra])

    def test_preserves_all_records_and_inputs_with_stable_pending_findings(self):
        inputs = {p: p.read_bytes() for p in self.root.iterdir() if p.is_file()}
        result = self.evaluate('first', '--contigs', 'copyA')
        self.assertFalse(result['sequence_changed'])
        self.assertTrue(result['all_input_records_retained'])
        self.assertEqual(result['input_contigs'], 5)
        self.assertEqual(result['input_bases'], 580)
        self.assertFalse(list((self.root / 'first').glob('*.fa')))
        for path, before in inputs.items():
            self.assertEqual(path.read_bytes(), before)
        with (self.root / 'first' / 'placement.contig_assignments.tsv').open() as stream:
            placements = list(csv.DictReader(stream, delimiter='\t'))
        self.assertEqual({p['contig'] for p in placements}, {'copyA', 'copyB', 'ambiguous', 'novel', 'chimera'})
        self.assertTrue(all(p['kept'] == 'yes' for p in placements))
        _, first, _ = load_scan(self.root / 'first')
        self.assertTrue(all(p['action'] == 'inspect' and p['decision'] == 'pending' for p in first['proposals']))
        by_name = {p['target']: p for p in first['proposals']}
        self.assertIn('user_requested_investigation', by_name['copyA']['reason'])
        self.assertIn('novel', by_name)
        self.assertIn('ambiguous', by_name)
        self.evaluate('second', '--contigs', 'copyA')
        _, second, _ = load_scan(self.root / 'second')
        self.assertEqual(first['proposals'], second['proposals'])
        before = (self.root / 'first' / 'scan.json').read_bytes()
        with self.assertRaisesRegex(ValueError, 'never overwritten'):
            self.evaluate('first')
        self.assertEqual((self.root / 'first' / 'scan.json').read_bytes(), before)

    def test_raw_inputs_and_manifest_handoff_preserve_event_and_scan(self):
        result = assembly_eval.main(['--assembly-fasta', str(self.root / 'assembly.fa'),
            '--ref-fasta', str(self.root / 'A.fa'), '--paf', str(self.root / 'A.paf'),
            '--sample', 'sample', '--output-dir', str(self.root / 'raw'), '--contigs', 'copyA'])
        _, scan, bundle = load_scan(self.root / 'raw')
        self.assertEqual(bundle.assembly_digest, result['assembly_sha256'])
        receipt = initialize(self.root / 'project', evaluation=self.root / 'raw', sample='sample', run='run')
        project = Investigation(self.root / 'project')
        try:
            binding = project.call('inspect_curation', {})
            self.assertEqual(binding['scan_dir'], str((self.root / 'raw').resolve()))
            event = next(p for p in scan['proposals'] if p['target'] == 'copyA')
            finding = project.call('save_finding', {'kind': 'landmark', 'title': 'Investigate copyA',
                'selection': {'source_id': receipt['source_id'], 'source_revision': receipt['source_revision'],
                    'context_revision': receipt['context_revision'], 'node_ids': ['copyA'], 'event_id': event['event_id']}})
            self.assertEqual(finding['selection']['event_id'], event['event_id'])
        finally:
            project.close()
        graph = self.root / 'same.p_ctg.gfa'
        from chromosort.reference_order import iter_fasta_records
        graph.write_text(''.join('S\t%s\t%s\n' % (n, s) for n, _, s in iter_fasta_records(bundle.assembly)))
        attach_graph(self.root / 'project', graph)
        project = Investigation(self.root / 'project')
        try:
            self.assertEqual(project.call('inspect_curation', {})['scan_dir'], str((self.root / 'raw').resolve()))
        finally:
            project.close()

    def test_smaller_secondary_group_is_reviewed_without_claiming_a_split(self):
        assembly = self.root / 'fragment.fa'
        reference = self.root / 'reference.fa'
        paf = self.root / 'fragment.paf'
        assembly.write_text('>fragment\n' + 'A' * 200 + '\n')
        reference.write_text('>chr1\n' + 'A' * 1000 + '\n>chr2\n' + 'A' * 1000 + '\n')
        paf.write_text('fragment\t200\t0\t180\t+\tchr1\t1000\t0\t180\t180\t180\t60\tcg:Z:180M\ttp:A:P\n'
                       'fragment\t200\t180\t200\t+\tchr2\t1000\t0\t20\t20\t20\t60\tcg:Z:20M\ttp:A:P\n')
        assembly_eval.main(['--assembly-fasta', str(assembly), '--ref-fasta', str(reference),
                           '--paf', str(paf), '--sample', 'sample', '--min-aligned-bp', '10',
                           '--output-dir', str(self.root / 'fragment-eval')])
        _, record, _ = load_scan(self.root / 'fragment-eval')
        self.assertEqual(len(record['proposals']), 1)
        self.assertIn('multiple_reference_groups_with_alignment', record['proposals'][0]['reason'])
        self.assertEqual(record['proposals'][0]['action'], 'inspect')
        with (self.root / 'fragment-eval' / 'placement.contig_assignments.tsv').open() as stream:
            assignment = next(csv.DictReader(stream, delimiter='\t'))
        self.assertEqual(assignment['partition'], 'placed')

    def test_alternative_reference_multiplicity_does_not_create_extra_group_support(self):
        document = json.loads(self.manifest.read_text())
        document['references'] = [r for r in document['references'] if r['reference_id'] != 'B']
        document['reference_sequences'] = [r for r in document['reference_sequences'] if r['reference_id'] != 'B']
        document['evidence'] = [r for r in document['evidence'] if r['reference_id'] != 'B']
        self.manifest.write_text(json.dumps(document))
        self.evaluate('alternative', '--contigs', 'copyA')
        _, record, _ = load_scan(self.root / 'alternative')
        row = next(p for p in record['proposals'] if p['target'] == 'copyA')
        self.assertNotIn('multiple_reference_groups_with_alignment', row['reason'])

    def test_invalid_contigs_stale_inputs_and_bad_paf_never_publish_scan(self):
        with self.assertRaisesRegex(ValueError, 'absent'):
            self.evaluate('absent', '--contigs', 'missing')
        self.assertFalse((self.root / 'absent' / 'scan.json').exists())
        original = (self.root / 'A.paf').read_text()
        (self.root / 'A.paf').write_text(original + 'invalid\n')
        with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
            self.evaluate('stale')
        self.assertFalse((self.root / 'stale' / 'scan.json').exists())
        document = json.loads(self.manifest.read_text())
        document['evidence'][0]['sha256'] = sha256_file(self.root / 'A.paf')
        self.manifest.write_text(json.dumps(document))
        with self.assertRaisesRegex(ValueError, 'Malformed'):
            self.evaluate('malformed')
        self.assertFalse((self.root / 'malformed' / 'scan.json').exists())

    def test_manifest_replacement_after_validation_is_rejected(self):
        original = assembly_eval.InputBundle
        def replace_after_validation(path):
            bundle = original(path)
            data = json.loads(Path(path).read_text())
            data['assembly']['sample_id'] = 'replacement'
            Path(path).write_text(json.dumps(data))
            return bundle
        with patch.object(assembly_eval, 'InputBundle', side_effect=replace_after_validation):
            with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
                self.evaluate('changed')
        self.assertFalse((self.root / 'changed' / 'scan.json').exists())

    @unittest.skipUnless(shutil.which('node'), 'Node required for dashboard handoff check')
    def test_dashboard_handoff_uses_native_target_and_exact_assembly_identity(self):
        row = {'target': 'native<contig>__DIGEST__', 'reason': 'inspect <script>', 'event_id': 'event:1'}
        path = self.root / 'index.html'
        assembly_eval.write_dashboard(path, [row], 'a' * 64)
        text = path.read_text()
        self.assertNotIn('inspect <script>', text)
        script = text.split('<script>', 1)[1].split('</script>', 1)[0]
        harness = """
const assert=require('node:assert/strict'), elements={rows:{},launch:{value:'http://127.0.0.1:1234/#token=secret&source=src1&start=1&end=2'},status:{}};
global.document={getElementById:id=>elements[id]};let opened=null;global.window={open:(...args)=>{opened=args}};
""" + script + """
elements.rows.onclick({target:{closest:()=>({dataset:{index:'0'}})},preventDefault(){}});
const url=new URL(opened[0]), p=new URLSearchParams(url.hash.slice(1));
assert.equal(p.get('contig'),'native<contig>__DIGEST__');assert.equal(p.get('event'),'event:1');assert.equal(p.get('assembly_sha256'),'a'.repeat(64));assert.equal(p.get('start'),null);assert.equal(p.get('end'),null);assert.equal(opened[2],'noopener');
opened=null;elements.launch.value='https://evil.example/#token=secret&source=src1';elements.rows.onclick({target:{closest:()=>({dataset:{index:'0'}})},preventDefault(){}});assert.equal(opened,null);assert.match(elements.status.textContent,/127.0.0.1/);
"""
        executed = subprocess.run(['node', '-e', harness], capture_output=True, text=True)
        self.assertEqual(executed.returncode, 0, executed.stderr)


if __name__ == '__main__':
    unittest.main()
