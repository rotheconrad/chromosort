"""Original-read recruitment preserves records, scopes, and immutable inputs."""
import gzip
import hashlib
import json
from pathlib import Path
import random
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from chromosort.investigation import Investigation
from chromosort.investigation_recruit import recruit_reads, attach_recruited_reads
from chromosort._assembly.gfa import reverse_complement


class RecruitmentTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.project = Investigation(self.root / 'project')
        rng = random.Random(42)
        self.left = ''.join(rng.choices('ACGT', k=60))
        self.right = ''.join(rng.choices('ACGT', k=60))
        self.ctg = self.left + 'ATATAT' + self.right
        self.utg = self.left + 'ATATTAT' + self.right
        self.sources = []
        for sequence, product in [(self.ctg, 'p_ctg'), (self.utg, 'p_utg')]:
            row = self.project.engine.call('import_gfa', dict(mode='assembly', name=product, text='S\tsame\t' + sequence + '\n'))
            self.project.call('set_source_context', dict(source_id=row['id'], expected_revision=0,
                context=dict(sample_id='sample', assembly_run_id='run', producer='hifiasm', product=product)))
            self.sources.append(row)
        self.windows = [dict(source_id=self.sources[0]['id'], segment='same', start=0, end=len(self.ctg), orientation='+')]
        self.fastq = self.root / 'original.fq.gz'
        self.raw = self.record('forward', self.ctg.lower()) + self.record('reverse', reverse_complement(self.utg)) + self.record('named', 'N' * 80) + self.record('other', 'G' * 80)
        self.fastq.write_bytes(gzip.compress(self.raw))

    def tearDown(self):
        self.project.close()
        self.temp.cleanup()

    def record(self, name, sequence):
        return ('@' + name + ' original description\r\n' + sequence + '\r\n+\r\n' + 'I' * len(sequence) + '\r\n').encode()

    def recruit(self, **kwargs):
        return recruit_reads(self.project, self.fastq, self.root / 'bundle', self.windows,
                             method='exact-anchors', anchors=[self.left[:25]], **kwargs)

    def test_gzip_original_bytes_bases_quality_and_scope_preserved(self):
        result = self.recruit(names=['named', 'missing'])
        provenance = result['manifest']['provenance']
        self.assertEqual(provenance['scanned_reads'], 4)
        self.assertEqual(provenance['retrieved_records'], 3)
        self.assertEqual(provenance['input_sha256'], hashlib.sha256(self.fastq.read_bytes()).hexdigest())
        self.assertEqual(provenance['names_missing']['count'], 1)
        self.assertEqual((self.root / 'bundle/names_missing.txt').read_text(), 'missing\n')
        self.assertEqual((self.root / 'bundle/reads.fastq').read_bytes(), self.raw[:self.raw.index(b'@other')])
        with self.assertRaises(FileExistsError):
            self.recruit()

    def test_single_source_bundle_attaches_later_without_fabricated_unitig_scope(self):
        self.recruit()
        result = attach_recruited_reads(self.project, self.root / 'bundle', self.sources[1]['id'])
        self.assertEqual(result['readset']['unique_reads'], 2)
        self.assertEqual(len(result['readset']['provenance']['recruitment_windows']), 1)
        self.assertEqual(result['readset']['provenance']['original_bundle']['directory'], str((self.root / 'bundle').resolve()))
        binding = result['readset']['binding']
        args = {key if key.endswith('_id') else 'expected_' + key: value for key, value in binding.items()}
        selections = [dict(source_id=source['id'], segment='same', start=10, end=116 + i, orientation='+') for i, source in enumerate(self.sources)]
        queried = self.project.call('query_read_support', dict(args, selections=selections, align=False))
        self.assertEqual(queried['status'], 'ready')
        self.assertEqual(queried['counts']['contig_exact'], 1)
        self.assertEqual(queried['counts']['unitig_exact'], 1)
        self.assertTrue(any('primary-contig-recruited' in message for message in queried['limitations']))

    def test_budget_failure_does_not_publish_truncation(self):
        with self.assertRaisesRegex(ValueError, 'budget'):
            self.recruit(max_reads=1)
        self.assertFalse((self.root / 'bundle').exists())

    def test_conflicting_duplicate_rejected(self):
        self.fastq.write_bytes(gzip.compress(self.record('same', self.ctg) + self.record('same', self.utg)))
        with self.assertRaisesRegex(ValueError, 'conflicting'):
            self.recruit()
        self.assertFalse((self.root / 'bundle').exists())

    def test_malformed_fastq_rejected_even_unselected(self):
        self.fastq.write_bytes(gzip.compress(self.raw + b'@bad\nNNNN\n+\nI\n'))
        with self.assertRaisesRegex(ValueError, 'Invalid FASTQ'):
            self.recruit()
        self.assertFalse((self.root / 'bundle').exists())

    def test_anchor_and_source_scope_validation(self):
        with self.assertRaisesRegex(ValueError, 'anchor'):
            recruit_reads(self.project, self.fastq, self.root / 'bundle', self.windows,
                          method='exact-anchors', anchors=['A' * 25])
        self.recruit()
        self.project.call('set_source_context', dict(source_id=self.sources[0]['id'], expected_revision=1,
            context=dict(sample_id='sample', assembly_run_id='other', producer='hifiasm', product='p_ctg')))
        with self.assertRaisesRegex(ValueError, 'changed'):
            attach_recruited_reads(self.project, self.root / 'bundle', self.sources[1]['id'])

    def test_minimap_keeps_low_mapq_and_reuses_only_pinned_paf(self):
        def run(command, **kwargs):
            if '--version' in command:
                return type('Result', (), {'stdout': 'test-minimap2'})()
            kwargs['stdout'].write(('forward\t126\t0\t126\t+\twindow_0\t126\t0\t126\t126\t126\t0\n').encode())
        with patch('chromosort.investigation_recruit.shutil.which', return_value='/fake/minimap2'), patch('chromosort.investigation_recruit.subprocess.run', side_effect=run):
            result = recruit_reads(self.project, self.fastq, self.root / 'mapped', self.windows)
        self.assertEqual(result['manifest']['provenance']['retrieved_records'], 1)
        reused = recruit_reads(self.project, self.fastq, self.root / 'reused', self.windows,
                               read_paf=self.root / 'mapped/recruitment.paf', paf_manifest=self.root / 'mapped/manifest.json')
        self.assertEqual(reused['manifest']['reads_sha256'], result['manifest']['reads_sha256'])
        (self.root / 'mapped/recruitment.paf').write_text('foreign')
        with self.assertRaisesRegex(ValueError, 'does not match'):
            recruit_reads(self.project, self.fastq, self.root / 'bad', self.windows,
                          read_paf=self.root / 'mapped/recruitment.paf', paf_manifest=self.root / 'mapped/manifest.json')

    def test_fasta_first_recruitment_survives_exact_graph_attachment(self):
        from chromosort.investigation_setup import initialize, attach_graph
        fasta = self.root / 'assembly.fa'
        graph = self.root / 'assembly.p_ctg.gfa'
        fasta.write_text('>same\n' + self.ctg + '\n')
        graph.write_text('S\tsame\t' + self.ctg + '\n')
        initial = initialize(self.project, assembly_fasta=fasta, sample='sample', run='run')
        windows = [dict(self.windows[0], source_id=initial['source_id'])]
        recruit_reads(self.project, self.fastq, self.root / 'early', windows,
                      method='exact-anchors', anchors=[self.left[:25]])
        attached = attach_graph(self.project, graph)
        evidence = attach_recruited_reads(self.project, self.root / 'early', self.sources[1]['id'])
        provenance = evidence['readset']['provenance']
        self.assertEqual(evidence['source_id'], attached['source_id'])
        self.assertEqual(provenance['original_recruitment_windows'][0]['source_id'], initial['source_id'])
        self.assertEqual(provenance['source_correspondence']['method'], 'exact_complete_contig_sequence')

    def test_rebind_rejects_same_name_contig_with_changed_sequence(self):
        self.recruit()
        changed = self.project.engine.call('import_gfa', dict(mode='assembly', name='changed',
            text='S\tsame\t' + ('A' if self.ctg[0] != 'A' else 'C') + self.ctg[1:] + '\n'))
        self.project.call('set_source_context', dict(source_id=changed['id'], expected_revision=0,
            context=dict(sample_id='sample', assembly_run_id='run', producer='hifiasm', product='p_ctg')))
        with self.assertRaisesRegex(ValueError, 'complete contig sequence'):
            attach_recruited_reads(self.project, self.root / 'bundle', self.sources[1]['id'], source_id=changed['id'])

    def test_attachment_checks_complete_audit_artifacts(self):
        self.recruit(names=['named'])
        (self.root / 'bundle/names_requested.txt').write_text('forged\n')
        with self.assertRaisesRegex(ValueError, 'artifact checksum'):
            attach_recruited_reads(self.project, self.root / 'bundle', self.sources[1]['id'])

    def test_plain_fastq_checksum_and_corrupted_snapshot(self):
        self.fastq.write_bytes(self.raw)
        self.recruit()
        (self.root / 'bundle/reads.fastq').write_text('changed')
        with self.assertRaisesRegex(ValueError, 'checksum'):
            attach_recruited_reads(self.project, self.root / 'bundle', self.sources[1]['id'])


if __name__ == '__main__':
    unittest.main()
