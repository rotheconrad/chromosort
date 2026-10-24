"""Independent node intervals: strand, absent sequence, alignment and SQL bounds."""
from contextlib import contextmanager
from pathlib import Path
import shutil
import sqlite3
import subprocess
import signal
import tempfile
import unittest
from unittest.mock import patch
from chromosort._assembly import sequence_view, indexed
from chromosort._assembly.gfa import DomainError, parse_gfa

SOURCE = {'id': 'source_fixture', 'revision': 'immutable_revision'}


class SequenceViewTests(unittest.TestCase):
    def query(self, text, selections, align=False):
        return sequence_view.query(SOURCE, selections, align, graph=parse_gfa(text))

    def test_forward_native_crop_then_reverse_complement(self):
        response = self.query('S\ta\tAACCGTTG\n', [{'segment':'a', 'orientation':'-', 'start':1, 'end':6}])
        row = response['rows'][0]
        self.assertEqual((row['start'], row['end'], row['sequence']), (1, 6, 'ACGGT'))
        self.assertTrue(row['cropped'])
        self.assertEqual(response['source_revision'], SOURCE['revision'])
        self.assertEqual(response['method'], 'unaligned')
        self.assertIn('native=[1,6)', response['fasta'])

    def test_missing_sequence_never_fabricated(self):
        response = self.query('S\ta\t*\tLN:i:9000000\nS\tb\t*\n', [{'segment':'a'}, {'segment':'b'}])
        self.assertEqual([r['sequence'] for r in response['rows']], [None, None])
        self.assertEqual(response['rows'][0]['end'], 2000)
        self.assertIsNone(response['rows'][1]['end'])
        self.assertEqual(response['fasta'], '')
        with self.assertRaisesRegex(DomainError, 'every selected node'):
            self.query('S\ta\t*\nS\tb\tA\n', [{'segment':'a'}, {'segment':'b'}], True)

    @unittest.skipUnless(shutil.which('mafft'), 'MAFFT optional dependency is unavailable')
    def test_real_mafft_known_insertion_preserves_rows_and_orientation(self):
        reference='ACGTGCTAGCTAGGCTAACCGTACGATCGATCGGATC'
        insertion=reference[:16]+'TTTT'+reference[16:]
        from chromosort._assembly.gfa import reverse_complement
        response = self.query('S\ta\t'+reference+'\nS\tb\t'+reverse_complement(insertion)+'\n',
                              [{'segment':'a'}, {'segment':'b','orientation':'-'}], True)
        rows = response['rows']
        self.assertEqual(response['method'], 'mafft_auto')
        self.assertEqual(rows[0]['aligned_sequence'].replace('-', ''), reference)
        self.assertEqual(rows[1]['aligned_sequence'].replace('-', ''), insertion)
        self.assertEqual(len(rows[0]['aligned_sequence']), len(rows[1]['aligned_sequence']))
        self.assertIn('-', rows[0]['aligned_sequence'])
        self.assertIn('7.', response['aligner_version'])

    def test_absent_aligner_keeps_inspection_available(self):
        with patch('chromosort._assembly.sequence_view.shutil.which', return_value=None):
            self.assertEqual(self.query('S\ta\tAC\n', [{'segment':'a'}])['rows'][0]['sequence'], 'AC')
            with self.assertRaisesRegex(DomainError, 'not installed'):
                self.query('S\ta\tAC\nS\tb\tAG\n', [{'segment':'a'},{'segment':'b'}], True)

    def test_limits_and_invalid_intervals_fail_before_aligner(self):
        text = 'S\ta\t'+'A'*3000+'\n'
        for selection in ([{'segment':'a','start':True}], [{'segment':'a','start':3000}],
                          [{'segment':'a','start':5,'end':4}], [{'segment':'a','end':2001}],
                          [{'segment':'a','start':2500,'end':3001}], [{'segment':'a','orientation':'?'}],
                          [{'segment':'a'}]*21, [{'segment':'a'}]*11):
            with self.subTest(selection=selection), self.assertRaises(DomainError):
                self.query(text, selection, True)
        with self.assertRaises(DomainError):
            self.query(text, [{'segment':'a'}], 1)

    def test_long_indexed_nodes_are_sliced_inside_sql(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary)/'source.sqlite3'
            with sqlite3.connect(path) as db:
                db.execute('CREATE TABLE segments(name TEXT PRIMARY KEY,length INTEGER,sequence TEXT)')
                db.execute('INSERT INTO segments VALUES (?,?,?)', ('long', 2_000_000, 'A'*1_999_995+'CCGTA'))
            statements = []
            connect = indexed.connect
            @contextmanager
            def traced(path):
                with connect(path) as db:
                    db.set_trace_callback(statements.append)
                    yield db
            with patch.object(indexed, 'connect', traced):
                response = sequence_view.query(SOURCE,[{'segment':'long','start':1_999_995,'orientation':'-'}],index_path=path)
            row=response['rows'][0]
            self.assertEqual(row['sequence'], 'TACGG')
            self.assertEqual(row['node_length'], 2_000_000)
            self.assertTrue(row['cropped'])
            self.assertTrue(any('substr(sequence,1999996,5)' in sql for sql in statements))
            self.assertFalse(any('SELECT *' in sql or 'SELECT sequence FROM' in sql for sql in statements))
            default=sequence_view.query(SOURCE,[{'segment':'long'}],index_path=path)
            self.assertEqual(len(default['rows'][0]['sequence']),2000)

    def test_aligner_output_must_preserve_sequence_and_identity(self):
        class Process:
            returncode=0
            def communicate(self, *args, **kwargs):
                return '>row_0\nAC\n>row_1\nTT\n', ''
        with patch('chromosort._assembly.sequence_view.shutil.which',return_value='/fake/mafft'), patch('chromosort._assembly.sequence_view.subprocess.Popen',return_value=Process()):
            with self.assertRaisesRegex(DomainError, 'preservation'):
                self.query('S\ta\tAC\nS\tb\tAG\n', [{'segment':'a'},{'segment':'b'}], True)

    def test_timeout_terminates_aligner_process_group(self):
        class Process:
            pid=43210
            calls=0
            def communicate(self, *args, **kwargs):
                self.calls += 1
                if self.calls == 1:
                    raise subprocess.TimeoutExpired('mafft',15)
                return '', ''
        process=Process()
        with patch('chromosort._assembly.sequence_view.shutil.which',return_value='/fake/mafft'), patch('chromosort._assembly.sequence_view.subprocess.Popen',return_value=process), patch('chromosort._assembly.sequence_view.os.killpg') as kill:
            with self.assertRaisesRegex(DomainError, '15 seconds'):
                self.query('S\ta\tAC\nS\tb\tAG\n',[{'segment':'a'},{'segment':'b'}],True)
            kill.assert_called_once_with(process.pid,signal.SIGKILL)
            self.assertEqual(process.calls,2)
