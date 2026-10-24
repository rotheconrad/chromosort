"""Native coordinate pairwise alignment, disclosure grants, and resource bounds."""
from contextlib import contextmanager
from pathlib import Path
import random
import shutil
import signal
import sqlite3
import tempfile
import unittest
from unittest.mock import patch
from ._support import service
from chromosort._assembly import dotplot, indexed, schemas
from chromosort._assembly.gfa import DomainError, parse_gfa, reverse_complement

SOURCE = {'id': 'source_fixture', 'revision': 'immutable_revision'}


class DotplotTests(unittest.TestCase):
    def query(self, text, selections):
        return dotplot.query(SOURCE, selections, graph=parse_gfa(text))

    @unittest.skipUnless(shutil.which('minimap2'), 'minimap2 unavailable')
    def test_real_forward_reverse_insertion_and_native_offsets(self):
        rng = random.Random(274)
        sequence = ''.join(rng.choices('ACGT', k=12000))
        inserted = sequence[:5000] + 'TTGAGGCTAC' * 5 + sequence[5000:]
        text = 'S\ta\t' + 'N'*100 + sequence + '\nS\tb\t' + 'N'*200 + reverse_complement(inserted) + '\nS\tc\t' + sequence + '\n'
        result = self.query(text, [{'segment':'a','start':100}, {'segment':'b','start':200}, {'segment':'c'}])
        self.assertEqual(result['source_revision'], SOURCE['revision'])
        self.assertEqual(len(result['pairs']), 3)
        reverse = result['pairs'][0]['blocks'][0]
        self.assertEqual(reverse['strand'], '-')
        self.assertGreaterEqual(reverse['query_start'], 200)
        self.assertGreaterEqual(reverse['target_start'], 100)
        self.assertIn('50I', reverse['cigar'])
        self.assertGreater(reverse['identity'], .99)
        self.assertEqual(result['pairs'][1]['blocks'][0]['strand'], '+')
        self.assertNotIn('sequence', result['rows'][0])

    def test_disclosure_and_machine_schema(self):
        self.assertIn('query_sequence_dotplot', service.SEQUENCE_OPERATIONS)
        with self.assertRaisesRegex(DomainError, 'allow-sequence'):
            service.dispatch(None, 'query_sequence_dotplot', {}, allow_sequence=False)
        schema = schemas.input_schema('query_sequence_dotplot')
        self.assertEqual(schema['properties']['selections']['maxItems'], 6)
        self.assertNotIn('orientation', schema['properties']['selections']['items']['properties'])

    def test_rejects_missing_invalid_oversize_duplicate_before_subprocess(self):
        text = 'S\ta\t' + 'A'*250001 + '\nS\tb\t*\tLN:i:20\nS\tc\tAGT\n'
        selections = [
            [{'segment':'a'}, {'segment':'c'}],
            [{'segment':'b'}, {'segment':'c'}],
            [{'segment':'c'}, {'segment':'c'}],
            [{'segment':'a','end':10}, {'segment':'c','start':True}],
            [{'segment':'a','end':10}, {'segment':'c','end':4}],
            [{'segment':'a','end':10}, {'segment':'c','orientation':'-'}],
        ]
        with patch.object(dotplot, '_run') as run:
            for selected in selections:
                with self.subTest(selected=selected), self.assertRaises(DomainError):
                    self.query(text, selected)
            run.assert_not_called()

    def test_indexed_fetch_is_sql_bounded(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary)/'source.sqlite3'
            with sqlite3.connect(path) as db:
                db.execute('CREATE TABLE segments(name TEXT PRIMARY KEY,length INTEGER,sequence TEXT)')
                db.execute('INSERT INTO segments VALUES (?,?,?)', ('long', 2000000, 'A'*1999995+'CCGTA'))
            statements = []
            connect = indexed.connect
            @contextmanager
            def traced(path):
                with connect(path) as db:
                    db.set_trace_callback(statements.append)
                    yield db
            with patch.object(indexed, 'connect', traced):
                rows, sequences, total = dotplot._fetch([('long',1999995,2000000),('long',0,5)], None, path)
            self.assertEqual(sequences, ['CCGTA','AAAAA'])
            self.assertEqual(total, 10)
            self.assertTrue(any('substr(sequence,1999996,5)' in sql for sql in statements))
            self.assertFalse(any('SELECT sequence FROM' in sql or 'SELECT *' in sql for sql in statements))

    def test_parse_preserves_split_alternatives_and_rejects_wrong_identity(self):
        q={'index':1,'start':100,'end':200};t={'index':0,'start':200,'end':300}
        line='row_1\t100\t10\t30\t-\trow_0\t100\t40\t60\t19\t20\t0\tcg:Z:10=1X9='
        blocks=dotplot._parse(line+'\n'+line,q,t)
        self.assertEqual(len(blocks),2)
        self.assertEqual((blocks[0]['query_start'],blocks[0]['target_start']), (110,240))
        with self.assertRaises(DomainError):
            dotplot._parse(line.replace('row_1','row_9'),q,t)
        with self.assertRaises(DomainError):
            dotplot._parse(line.replace('\t10\t30\t','\t10\t130\t'),q,t)

    def test_timeout_and_output_limit_kill_process_group(self):
        class Process:
            pid=43210
            returncode=None
            def poll(self): return None
            def wait(self): return -9
        for deadline, remaining, error in ((0,4000000,'20 seconds'),(float('inf'),-1,'4 MB')):
            with tempfile.TemporaryDirectory() as temporary, patch.object(dotplot.subprocess,'Popen',return_value=Process()), patch.object(dotplot.os,'killpg') as kill:
                with self.assertRaisesRegex(DomainError,error):
                    dotplot._run(['minimap2'],Path(temporary)/'out',Path(temporary)/'err',deadline,remaining)
                kill.assert_called_once_with(43210,signal.SIGKILL)

    def test_no_alignment_distinct_from_unavailable(self):
        with patch.object(dotplot.shutil,'which',return_value='/minimap2'), patch.object(dotplot,'_run',return_value=('',0)), patch.object(dotplot,'_version',return_value='test'):
            result=self.query('S\ta\tAC\nS\tb\tGT\n',[{'segment':'a'},{'segment':'b'}])
            self.assertEqual(result['pairs'][0]['status'],'no_alignment')
        with patch.object(dotplot.shutil,'which',return_value=None), self.assertRaisesRegex(DomainError,'Install minimap2'):
            self.query('S\ta\tAC\nS\tb\tGT\n',[{'segment':'a'},{'segment':'b'}])
