"""Complete aggregate inventory stays independent of detail and labeling budgets."""
import hashlib
import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch

from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError, parse_gfa
from chromosort._assembly import overview
from chromosort._assembly.schemas import input_schema
from ._support.service import envelope
from jsonschema import validate


class OverviewTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.project = Project(Path(self.temp.name) / 'project')

    def tearDown(self):
        self.project.close()
        self.temp.cleanup()

    def source(self, text, mode='pangenome', indexed=False):
        if indexed:
            path = Path(self.temp.name) / 'input.gfa'
            path.write_text(text)
            return self.project.index_gfa(path, 'fixture', mode)['id']
        return self.project.call('import_gfa', {'name': 'fixture', 'mode': mode, 'text': text})['id']

    def query(self, source, **kwargs):
        return self.project.call('query_overview', {'source_id': source, **kwargs})

    def test_all_components_preserved_beyond_page_and_anchor_budgets(self):
        text = ''.join('S\tn'+str(i)+'\tACGT\n' for i in range(250))
        source = self.source(text, indexed=True)
        with patch.object(overview, 'MAX_ANCHOR_SEGMENTS', 12):
            result = self.query(source, limit=3)
        self.assertTrue(result['inventory_complete'])
        self.assertEqual(result['total_components'], 250)
        self.assertEqual(result['totals']['node_count'], 250)
        self.assertEqual(result['totals']['total_bases'], '1000')
        self.assertEqual(result['groups'][0]['component_count'], 250)
        self.assertEqual(result['reference_anchor_scan']['segments_examined'], 12)
        self.assertFalse(result['reference_anchor_scan']['complete'])
        self.assertEqual(len(result['components']), 3)
        self.assertEqual(result['next_offset'], 3)
        page = self.query(source, group_id='unplaced', offset=249, limit=3)
        self.assertEqual(len(page['components']), 1)
        self.assertIsNone(page['next_offset'])

    def test_reference_anchor_groups_are_observed_not_inferred(self):
        text = ('S\ta\tAAA\tSN:Z:Chr01\tSO:i:0\tSR:i:0\n'
                'S\tb\tCC\tSN:Z:Chr02\tSO:i:0\tSR:i:0\nL\ta\t+\tb\t+\t0M\n'
                'S\tc\tG\tSN:Z:Chr03\tSO:i:3\tSR:i:0\n'
                'S\td\tTT\tSN:Z:Chr04\tSO:i:0\tSR:i:1\n'
                'S\te\t*\n')
        for disk in (False, True):
            with self.subTest(indexed=disk):
                source = self.source(text + ('# disk\n' if disk else ''), indexed=disk)
                result = self.query(source)
                groups = {g['id']: g for g in result['groups']}
                self.assertEqual(set(groups), {'multi-reference', 'reference:Chr03', 'unplaced'})
                self.assertEqual(groups['multi-reference']['node_count'], 2)
                self.assertEqual(groups['unplaced']['node_count'], 2)
                self.assertEqual(result['totals']['unknown_length_count'], 1)
                self.assertEqual(sum(g['node_count'] for g in groups.values()), 5)
                self.assertTrue(result['reference_anchor_scan']['complete'])
                component = self.query(source, group_id='reference:Chr03')['components'][0]
                detail = self.project.call('query_neighborhood', {'source_id': source, 'component_id': component['id']})
                self.assertEqual([n['id'] for n in detail['nodes']], ['c'])

    def test_missing_reference_does_not_infer_from_filename(self):
        source = self.project.call('import_gfa', {'name': 'Chromosome01.gfa', 'mode': 'assembly', 'text': 'S\ta\tAC\n'})['id']
        result = self.query(source)
        self.assertEqual(result['reference_status'], 'not_prepared')
        self.assertEqual(result['groups'][0]['id'], 'unplaced')
        self.assertIsNone(result['reference_anchor_scan'])

    def test_inline_anchor_discovery_groups_nodes_once(self):
        class CountedNodes(dict):
            item_iterations = 0
            def items(self):
                self.item_iterations += 1
                return super().items()

        graph = parse_gfa(''.join('S\tn'+str(i)+'\tAC\n' for i in range(1000)))
        nodes = CountedNodes(graph['segments'])
        graph['segments'] = nodes
        result = overview.query(self.project.directory, {'id': 'fixture', 'revision': graph['revision'], 'mode': 'pangenome'}, graph=graph)
        self.assertEqual(nodes.item_iterations, 1)
        self.assertEqual(result['total_components'], 1000)
        self.assertEqual(result['reference_anchor_scan']['segments_examined'], 1000)

    def test_chromosort_grouping_keeps_unassigned_and_mixed_components(self):
        text = 'S\ta\tAC\nS\tb\tGG\nS\tc\tTT\nS\td\tCC\nL\ta\t+\tb\t+\t0M\n'
        source = self.source(text, mode='assembly', indexed=True)
        folder = Path(self.temp.name) / 'chromosort'
        folder.mkdir()
        fasta = '>a\nAC\n>b\nGG\n>c\nTT\n>d\nCC\n'
        (folder / 'sha256.txt').write_text(hashlib.sha256(fasta.encode()).hexdigest() + '  source.fa\n')
        (folder / 'sorted.contig_assignments.tsv').write_text('contig\tlength\tstatus\tkept\tassigned_ref\na\t2\tkept\tTrue\tGm01\nb\t2\tkept\tTrue\tGm02\nc\t2\tkept\tTrue\tGm01\nd\t2\tunplaced\tFalse\t.\n')
        (folder / 'before.paf').write_text('a\t2\t0\t2\t+\tGm01\t100\t0\t2\t2\t2\t60\n')
        (folder / 'sorted.run_summary.txt').write_text('test evidence\n')
        self.project.call('import_reference_evidence', {'source_id': source, 'directory': str(folder)})
        result = self.query(source)
        self.assertEqual(result['reference_status'], 'chromosort_assignments')
        self.assertEqual({g['id']:g['component_count'] for g in result['groups']}, {'reference:Gm01':1, 'multi-reference':1, 'unplaced':1})
        self.assertEqual(self.query(source, group_id='multi-reference')['components'][0]['observed_references'], ['Gm01', 'Gm02'])
        self.project.connection.execute('UPDATE sources SET revision=? WHERE id=?', ('changed', source))
        stale = self.query(source)
        self.assertEqual(stale['reference_status'], 'stale')
        self.assertEqual(stale['groups'][0]['component_count'], 3)

    def test_reference_groups_bounded_without_dropping_components(self):
        text = ''.join('S\tn'+str(i)+'\tAC\tSN:Z:Chr'+str(i)+'\tSO:i:0\tSR:i:0\n' for i in range(10))
        source = self.source(text, indexed=True)
        with patch.object(overview, 'MAX_REFERENCE_GROUPS', 3):
            result = self.query(source)
        self.assertEqual(len(result['groups']), 4)
        self.assertEqual(sum(g['component_count'] for g in result['groups']), 10)
        self.assertEqual(sum(g['node_count'] for g in result['groups']), 10)
        self.assertEqual(next(g for g in result['groups'] if g['id']=='other-references')['component_count'], 7)

    def test_schema_grants_and_invalid_arguments(self):
        source = self.source('S\ta\tA\n')
        args = {'source_id': source, 'group_id': 'unplaced', 'limit': 100, 'offset': 0}
        validate(args, input_schema('query_overview'))
        denied = envelope(self.project, 'query_overview', args, allow_sequence=False)
        self.assertFalse(denied['ok'])
        self.assertTrue(envelope(self.project, 'query_overview', args, allow_write=False)['ok'])
        for kwargs in ({'limit':101}, {'limit':True}, {'offset':-1}, {'group_id':'absent'}, {'group_id':0}):
            with self.subTest(kwargs=kwargs), self.assertRaises(DomainError):
                self.query(source, **kwargs)
