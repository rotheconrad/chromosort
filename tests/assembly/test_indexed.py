"""Disk index correctness, bounded dispatch and immutable snapshot regression tests."""
import gzip
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from chromosort._assembly import indexed
from chromosort._assembly.core import Project
from chromosort._assembly.gfa import DomainError

GFA = ('H\tVN:Z:1.0\nS\ta\tACGT\nS\tb\t*\tLN:i:9\nS\tc\tAAC\n'
       'S\td\tTTT\nS\te\t*\nL\ta\t+\tb\t+\t0M\nL\ta\t+\tc\t-\t0M\n'
       'L\tb\t+\td\t+\t0M\nL\tc\t-\td\t+\t0M\nP\tp\ta+,b+,d+\t*\n')


class IndexedTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.directory = Path(self.temp.name)
        self.project = Project(self.directory / 'project')
        self.path = self.directory / 'input.gfa'
        self.path.write_text(GFA)

    def tearDown(self):
        self.project.close()
        self.temp.cleanup()

    def index(self):
        return self.project.index_gfa(self.path, 'Test', 'assembly')

    def test_unicode_segment_ids_remain_addressable_in_both_storage_modes(self):
        name = '\U0001f9ec' * 256
        text = f'S\t{name}\tACGT\n'
        self.path.write_text(text)
        cards = [self.index(), self.project.call('import_gfa', {
            'name': 'Unicode inline', 'mode': 'pangenome', 'text': text})]
        for card in cards:
            result = self.project.call('query_neighborhood', {'source_id': card['id'], 'seed': name})
            self.assertEqual(result['nodes'][0]['id'], name)
            self.assertEqual(len(result['nodes']), 1)

    def test_index_card_and_component_inventory_without_graph_loading(self):
        card = self.index()
        self.assertEqual(card['revision'], hashlib.sha256(GFA.encode()).hexdigest())
        self.assertEqual(card['storage'], 'indexed')
        self.assertEqual(card['component_count'], 2)
        self.assertEqual(card['segment_count'], 5)
        with patch.object(self.project, '_graph', side_effect=AssertionError('all graph load')):
            self.project.call('inspect_project', {})
            self.project.call('inspect_source', {'source_id': card['id']})
            result = self.project.call('query_components', {'source_id': card['id'], 'limit': 1})
            self.assertEqual(result['total_components'], 2)
            self.assertEqual(result['next_offset'], 1)
            self.assertEqual(result['components'][0]['node_count'], 4)
            self.assertEqual(result['components'][0]['edge_count'], 4)
            self.assertEqual(result['components'][0]['total_bases'], '19')
            neighborhood = self.project.call('query_neighborhood', {'source_id': card['id'],
                'component_id': result['components'][0]['id'], 'max_nodes': 2})
            self.assertEqual(len(neighborhood['nodes']), 2)
            self.assertEqual(len(neighborhood['boundary_connections']), 2)
            self.assertTrue(all(n['degree'] == 2 for n in neighborhood['nodes']))
            self.assertTrue(any(o['kind'] == 'uninterpreted_source_records' for o in neighborhood['omissions']))

    def test_snapshot_survives_changed_input_and_gzip_identity(self):
        card = self.index()
        snapshot = self.project.directory / 'indexes' / card['id'] / 'source.gfa'
        self.path.write_text('bad replacement')
        self.assertEqual(snapshot.read_bytes(), GFA.encode())
        gz = self.directory / 'same.gfa.gz'
        with gzip.open(gz, 'wb') as output:
            output.write(GFA.encode())
        self.assertEqual(self.project.index_gfa(gz, 'Gzip', 'assembly')['id'], card['id'])
        self.assertFalse(list((self.project.directory / 'indexes').glob('.building-*')))

    def test_invalid_stream_is_atomic_and_forward_links_resolve(self):
        self.path.write_text('L\ta\t+\tb\t+\t0M\nS\ta\tA\nS\tb\tA\n')
        card = self.index()
        self.assertEqual(card['component_count'], 1)
        self.path.write_text('S\ta\tA\nL\ta\t+\tmissing\t+\t0M\n')
        with self.assertRaises(DomainError):
            self.index()
        self.assertEqual(len(self.project.call('inspect_project', {})['sources']), 1)
        self.assertFalse(list((self.project.directory / 'indexes').glob('.building-*')))

    def test_explicit_unsupported_operations_and_capsule(self):
        card = self.index()
        for operation, args in [('extract_sequence', {'source_id': card['id'], 'route': [{'segment': 'a', 'orientation': '+'}]}),
                                ('export_investigation', {'id': 'any'})]:
            with self.assertRaises(DomainError) as error:
                self.project.call(operation, args)
            self.assertIn(error.exception.code, ('unsupported_capability', 'limit_exceeded'))
        with self.assertRaises(DomainError):
            self.project.call('index_gfa', {'path': str(self.path)})

    def test_parallel_links_self_loop_degree_and_boundary_zero_budget(self):
        self.path.write_text('S\ta\tA\nS\tb\tA\nS\tc\tA\nL\ta\t+\ta\t+\t0M\n'
            'L\ta\t+\tb\t+\t0M\nL\ta\t+\tb\t+\t0M\nL\tb\t+\tc\t+\t0M\n')
        card = self.index()
        result = self.project.call('query_neighborhood', {'source_id': card['id'], 'seed': 'a', 'max_nodes': 1, 'max_edges': 0})
        self.assertEqual(result['nodes'][0]['degree'], 4)
        self.assertTrue(result['nodes'][0]['is_branch'])
        self.assertFalse(result['boundary_connections_complete'])
        self.assertIn({'kind': 'edge_limit', 'edge_count': 1}, result['omissions'])
        self.assertIn({'kind': 'boundary_connections', 'edge_count': 2}, result['omissions'])

    def test_small_source_components_and_degrees(self):
        card = self.project.call('import_gfa', {'name': 'Small', 'mode': 'pangenome', 'text': GFA})
        components = self.project.call('query_components', {'source_id': card['id']})
        isolate = components['components'][1]
        result = self.project.call('query_neighborhood', {'source_id': card['id'], 'component_id': isolate['id']})
        self.assertEqual([n['id'] for n in result['nodes']], ['e'])
        self.assertTrue(result['nodes'][0]['is_isolated'])
        with self.assertRaises(DomainError):
            self.project.call('query_neighborhood', {'source_id': card['id'], 'component_id': isolate['id'], 'seed': 'a'})

    def test_parallel_records_do_not_hide_reachable_neighbors(self):
        self.path.write_text('S\ta\tA\nS\tb\tA\nS\tc\tA\n'
            + 'L\ta\t+\tb\t+\t0M\n' * 20 + 'L\ta\t+\tc\t+\t0M\n')
        card = self.index()
        result = self.project.call('query_neighborhood', {'source_id': card['id'], 'seed': 'a', 'max_nodes': 3})
        self.assertEqual({n['id'] for n in result['nodes']}, {'a', 'b', 'c'})
        self.assertEqual(len(result['edges']), 21)

    def test_publication_failure_cleans_snapshot_and_catalog(self):
        import sqlite3
        self.project.connection.execute("CREATE TRIGGER reject_index BEFORE INSERT ON indexed_sources "
            "BEGIN SELECT RAISE(ABORT,'test rejection'); END")
        self.project.connection.commit()
        with self.assertRaises(sqlite3.IntegrityError):
            self.index()
        self.assertEqual(self.project.call('inspect_project', {})['sources'], [])
        self.assertEqual(list((self.project.directory / 'indexes').iterdir()), [])

    def test_nested_import_refused_before_creating_files(self):
        with self.project.transaction():
            with self.assertRaises(DomainError) as error:
                self.index()
            self.assertEqual(error.exception.code, 'invalid_state')
        self.assertFalse((self.project.directory / 'indexes').exists())

    def test_component_identifiers_agree_with_inline_union_order(self):
        text = 'S\ta\tA\nS\tb\tA\nS\tc\tA\nS\td\tA\nL\tc\t+\td\t+\t0M\nL\ta\t+\tc\t+\t0M\n'
        self.path.write_text(text)
        indexed_card = self.index()
        inline = Project(self.directory / 'other')
        try:
            inline_card = inline.call('import_gfa', {'name': 'same', 'mode': 'assembly', 'text': text})
            self.assertEqual(indexed_card['id'], inline_card['id'])
            self.assertEqual(self.project.call('query_components', {'source_id': indexed_card['id']}),
                             inline.call('query_components', {'source_id': inline_card['id']}))
        finally:
            inline.close()

    def test_hydration_vm_work_scales_with_selection_not_source(self):
        self.path.write_text(''.join(f'S\tn{i}\tA\n' for i in range(5000)))
        card = self.index()
        with indexed.connect(self.project.directory / 'indexes' / card['id'] / 'graph.sqlite3') as db:
            db.execute('CREATE TEMP TABLE selected(n INTEGER PRIMARY KEY)')
            db.execute('INSERT INTO selected VALUES (2500)')
            steps = [0]
            def tick():
                steps[0] += 1
                return 0
            db.set_progress_handler(tick, 1)
            nodes = list(db.execute(indexed.NODE_HYDRATION_SQL))
            db.set_progress_handler(None, 0)
            self.assertEqual([n['name'] for n in nodes], ['n2499'])
            self.assertLess(steps[0], 100, 'Hydration must seek selected node IDs rather than scan the full source')

    def test_large_edge_metadata_is_not_loaded_into_topology_responses(self):
        text = 'S\ta\tA\nS\tb\tA\nL\ta\t+\tb\t+\t' + '1M' * 1000000 + '\tZZ:Z:' + 'x' * 5000000 + '\n'
        self.path.write_text(text)
        card = self.index()
        for max_nodes, edge_key in ((1, 'boundary_connections'), (2, 'edges')):
            result = self.project.call('query_neighborhood', {'source_id': card['id'], 'seed': 'a', 'max_nodes': max_nodes})
            self.assertLess(len(json.dumps(result)), 5000)
            edge = result[edge_key][0]
            self.assertEqual(edge['tags'], [])
            self.assertTrue(edge['tags_omitted'])
            self.assertIsNone(edge['overlap'])
            self.assertTrue(edge['overlap_omitted'])
            omission = next(o for o in result['omissions'] if o['kind'] == 'topology_metadata_omitted')
            self.assertEqual(omission['edge_tags_omitted'], 1)
            self.assertEqual(omission['edge_overlaps_omitted'], 1)
            self.assertEqual(result['completeness'], 'partial')
        snapshot = self.project.directory / 'indexes' / card['id'] / 'source.gfa'
        self.assertEqual(hashlib.sha256(snapshot.read_bytes()).hexdigest(), hashlib.sha256(text.encode()).hexdigest())

    def test_aggregate_response_budget_includes_escaped_names_and_boundary(self):
        # Non-BMP names expand to 12 JSON bytes per character. The importer accepts
        # bounded names, but many repeated endpoint IDs still need an aggregate cap.
        left, right = chr(0x1f30d) * 256, chr(0x1f30e) * 256
        self.path.write_text(f'S\t{left}\tA\nS\t{right}\tA\n' + f'L\t{left}\t+\t{right}\t+\t0M\n' * 2000)
        card = self.index()
        for max_nodes, edge_key in ((1, 'boundary_connections'), (2, 'edges')):
            result = self.project.call('query_neighborhood', {'source_id': card['id'], 'max_nodes': max_nodes, 'max_edges': 10000})
            self.assertLess(len(json.dumps(result)), indexed.MAX_TOPOLOGY_RESPONSE_BYTES)
            self.assertLess(len(result[edge_key]), 2000)
            omission = next(o for o in result['omissions'] if o['kind'] == 'topology_metadata_omitted')
            self.assertTrue(omission['edge_response_byte_limit'])
            if max_nodes == 1:
                self.assertFalse(result['boundary_connections_complete'])
            else:
                self.assertIn({'kind': 'edge_limit', 'edge_count': 2000 - len(result['edges'])}, result['omissions'])

    def test_node_response_budget_recomputes_selected_set(self):
        with self.path.open('w') as output:
            for i in range(3000):
                output.write(f'S\t{i}' + chr(0x1f30d) * 250 + '\tA\n')
        card = self.index()
        result = self.project.call('query_neighborhood', {'source_id': card['id'], 'max_nodes': 3000})
        self.assertLess(len(json.dumps(result)), indexed.MAX_TOPOLOGY_RESPONSE_BYTES)
        self.assertLess(len(result['nodes']), 3000)
        omission = next(o for o in result['omissions'] if o['kind'] == 'topology_metadata_omitted')
        self.assertEqual(omission['node_response_byte_limit'], 3000 - len(result['nodes']))
        self.assertEqual(result['edges'], [])
        self.assertEqual(result['boundary_connections'], [])

    def test_component_limits_match_published_schema(self):
        from chromosort._assembly.schemas import input_schema
        card = self.index()
        schema = input_schema('query_components')['properties']
        for argument, maximum in (('limit', 200), ('offset', 1000000000)):
            self.assertEqual(schema[argument]['maximum'], maximum)
            self.project.call('query_components', {'source_id': card['id'], argument: maximum})
            with self.assertRaises(DomainError) as error:
                self.project.call('query_components', {'source_id': card['id'], argument: maximum + 1})
            self.assertEqual(error.exception.code, 'invalid_argument')

    def test_index_larger_than_inline_limits(self):
        count = 21000
        with self.path.open('w') as output:
            for i in range(count):
                output.write(f'S\tn{i}\t*\tLN:i:100\n')
            for i in range(count - 1):
                output.write(f'L\tn{i}\t+\tn{i + 1}\t+\t0M\n')
        card = self.index()
        result = self.project.call('query_neighborhood', {'source_id': card['id'], 'seed': 'n10000', 'max_nodes': 3000, 'max_edges': 10000})
        self.assertEqual(len(result['nodes']), 3000)
        self.assertEqual(len(result['edges']), 2999)
        self.assertEqual(len(result['boundary_connections']), 2)
        self.assertEqual(self.project._graphs, {})


if __name__ == '__main__':
    unittest.main()
