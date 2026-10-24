"""Physical-port topology stays faithful across duplicate records and display cuts."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from chromosort._assembly import indexed
from chromosort._assembly.core import Project


class PortTopologyTests(unittest.TestCase):
    def both_storage(self, text, **query):
        """Use independent projects so identical revisions exercise both paths."""
        for storage in ('inline', 'indexed'):
            with self.subTest(storage=storage), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                project = Project(root / 'project')
                try:
                    if storage == 'indexed':
                        path = root / 'source.gfa'
                        path.write_text(text)
                        card = project.index_gfa(path, 'Port fixture', 'assembly')
                        with patch.object(project, '_graph', side_effect=AssertionError('unbounded graph load')):
                            result = project.call('query_neighborhood', {'source_id': card['id'], **query})
                    else:
                        card = project.call('import_gfa', {'name': 'Port fixture', 'mode': 'assembly', 'text': text})
                        result = project.call('query_neighborhood', {'source_id': card['id'], **query})
                    yield result, project.call('query_components', {'source_id': card['id']})
                finally:
                    project.close()

    def assert_ports(self, node, left, right):
        self.assertEqual((node['left_degree'], node['right_degree']), (left, right))
        self.assertEqual(node['unique_degree'], left + right)
        self.assertEqual(node['free_ends'], [p for p, n in (('L', left), ('R', right)) if n == 0])
        self.assertEqual(node['topology_terminal'], (left == 0) != (right == 0))
        self.assertEqual(node['topology_junction'], left > 1 or right > 1)

    def test_reciprocal_parallel_records_and_distinct_overlap_do_not_invent_branches(self):
        text = ('S\ta\tAAA\nS\tb\tAAA\nS\tc\tAAA\nS\tisolate\tA\n'
                'L\ta\t+\tb\t+\t0M\nL\tb\t-\ta\t-\t1M\nL\ta\t+\tb\t+\t2M\n'
                'L\tb\t+\tc\t+\t0M\nL\tc\t-\tb\t-\t0M\n')
        for result, inventory in self.both_storage(text):
            nodes = {n['id']: n for n in result['nodes']}
            for key, ends in {'a': (0, 1), 'b': (1, 1), 'c': (1, 0), 'isolate': (0, 0)}.items():
                self.assert_ports(nodes[key], *ends)
            self.assertEqual([nodes[k]['degree'] for k in ('a', 'b', 'c')], [3, 5, 2])
            self.assertEqual(len(result['edges']), 5)
            self.assertEqual(inventory['components'][0]['tip_count'], 0)
            self.assertEqual(inventory['components'][0]['branch_count'], 2)

    def test_inversions_and_two_ports_of_same_neighbor_are_distinct(self):
        text = ('S\ta\tA\nS\tb\tA\nS\tc\tA\nS\td\tA\n'
                'L\ta\t+\tb\t+\t0M\nL\ta\t+\tb\t-\t0M\n'
                'L\tc\t-\td\t+\t0M\nL\td\t-\tc\t+\t0M\n')
        for result, _ in self.both_storage(text):
            nodes = {n['id']: n for n in result['nodes']}
            self.assert_ports(nodes['a'], 0, 2)
            self.assert_ports(nodes['b'], 1, 1)
            self.assert_ports(nodes['c'], 1, 0)
            self.assert_ports(nodes['d'], 1, 0)

    def test_self_links_deduplicate_same_end_but_keep_opposite_ends(self):
        text = ('S\ta\tA\nS\tb\tA\nS\tc\tA\n'
                'L\ta\t+\ta\t+\t0M\nL\ta\t-\ta\t-\t0M\n'
                'L\tb\t+\tb\t-\t0M\nL\tb\t+\tb\t-\t0M\n'
                'L\tc\t-\tc\t+\t0M\n')
        for result, _ in self.both_storage(text):
            nodes = {n['id']: n for n in result['nodes']}
            self.assert_ports(nodes['a'], 1, 1)
            self.assert_ports(nodes['b'], 0, 1)
            self.assert_ports(nodes['c'], 1, 0)
            self.assertEqual([nodes[k]['degree'] for k in ('a', 'b', 'c')], [4, 4, 2])

    def test_hidden_neighbors_and_zero_edge_budget_keep_full_source_ports(self):
        text = ('S\ta\tA\nS\tb\tA\nS\tc\tA\nS\td\tA\n'
                'L\ta\t+\tb\t+\t0M\nL\tb\t-\ta\t-\t0M\n'
                'L\tb\t+\tc\t+\t0M\nL\tc\t-\tb\t-\t0M\n'
                'L\tb\t+\td\t-\t0M\n')
        for result, _ in self.both_storage(text, seed='b', max_nodes=1, max_edges=0):
            self.assertEqual(len(result['nodes']), 1)
            self.assert_ports(result['nodes'][0], 1, 2)
            self.assertEqual(result['nodes'][0]['degree'], 5)
            self.assertEqual(result['edges'], [])
            self.assertEqual(result['boundary_connections'], [])
            self.assertFalse(result['boundary_connections_complete'])

    def test_index_port_query_seeks_selected_segments(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / 'source.gfa'
            path.write_text(''.join(f'S\tn{i}\tA\n' for i in range(5000))
                            + ''.join(f'L\tn{i}\t+\tn{i+1}\t+\t0M\n' for i in range(4999)))
            project = Project(root / 'project')
            try:
                card = project.index_gfa(path, 'Scale fixture', 'assembly')
                with indexed.connect(project.directory / 'indexes' / card['id'] / 'graph.sqlite3') as db:
                    db.execute('CREATE TEMP TABLE selected(n INTEGER PRIMARY KEY)')
                    db.execute('INSERT INTO selected VALUES (2500)')
                    steps = [0]
                    def tick():
                        steps[0] += 1
                        return 0
                    db.set_progress_handler(tick, 1)
                    result = [dict(row) for row in db.execute(indexed.PORT_COUNTS_SQL)]
                    db.set_progress_handler(None, 0)
                    self.assertEqual(result, [{'n': 2500, 'port': 'L', 'degree': 1},
                                              {'n': 2500, 'port': 'R', 'degree': 1}])
                    self.assertLess(steps[0], 400, 'Port aggregation must not scan all source edges')
            finally:
                project.close()


if __name__ == '__main__':
    unittest.main()
