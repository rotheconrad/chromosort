"""Observed undirected supported-link topology, without biological labels."""
from collections import deque


def port_fields(left, right):
    """Summarize unique physical neighbor endpoints, not L-record incidences.

    Exactly one free end is a topological terminal. An isolated segment has
    both ends free and is deliberately not classified as a terminal.
    """
    return {'left_degree': left, 'right_degree': right, 'unique_degree': left + right,
            'free_ends': [side for side, count in (('L', left), ('R', right)) if count == 0],
            'topology_terminal': (left == 0) != (right == 0),
            'topology_junction': left > 1 or right > 1}


def physical_ports(graph, selected):
    """Return selected segments' port degrees using all supported source links."""
    ports = {key: {'L': set(), 'R': set()} for key in selected}
    for edge in graph['links']:
        a, b = edge['from'], edge['to']
        ap = 'R' if edge['from_orient'] == '+' else 'L'
        bp = 'L' if edge['to_orient'] == '+' else 'R'
        if a in ports:
            ports[a][ap].add((b, bp))
        if b in ports:
            ports[b][bp].add((a, ap))
    return {key: port_fields(len(ends['L']), len(ends['R'])) for key, ends in ports.items()}


def inventory(graph):
    adjacency = {key: [] for key in graph['segments']}
    for edge in graph['links']:
        adjacency[edge['from']].append(edge['to'])
        adjacency[edge['to']].append(edge['from'])
    assigned, components = {}, []
    for index, seed in enumerate(graph['segments'], 1):
        if seed in assigned:
            continue
        identifier, queue = 'component_' + str(index), deque([seed])
        assigned[seed] = identifier
        item = {'id': identifier, 'seed': seed, 'node_count': 0, 'edge_count': 0,
                'total_bases': 0, 'tip_count': 0, 'branch_count': 0, 'unknown_length_count': 0}
        while queue:
            key = queue.popleft()
            segment, neighbors = graph['segments'][key], adjacency[key]
            item['node_count'] += 1
            item['edge_count'] += len(neighbors)
            item['total_bases'] += segment['length'] or 0
            item['unknown_length_count'] += segment['length'] is None
            item['tip_count'] += len(neighbors) == 1
            item['branch_count'] += len(neighbors) > 2
            for neighbor in neighbors:
                if neighbor not in assigned:
                    assigned[neighbor] = identifier
                    queue.append(neighbor)
        item['edge_count'] //= 2
        item['total_bases'] = str(item['total_bases'])
        components.append(item)
    return sorted(components, key=lambda c: (-c['node_count'], int(c['id'][10:]))), assigned, adjacency
