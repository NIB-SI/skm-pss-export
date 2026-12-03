'''
The PSS Explorer's search algorithms before graph_queries (pss_viz services/web/utils.py, 2026-11), on a
networkx graph of the reaction graph JSON: kept only to check that graph_queries finds the same nodes and
edges (test_graph_queries.py).

One deliberate difference: the Explorer's nx.DiGraph kept one edge per (source, target), the last one, so a
gene that activates its own transcription (ACTIVATES and a SUBSTRATE gene edge into the same reaction) lost
its ACTIVATES edge in directed searches (the SUBSTRATE edge is dropped there). graph_queries keeps every
edge; so does this copy (a MultiDiGraph).
'''
import itertools

import networkx as nx


def graph_from_reaction_graph_json(data):
    g = nx.MultiDiGraph()
    for node in data['nodes']:
        g.add_node(node['id'], node_type=node['node_type'])
    for edge in data['edges']:
        g.add_edge(edge['source'], edge['target'], label=edge['edge_type'], form=edge['form'])
    return g


def is_reaction(g, n):
    return g.nodes[n].get('node_type') == 'reaction'


def directed_graph(g):
    g = nx.MultiDiGraph(g)
    g.remove_edges_from([(u, v, k) for u, v, k, d in g.edges(keys=True, data=True)
                         if d['label'] in ('SUBSTRATE', 'TRANSLOCATE_FROM') and d['form'] != 'metabolite'])
    return g


def neighbourhood(g, nodes, k=1, ignore_direction=True):
    nodes = [n for n in nodes if n in g.nodes]
    searchable = nx.Graph(g) if ignore_direction else directed_graph(g)
    found, frontier = set(nodes), nodes
    for _ in range(k):
        neighbours = set(itertools.chain.from_iterable(searchable.neighbors(n) for n in frontier))
        if not neighbours:
            break
        found |= neighbours
        frontier = neighbours
    return found


def reaction_expansion(g, nodes):
    return neighbourhood(g, [n for n in nodes if is_reaction(g, n)], k=1, ignore_direction=True)


def shortest_paths(g, query, ignore_direction=True):
    searchable = nx.Graph(g) if ignore_direction else directed_graph(g)
    pairs = itertools.combinations(query, 2) if ignore_direction else itertools.permutations(query, 2)
    found = set()
    for fr, to in pairs:
        try:
            found |= {n for p in nx.all_shortest_paths(searchable, fr, to) for n in p}
        except nx.NetworkXNoPath:
            pass
    return found | set(query)


def extract_query(g, query, ignore_direction=True, search_type=None):
    ''' search_type 'neighbourhood' (the Explorer's "neighbourhood" checkbox) or None: one node's
    neighbourhood, or the paths between several '''
    if search_type is None:
        search_type = 'neighbourhood' if len(query) == 1 else 'paths'
    nodes = (neighbourhood(g, query, ignore_direction=ignore_direction) if search_type == 'neighbourhood'
             else shortest_paths(g, query, ignore_direction=ignore_direction))
    nodes |= reaction_expansion(g, nodes)
    return g.subgraph(nodes)


def expand_nodes(g, node):
    ''' the Explorer's expand: a reaction one step, an entity two steps (undirected), then reaction
    expansion '''
    nodes = neighbourhood(g, [node], k=1 if is_reaction(g, node) else 2)
    nodes |= reaction_expansion(g, nodes)
    return g.subgraph(nodes)
