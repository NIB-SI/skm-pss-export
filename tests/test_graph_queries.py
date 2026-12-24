'''
graph_queries against a running Neo4j with PSS (MY_NEO4J_URI, ...; skipped without one):
- the same nodes and edges as the PSS Explorer's former networkx search (tests/legacy_explorer.py) on the
  reaction graph JSON of the same database, for sampled nodes, pairs and groups (neighbourhood, paths,
  expand), undirected and directed, public and restricted;
- restricted reactions only for access 'restricted'.
'''
import json
import os
import random

import pytest
from neo4j import GraphDatabase

from pss_export import PSSAdapter
from pss_export.graph_queries import MAX_PATH_QUERY_NODES, GraphQueries
import legacy_explorer as legacy

URI = os.getenv("MY_NEO4J_URI", "bolt://localhost:7687")
AUTH = (os.getenv("MY_NEO4J_USER", "neo4j"), os.getenv("MY_NEO4J_PASSWORD", "password"))
SAMPLE = int(os.getenv("GRAPH_QUERIES_SAMPLE", "60"))


@pytest.fixture(scope='module')
def driver():
    driver = GraphDatabase.driver(URI, auth=AUTH)
    try:
        driver.verify_connectivity()
    except Exception as e:
        pytest.skip(f"no Neo4j at {URI}: {e}")
    yield driver
    driver.close()


@pytest.fixture(scope='module', params=['public', 'restricted'])
def setup(request, driver, tmp_path_factory):
    ''' the legacy graph from the reaction graph export, and the queries, of one access level '''
    access = request.param
    adapter = PSSAdapter(neo4j_uri=URI, neo4j_user=AUTH[0], neo4j_password=AUTH[1])
    adapter.collect_reactions(access=access, species=None, nodes_to_ignore=None)
    path = tmp_path_factory.mktemp(access) / 'graph.json'
    adapter.create_reaction_graph_json(path)
    data = json.loads(path.read_text())
    return access, legacy.graph_from_reaction_graph_json(data), GraphQueries(driver, access=access)


def node_and_edge_sets(result):
    nodes = {n['id'] for n in result['nodes']}
    # compare the (source, target) pairs (several edge types can join the same two nodes)
    edges = {(e['source'], e['target']) for e in result['edges']}
    return nodes, edges


def legacy_sets(g):
    return set(g.nodes), {(u, v) for u, v, *_ in g.edges}


def sample(population, k, seed):
    population = sorted(population)
    return random.Random(seed).sample(population, min(k, len(population)))


@pytest.mark.parametrize('directed', [False, True])
def test_neighbourhood_as_before(setup, directed):
    access, g, queries = setup
    for node in sample(g.nodes, SAMPLE, seed=1):
        expected = legacy_sets(legacy.extract_query(g, [node], ignore_direction=not directed))
        assert node_and_edge_sets(queries.neighbourhood([node], directed=directed)) == expected, (access, node)


@pytest.mark.parametrize('directed', [False, True])
def test_paths_as_before(setup, directed):
    access, g, queries = setup
    entities = [n for n in g.nodes if not legacy.is_reaction(g, n)]
    rng = random.Random(2)
    for _ in range(SAMPLE // 2):
        pair = rng.sample(sorted(entities), 2)
        expected = legacy_sets(legacy.extract_query(g, pair, ignore_direction=not directed))
        assert node_and_edge_sets(queries.paths(pair, directed=directed)) == expected, (access, pair)


@pytest.mark.parametrize('directed', [False, True])
def test_neighbourhood_of_several_as_before(setup, directed):
    ''' the Explorer's "neighbourhood" option with several query nodes '''
    access, g, queries = setup
    rng = random.Random(3)
    for _ in range(SAMPLE // 2):
        query = rng.sample(sorted(g.nodes), rng.randint(2, 5))
        expected = legacy_sets(legacy.extract_query(g, query, ignore_direction=not directed,
                                                    search_type='neighbourhood'))
        assert node_and_edge_sets(queries.neighbourhood(query, directed=directed)) == expected, (access, query)


@pytest.mark.parametrize('directed', [False, True])
def test_paths_between_several_as_before(setup, directed):
    ''' paths between 3 to 5 nodes, entities and reactions '''
    access, g, queries = setup
    rng = random.Random(4)
    for _ in range(SAMPLE // 4):
        query = rng.sample(sorted(g.nodes), rng.randint(3, 5))
        expected = legacy_sets(legacy.extract_query(g, query, ignore_direction=not directed))
        assert node_and_edge_sets(queries.paths(query, directed=directed)) == expected, (access, query)


def test_expand_as_before(setup):
    access, g, queries = setup
    for node in sample(g.nodes, SAMPLE, seed=5):
        expected = legacy_sets(legacy.expand_nodes(g, node))
        assert node_and_edge_sets(queries.expand(node)) == expected, (access, node)


def test_same_graph(setup):
    ''' every node of the export is found, and nothing else '''
    access, g, queries = setup
    assert queries.find(list(g.nodes)) == set(g.nodes)


def test_restricted_only_for_restricted(driver):
    public, restricted = GraphQueries(driver, 'public'), GraphQueries(driver, 'restricted')
    hidden = restricted.find(['rx00178']) - public.find(['rx00178'])
    if not hidden:
        pytest.skip('rx00178 is not restricted in this database')
    assert public.neighbourhood(['rx00178'])['missing'] == ['rx00178']
    assert not any(n['id'] == 'rx00178' for n in public.autocomplete('rx00178'))
    assert any(n['id'] == 'rx00178' for n in restricted.autocomplete('rx00178'))


def test_rows(driver):
    queries = GraphQueries(driver, 'public')
    result = queries.neighbourhood(['ABA'])
    node = next(n for n in result['nodes'] if n['id'] == 'ABA')
    assert node['node_type'] == 'Metabolite' and node['display_label'] and 'curator_notes' not in node
    edge = result['edges'][0]
    assert {'source', 'target', 'edge_type', 'reaction_id', 'role', 'form', 'location'} <= set(edge)
    assert not any(k.startswith(('source_', 'target_')) for k in edge)


def test_limits(driver):
    queries = GraphQueries(driver, 'public', max_nodes=5)
    result = queries.neighbourhood(['ABA'])
    assert result['truncated'] and len(result['nodes']) <= 5 and 'ABA' in result['query']
    with pytest.raises(ValueError):
        queries.paths([f'x{i}' for i in range(MAX_PATH_QUERY_NODES + 1)])
    with pytest.raises(ValueError):
        GraphQueries(driver, 'everyone')
