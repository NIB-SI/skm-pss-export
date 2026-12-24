'''
Live queries on the PSS reaction graph: neighbourhoods, shortest paths and node search, straight from
Neo4j, for interactive tools (the PSS Explorer, a web API). The same graph as the reaction graph export
(networks.reaction_graph_nodes/edges): entities and reactions, one edge per participant, the reaction's
participant edges as in Neo4j, but with all the properties the database has (not only the export's
columns), computed per request instead of from a file. For example::

    from neo4j import GraphDatabase
    from pss_export.graph_queries import GraphQueries

    driver = GraphDatabase.driver("bolt://localhost:7687", auth=("neo4j", ""))
    queries = GraphQueries(driver, access='public')
    queries.neighbourhood(['WRKY33[fc00068]'])          # {"nodes": [...], "edges": [...], ...}
    queries.paths(['ABA', 'RD29'], directed=True)
    queries.autocomplete('wrky33')

The caller owns the driver (a web app shares its connection pool); each call is one or a few read
transactions with a timeout.

Graph (as the PSS Explorer has always searched it):

- nodes are entities (id: name) and reactions (id: reaction_id); edges are the six participant
  relationships (SUBSTRATE, TRANSLOCATE_FROM, ACTIVATES, INHIBITS into the reaction; PRODUCT,
  TRANSLOCATE_TO out of it);
- access 'public': only public reactions (a source that isn't other:/invented:, as the public downloads),
  and only entities that take part in one; 'restricted': all live reactions;
- directed searches follow the edges' direction, and an entity's SUBSTRATE/TRANSLOCATE_FROM edge counts
  only for a metabolite (a protein consumed by a reaction doesn't flow into it); undirected ones don't;
- every search ends with the reactions in the result expanded to all their participants, and returns the
  induced subgraph (all participant edges between the nodes found).
'''
from itertools import combinations, permutations

from neo4j import unit_of_work

from .entity_classes import Node, Reaction, Species
from .pss.collectors import INVENTED_REASON_ALLOWLIST
from .pss.pss_reaction_definitions import edge_types, participant_roles

ACCESS_LEVELS = ('public', 'restricted')

# the participant relationships, as a Cypher type list
PARTICIPANT_TYPES = '|'.join(edge_types.INPUTS + edge_types.MODIFIERS + edge_types.OUTPUTS)
# entity -> reaction edges that count in a directed search only for metabolites
METABOLITE_ONLY_INPUTS = ['SUBSTRATE', 'TRANSLOCATE_FROM']

# node and edge properties not returned: internal copies and curation records
HIDDEN_PROPERTIES = {'public', 'curator_notes', 'added_by', 'edited_by', 'creation_date', 'model_version',
                     'proposed_identifiers', 'sequence'}

# shortest paths: at most this many query nodes (paths of any length, as the Explorer always searched; the
# query timeout bounds the work)
MAX_PATH_QUERY_NODES = 20


class GraphQueries:
    ''' Queries on the reaction graph of one access level.

    Every method returns a graph::

        {"nodes": [...], "edges": [...], "query": [ids found], "missing": [ids not found],
         "truncated": bool}

    Nodes: all their database properties (but HIDDEN_PROPERTIES and _internal ones), with `id`,
    `node_type` (an entity's most specific label, or 'reaction'), `display_label`, `synonyms` (with the
    short name), `components` (a complex's) and `component_cluster_ids`. Edges: `source`, `target` (node
    ids, in the edge's direction), `edge_type`, `reaction_id`, `role` (substrate, product, catalyst, ...),
    `form`, `location`, `location_putative`, `organ`, `organ_putative`, `identifiers` (from the
    source_*/target_* properties), and any other edge properties.
    '''

    def __init__(self, driver, access='public', database=None, timeout=10, max_nodes=1000):
        if access not in ACCESS_LEVELS:
            raise ValueError(f"access must be one of {ACCESS_LEVELS}, not {access!r}")
        self.driver = driver
        self.access = access
        self.database = database
        self.timeout = timeout
        self.max_nodes = max_nodes

    # ------------------------------------------------------------------
    # Cypher building blocks
    # ------------------------------------------------------------------

    def visible(self, r='r'):
        ''' Cypher condition: the reaction `r` is in this access level's graph '''
        if self.access == 'restricted':
            return 'true'
        return (f"(any(link IN coalesce({r}.external_links, []) WHERE NOT (link STARTS WITH 'other:' "
                f"OR link STARTS WITH 'invented:')) OR any(link IN coalesce({r}.external_links, []) "
                f"WHERE link IN $allowlist))")

    def _match_ids(self, n='n', parameter='ids'):
        ''' Cypher: match the nodes of the ids in $parameter that are in the graph (an entity with a visible
        reaction, a visible reaction) '''
        return f'''
            MATCH ({n})
            WHERE ({n}:Reaction AND {n}.reaction_id IN ${parameter} AND {self.visible(n)})
               OR (NOT {n}:ReactionClass AND {n}.name IN ${parameter}
                   AND EXISTS {{ MATCH ({n})-[:{PARTICIPANT_TYPES}]-(r:Reaction) WHERE {self.visible()} }})
        '''

    @staticmethod
    def _id(n='n'):
        return f"CASE WHEN {n}:Reaction THEN {n}.reaction_id ELSE {n}.name END"

    def _edge_rule(self, rel='e'):
        ''' Cypher condition for a directed search: an input edge counts only for a metabolite '''
        types = ', '.join(f"'{t}'" for t in METABOLITE_ONLY_INPUTS)
        return f"(NOT type({rel}) IN [{types}] OR {rel}.source_form = 'metabolite')"

    def _read(self, cypher, **parameters):
        @unit_of_work(timeout=self.timeout)
        def work(tx):
            return tx.run(cypher, allowlist=INVENTED_REASON_ALLOWLIST, **parameters).data()
        with self.driver.session(database=self.database) as session:
            return session.execute_read(work)

    # ------------------------------------------------------------------
    # Searches
    # ------------------------------------------------------------------

    def find(self, ids):
        ''' The ids (entity names, reaction ids) that are in the graph '''
        rows = self._read(f"{self._match_ids()} RETURN {self._id()} AS id", ids=list(ids))
        return {row['id'] for row in rows}

    def neighbourhood(self, ids, directed=False):
        ''' The nodes and their neighbours (one step; directed: along the edges, metabolite inputs only),
        then the reactions among them with all their participants '''
        found = self.find(ids)
        if directed:
            step = f"MATCH (n)-[e:{PARTICIPANT_TYPES}]->(m) WHERE {self._edge_rule('e')}"
        else:
            step = f"MATCH (n)-[:{PARTICIPANT_TYPES}]-(m) WHERE true"
        rows = self._read(f'''
            {self._match_ids()}
            {step}
              AND (NOT m:Reaction OR {self.visible('m')})
            RETURN DISTINCT {self._id('m')} AS id''', ids=list(found))
        return self._expanded(found | {row['id'] for row in rows}, found, ids)

    def paths(self, ids, directed=False):
        ''' All shortest paths between the nodes (each pair; directed: both ways, along the edges, metabolite
        inputs only), then the reactions on them with all their participants. One query for all pairs, so the
        timeout bounds the whole search. '''
        ids = list(dict.fromkeys(ids))
        if len(ids) > MAX_PATH_QUERY_NODES:
            raise ValueError(f"at most {MAX_PATH_QUERY_NODES} nodes for paths")
        found = self.find(ids)
        pairs = [list(pair) for pair in (permutations if directed else combinations)(sorted(found), 2)]
        nodes = set(found)
        if pairs:
            arrow = '->' if directed else '-'
            rule = f"AND all(e IN relationships(p) WHERE {self._edge_rule('e')})" if directed else ''
            rows = self._read(f'''
                {self._match_ids()}
                WITH collect({{id: {self._id()}, node: n}}) AS found
                UNWIND $pairs AS pair
                WITH [f IN found WHERE f.id = pair[0]][0].node AS a, [f IN found WHERE f.id = pair[1]][0].node AS b
                MATCH p = allShortestPaths((a)-[:{PARTICIPANT_TYPES}*]{arrow}(b))
                WHERE all(x IN nodes(p) WHERE NOT x:Reaction OR {self.visible('x')}) {rule}
                UNWIND nodes(p) AS x
                RETURN DISTINCT {self._id('x')} AS id''', ids=sorted(found), pairs=pairs)
            nodes |= {row['id'] for row in rows}
        return self._expanded(nodes, found, ids)

    def expand(self, node_id):
        ''' A reaction with its participants, or an entity with its reactions and their participants (the
        undirected neighbourhood) '''
        return self.neighbourhood([node_id])

    def subgraph(self, ids):
        ''' The nodes found among the ids, and the edges between them '''
        found = self.find(ids)
        return self.graph(found, found, ids)

    def nodes(self, ids):
        ''' The nodes found among the ids, without edges '''
        found = self.find(ids)
        return {'nodes': self._node_rows(found), 'edges': [], 'query': sorted(found),
                'missing': sorted(set(ids) - found), 'truncated': False}

    def autocomplete(self, text, limit=50):
        ''' Nodes whose name, short name, synonyms, gene ids, functional cluster id, links, description or
        evidence contain the text (case-insensitive): exact and prefix matches of the name first. Rows with
        `id`, `node_type`, `display_label`, `short_name`, `synonyms`, `functional_cluster_id`,
        `description`, `evidence_sentence`, `external_links`, `reaction_type` and `matched_genes`. '''
        text = (text or '').strip().lower()
        if not text:
            return []
        rows = self._read(f'''
            MATCH (n)
            WHERE (n:Reaction AND {self.visible('n')})
               OR (NOT n:ReactionClass
                   AND EXISTS {{ MATCH (n)-[:{PARTICIPANT_TYPES}]-(r:Reaction) WHERE {self.visible()} }})
            WITH n, {self._id()} AS id,
                 [g IN coalesce(n.all_homologues, []) WHERE toLower(g) CONTAINS $text] AS genes
            WITH n, id, genes,
                 [x IN [id, n.short_name, n.display_label, n.functional_cluster_id] + coalesce(n.synonyms, [])
                  WHERE x IS NOT NULL | toLower(x)] AS names
            WHERE any(x IN names WHERE x CONTAINS $text) OR size(genes) > 0
               OR toLower(coalesce(n.description, '')) CONTAINS $text
               OR toLower(coalesce(n.evidence_sentence, '')) CONTAINS $text
               OR any(link IN coalesce(n.external_links, []) WHERE toLower(link) CONTAINS $text)
            WITH n, id, genes,
                 CASE WHEN $text IN names THEN 0
                      WHEN any(x IN names WHERE x STARTS WITH $text) THEN 1
                      WHEN any(g IN genes WHERE toLower(g) = $text) THEN 0
                      ELSE 2 END AS rank
            RETURN id, labels(n) AS labels, properties(n) AS properties, genes AS matched_genes
            ORDER BY rank, toLower(id)
            LIMIT $limit''', text=text, limit=int(limit))
        out = []
        for row in rows:
            node = self._node(row['id'], row['labels'], row['properties'])
            out.append({key: node.get(key) for key in (
                'id', 'node_type', 'display_label', 'short_name', 'synonyms', 'functional_cluster_id',
                'description', 'evidence_sentence', 'external_links', 'reaction_type')}
                | {'matched_genes': row['matched_genes']})
        return out

    # ------------------------------------------------------------------
    # The result graph
    # ------------------------------------------------------------------

    def _expanded(self, nodes, found, asked):
        ''' Add all participants of the reactions among the nodes, then the induced subgraph '''
        rows = self._read(f'''
            MATCH (r:Reaction)-[:{PARTICIPANT_TYPES}]-(m)
            WHERE r.reaction_id IN $ids AND {self.visible()}
            RETURN DISTINCT m.name AS id''', ids=list(nodes))
        return self.graph(nodes | {row['id'] for row in rows}, found, asked)

    def graph(self, nodes, found, asked):
        ''' The nodes and the participant edges between them (of visible reactions), capped at max_nodes (the
        query nodes kept) '''
        nodes = set(nodes)
        truncated = len(nodes) > self.max_nodes
        if truncated:
            rest = sorted(nodes - set(found))[:max(self.max_nodes - len(found), 0)]
            nodes = set(found) | set(rest)
        return {'nodes': self._node_rows(nodes), 'edges': self._edge_rows(nodes), 'query': sorted(found),
                'missing': sorted(set(asked) - set(found)), 'truncated': truncated}

    def _node_rows(self, ids):
        if not ids:
            return []
        rows = self._read(f'''
            {self._match_ids()}
            RETURN {self._id()} AS id, labels(n) AS labels, properties(n) AS properties,
                   [(x)-[:COMPONENT_OF]->(n) | [x.name, x.functional_cluster_id,
                    'FunctionalCluster' IN labels(x) AND NOT 'PlantAbstract' IN labels(x)]] AS components
            ORDER BY id''', ids=list(ids))
        return [self._node(row['id'], row['labels'], row['properties'], row['components']) for row in rows]

    @staticmethod
    def _node(node_id, labels, properties, components=()):
        props = {k: v for k, v in properties.items() if not k.startswith('_') and k not in HIDDEN_PROPERTIES}
        if 'Reaction' in labels:
            return {**props, 'id': node_id, 'node_type': 'reaction', 'display_label': node_id}
        node = Node(node_id, labels=labels, short_name=props.get('short_name'),
                    display_label=props.get('display_label'), synonyms=props.get('synonyms'))
        components = sorted(components or [])
        return {**props, 'id': node_id, 'node_type': node.type, 'display_label': node.display_label,
                'synonyms': node.synonyms,
                'components': [name for name, _, _ in components],
                'component_cluster_ids': [fc for _, fc, gene_cluster in components if gene_cluster]}

    def _edge_rows(self, ids):
        if not ids:
            return []
        rows = self._read(f'''
            MATCH (r:Reaction)-[e:{PARTICIPANT_TYPES}]-(m)
            WHERE r.reaction_id IN $ids AND m.name IN $ids AND {self.visible()}
            RETURN r.reaction_id AS reaction_id, r.reaction_type AS reaction_type, type(e) AS edge_type,
                   m.name AS name, properties(e) AS properties
            ORDER BY reaction_id, edge_type, name''', ids=list(ids))
        return [self._edge(**row) for row in rows]

    @staticmethod
    def _edge(reaction_id, reaction_type, edge_type, name, properties):
        output = edge_type in edge_types.OUTPUTS
        key = 'target' if output else 'source'
        participant = Species(name, properties.get(f'{key}_form'), properties.get(f'{key}_location'),
                              properties.get(f'{key}_organ'), properties.get(f'{key}_identifiers'))
        participant.edge_type = edge_type
        reaction = Reaction(reaction_id, reaction_type, {})
        others = {k: v for k, v in properties.items()
                  if not k.startswith(('source_', 'target_', '_')) and k not in HIDDEN_PROPERTIES}
        return {**others,
                'source': reaction_id if output else name, 'target': name if output else reaction_id,
                'edge_type': edge_type, 'reaction_id': reaction_id,
                'role': participant_roles.of(reaction, participant),
                'form': participant.form, 'location': participant.location,
                'location_putative': participant.location_putative, 'organ': participant.organ,
                'organ_putative': participant.organ_putative, 'identifiers': participant.identifiers}
