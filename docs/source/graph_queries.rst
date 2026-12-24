=====================
Graph queries (live)
=====================

:class:`~pss_export.graph_queries.GraphQueries` searches the reaction graph straight from Neo4j,
per request (no export file): for interactive tools such as the PSS Explorer and the SKM web API.
Same graph as the :doc:`reaction graph export <formats/networks>` (entities and reactions, one edge
per participant), with all the properties the database has (but internal and curation-only ones)
and the computed fields (``node_type``, ``display_label``, ``synonyms``, ``components``, ``role``,
form and location from the edge).

.. code-block:: python

   from neo4j import GraphDatabase
   from pss_export.graph_queries import GraphQueries

   driver = GraphDatabase.driver("bolt://localhost:7687", auth=("neo4j", ""))   # the caller's driver (a pool)
   queries = GraphQueries(driver, access='public')       # or 'restricted' (all live reactions)

   queries.neighbourhood(['WRKY33[fc00166]'])             # one step, then whole reactions
   queries.neighbourhood(['ABA'], directed=True)          # along the edges (inputs: metabolites only)
   queries.paths(['ABA', 'MeJA'], directed=False)         # all shortest paths of each pair (max 20 nodes, one query)
   queries.expand('rx00160')                              # a reaction and its participants
   queries.subgraph([...]); queries.nodes([...])          # the nodes found, with or without their edges
   queries.autocomplete('at2g38470', limit=50)            # names, synonyms, gene ids, fc ids, links, text

Each search returns ``{"nodes": [...], "edges": [...], "query": [ids found], "missing": [ids not
found], "truncated": bool}``. Ids are entity names and reaction ids. Edges run in the database's
direction (input or modifier -> reaction -> output) with ``source``, ``target``, ``edge_type``,
``reaction_id``, ``role``, ``form``, ``location``, ``location_putative``, ``organ``,
``organ_putative``, ``identifiers``. Options: ``timeout`` (seconds per query, default 10),
``max_nodes`` (default 1000: larger results are cut, ``truncated`` true, query nodes kept),
``database``.

Access ``public`` uses the rule of the public downloads (a source that isn't
``other:``/``invented:``), computed live; entities are in the graph if they take part in a
reaction of it.
