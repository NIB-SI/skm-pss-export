========
Networks
========

The reaction graph, the interaction network and the gene network: tab-separated edge and node
files. The edge files are *extended SIF* (as in Pathway Commons): a header, and the first three
columns are ``source, interaction, target`` (``source, role, target`` in the reaction graph), so
they can be read as SIF or imported as a table (e.g. in Cytoscape). The networks keep every
collected reaction and participant (no :ref:`nodes to ignore <nodes-to-ignore>`). How each reaction
type projects into them is shown in the :doc:`projection document <../projections>`. To analyse
them, see `skm-tools <https://nib-si.github.io/skm-tools>`_.


Reaction graph
==============

.. pss-format:: reaction-graph

Bipartite, entities and reactions (as in the database and the PSS Explorer), one edge per
participant, lossless (conditions and gene templates included). ``role`` is the participant's role
(substrate, product, interactor, template, modifier, stimulator, inhibitor, catalyst, transporter);
participant → reaction for inputs and modifiers, reaction → participant for products. The edges have
the participant's ``form``, ``location`` and ``organ`` (organ or tissue, e.g. ``leaf``; both with a
``…_putative`` flag for a curated ``putative:`` prefix) and ``identifiers`` (the participant's own
genes where curated, e.g. ``AT3G03990`` of a functional cluster). One node file with the entities
and the reactions.

Edge columns: :pss-columns:`pss_export.networks.network_api.REACTION_GRAPH_EDGE_COLUMNS`.

Node columns: :pss-columns:`pss_export.networks.network_api.REACTION_GRAPH_NODE_COLUMNS`, and the
gene columns (see `Node files`_).

Reaction graph (JSON)
---------------------

.. pss-format:: reaction-graph-json

Made with no species filter for the PSS Explorer, so with a ``<species>_homologues`` list per
species.


Interaction network
===================

.. pss-format:: interaction-network

Entity → entity influences through the reactions (an SBGN Activity Flow view). Nodes are entities
(location and form are edge attributes). ``interaction`` is ``positive-influence``,
``negative-influence`` or ``unknown-influence`` (with ``influence_sbo``: SBO:0000170, SBO:0000169,
SBO:0000168), ``reaction_sbo`` the reaction's SBO term (as in SBML: its result, e.g. activation),
``reaction_mechanism_sbo`` its mechanism's (e.g. phosphorylation). ``directed=False`` marks mutual
influences (binding partners), listed in both directions. Every edge (also in the reaction graph and
the gene network) has ``rank`` 0, CKN's rank for the best supported edges (CKN: 0 to 4).

Edge columns: :pss-columns:`pss_export.networks.network_api.INTERACTION_EDGE_COLUMNS`.

Node columns: :pss-columns:`pss_export.networks.network_api.ENTITY_NODE_COLUMNS`, and the gene
columns (see `Node files`_).


.. _interaction-rules:

Edges per reaction type
-----------------------

The edges each reaction type gives, from the reaction's participants (``From``) to others (``To``),
are the ``interaction_rules`` in :source:`pss_export/pss/pss_export_config.yaml`; *mutual* edges
(``directed=False``) are listed in both directions. On top of these: no self-loops between a
reaction's own inputs and outputs (so e.g. an inactive → active form of the same protein, or a
translocation without a transporter, gives no edge; autoregulation, a modifier on its own entity, is
kept), and of two edges from a reaction between the same pair, the one to the product. Condition
nodes are left out; reaction types without rules give no edges (with a warning). The
:doc:`projection document <../projections>` draws each case.

.. pss-interaction-rules::


Gene network
============

.. pss-format:: gene-network

The interaction network with functional clusters expanded into their genes in the species the export
is made for (from the clusters' homologue lists; all gene pairs, but for autoregulation each gene →
itself only). Needs a species. The same edge columns as the interaction network
(``source_entity`` / ``target_entity``: the gene's functional cluster; ``source_type`` /
``target_type``: the cluster's class). The node file has a row per gene, annotated only with its
functional cluster(s) (PSS has no gene-level annotations; ``species`` is filled for genes only), and
per other node (metabolites, complexes, …). A gene in functional clusters of different classes is an
error. Node columns: :pss-columns:`pss_export.networks.network_api.GENE_NODE_COLUMNS`.


Node files
==========

The node files have:

- ``node_type``: the node's class, its most specific database label (``PlantCoding``,
  ``Metabolite``, ``Complex``, …; ``reaction`` for the reaction graph's reactions; a gene in the
  gene network has the class of its functional clusters, ``PlantCoding`` or ``PlantNonCoding``, as
  the genes in CKN);
- ``display_label``: what to show, as in the database (the short name for functional clusters, the
  name for other nodes; functional clusters are named ``short_name[functional_cluster_id]``, e.g.
  ``WRKY33[fc00166]``);
- ``short_name`` and ``synonyms`` (the short name and the synonyms);
- ``components``: a complex's components as PSS entity names, not limited to the exported
  reactions, from the database's ``COMPONENT_OF`` edges: the substrates of the binding reactions
  that form the complex, never complexes themselves (a complex in a complex is listed as its
  components); ``component_cluster_ids``: the functional cluster ids of those that are clusters (in
  the gene network, clusters are expanded into genes, which carry the ``functional_cluster_id``);
- ``pathway`` (the main one) and ``all_pathways``;
- ``mapman``: the MapMan bins of a functional cluster's Arabidopsis genes (GoMapMan 2, MapMan4), as
  ``<bin code>_<full bin name>`` (also notes in SBML and TabularQual);
- the genes (entity node files: interaction network, reaction graph): a ``genes`` column with the
  genes in the species exported for, or with no species filter (``--species all``) a
  ``<species>_homologues`` column per species (see :ref:`species`).

The interaction and gene network edges have the reaction's ``evidence_sentence`` and
``experimental_techniques``.


Lists
=====

Lists are joined with ``|``, as in TAIR's files and GAF (names can contain commas, ``AHK2,3,4``,
and gene symbols ``;``, ``PIP1;3``). Names, synonyms and the other values that go into lists are
plain ASCII without ``|`` in the database (Greek letters spelled out, as in ChEBI:
``beta-carotene``), except complex names (``ABF1|IDD14``), which are never in a list; a value with
``|`` anyway is written with ``/`` instead, with a warning. In the gene network, a gene in several
functional clusters has one entry per cluster, in the same order, in ``display_label``,
``short_name``, ``pathway`` and ``functional_cluster_id`` (empty entries where a cluster has no
value), and all of the clusters' ``synonyms``, ``all_pathways`` and ``mapman``.
