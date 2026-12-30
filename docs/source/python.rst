============
Python usage
============

The package handles the database connection itself: it connects only while collecting data, and
closes the connection afterwards.

.. code-block:: python

   from pss_export import PSSAdapter

   # connection settings as arguments, or from the environment / .env
   adapter = PSSAdapter(neo4j_uri="bolt://localhost:7687",
                        neo4j_user="neo4j",
                        neo4j_password="password",
                        # optional model metadata, written into the exports
                        model_name="PSS", model_version="v3.0.0",
                        creator=["familyName | givenName | organization | email"])

   adapter.collect_reactions(access="public")   # connects, queries, closes
   adapter.create_sbml(filename="output.sbml")
   adapter.create_tabularqual(filename="output.xlsx")

See :class:`~pss_export.pss.pss_adapter.PSSAdapter` for all the options, and :ref:`connection`
for the connection settings.


Formats
=======

The formats pss-export makes, with their titles and descriptions (Markdown), files and options,
are in :data:`pss_export.formats.FORMATS` (``pss-export formats`` lists them). Any of them can be
written by its key, with :meth:`~pss_export.pss.pss_adapter.PSSAdapter.export`:

.. code-block:: python

   adapter.collect_reactions(access="public", species="stu")
   adapter.export("gene-network", edges_file="edges.tsv", nodes_file="nodes.tsv")

The keys: ``sbml``, ``tabularqual``, ``sbgn``, ``sbgn-newt``, ``boolnet``, ``reaction-graph``,
``reaction-graph-json``, ``interaction-network``, ``gene-network``, ``faidare``. Each format has a
page in this documentation (see the menu).


.. _species:

Species
=======

Every export is for a species: ``collect_reactions(species=...)`` / ``--species``, one of ath
(default), stu, sly, mdo, vvi, ppe, pavi, pcer, pdul, parm, pcox, psib, osa, nta (``species`` in
:source:`pss_export/pss/pss_schema_config.yaml`). Only the reactions whose gene clusters
(functional clusters of homologues), including those among the components of their complexes, all
have genes in that species (in the clusters' homologue lists) are exported; reactions without them
always are. Abstract clusters (``PlantAbstract``, no genes) don't decide, like metabolites: they are
in a species when their reactions are (their ``species`` property isn't kept up to date), and stay
named nodes in the gene network. The Arabidopsis gene annotations from the homologue lists
(``tair.name:``) are only added for ath (curated TAIR links of a node are always kept); the gene
network is in that species. ``species=None`` (``--species all``): no species filter, for all
exports except the gene network.

Several species (``collect_reactions(species=['ath', 'stu'])`` / ``--species ath,stu``), with
``species_match`` / ``--species-match``:

- ``any`` (default): the reactions of any of them, whose gene clusters all have genes in one of the
  species: the reactions of the single-species exports together (Arabidopsis or potato).
- ``all``: the reactions of all of them, whose gene clusters all have genes in each species
  (Arabidopsis and potato).

A reaction whose clusters only have genes in different species (one only in ath, another only in
stu) is in neither. The node files of the networks then have a ``<code>_homologues`` column per
species (``ath_homologues``, ``stu_homologues``) instead of ``genes``; TAIR annotations are added
when ath is among them. Not for the gene network (one species). ``PSSAdapter.species`` is the
tuple of codes collected for (``('ath',)``), or None.


.. _nodes-to-ignore:

Nodes left out of the models
============================

``nodes_to_ignore`` in :source:`pss_export/pss/pss_export_config.yaml` lists nodes (by name;
functional clusters by their stable name ``short_name[functional_cluster_id]``) that only the
**models** leave out: SBML, TabularQual, BoolNet, SBGN and the model fixes. Their edges are left
out, and so is a reaction left without substrates or products
(:attr:`~pss_export.pss.pss_adapter.PSSAdapter.model_reaction_ids`). The networks (reaction graph,
interaction network, gene network) keep every collected reaction and participant. Otherwise the
ignored nodes are as if they weren't there: they don't select a reaction for a pathway, or leave it
out of a species (also as components of complexes). ``collect_reactions(nodes_to_ignore=...)``
takes another list, or ``None`` for none. On the command line (the model commands ``to-sbml``,
``to-tabularqual``, ``to-boolnet``, ``to-sbgn``), repeat ``--nodes-to-ignore`` for each node (names
can contain commas), or give ``--nodes-to-ignore none``:

.. code-block:: bash

   pss-export to-sbml model.xml --nodes-to-ignore "AHK2,3,4" --nodes-to-ignore ABA
   pss-export to-sbml model.xml --nodes-to-ignore none


Model fixes
===========

The models also come "with model fixes", which connect the parts PSS leaves disconnected:

.. code-block:: python

   adapter.collect_reactions(access="public")
   adapter.export("sbml", filename="model.xml")                                    # exactly PSS
   adapter.export("sbml", filename="model-with-model-fixes.xml", model_fixes=True)  # connected

See :doc:`model_fixes`.


.. _export-to-folder:

Several formats in one call
===========================

:func:`~pss_export.folder.export_to_folder` collects a selection and writes formats of it into a folder,
under the file names of the SKM web app's downloads (``<format>/<file>.<ext>``, the "with model fixes"
variant as ``<format>/<file>-with-model-fixes.<ext>``, the gene network in a folder per species). As for the
web app's downloads, the networks keep every node (:ref:`nodes-to-ignore` is for the models only).

.. code-block:: python

   from pss_export import export_to_folder

   # the model of a reaction selection, for Arabidopsis (its genes annotated), with model fixes
   export_to_folder("pss/selection", ["tabularqual"], reactions=["rx00474", "rx00569"], species="ath",
                    model_fixes=True, note="curation of 2026-12 not yet confirmed")
   # the interaction network of all public reactions
   export_to_folder("pss/all", ["interaction-network"])

``model_fixes=(False, True)`` writes both variants of the models. It returns the paths written, by format.

.. _provenance:

Where the files come from: an `RO-Crate <https://www.researchobject.org/ro-crate/>`_ (schema.org JSON-LD,
``ro-crate-metadata.json`` in the folder, made with :func:`~pss_export.folder.write_crate`):

- the folder: the model's name, version (``model_version``) and description, the ``note`` (e.g. that the
  database holds curation not yet confirmed; ``disambiguatingDescription``), the license (CC BY-NC 4.0), the
  export time;
- each file: media type, size, sha256; a "with model fixes" file is based on its plain variant;
- the model fixes applied, as ``model-fixes.tsv`` (a row per fix: type, reaction added or changed, node, what
  changed), when a "with model fixes" file was written;
- an export run per collection the files were made from (``#export``, or ``#export-1``, ``#export-2``, ... with
  several: the models leave out the nodes to ignore, the networks don't): pss-export and its version, PSS, the
  selection (``PropertyValue`` entities ``access``, ``species``, ``species_match``, and ``reactions`` or
  ``pathways``: the ids asked for), and the files it made.

One call per folder: a later call into the same folder replaces the crate. ``crate=False`` writes none.
:func:`~pss_export.folder.write_crate` takes the collections and what each wrote, e.g. the main formats from one
collection and each species' gene network (:func:`~pss_export.folder.write_format`) from its own:

.. code-block:: python

   write_crate("pss/live", [(adapter, written), (adapter_ath, {"gene-network": paths_ath})], note="...")

``root`` (in ``write_crate`` and ``export_to_folder``) adds properties to the folder, e.g. who publishes it; a
dict with ``@id`` and more becomes an entity of its own, also within one (a publisher's ``contactPoint``). They replace pss-export's own (name, description,
version, license, date, note), not the list of files or the export runs:

.. code-block:: python

   export_to_folder("pss/release", formats, root={
       "publisher": {"@id": "https://ror.org/03s5t0r17", "@type": "Organization",
                     "name": "National Institute of Biology"},
       "keywords": ["plant stress", "signalling"]})

Which collection each format is made from is in the registry:
:meth:`~pss_export.formats.ExportFormat.collect_options` (the models leave out the nodes to ignore, the networks keep
every node; with ``nodes_to_ignore=None`` all formats share one collection). :func:`~pss_export.folder.write_format`
writes one format of an adapter's collection into the same layout, and :func:`~pss_export.folder.file_path` gives its
paths: the SKM web app makes its downloads with them.


Output and logging
==================

pss-export prints nothing: it reports what it does (progress at the ``INFO`` level, data it skips as
warnings) through :mod:`logging`, under the logger ``pss_export``. To see it:

.. code-block:: python

   import logging

   logging.basicConfig(level=logging.INFO)

The model fixing is quiet too: the fixes applied are in ``model_fixes_report`` and the RO-Crate's
``model-fixes.tsv``;
``quiet=False`` prints what it finds (see :doc:`model_fixes`). The ``pss-export`` command shows the log on
the standard error.
