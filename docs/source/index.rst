==========
pss-export
==========

Export models and networks from the Plant Stress Signalling (PSS) knowledge graph of the
`Stress Knowledge Map <https://skm.nib.si>`_ (SKM) to various file formats.

| **Homepage:** https://github.com/NIB-SI/skm-pss-export
| **Documentation:** https://nib-si.github.io/skm-pss-export
| **License:** MIT

Overview
--------

PSS (Plant Stress Signalling) is a highly curated, detailed mechanistic model of plant stress
signalling, mostly compiled from targeted biochemical studies in the literature, stored as a
Neo4j knowledge graph behind the SKM web app. pss-export collects its reactions (with filters:
access level, species, nodes left out of the models) and writes them as:

- **Models:** :doc:`SBML <formats/sbml>`, :doc:`TabularQual <formats/tabularqual>`, :doc:`BoolNet <formats/boolnet>` and :doc:`SBGN-ML <formats/sbgn>`
  (also for the Newt editor), optionally with :ref:`model fixes <model-fixes>`
- **Networks:** the :doc:`reaction graph, interaction network and gene networks
  <formats/networks>`, as extended SIF (and the reaction graph as JSON, for the PSS Explorer)
- **Data discovery:** the :doc:`FAIDARE <formats/faidare>` file

The SKM web app makes all of its PSS downloads with pss-export.

.. figure:: ../pss-export-overview.svg
   :alt: How pss-export works: collect reactions from PSS (with filters), then write the networks
         (reaction graph, interaction and gene networks, FAIDARE) or the models (SBML,
         TabularQual, BoolNet, SBGN-ML), optionally with model fixes
   :width: 100%

   How pss-export works (figure source: :source:`docs/make_overview_svg.py`).


.. toctree::
   :maxdepth: 1
   :caption: Manual and guides

   installation
   python
   cli
   model_fixes
   annotations
   graph_queries
   projections
   development

.. toctree::
   :maxdepth: 1
   :caption: Formats

   formats/sbml
   formats/tabularqual
   formats/boolnet
   formats/sbgn
   formats/networks
   formats/faidare

.. toctree::
   :maxdepth: 1
   :caption: Reference

   API reference <autoapi/index>
   Changelog <https://github.com/NIB-SI/skm-pss-export/blob/main/CHANGELOG.md>


Related projects
================

- `Stress Knowledge Map (SKM) <https://skm.nib.si>`_: the web interface for the knowledge graphs
- `skm-tools <https://nib-si.github.io/skm-tools>`_: analysis of the PSS networks (and CKN) with networkx
- `BoolDog <https://nib-si.github.io/BoolDog/>`_: Boolean modelling, e.g. of the TabularQual and BoolNet models
- `skm-neo4j <https://github.com/NIB-SI/skm-neo4j>`_: PSS database snapshots


Citation
========

If you use pss-export (or SKM) in your work, please cite:

   Bleker C, Ramšak Ž, Bittner A, Podpečan V, Zagorščak M, Wurzinger B, Baebler Š, Petek M,
   Križnik M, van Dieren A, Gruber J, Afjehi-Sadat L, Weckwerth W, Županič A, Teige M,
   Vothknecht UC, Gruden K (2024).
   *Stress Knowledge Map: A knowledge graph resource for systems biology analysis of plant
   stress responses*. Plant Communications.
   https://doi.org/10.1016/j.xplc.2024.100920


Indices
=======

* :ref:`genindex`
* :ref:`modindex`
