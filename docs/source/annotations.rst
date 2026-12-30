==================================
External links and annotations
==================================

PSS external links are identifiers.org CURIEs, in the case each database requires (e.g.
``CHEBI:15653``, ``pubmed:29934298``, ``biocyc:META:CPD-728``, ``kegg:C04785``). The exports use
them as they are: the annotations (SBML CV terms, TabularQual, SBGN-ML) are
``https://identifiers.org/<CURIE>``, with the qualifiers in
:source:`pss_export/annotations/annotation_registry.yaml`; databases without an identifiers.org
namespace have their own URL there (``aracyc``: PMN), the same in every format (TabularQual, which takes
CURIEs, gets that URL in their place). ``skm:`` (reactions and functional clusters)
is an identifiers.org namespace too. PSS-internal links (``invented:``, ``other:``,
``conceptual:``) are no annotations.

For Arabidopsis (``ath`` among the species exported for), the genes of a functional cluster from
its homologue list are added as ``tair.name:`` links (see :ref:`species`).


Qualifiers
==========

The qualifiers are biological (``bqbiol``), in every format. Per database, and per kind of id:

- the entity or reaction itself: ``is`` (e.g. ``CHEBI:``, ``uniprot:``, ``skm:``);
- a class or a family it belongs to: ``isVersionOf`` (e.g. ``kegg:`` compounds, orthologs and
  reactions, ``biocyc:``, ``ec-code:``, ``GO:``);
- a pathway it is part of: ``isPartOf`` (KEGG maps such as ``kegg:map00908`` or ``kegg:ath04075``,
  BioCyc and AraCyc pathways such as ``aracyc:PWY-4203``);
- a paper: ``isDescribedBy`` (``doi:``, ``pubmed:``, ``pmc:``).

Some depend on the context:

- **Genes**: the genes of a functional cluster (``tair.name:``) are versions of it
  (``hasVersion``) when it has several, and ``is`` when it has one. The cluster itself
  (``skm:fc…``) is ``is``.
- **Complexes**: a complex has its components' identities as parts (``hasPart``: their
  ``skm:fc…``, ``CHEBI:``, … links, from the database's ``COMPONENT_OF`` edges), next to its own
  links.
- **Rules** (TabularQual transitions): a rule made from several reactions has them as parts
  (``hasPart skm:rx…``); from one reaction, ``is``. The reactions' other links are the rule's too.
- **Reactions added by the model fixes** have no ``skm:`` link (they are not in PSS), but a note
  (see :doc:`model_fixes`).

- **Models**: the taxa of the species exported for (``taxonomy:3702`` for Arabidopsis; every
  species without a species filter): SBML ``hasTaxon``, TabularQual's model ``Taxon``. The NCBI
  Taxonomy ids are in :source:`pss_export/pss/pss_schema_config.yaml`.

Ids a database doesn't accept (by identifiers.org's pattern, e.g. for ``skm:``) are skipped with a
warning.
