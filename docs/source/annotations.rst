==================================
External links and annotations
==================================

PSS external links are identifiers.org CURIEs, in the case each database requires (e.g.
``CHEBI:15653``, ``pubmed:29934298``, ``biocyc:META:CPD-728``, ``kegg:C04785``). The exports use
them as they are: the annotations (SBML CV terms, TabularQual, SBGN-ML) are
``https://identifiers.org/<CURIE>``, with the qualifiers in
:source:`pss_export/annotations/annotation_registry.yaml`; databases without an identifiers.org
namespace have their own URL there (``aracyc``: PMN). ``skm:`` (reactions and functional clusters)
is an identifiers.org namespace too. PSS-internal links (``invented:``, ``other:``,
``conceptual:``) are no annotations.

For Arabidopsis (``ath`` among the species exported for), the genes of a functional cluster from
its homologue list are added as ``tair.name:`` links (see :ref:`species`).
