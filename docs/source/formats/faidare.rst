=======
FAIDARE
=======

.. pss-format:: faidare

An entry per gene and species of the gene clusters that take part in the collected reactions,
describing the gene's functional cluster (genes, pathway, its reactions and their participants,
synonyms, links), with a link to the cluster in the PSS Explorer and the cluster's MapMan bins as
annotations (``MapMan4:<code>``). Made without a species filter:

.. code-block:: python

   adapter.collect_reactions(access="public", species=None)
   adapter.create_faidare("faidare.json")
