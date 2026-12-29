=======
BoolNet
=======

.. pss-format:: boolnet

It is made with the same machinery as the TabularQual export
(:meth:`~pss_export.pss.pss_adapter.PSSAdapter.boolean_model`). Comments after the header give the
model's notes (description, version, access, species, source, export date, model fixes), and the
reactions of each rule are a comment above it. Inputs are written as ``s_x, s_x``, so every variable is defined.

The node file has a row per species: columns :pss-columns:`pss_export.boolean.tabularqual_api.NODE_COLUMNS`,
then the genes of the species exported for, as in the networks' node files (``genes``, or a
``<code>_homologues`` column per species). ``name`` is the species' name in the model (see :doc:`tabularqual`),
``node`` the PSS node (``short_name[functional_cluster_id]`` for a functional cluster), ``input`` is ``True`` for
a species without a rule, ``reactions`` are those its rule is built from, and ``components`` are a complex's (PSS
node names).


Known limitations
=================

- **Disconnected parts**: PSS leaves some parts of the model disconnected (a node in several
  compartments without a transport, a protein or complex that is made but never activated, an
  active form that is only ever switched off). The "with model fixes" variant connects them: see
  :doc:`../model_fixes`.
