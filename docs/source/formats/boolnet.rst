=======
BoolNet
=======

.. pss-format:: boolnet

It is made with the same machinery as the TabularQual export
(:meth:`~pss_export.pss.pss_adapter.PSSAdapter.boolean_model`). Comments after the header give the
model's notes (description, version, access, species, source, export date, model fixes), and the
reactions of each rule are a comment above it. Inputs are written as ``s_x, s_x``, so every variable is defined. Node file
columns: :pss-columns:`pss_export.boolean.boolnet_api.NODE_COLUMNS`.


Known limitations
=================

- **Disconnected parts**: PSS leaves some parts of the model disconnected (a node in several
  compartments without a transport, a protein or complex that is made but never activated, an
  active form that is only ever switched off). The "with model fixes" variant connects them: see
  :doc:`../model_fixes`.
