===========
TabularQual
===========

.. pss-format:: tabularqual

The :ref:`nodes to ignore <nodes-to-ignore>` are left out.


Boolean rules
=============

.. pss-docstring:: pss_export.boolean.boolean

The :doc:`BoolNet <boolnet>` model has the same rules.


Known limitations
=================

- **Disconnected parts**: PSS leaves some parts of the model disconnected (a node in several
  compartments without a transport, a protein or complex that is made but never activated, an
  active form that is only ever switched off). The "with model fixes" variant connects them: see
  :doc:`../model_fixes`.
