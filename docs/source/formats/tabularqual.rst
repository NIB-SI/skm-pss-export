===========
TabularQual
===========

.. pss-format:: tabularqual

The :ref:`nodes to ignore <nodes-to-ignore>` are left out.

A species is named by its node's label, which the node's species share (``PP2C`` for both its forms). With
``PSSAdapter(full_species_names=True)`` (``--full-species-names``) the name is in full, unique in the model:
label, form and compartment, e.g. ``ABA (metabolite, cytoplasm)``, ``PP2C (protein, cytoplasm)`` and
``PP2C (protein_active, cytoplasm)`` (the same in the SBML model).

Each species' annotations (its functional cluster as ``is skm:…``, its genes as ``hasVersion``, a complex's
components as ``hasPart``) are in the ``Species`` sheet; the :doc:`BoolNet <boolnet>` export's node file has them
as a table. AraCyc ids, which have no identifiers.org namespace, are PMN links (as in the SBML model; see
:doc:`../annotations`).

The ``Compartment`` column has the compartment's id, the same in every format: its PSS name with ``_`` for
spaces, e.g. ``endoplasmic_reticulum`` (a valid SBML id).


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
