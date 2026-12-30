====
SBML
====

.. pss-format:: sbml

The Boolean (qualitative) models are :doc:`TabularQual <tabularqual>` and :doc:`BoolNet <boolnet>`.
The :ref:`nodes to ignore <nodes-to-ignore>` are left out.

To add equations to the SBML file, you can use `SBMLsqueezer
<https://github.com/draeger-lab/SBMLsqueezer>`_, e.g.

.. code-block:: bash

   java -jar /path/to/SBMLsqueezer-2.2.jar --sbml-in-file output.sbml --sbml-out-file output-squeezed


Genes and transcription
=======================

By default the genes are left out: a transcription or translation makes its product from nothing
(no reactants), with the regulators as modifiers. With ``--include-genes``
(``collect_reactions(include_genes=True)``), the gene is a modifier with the role *template*
(SBO:0000645), after the regulators: it is needed, not consumed (SBGN PD Level 1, Fig. 2.42: the
gene as necessary stimulation of a process from source and sink). The Boolean rules leave the gene
out either way.


Pathways
========

The PSS pathways (the entities' ``pathway`` and ``all_pathways``, e.g. ``Hormone - Jasmonate
(JA)``) are SBML Level 3 `Groups <https://sbml.org/documents/specifications/level-3/version-1/groups/>`_:
a group per pathway (kind ``classification``, the pathway as its name, id e.g.
``pathway_Hormone_Jasmonate_JA``) with the species of its entities as members, all forms and
compartments. The package is not required (``groups:required="false"``): tools without it read the
model without the groups. Reactions are in no group, as in PSS pathways belong to the entities.
Each species also has the notes ``pathway`` (the main one) and ``all pathways`` (joined with
``|``). Without the groups: ``create_sbml(pathway_groups=False)`` (CLI: ``--no-pathway-groups``);
the notes are written either way.


Compartments
============

A compartment's id is its PSS name with ``_`` for spaces (``endoplasmic_reticulum``), the same in
every format; its name is the PSS name.

SBML Level 3 has no compartment containment (Level 2's ``outside`` attribute was removed). The
export records it as a ``bqbiol:isPartOf`` annotation pointing to the containing compartment's
metaid (e.g. ``#metaid_cytoplasm``), set in ``compartment_part_of`` in
:source:`pss_export/pss/pss_export_config.yaml`: the organelles are part of the cytoplasm, the
nucleolus of the nucleus, the apoplast of extracellular; cytoplasm and extracellular are part of no
other. A containing compartment is added to the model with the one it contains.


SBO terms
=========

The SBO terms are set in :source:`pss_export/pss/pss_export_config.yaml`: per species form
(``node_form_to_SBO``), reaction type (``reaction_subtype_to_SBO``, with the rate law type used for
the optional kinetic laws) and participant role (``node_role_to_SBO``). Choices that differ from
what a validator expects:

- **Transporter** (the modifier of a translocation): SBO:0000013 *catalyst*. SBO has no transporter
  participant role; its *transporter* (SBO:0000284) is a physical entity, not a role.
- **Processes** (species forms ``process``, ``process_active``): SBO:0000375 *process*. SBML
  expects species to be material entities (SBO:0000240), but PSS models processes (e.g. ROS
  production) as species; the term is kept, as it describes them. libSBML warns: ``SBO term
  'SBO:0000375' on the <species> is not in the appropriate branch`` (10713).
- **RNAs** (species forms ``mrna``, ``mirna``, ``ncrna``, ``ta-sirna``): SBO:0000278 *messenger
  RNA*, SBO:0000316 *microRNA*, SBO:0000334 *non-coding RNA*. These are in SBO's *functional
  entity* branch only, not under *material entity* (unlike *gene*), so libSBML warns as for
  processes (10713). This is an open SBO issue: `EBI-BioModels/SBO#5
  <https://github.com/EBI-BioModels/SBO/issues/5>`_.


Known limitations
=================

- **Missing equations**: the SBML file does not contain reaction equations. Add them using
  SBMLsqueezer as shown above. See also `ThesisRepository
  <https://github.com/R4d0slav/ThesisRepository>`_.
- **No initial values**: the species have no initial amount or concentration (PSS has none); set
  them for a simulation. libSBML warns once per species (80601, modeling practice).
- **Disconnected parts**: PSS leaves some parts of the model disconnected (a node in several
  compartments without a transport, a protein or complex that is made but never activated, an
  active form that is only ever switched off). The "with model fixes" variant connects them: see
  :doc:`../model_fixes`.
