=======
SBGN-ML
=======

.. pss-format:: sbgn

The same reactions, participants and species ids as :doc:`SBML <sbml>` (:ref:`nodes to ignore
<nodes-to-ignore>` left out). Needs `Graphviz <https://graphviz.org/>`_ (the ``sfdp`` program).

.. code-block:: bash

   pss-export to-sbgn map.sbgn --access public --species all
   pss-export to-sbgn map-newt.sbgn --access public --species all --newt


For Newt
========

.. pss-format:: sbgn-newt


Glyphs
======

By the participant's form: protein → macromolecule with an ``active``/``inactive`` state variable;
metabolite → simple chemical; gene, mRNA, miRNA, ncRNA → nucleic acid feature; complex → complex
with its components (the database's ``COMPONENT_OF`` edges); process and foreign entity →
unspecified entity (no state variables in SBGN: "(active)" in the label); abiotic → perturbing
agent. A process node per reaction (association for binding, dissociation for dissociation) with an
input and an output port. Conditions are left out.


Arcs
====

By the participant's role: substrate, interactor → consumption; product → production; template (the
gene of a transcription/translation) → necessary stimulation, the process then consumes a source and
sink; catalyst, transporter → catalysis; stimulator → stimulation; inhibitor → inhibition; modifier
→ stimulation or inhibition by its edge. Degradation/secretion produces a source and sink.


Compartments
============

Entities carry their compartment (``compartmentRef``); nucleus, chloroplast, ER, Golgi,
mitochondrion, peroxisome and vacuole are in the cytoplasm, the nucleolus in the nucleus; cytoplasm,
apoplast and extracellular space are at the top. Processes are in no compartment (SBGN), except in
the Newt variant: Newt would put them in the first compartment whose box has them, so they get the
one they are laid out in.


Annotations
===========

MIRIAM RDF (``bqbiol:is`` etc., identifiers.org URLs from the database's CURIEs, as in SBML; see
:doc:`../annotations`) in each glyph's extension; notes with the description, or the reaction's
type, mechanism and evidence. The Newt variant (``sbgn-newt``, ``--newt``) adds `Newt
<https://newteditor.org/>`_'s custom properties (name, location, pathway, functional cluster) and
colours (by form; compartment borders by compartment).


Layout
======

Compartment by compartment, bottom-up: each compartment's content is laid out with sfdp
(force-directed), then the compartment is one node of that size in its parent's layout. A process is
laid out in the innermost compartment with all its participants (or, e.g. apoplast and cytoplasm,
its first participant's). No overlaps; the whole PSS is roughly square (about 10,000 × 7,000).


Known limitations
=================

- **Disconnected parts**: PSS leaves some parts of the model disconnected (a node in several
  compartments without a transport, a protein or complex that is made but never activated, an
  active form that is only ever switched off). The "with model fixes" variant connects them: see
  :doc:`../model_fixes`.
