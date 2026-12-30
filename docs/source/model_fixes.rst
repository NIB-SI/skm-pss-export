.. _model-fixes:

===========
Model fixes
===========

PSS holds only biologically validated reactions, and the models made from it (:doc:`SBML
<formats/sbml>`, :doc:`TabularQual <formats/tabularqual>`, :doc:`BoolNet <formats/boolnet>`,
:doc:`SBGN <formats/sbgn>`) have parts that are not connected. The model fixes connect them, at
export time only: they infer reactions that are not in PSS, and are never written to the database.
They need the ``model-fixing`` extra (see :doc:`installation`).


What they fix
=============

.. pss-docstring:: pss_export.model_fixes.model_fixes
   :no-summary:


The "with model fixes" variant
==============================

Each model comes in two variants, from one collection: without model fixes (exactly PSS, the
default) and with them.
:meth:`~pss_export.pss.pss_adapter.PSSAdapter.with_model_fixes` makes a fixed copy of the
collected reactions, and the collected reactions stay as they are:

.. code-block:: python

   adapter.collect_reactions(access="public")
   adapter.export("sbml", filename="model.xml")                                    # exactly PSS
   adapter.export("sbml", filename="model-with-model-fixes.xml", model_fixes=True)  # connected

The fixed models say so in their model notes (BoolNet: in the comments at the top). The reactions a
fix changed or added say so in their notes (SBML, SBGN; e.g. "Added by pss-export (model fix), not in
PSS: transport to where the node is used, from where it is made"), and are marked where the rules
list their reactions (TabularQual transitions' notes, BoolNet comments: "(added by the model fixes)",
"(changed by the model fixes)"). The added reactions have no ``skm:`` link, as they are not in PSS.

The fixes applied are also kept as data, a row per fix (its type, the reaction added or changed, the node
and what changed), in ``PSSAdapter.model_fixes_report`` of the fixed copy, e.g. to show them as a table:

.. code-block:: python

   import pandas as pd

   pd.DataFrame(adapter.with_model_fixes().model_fixes_report)

``export(..., model_fixes=True)`` and ``with_model_fixes()`` fix quietly: the report holds what they did.
With ``quiet=False`` they print what they find and do as they go, as ``model_fixes()`` (in place, also
interactive) does unless ``quiet=True``.

``export_to_folder`` writes them as ``model-fixes.tsv``, listed in its :ref:`RO-Crate <provenance>`.

On the command line (the model commands, see :doc:`cli`), ``--model-fixes-identify`` lists the
fixes, and with ``--model-fixes-apply`` they are applied before the model is written:

.. code-block:: bash

   pss-export to-sbml model-with-model-fixes.xml --access public --model-fixes-identify --model-fixes-apply


.. _interactive-model-fixing:

Interactive model fixing
========================

``--model-fixes-interactive`` (in Python: ``adapter.model_fixes(interactive=True)``, which changes
the collected reactions) goes through the issues one by one, and you decide on each fix:

- **Forms and compartments** (fixes 1 and 2): for each disconnected node, the suggested fixes are
  printed (or that none was found), and a plot shows the node's neighbourhood: the node's species
  (its forms or compartments) in red, the reactions in yellow, the other participants in blue, with a
  closed arrowhead for modifiers. Enter ``a`` to apply the node's fixes, ``s`` to skip the node, or
  ``q`` to skip the rest of the round.
- **Activations** (fix 3): the suggested activations are listed together; ``a`` applies them all,
  ``s`` skips them.

It overrides ``--model-fixes-apply``. The plots need the ``model-fixing-plots`` extra (matplotlib and
`pygraphviz <https://pygraphviz.github.io/>`_, laid out with Graphviz's ``dot``). pygraphviz builds
against Graphviz, so Graphviz and its development files must be installed first (see pygraphviz's
`installation guide <https://pygraphviz.github.io/documentation/stable/install.html>`_; with conda:
``conda install pygraphviz``).

.. code-block:: bash

   pss-export to-sbml model-fixed.xml --access public --model-fixes-identify --model-fixes-interactive

.. code-block:: python

   adapter.collect_reactions(access="public")
   adapter.model_fixes(interactive=True)
   adapter.create_sbml("model-fixed.xml")
