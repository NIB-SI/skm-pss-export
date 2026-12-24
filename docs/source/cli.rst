=========
CLI usage
=========

The ``pss-export`` command writes each format from the database (see :ref:`connection`; the
``--neo4j-*`` options override it). The commands and their options are listed below, as ``pss-export
--help`` and ``pss-export <command> --help`` show them. For ``--species``, see :ref:`species`; for
``--nodes-to-ignore``, :ref:`nodes-to-ignore`; for the ``--model-fixes-*`` options,
:ref:`model-fixes`. Each format's page (:doc:`formats/sbml` and the others) shows its command.


Examples
========

.. code-block:: bash

   pss-export to-sbml output.sbml --access public

   # with model fixes (needs the model-fixing extra)
   pss-export to-sbml output-model-fixes.sbml \
     --access public \
     --model-fixes-identify \
     --model-fixes-apply

   pss-export to-tabularqual output.xlsx --access public
   pss-export to-gene-network edges.tsv nodes.tsv --access public --species stu


Commands
========

.. click:: pss_export.cli:cli
   :prog: pss-export
   :nested: full
