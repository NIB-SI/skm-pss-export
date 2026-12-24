============
Installation
============

pss-export needs Python 3.11 or later.

Install from GitHub
===================

.. code-block:: bash

   pip install "pss-export @ git+https://github.com/NIB-SI/skm-pss-export.git"

Or download and install:

.. code-block:: bash

   git clone https://github.com/NIB-SI/skm-pss-export.git
   cd skm-pss-export
   pip install .

For development (editable install):

.. code-block:: bash

   pip install -e ".[dev]"

This installs the ``pss-export`` command (see :doc:`cli`) and the ``pss_export`` package (see
:doc:`python`).


Optional dependencies
=====================

.. code-block:: bash

   pip install "pss-export[<optional-dependencies>] @ git+https://github.com/NIB-SI/skm-pss-export.git"

Where ``<optional-dependencies>`` is a comma-separated list of:

* ``model-fixing``: the :ref:`model fixes <model-fixes>` (networkx)
* ``model-fixing-plots``: :ref:`interactive model fixing <interactive-model-fixing>`, with plots (networkx,
  matplotlib, pygraphviz; pygraphviz needs `Graphviz <https://graphviz.org/>`_ with its development files)
* ``dev``: the tests (pytest)
* ``docs``: building this documentation (Sphinx)

The :doc:`SBGN export <formats/sbgn>` also needs `Graphviz <https://graphviz.org/>`_ (its ``sfdp``
program on the ``PATH``).


PSS database
============

pss-export reads PSS from its Neo4j database. For testing, a snapshot of the PSS database is
available at https://github.com/NIB-SI/skm-neo4j.


.. _connection:

Connection to Neo4j
-------------------

You can pass the connection settings (URI, username, password) to the CLI as command-line
arguments:

.. code-block:: text

   --neo4j-uri TEXT       Neo4j connection URI.
   --neo4j-user TEXT      Neo4j username.
   --neo4j-password TEXT  Neo4j password.

or to :class:`~pss_export.pss.pss_adapter.PSSAdapter` (``neo4j_uri``, ``neo4j_user``,
``neo4j_password``). Alternatively, set them as environment variables, or in an ``.env`` file in
the current directory, using the following variables:

.. code-block:: bash

   MY_NEO4J_URI=bolt://localhost:7687
   MY_NEO4J_USER=neo4j
   MY_NEO4J_PASSWORD=password

Each setting is taken from the argument if given, otherwise from the environment, otherwise from
the ``.env`` file.

If you used the defaults in the `skm-neo4j <https://github.com/NIB-SI/skm-neo4j>`_ repository, you
can use the ``.env.example`` file as provided:

.. code-block:: bash

   mv .env.example .env
