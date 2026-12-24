===========
Development
===========

Tests
=====

The tests are in ``tests/``:

- ``test_pss_export.py`` and the other unit tests (entity classes, reaction logic, annotations,
  Boolean rules, ...): no database required
- ``test_integration.py``: integration tests of the exports; requires a running Neo4j instance
- ``test_graph_queries.py``: the live :doc:`graph queries <graph_queries>` against the former PSS
  Explorer search (networkx, ``legacy_explorer.py``) on the same database, public and restricted,
  directed and undirected (``GRAPH_QUERIES_SAMPLE``, default 60 nodes); requires Neo4j

Run with:

.. code-block:: bash

   pip install -e ".[dev]"
   pytest tests/ -v

The tests that need the database skip automatically if no database connection is available. Set
the connection details with environment variables or an ``.env`` file (see :ref:`connection`).

*Tests were AI-generated (Claude) and minimally human-curated.*


Documentation
=============

This documentation is built with Sphinx from ``docs/source/`` (the API reference from the
docstrings, with sphinx-autoapi). The workflow ``.github/workflows/deploy-docs.yml`` builds it (with
``-W``: warnings are errors) and runs the tests that need no database for every pull request that
changes the docs, the package, the tests, the README or ``pyproject.toml``, and publishes it to GitHub
Pages when such a change is merged into ``main``. To build it locally:

.. code-block:: bash

   pip install -e ".[docs]"
   cd docs
   make html        # docs/build/html/index.html

Parts of the pages are written from the code by the directives in ``docs/source/_ext/pss_docs.py``
(so the build imports ``pss_export``), to keep them in step with it:

- ``.. pss-format:: <key>``: a format's description, files, Python and CLI calls, access levels and
  model fixes, from the registry (:source:`pss_export/formats.py`; its Markdown is what the SKM web
  app's downloads page shows);
- ``.. pss-columns:: <module>.<NAME>`` (and the role ``:pss-columns:``): the columns of a file;
- ``.. pss-interaction-rules::``: the interaction network's edges per reaction type (from
  ``pss_export_config.yaml``);
- ``.. pss-docstring:: <module>``: a module's docstring (the Boolean rules, the model fixes);
- the :doc:`CLI reference <cli>` comes from the click commands (sphinx-click).

``tests/test_docs.py`` checks the rest against the code: the commands, options and methods named in
the pages and the README exist, every format has a page, and the registry's Markdown has only links
and inline code.

The :doc:`projection document <projections>` is copied into the site as it is: the build doesn't
regenerate it, as that needs the database. To regenerate it (with the database of ``.env``, and
`skm-tools <https://github.com/NIB-SI/skm-tools>`_ importable for its third section), then commit
``docs/projections/``:

.. code-block:: bash

   python docs/projection_figures.py                       # everything, and the document
   python docs/projection_figures.py --type catalysis      # only the catalysis figures (no document)
   python docs/projection_figures.py --reaction rx00001    # these reactions (no document)
