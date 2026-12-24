=======================
How reactions project
=======================

The networks (reaction graph, interaction network, gene network) are projections of the PSS
reactions. The `projection document <projections/index.html>`_ shows them with figures made by
pss-export itself:

1. **Projections:** an example reaction of each reaction type and effect, in the three networks,
   with the rules that make its interaction network edges.
2. **Chains:** for each reaction type and effect, the reactions its products are most often an
   input or modifier of, with an example of the most common links (all counts in
   :source:`docs/projections/chains/chains.tsv`).
3. **skm-tools:** what `skm-tools <https://nib-si.github.io/skm-tools>`_' ``simplify_pss``,
   ``remove_and_rewire`` and ``remove_duplicated_binding_edges`` do to the interaction network, on
   examples from the data.

The document is made by :source:`docs/projection_figures.py` from the database (comments on the
figures in :source:`docs/projection_notes.yaml`); the date and the number of reactions it was made
from are at its top. After a change to the projections (``interaction_rules`` in
:source:`pss_export/pss/pss_export_config.yaml`, :source:`pss_export/networks/network_api.py`,
:source:`pss_export/pss/pss_reaction_definitions.py`), running it again shows the new ones (see
:doc:`development`).
