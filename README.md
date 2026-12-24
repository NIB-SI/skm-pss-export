# skm-pss-export

[![Docs](https://img.shields.io/github/actions/workflow/status/NIB-SI/skm-pss-export/deploy-docs.yml?label=docs)](https://nib-si.github.io/skm-pss-export)
[![License: MIT](https://img.shields.io/github/license/NIB-SI/skm-pss-export)](https://github.com/NIB-SI/skm-pss-export/blob/main/LICENSE)

Export models and networks from the Plant Stress Signalling (PSS) knowledge graph of the
[Stress Knowledge Map](https://skm.nib.si) (SKM) to various file formats.

pss-export collects the PSS reactions from its Neo4j database (with filters: access level, species, nodes left out of
the models) and writes them as models (SBML, TabularQual, BoolNet, SBGN-ML, optionally with model fixes), networks
(reaction graph, interaction network, gene networks; the reaction graph also as JSON for the PSS Explorer) and the
FAIDARE data discovery file. The SKM web app makes all of its PSS downloads with it.

![How pss-export works: collect reactions from PSS (with filters), then write the networks (reaction graph, interaction and gene networks, FAIDARE) or the models (SBML, TabularQual, BoolNet, SBGN-ML), optionally with model fixes](docs/pss-export-overview.svg)

**Documentation:** https://nib-si.github.io/skm-pss-export (installation, Python and CLI usage, each format's rules
and known limitations, the API reference).

## Installation

```bash
pip install "pss-export @ git+https://github.com/NIB-SI/skm-pss-export.git"
```

## Usage

The connection settings come from arguments, the environment or an `.env` file (`MY_NEO4J_URI`, `MY_NEO4J_USER`,
`MY_NEO4J_PASSWORD`).

```python
from pss_export import PSSAdapter

adapter = PSSAdapter()
adapter.collect_reactions(access="public", species="ath")   # connects, queries, closes
adapter.export("sbml", filename="pss.xml")
adapter.export("sbml", filename="pss-with-model-fixes.xml", model_fixes=True)
adapter.export("gene-network", edges_file="edges.tsv", nodes_file="nodes.tsv")
```

```bash
pss-export formats
pss-export to-sbml pss.xml --access public
```

## Related projects

- [Stress Knowledge Map (SKM)](https://skm.nib.si): the web interface for the knowledge graphs
- [skm-tools](https://nib-si.github.io/skm-tools): analysis of the PSS networks (and CKN) with networkx
- [skm-neo4j](https://github.com/NIB-SI/skm-neo4j): PSS database snapshots

## License

MIT License. See [LICENSE](LICENSE) for details.
