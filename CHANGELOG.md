# Changelog

Versions are tagged `v<version>` (e.g. `v0.2.0`); the SKM web app pins a tag.

## 0.6.1 (2026-12-30)

The RO-Crate takes more about the folder (`root=`), e.g. its publisher; the exports' content is as in 0.6.0.

- **RO-Crate, more about the folder**: `write_crate(..., root=...)` and `export_to_folder(..., root=...)` add
  schema.org properties to the crate's root, e.g. its publisher, citation, keywords, `isPartOf`; a dict with `@id`
  and more becomes an entity of its own, also within such an entity (e.g. a publisher's `contactPoint`). They replace pss-export's own (name, description, version, license,
  `datePublished`, the note), not `@id`, `@type`, `hasPart` or `mentions` (`ValueError`). A crate with one file has
  `hasPart` as a single value (no singleton array).

## 0.6.0 (2026-12-30)

Boolean rules (the models' content changes), full species names as an option, BoolNet's node file extended, an RO-Crate
for exports into a folder, shared export code, logging, and the same compartment ids and annotation links in every
format.

What changes for users of 0.5.0:

- The Boolean models: the products of repressions without an activation are made from their gene (13 rules in the
  public Arabidopsis models of 2026-12-24); one model fix (AREB/ABF's transport) changes.
- Compartment ids: `cytoplasm`, `endoplasmic_reticulum`, ... in SBML and SBGN-ML (were `c_cyt`, `c_er`) and in
  TabularQual and BoolNet's node file (were names with spaces). Species and reaction ids don't change.
- BoolNet's node file: new and renamed columns (`node` was `name`, `compartment` was `location`).
- pss-export logs instead of printing: the `pss-export` command's counts go to stderr; in Python, nothing shows
  unless logging is configured.
- New dependency: `rocrate` (Apache-2.0).
- The networks and the FAIDARE file are as in 0.5.0.

Changes:

- **Boolean rules** (#38): the product of a transcriptional/translational repression without an activation is made
  from its gene, which is there: it is on while none of its inhibitors are (`SOD = !miR398b`), instead of keeping its
  value (`SOD = SOD & !miR398b`, which never made SOD again once miR398b had been on, nor if SOD started off). Other
  inhibitions of the same species (a degradation, ...) are inhibitions too: it comes back when all are off. Rules with
  an activation don't change. In the public Arabidopsis models of 2026-12-24: 13 rules (12 with model fixes), e.g.
  AGO1, COI1, PIF4, PYL, SOD.
- **Full species names, as an option** (TabularQual `Name`, SBML species `name`, the node file's `name`):
  `PSSAdapter(full_species_names=True)` (`--full-species-names` on `to-sbml`, `to-tabularqual`, `to-boolnet`) names
  each species by its node's display label, form and compartment, e.g. `PP2C (protein_active, cytoplasm)`, unique in
  the model (the id added where two nodes share a label). By default the name is the label, as before (145 names
  repeated in the public Arabidopsis SBML with model fixes).
- **BoolNet's node file** is a fuller table of the species: a row per species with its name, PSS node, functional
  cluster id, type, form, compartment, whether it is an input, the reactions of its rule, a complex's components, and
  its genes (as the networks' node files). Its columns changed: `name` is the species' name (the label, or the full
  name), the PSS node is `node` (was `name`), `location` is `compartment`; new columns. (The TabularQual export has the
  same information as annotations in its `Species` sheet.)
- **Several formats in one call**: `pss_export.export_to_folder(folder, formats, reactions=..., species=...,
  model_fixes=..., note=...)` collects a selection and writes the formats into a folder under the web app's download
  names (`tabularqual/model-with-model-fixes.xlsx`, `interaction-network/edges.tsv`, ...).
  Where the files come from is an [RO-Crate](https://www.researchobject.org/ro-crate/) in the folder
  (`ro-crate-metadata.json`, made with the `rocrate` library, a new dependency; `write_crate`): the folder (model
  name, `model_version`, description, the `note`, license, export time), each file (media type, size, sha256; a
  "with model fixes" file based on its plain variant), the model fixes applied (`model-fixes.tsv`), and the export
  runs (pss-export and its version, PSS, the selection as `PropertyValue`s: access, species, reactions or pathways
  asked for), one per collection the files were made from: `write_crate(folder, runs)` takes the collections and
  what each wrote, e.g. each species' gene network from its own collection. `pss_export.folder.write_format(adapter, folder, format_key, ...)` writes one format of a collection
  into that layout, and `file_path` / `format_paths` give its paths: the web app shares them.
- **Which collection a format is made from** is in the registry: `ExportFormat.collect_options(nodes_to_ignore)`
  (the models leave out the nodes to ignore, the networks keep every node); `export_to_folder` follows it (one
  collection per set of options; with `nodes_to_ignore=None`, one for all). `scripts/export_pss.py` uses
  `export_to_folder` (the gene network moves to `gene-network/ath/` in `pss/` when it is next remade).
- **The same ids and links in every format** (#28): a compartment's id is its PSS name with `_` for spaces
  (`endoplasmic_reticulum`, `cytoplasm`) in SBML, SBGN-ML, TabularQual and BoolNet's node file (`entity_classes.
  compartment_id`; the SBML and SBGN-ML ids were short codes, `c_er`, `c_cyt`; TabularQual had the PSS name with
  spaces, which isn't an SBML id: tabularqual rewrote it with a warning per species). AraCyc annotations in
  TabularQual are the PMN link, as in SBML (`Annotation.reference`; the `aracyc:` CURIE became an identifiers.org URL
  that doesn't resolve). Species ids keep their short codes (`s_ABAGE_er_m`).
- **No printing**: pss-export reports through `logging` (logger `pss_export`, with a `NullHandler`: silent unless the
  application configures logging) instead of `print`; the `pss-export` command shows the log on stderr (the counts
  were printed on stdout). `export(..., model_fixes=True)` and `with_model_fixes()` are quiet by default
  (`quiet=False` prints the fixing); `model_fixes()` still prints unless `quiet=True`.
- **Model fixes as data**: `PSSAdapter.model_fixes_report`, a row per fix applied (type, reaction added or changed,
  node, what changed); `export_to_folder` writes it as `model-fixes.tsv`. `quiet` (`export`, `with_model_fixes`, `model_fixes`) prints
  nothing while fixing; the fixing printed through a module-level rich console before, which callers couldn't silence
  (in Jupyter, not even by redirecting stdout).
- **Model fixes, compartments**: a deactivation's product is no longer a source to transport from. A protein
  switched off in one compartment and used inactive in another was transported back to where it is used, whose
  inactive pool, an input of the Boolean model, then became a copy of the deactivated pool, which nothing makes
  (with a nuclear dephosphorylation of AREB/ABF, `AREB/ABF (inactive, cytoplasm)` followed the nucleus' pool, and
  nothing downstream responded to ABA). In the public Arabidopsis model with that reaction, AREB/ABF's inactive form
  is now transported from the cytoplasm to the nucleus instead; no other fix changes.
- Tests: the docs workflow runs every test that needs no database (was three files), with the model-fixing extra.
- The export time (model notes, TabularQual `Created`, the RO-Crate) is in UTC (`2026-12-24T21:26:10Z`; was local
  time without a time zone); TabularQual's `Modified` is the export time too (was the time of writing).

## 0.5.0 (2026-12-24)

Documentation site, annotations (qualifiers by kind of id and context, taxa, default model id and name), `to-boolnet`,
`ExportFormat.docs`. The models' content (species, reactions, rules) and the networks and FAIDARE files are as in
0.4.0; the models' annotations, notes and default id change.

Requirements: Python 3.11+ (as TabularQual has always needed) and TabularQual 0.1.7+, which needs sbmlutils 0.10+ and
no longer installs streamlit, pandas, libroadrunner and the like (#9).

Documentation:

- Documentation on GitHub Pages, https://nib-si.github.io/skm-pss-export (Sphinx, built from `docs/source/` by
  `.github/workflows/deploy-docs.yml`): installation, Python and CLI usage, a page per format with its rules and known
  limitations, the API reference, and the projection document (`docs/projections/`, copied as it is). The README is
  now a short introduction; the `docs` extra installs what the build needs.
- Parts of the docs are written from the code, so they stay in step with it: each format's summary from the
  registry (`FORMATS`), the CLI reference from the click commands (sphinx-click), the network files' columns, the
  interaction network's edges per reaction type (`interaction_rules`), the Boolean rules and the model fixes from
  their modules' docstrings. `tests/test_docs.py` checks the commands, options, methods and formats the docs name,
  and that the registry's Markdown is links and inline code only (as the web app's downloads page renders it).
- A model fixes page: what they fix (from the `model_fixes` docstring, which now also covers the complex forms and
  the order of the transport fixes), the "with model fixes" variant, and the interactive mode; the model formats'
  "known limitations" point to it.
- The `model-fixing-plots` extra also installs pygraphviz (the interactive plots are laid out with it).
- The interaction network's description links to its edges per reaction type in the docs.
- `ExportFormat.docs`: each format's documentation, relative to `pss_export.formats.DOCS_URL` (`docs_url`: the full
  URL), e.g. for a docs link on the web app's downloads page; `pss-export formats` shows it.
- BoolNet: the model's notes (description, version, access, species, source, export date, model fixes) as comments
  after the header, as the other models have them in their notes.
- Fixes applied interactively (`--model-fixes-interactive` without `--model-fixes-apply`) are now noted in the model
  (they were applied, but not noted); the model fixes note names all three kinds of fixes, and says where each format
  marks the reactions added or changed.
- CLI: `--nodes-to-ignore` can be repeated, one node each (node names can contain commas), and `--nodes-to-ignore none`
  leaves none out; before, it took a single node name.
- `pss-export to-boolnet`: the BoolNet model from the command line (`--nodes-file` for the node file), with the
  same collection, nodes to ignore and model fixes options as the other model commands.
- `pss_export.pss` is a regular package (an `__init__.py`); docstrings fixed where they didn't render (reST lists
  and literal blocks, NumPy parameters, property summaries), and the package docstrings added.

Annotations (the exported models' annotations change):

- All qualifiers are biological (`bqbiol`): papers are `isDescribedBy` (was `bqmodel:isDescribedBy` in SBML and SBGN).
- Qualifiers per kind of id: KEGG maps and BioCyc/AraCyc pathways are `isPartOf` (the other ids of these databases
  stay `isVersionOf`).
- The genes of a functional cluster with several genes are `hasVersion` (one gene: `is`); complexes have their
  components' identities as `hasPart`; a TabularQual transition of several reactions has them as `hasPart`.
- The reactions added by the model fixes have no `skm:` link (they are not in PSS); `skm:` ids are checked against
  identifiers.org's pattern.
- The models have the taxa of the species exported for (SBML `bqbiol:hasTaxon`, TabularQual `Taxon`); the NCBI
  Taxonomy ids are in `pss_schema_config.yaml` (`species: ... taxonomy`).
- One default model id and name, made from the selection (access, species, limited to reactions or pathways, date),
  e.g. `pss_public_ath_20261224` and "PSS (public, Arabidopsis thaliana, 2026-12-24)"; `model_id`/`model_name` (CLI
  `--model-id`/`--model-name`) override them. Before, every export was `pss_exported_model` (CLI: `my_pss_model`).
- Model fixes' notes are readable ("Added by pss-export (model fix), not in PSS: ...", "Changed by ..."), one per fix,
  joined with `; ` (the fix codes ran together); TabularQual transitions' notes and BoolNet's comments mark the reactions
  the model fixes added or changed.

## 0.4.0 (2026-11-30)

Live graph queries (no breaking changes).

- `pss_export.graph_queries.GraphQueries(driver, access=...)`: neighbourhood (undirected or directed), shortest
  paths, expand, subgraph, nodes and autocomplete on the reaction graph, straight from Neo4j per request, with all
  database properties; for the PSS Explorer and the SKM web API. Same results as the PSS Explorer's former
  in-memory search (tested on 600 samples), except that a gene activating its own transcription keeps its
  ACTIVATES edge in directed searches (networkx kept one edge per node pair). Limits: a timeout per query (paths:
  all pairs in one query), `max_nodes` (results cut, `truncated`), at most 20 nodes for paths.

## 0.3.0 (2026-11-26)

SBML genes as templates, pathways as groups, compartment containment; several species at once (two breaking changes).

- SBML with `--include-genes` (`include_genes=True`): the gene of a transcription/translation is a modifier with
  the role template (SBO:0000645), after the regulators, no longer a reactant (it was consumed by its own
  transcription). Breaking for tools that read the gene as the reactant (e.g. rate laws with `S` = the gene).
  `Reaction.templates` holds the genes; the default export (without genes) is unchanged.
- Model fixes: genes are never transported between compartments (a modelling rule; a gene in two compartments is
  a data error).
- SBML: the PSS pathways as groups (SBML Level 3 Groups package, not required): a group per pathway with the
  species of its entities as members; the notes `pathway` and `all pathways` on each species. Optional:
  `create_sbml(pathway_groups=False)`, CLI `--no-pathway-groups` (the notes stay).
- SBML: compartment containment as `bqbiol:isPartOf` annotations (config `compartment_part_of`); the apoplast is
  part of extracellular. The Level 2 `outside` call, which Level 3 ignores, is removed.
- Several species: `collect_reactions(species=['ath', 'stu'], species_match='any'|'all')`, CLI `--species ath,stu
  --species-match any|all`: the reactions of any of the species (default; the single-species exports together) or of
  all of them (gene clusters with genes in each); the network node files then have a `<code>_homologues` column per
  species instead of `genes`. Not for the gene network. `PSSAdapter.species` is now a tuple of codes (`('ath',)`)
  or None, instead of a code (a code is still accepted wherever a species is read).

## 0.2.1 (2026-11-09)

Boolean models (TabularQual, BoolNet): corrected rules, and a new model fix.

- Boolean rules: several activations are bracketed before an inhibition, so the inhibition applies to all of them
  (it applied to the last activation only: 14 of the public model's 156 inhibited rules, e.g. EIN3).
- Boolean rules: a rule per target. A binding inhibition switches each partner off by the other partners, no
  longer by itself as well; a regulated process is no input of its own rule (Thermotolerance, Phenolics production
  and O2 deficiency could never switch on); a rule used by several reactions appears once.
- New model fix (`fix-form:activation-from-inactive`, "with model fixes" variant only): an active form that is only
  switched off (deactivated, degraded, bound) gets an activation from its inactive form when that is in the model.
  Without it, the Boolean models never switch it on again (15 activations in the public model, e.g. ARF, PP2C, JAM).
- Model fixes are deterministic: the location fixes are added in the same order every run.
- Tests for the Boolean rules of each reaction type.

## 0.2.0 (2026-10-07)

All PSS exports of the SKM web app (skm.nib.si) are made by pss-export.

- New formats: the network exports (reaction graph, interaction network, gene network per species; extended SIF)
  (#14), the reaction graph as JSON, the data of the PSS Explorer (#20), FAIDARE (#18), BoolNet (#21), SBGN-ML and
  its Newt variant (#22). A format registry (`pss_export.formats`) with titles, descriptions and files.
- Models (SBML, TabularQual, BoolNet, SBGN) in two variants, without and with model fixes (#15); model fixes add
  Boolean rules for transport reactions (#12); `nodes_to_ignore` for the models only (#14, #17).
- Species filter for all exports (#14); gene network genes get their functional cluster's class (#19).
- SBML: species annotations, notes and model metadata (#13); annotations from identifiers.org CURIEs (#16); species
  ids start with `s_` (#11).
- Export correctness fixes; `PSSAdapter` owns the Neo4j connection (#10).

## 0.1.0

First version.
