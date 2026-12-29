'''
PSSAdapter: collects the PSS reactions from the Neo4j database and writes every export.
'''
# library imports
import logging
import copy

from .config import pss_export_config, pss_schema_config, species_codes
from .collectors import PSSCollector

# internal imports
# (ModelFixer is imported in model_fixes(), as it needs optional dependencies)
from ..graph_db import GraphDB, resolve_connection_settings
from ..entity_classes import Person

# # SBGN
# from .sbgn_api import SBGN

# SBML
from ..sbml import SBML

from ..boolean import TabularQual, create_boolnet

from .. import networks
from .. import faidare
from .. import sbgn

# # projection for DiNAR
# from .pss_dinar_translation import pss_dinar_translation


from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os

logger = logging.getLogger(__name__)

def pss_export_version():
    ''' The installed pss-export's version ('unknown' when run from the source without installing it) '''
    try:
        return importlib.metadata.version('pss-export')
    except importlib.metadata.PackageNotFoundError:
        return 'unknown'


################################################################################
# Handles all exports, and has paths for endpoints to use
################################################################################
class PSSAdapter():
    ''' Collects the PSS reactions from the database, and writes the exports.

    The exports: SBML, TabularQual, BoolNet, SBGN-ML, the reaction graph, interaction network and gene network,
    and FAIDARE (all listed in :data:`pss_export.formats.FORMATS`, and written by :meth:`export`). Collect first,
    with :meth:`collect_reactions`.
    '''

    def __init__(self,
                    neo4j_uri=None,
                    neo4j_user=None,
                    neo4j_password=None,
                    model_id=None,
                    model_name=None,
                    model_description=None,
                    model_version=None,
                    creator=None,
                    full_species_names=False):
        '''
        Constructor for PSSAdapter class.

        The database is only connected to while collecting data
        (collect_reactions), and the connection is closed afterwards.

        Parameters
        ----------
        neo4j_uri, neo4j_user, neo4j_password : str, optional
            Database connection settings. Any setting not given is read from
            the environment (MY_NEO4J_URI, MY_NEO4J_USER, MY_NEO4J_PASSWORD),
            or from a .env file in the current folder.
        model_id, model_name : str, optional
            The models' id and name; by default made from the selection (access, species, limited to reactions
            or pathways, date), e.g. pss_public_ath_20261224 and "PSS (public, Arabidopsis thaliana, 2026-12-24)".
        model_description : str, optional
            The models' description.
        model_version : str, optional
            Version of the exported model, e.g. the PSS version.
        creator : list of str, optional
            Model creators, each in the format of:
            familyName | givenName | organization | email
        full_species_names : bool
            Name the models' species (TabularQual Name, SBML name, BoolNet's node file) in full: display label, form
            and compartment, e.g. "PP2C (protein_active, cytoplasm)", unique in the model. Default: the display label
            (several species of a node share it).

        Returns
        -------
        None

        '''
        # raises ValueError now if any setting is missing
        self.connection_settings = resolve_connection_settings(
            uri=neo4j_uri, user=neo4j_user, pwd=neo4j_password)

        self.reactions = {}
        self.reaction_ids = []
        self.include_genes = None

        self.nodes = {}
        self.reaction_pathways = {}

        self.additional_reactions = []
        self.model_fixes_applied = None     # number of model fixes applied (None: none run)
        self.model_fixes_report = []        # a row per applied fix (dicts: fix_type, reaction_id, change, node, ...)
        self.requested = {}                 # the selection asked for: {'reactions': [...]} or {'pathways': [...]}
        self._with_model_fixes = None

        # None: made from the selection (model_id, model_name)
        self._model_id = model_id
        self._model_name = model_name
        self.selection = None                # 'reactions' or 'pathways' if the collection was limited to them
        self.model_description = model_description or "Model exported from the Plant Stress Signalling knowledge graph (PSS) available at https://skm.nib.si using the skm-pss-export package."
        self.model_version = model_version
        self.full_species_names = full_species_names

        if creator:
            self.creators = [Person(*creator.split("|")) for creator in creator] # expects format of: familyName | givenName | organization | email
        else:
            self.creators = []

        self.export_datetime = None
        self.access = None
        self.species = None
        self.species_match = 'any'

    def collect_reactions(self, species='ath', species_match='any', **kwargs):
        ''' Collect reactions and annotations from the database.
        Optionally limit to specific pathways OR reactions, and to a species.

        Has to be done on the fly, to include any updates made to the database.

        Parameters
        ----------
        species : str, list of str or None
            Limit to the reactions whose functional clusters all have genes in this species (a code
            of pss_schema_config.species, default 'ath'), or in several (a list of codes, e.g. ['ath', 'stu'],
            see species_match); reactions without functional clusters are kept. The gene annotations from
            the homologue lists (tair: when ath is among them) are then for these species, and the gene
            network for the one species (not for several). None: no species filter (no gene network).
            Kept as self.species: a tuple of codes, or None.
        species_match : {'any', 'all'}
            With several species: 'any' (default), the reactions of any of them (whose functional clusters
            all have genes in one of the species: the reactions of each species together); 'all', the
            reactions of all of them (whose functional clusters all have genes in each species).
        **kwargs : dict
            Additional keyword arguments to pass to the PSSCollector.

        Returns
        -------
        None

        '''

        # reset data structures in case of re-collection
        self.model_fixes_applied = None
        self.model_fixes_report = []
        self._with_model_fixes = None
        self.reactions = {}
        self.reaction_ids = []
        self.nodes = {}
        self.additional_reactions = []

        logger.info("Collecting reactions and annotations from the database...")

        # connection is only open while collecting
        with GraphDB(**self.connection_settings) as graph_db:

            collector = PSSCollector(graph_db, species=species, species_match=species_match, **kwargs)
            self.species = collector.species
            self.species_match = species_match

            # collect reactions
            self.reactions = collector.collect_reactions()
            # sorted, so that the exports are in the same order every time
            self.reaction_ids = sorted(self.reactions)
            logger.info(f"Collected {len(self.reaction_ids)} reactions.")

            # collect the entities and their annotations
            self.nodes = collector.collect_nodes()

            # collect reaction pathways (for SBGN)
            self.reaction_pathways = collector.collect_reaction_pathways(self.reaction_ids)

        self.export_datetime = datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')   # UTC, as TabularQual's dates
        self.access = collector.access
        self.selection = 'reactions' if collector.reaction_filter else 'pathways' if collector.pathway_filter else None
        self.nodes_to_ignore = collector.nodes_to_ignore     # models only
        self.requested = ({'reactions': sorted(collector.REACTIONS)} if collector.reaction_filter else
                          {'pathways': sorted(collector.PATHWAYS)} if collector.pathway_filter else {})

        # needed for model fixes
        self.include_genes = collector.include_genes

    @property
    def model_reaction_ids(self):
        ''' The ids of the collected reactions that the models (SBML, TabularQual) include.

        Not those that the nodes to ignore (pss_export_config.yaml nodes_to_ignore) leave without substrates or
        products. The networks include all collected reactions. '''
        return [r for r in self.reaction_ids if self.reactions[r].in_model]

    @property
    def species_description(self):
        ''' The species collected for, in words.

        E.g. "Solanum tuberosum (stu)", "Arabidopsis thaliana (ath) or Solanum tuberosum (stu)" (several: the
        reactions of any of them; "and": of all of them), or "all species" (no species filter). '''
        codes = species_codes(self.species)
        if codes is None:
            return "all species"
        joiner = " and " if self.species_match == 'all' else " or "
        return joiner.join(f"{pss_schema_config.species[code]['name']} ({code})" for code in codes)

    @property
    def model_id(self):
        ''' The models' id: as given, or made from the selection: pss_<access>_<species codes, or all>[_selection]_<date>,
        e.g. pss_public_ath_20261224 (an SBML SId) '''
        if self._model_id:
            return self._model_id
        if self.access is None:
            return 'pss'
        codes = species_codes(self.species)
        parts = ['pss', self.access, '_'.join(codes) if codes else 'all']
        if self.selection:
            parts.append('selection')
        parts.append(self.export_datetime[:10].replace('-', ''))
        return '_'.join(parts)

    @model_id.setter
    def model_id(self, value):
        self._model_id = value

    @property
    def model_name(self):
        ''' The models' name: as given, or made from the selection, e.g. "PSS (public, Arabidopsis thaliana,
        2026-12-24)", "PSS (restricted, all species, selected reactions, 2026-12-24)" '''
        if self._model_name:
            return self._model_name
        if self.access is None:
            return 'PSS'
        codes = species_codes(self.species)
        joiner = ' and ' if self.species_match == 'all' else ' or '
        parts = [self.access, joiner.join(pss_schema_config.species[c]['name'] for c in codes) if codes else 'all species']
        if self.selection:
            parts.append(f'selected {self.selection}')
        parts.append(self.export_datetime[:10])
        return f"PSS ({', '.join(parts)})"

    @model_name.setter
    def model_name(self, value):
        self._model_name = value

    @property
    def taxa(self):
        ''' The NCBI Taxonomy ids of the species collected for, as CURIEs (taxonomy:3702), every species without a
        species filter: the models' taxon '''
        codes = species_codes(self.species) or tuple(pss_schema_config.species)
        return [f"taxonomy:{pss_schema_config.species[code]['taxonomy']}" for code in codes]

    def model_fixes(self, interactive=False, apply_fixes=True, quiet=False):
        ''' Identify model fixes to the collected reactions, and apply them (apply_fixes), or ask for each
        (interactive), changing the collected reactions (see :mod:`pss_export.model_fixes.model_fixes`):

        1) Fix node 'form' issues by changing input/outputs to active forms.
        2) Add transport reactions for species in multiple compartments.
        3) Add activations from the inactive form for active forms that are only switched off.

        Returns the number of fixes applied; the models note it (model_fixes_applied), and model_fixes_report lists
        them. quiet: print nothing (not with interactive).
        '''
        try:
            from ..model_fixes import ModelFixer
        except ImportError as e:
            raise ImportError(
                "Model fixing needs optional dependencies: "
                "pip install 'pss-export[model-fixing]'") from e

        fixes = ModelFixer(self, apply_fixes=apply_fixes, interactive=interactive, quiet=quiet).identify_model_fixes()
        # interactive: the fixes the user accepted are applied, whatever apply_fixes says
        if apply_fixes or interactive:
            self.model_fixes_applied = (self.model_fixes_applied or 0) + fixes
        return fixes

    def with_model_fixes(self, quiet=True):
        ''' A copy of the collected data with the model fixes applied (pss_export.model_fixes: translation
        products in the active form, transport reactions between compartments, activations of active forms that are
        only switched off), for the "with model fixes"
        variant of the models; this adapter stays as collected (exactly PSS). Made once per collection. quiet (the
        default): the fixing prints nothing, the fixes applied are in the copy's model_fixes_report; quiet=False
        prints what it finds and does (it applies when the copy is made). '''
        if self._with_model_fixes is None:
            fixed = copy.deepcopy(self)
            fixed.model_fixes(apply_fixes=True, interactive=False, quiet=quiet)
            self._with_model_fixes = fixed
        return self._with_model_fixes

    def create_sbml(self,
                    filename=None,
                    entities_table=None,
                    kinetic_laws=False,
                    pathway_groups=True):
        ''' The SBML model (Level 3 Version 2) of the collected reactions. pathway_groups: the pathways as groups
        (SBML Groups package, not required to read the model); the species' pathway notes are written either way. '''

        sbml = SBML(self, kinetic_laws=kinetic_laws, pathway_groups=pathway_groups)

        for reaction_id in self.model_reaction_ids:
            sbml.add_reaction(self.reactions[reaction_id])

        for reaction_id in self.additional_reactions:
            sbml.add_reaction(self.reactions[reaction_id])

        sbml.name_species()
        n_groups = sbml.add_pathway_groups()

        logger.info(f"SBML: {len(sbml.species_ids)} species, {n_groups} pathway groups, "
                    f"{len(sbml.species_types_ids)} species types, {len(sbml.compartment_ids)} compartments, "
                    f"{len(sbml.reaction_ids)} reactions")

        if entities_table:
            sbml.write_entities_table(entities_table)

        return sbml.write(filename)

    def boolean_model(self):
        ''' The Boolean model of the collected reactions (the models' reactions and any added by the model
        fixes): a TabularQual with its species and transitions (rules), for TabularQual and BoolNet '''
        tabqual = TabularQual(self)
        for reaction_id in self.model_reaction_ids + self.additional_reactions:
            tabqual.add_reaction(self.reactions[reaction_id])
        tabqual.create_transitions()
        return tabqual

    def create_boolnet(self, filename, nodes_file=None):
        ''' The Boolean model in the BoolNet format (the TabularQual model's rules; inputs keep their value),
        and optionally its node file (TabularQual.write_nodes). Returns the number of rules. '''
        return create_boolnet(self.boolean_model(), filename, nodes_file)

    def create_tabularqual(self, filename=None):
        ''' The Boolean model as a TabularQual spreadsheet '''

        tabqual = self.boolean_model()

        logger.info(f"TabularQual: {len(tabqual.species_ids)} species, {len(tabqual.compartment_ids)} compartments, "
                    f"{len(tabqual.transitions)} transitions")

        return tabqual.write(filename)

    def create_sbgn(self, filename):
        ''' SBGN-ML (Process Description) of the model reactions, laid out with Graphviz (needs the `sfdp`
        program), with MIRIAM annotations. Returns the number of process nodes. '''
        return sbgn.create_sbgn(self, filename)

    def create_sbgn_newt(self, filename):
        ''' The SBGN-ML map for Newt: as create_sbgn, plus Newt's custom properties (name, location, pathway,
        ...) and colours. Returns the number of process nodes. '''
        return sbgn.create_sbgn(self, filename, newt=True)

    def create_reaction_graph(self, edges_file=None, nodes_file=None):
        ''' The reaction graph (extended SIF): entities and reactions, one edge per participant.
        Returns the number of edges. '''
        return networks.create_reaction_graph(self, edges_file, nodes_file)

    def create_reaction_graph_json(self, filename):
        ''' The reaction graph as one JSON file, {"nodes": [...], "edges": [...]}, with the fields of
        the reaction graph's files: the data of the PSS Explorer. Returns the number of edges. '''
        return networks.create_reaction_graph_json(self, filename)

    def create_interaction_network(self, edges_file=None, nodes_file=None):
        ''' The interaction network (extended SIF): entity -> entity influences through the
        reactions (rules: interaction_rules in pss_export_config.yaml). Returns the number of edges. '''
        return networks.create_interaction_network(self, edges_file, nodes_file)

    def create_gene_network(self, edges_file=None, nodes_file=None):
        ''' The gene network (extended SIF, the interaction network's columns): the interaction
        network with functional clusters expanded into their genes in the species collected for
        (collect_reactions(species=...); not without a species). Returns the number of edges. '''
        return networks.create_gene_network(self, edges_file, nodes_file)

    def create_faidare(self, filename):
        ''' The FAIDARE data discovery file (JSON): an entry per gene and species of the gene clusters in the
        collected reactions; needs a collection without a species filter (collect_reactions(species=None)).
        Returns the number of entries. '''
        return faidare.create_faidare(self, filename)

    def provenance(self, format_key=None, files=None, note=None):
        ''' Where an export comes from, as a dict (JSON-ready): pss-export's version, the database (its URI, without
        user or password), the selection (access, species, reactions or pathways asked for, nodes left out of the
        models), the model, the model fixes applied (model_fixes_report) and the export time; with files (paths), each
        file's name and sha256; with note (free text, e.g. that the database holds curation not yet confirmed), the
        note. Of this adapter: for the "with model fixes" variant, call it on with_model_fixes(). '''
        record = {
            'pss_export_version': pss_export_version(),
            'source': 'PSS, the Plant Stress Signalling knowledge graph (https://skm.nib.si)',
            'database': self.connection_settings['uri'],
            'exported': self.export_datetime,
            'format': format_key,
            'access': self.access,
            'species': self.species_description,
            'species_match': self.species_match,
            'selection': self.requested or 'all reactions',
            'reactions': list(self.reaction_ids),
            'nodes_to_ignore': sorted(self.nodes_to_ignore or []),
            'model_id': self.model_id,
            'model_name': self.model_name,
            'full_species_names': self.full_species_names,
            'model_fixes': self.model_fixes_applied is not None,
            'model_fixes_report': list(self.model_fixes_report),
        }
        if files:
            record['files'] = [{'file': os.path.basename(path),
                                'sha256': hashlib.sha256(open(path, 'rb').read()).hexdigest()}
                               for path in files if path]
        if note:
            record['note'] = note
        return record

    def write_provenance(self, filename, format_key=None, files=None, note=None):
        ''' Write provenance() as JSON; returns the record '''
        record = self.provenance(format_key, files, note=note)
        with open(filename, 'w', encoding='utf-8') as out:
            json.dump(record, out, indent=2, ensure_ascii=True)
            out.write('\n')
        return record

    def export(self, format_key, model_fixes=False, provenance=None, quiet=True, **arguments):
        ''' Write a format of the registry (pss_export.formats) by its key, e.g.
        export("gene-network", edges_file="e.tsv", nodes_file="n.tsv"). The arguments are the
        format's file arguments. model_fixes: the "with model fixes" variant (the formats with
        ExportFormat.model_fixes), from with_model_fixes(); both variants come from one collection.
        provenance: a path to write the export's provenance record to (JSON, see provenance()). quiet (the
        default): the model fixing prints nothing (the fixes applied are in model_fixes_report and the provenance
        record); quiet=False prints what it finds and does. '''
        from ..formats import get_format

        fmt = get_format(format_key)
        allowed = {f.argument for f in fmt.files}
        unknown = set(arguments) - allowed
        if unknown:
            raise ValueError(f"'{format_key}' takes {', '.join(sorted(allowed))}, not {', '.join(sorted(unknown))}")
        if self.access is not None and self.access not in fmt.access:
            raise ValueError(f"'{format_key}' is not available for access '{self.access}'")
        if model_fixes and not fmt.model_fixes:
            raise ValueError(f"'{format_key}' has no variant with model fixes")
        adapter = self.with_model_fixes(quiet=quiet) if model_fixes else self
        result = getattr(adapter, fmt.method)(**arguments)
        if provenance:
            adapter.write_provenance(provenance, format_key, [arguments[f.argument] for f in fmt.files
                                                              if arguments.get(f.argument)])
        return result
