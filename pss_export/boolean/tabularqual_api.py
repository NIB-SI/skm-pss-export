'''
Use https://github.com/sys-bio/TabularQual to export table

'''

import logging
from collections import defaultdict
from importlib import resources
from typing import Dict, Any, Tuple, List, Set, Protocol, Optional

from tabularqual.types import QualModel, ModelInfo
from tabularqual.types import Species as TabularQualSpecies

from tabularqual.types import Transition as TabularQualTransition
from tabularqual.types import InteractionEvidence as TabularQualInteractionEvidence
from tabularqual.types import Person as TabularQualPerson

from tabularqual.spreadsheet_writer import write_spreadsheet

from ..entity_classes import IDTracker, Node, Species, SpeciesType, SpeciesReference, Reaction
from ..pss.pss_reaction_definitions import reaction_types
from .boolean import reaction_label, reaction_rule_constructor, rule_composer

from ..annotations.annotation_manager import node_annotations, transition_annotations
from ..networks.network_api import gene_columns
from ..pss.config import species_codes
from ..utils import MODEL_FIXES_NOTE, write_tsv

logger = logging.getLogger(__name__)

# the node file (TabularQual.write_nodes, also BoolNet's): a row per species of the model; the gene columns follow
# the networks' (gene_columns: 'genes' for one species, else <code>_homologues per species) before 'components'
NODE_COLUMNS = ['id', 'name', 'display_label', 'node', 'functional_cluster', 'node_type', 'form', 'compartment',
                'input', 'reactions', 'components']

def tabularqual_annotations(annotated):
    ''' (qualifier, curie) pairs for TabularQual (its qualifiers are all bqbiol), and the links that could not be
    used '''
    annotations, skipped_links = annotated
    return [(a.qualifier, a.reference) for a in annotations], skipped_links

#-------------------------------------
# TabularQual
#-------------------------------------

class TabularQual(IDTracker):

    def __init__(self, pss_adapter):
        '''


        '''

        IDTracker.__init__(self)

        self.pss_adapter = pss_adapter

        self.rules = defaultdict(lambda: {"activation":[], "inhibition":[]})
        self.rules_rx = defaultdict(list)
        # the products of transcriptional/translational repressions: made from their gene (rule_composer)
        self.made_from_gene = set()

        self.species_dict = {}
        self.transitions = []
        self.interactions = []

    def to_QualModel(self):
        return QualModel(
            model=self.create_model_info(),
            species=self.species_dict,
            transitions=self.transitions,
            interactions=self.interactions
        )

    def write(self, filename):
        ''' Write TabularQual spreadsheet to file '''

        qualmodel = self.to_QualModel()

        # use the template in "resources" folder
        # resources/tabular_qual_pss_template.xlsx

        template_path = None #resources.files('pss_export.resources') / 'tabular_qual_pss_template.xlsx'

        # print(template)
        # print(template.exists())

        write_spreadsheet(qualmodel, filename, template_path=template_path)

    def create_model_info(self):

        """Prepare model-level information"""

        model_id = self.pss_adapter.model_id
        name = self.pss_adapter.model_name

        notes = [self.pss_adapter.model_description, f"Species: {self.pss_adapter.species_description}"]
        if self.pss_adapter.model_fixes_applied is not None:
            notes.append("Model fixes: " + MODEL_FIXES_NOTE.format(n=self.pss_adapter.model_fixes_applied, marked="marked in the transitions' notes"))
        versions = [self.pss_adapter.model_version or "1.0.0"]

        source_urls = ["https://skm.nib.si"]
        described_by = [] # "Publication"
        derived_from = [] # "Origin_publication"
        biological_processes = []
        taxons = self.pss_adapter.taxa
        created_iso = self.pss_adapter.export_datetime
        modified_iso = created_iso     # (else TabularQual writes the time of writing)
        creators = [TabularQualPerson(
            family_name=creator.family_name,
            given_name=creator.given_name,
            organization=creator.organization,
            email=creator.email
        ) for creator in self.pss_adapter.creators]
        contributors = []

        return ModelInfo(
            model_id=model_id,
            name=name,
            source_urls=source_urls,
            described_by=described_by,
            derived_from=derived_from,
            biological_processes=biological_processes,
            taxons=taxons,
            created_iso=created_iso,
            modified_iso=modified_iso,
            creators=creators,
            contributors=contributors,
            versions=versions,
            notes=notes
        )


    def get_tabularqual_species(self, species):
        """Prepare species-level information"""

        species_id, status =  self.get_species_id(species) # look up the id in the IDTracker

        if status == 1:
            species.set_id(species_id)
            return species_id

        # its links (external links, functional cluster, Arabidopsis genes; a complex's components)
        node = self.pss_adapter.nodes.get(species.name) or Node(species.name)
        annotations, skipped_links = tabularqual_annotations(
            node_annotations(node, self.pss_adapter.nodes, self.pss_adapter.species))

        # Optional: Print tracking alerts for your skipped items
        for skipped in skipped_links:
            logger.warning(f"TabularQual: warning, skipping or could not parse external link for species {species.name}: {skipped}")


        notes = []

        # "description" as note 1
        description = node.description
        if description:
            notes.append((f"description:{description}"))

        # "form as note 2
        form = species.form
        if form:
            notes.append((f"species form:{form}"))

        # "additional_information" as note 3
        additional_information = node.additional_information
        if additional_information:
            notes.append((f"additional_information:{additional_information}"))

        # MapMan bins as note 4
        if node.mapman:
            notes.append(f"mapman:{';'.join(node.mapman)}")

        tabqual_species = TabularQualSpecies(
            species_id=species_id,
            name=species.label,     # until create_transitions() names the species
            compartment=self.tabularqual_compartment(species.compartment),
            constant=species.constant,
            initial_level=None,
            max_level=None,
            annotations=annotations,
            notes=notes,
        )

        self.set_species_id(species, species_id)
        species.set_id(species_id)

        self.species_dict[species_id] = tabqual_species

        # print(f"TabularQual: species id: {species.name} --> {species_id}", species.compartment, species.form, species.sbo_term)


        return species_id

    def tabularqual_compartment(self, compartment):
        ''' The compartment's id (IDTracker.get_compartment_id: the same as SBML's) '''
        id_, known = self.get_compartment_id(compartment)
        if not known:
            self.set_compartment_id(compartment, id_)
        return id_


    def add_reaction(self, reaction):

        # each reaction has ~4 nodes and ~3 arcs
        # substrate 1/+, product 1/+, process 1, modifier 1/+ nodes

        if reaction.reaction_type == 'unknown':
            # current_app.logger.info(f"{reaction_id}, undefined reaction type")
            logger.warning(f"TabularQual: {reaction.reaction_id}, unknown reaction type")

        # (1) create reaction object
        if reaction.reaction_id in self.reaction_ids:
            logger.warning(f"TabularQual: {reaction.reaction_id}, already exists")
            return -1

        # (2) substrate glyphs and arcs
        # (substrate)-[consumption]->(reaction)
        for species in reaction.substrates:
            # print("TabularQual: substrate species:", species.name)
            self.get_tabularqual_species(species)

        # (3) product glyphs and arcs
        # (reaction)-[production]->(product)
        for species in reaction.products:
            # print("TabularQual: product species:", species.name)
            self.get_tabularqual_species(species)

        # (4) modifier glyphs and arcs
        # (modifier)-[modifies]->(reaction)
        for species in reaction.modifiers:
            # print("TabularQual: modifier species:", species.name)
            self.get_tabularqual_species(species)

        # gene templates (include_genes): species without a rule of their own, in no transition's rule (as before)
        for species in reaction.templates:
            self.get_tabularqual_species(species)

        rule_constructor = reaction_rule_constructor(reaction)
        if rule_constructor is None:
            logger.warning(f"TabularQual: {reaction.reaction_id}, could not construct reaction rule")
            return -1

        reaction_rules = rule_constructor(reaction)

        # print("TabularQual: reaction rules:", reaction.reaction_id, reaction_rules)

        if not reaction_rules:
            logger.warning(f"TabularQual: {reaction.reaction_id}, no reaction rule generated")
            return

        for target in sorted(reaction_rules):
            self.rules[target][reaction.reaction_effect].append(reaction_rules[target])
            self.rules_rx[target].append(reaction.reaction_id)
        if reaction.reaction_type == reaction_types.TRANSCRIPTIONAL_TRANSLATIONAL_REPRESSION:
            self.made_from_gene.update(reaction_rules)

    def node_columns(self):
        ''' The columns of the node file: NODE_COLUMNS, with the gene columns of the species collected for '''
        return NODE_COLUMNS + gene_columns(self.pss_adapter.species)

    def nodes_table(self):
        ''' A row per species (dicts, node_columns()), sorted by id: its id and name (as in the model), the
        PSS node (name, display label, functional cluster id, type), form and compartment, whether it is an input
        (no rule) and the reactions its rule is built from, a complex's components, and its genes in the species
        collected for (as the networks' node files). After create_transitions(). '''
        nodes = self.pss_adapter.nodes
        genes = gene_columns(self.pss_adapter.species)
        rows = []
        for (name, form, compartment), species_id in self.species_ids.items():
            node = nodes.get(name) or Node(name)
            row = {'id': species_id, 'name': self.species_dict[species_id].name,
                   'display_label': node.display_label, 'node': name,
                   'functional_cluster': node.functional_cluster_id, 'node_type': node.type,
                   'form': form, 'compartment': self.compartment_ids.get(compartment, compartment), 'input': species_id not in self.rules_rx,
                   'reactions': self.rules_rx.get(species_id, []), 'components': node.components}
            if genes == ['genes']:
                row['genes'] = node.genes(species_codes(self.pss_adapter.species)[0])
            else:
                row.update({column: node.genes(column.removesuffix('_homologues')) for column in genes})
            rows.append(row)
        return sorted(rows, key=lambda row: row['id'])

    def write_nodes(self, filename):
        ''' Write nodes_table() as a TSV file (lists joined with ``|``); returns the number of species '''
        rows = self.nodes_table()
        write_tsv(filename, self.node_columns(), rows)
        return len(rows)

    def create_transitions(self):
        ''' Create TabularQual Transitions from the collected rules '''

        for species_id, rule_dict in self.rules.items():

            # print("TabularQual: creating transition for species:", species_id)

            activation_rules = rule_dict["activation"]
            inhibition_rules = rule_dict["inhibition"]

            update_function = rule_composer(species_id, activation_rules, inhibition_rules,
                                            made_from_gene=species_id in self.made_from_gene)

            transition_id = f"tr_{species_id}"

            # reactions in this transition
            reactions = [self.pss_adapter.reactions[reaction_id] for reaction_id in self.rules_rx[species_id]]

            # the reactions' links (the same reference is often given for several of them), and the reactions in SKM
            annotations, skipped_links = tabularqual_annotations(transition_annotations(reactions))

            # Optional: Print tracking alerts for your skipped items
            for skipped in skipped_links:
                logger.warning(f"TabularQual: warning, skipping or could not parse external link for species {species_id}: {skipped}")

            # notes -- generate a note based on how the transition was produced (e.g. if multiple reactions combined...)
            labels = [reaction_label(reaction) for reaction in reactions]
            if len(reactions) > 1:
                notes = [f"Transition rule composed from {len(reactions)} reactions: {', '.join(labels)}"]
            else:
                notes = [f"Transition rule generated from reaction: {labels[0]}"]

            transition = TabularQualTransition(
                transition_id=transition_id,
                target=species_id,
                name=None,
                level=1,
                rule=update_function,
                annotations=annotations,
                notes=notes
            )

            self.transitions.append(transition)

        # with the adapter's full_species_names, the full names (IDTracker.species_names: label, form, compartment),
        # known once all species are in; else the label
        if self.pss_adapter.full_species_names:
            names = self.species_names(self.pss_adapter.nodes)
            for species_id, species in self.species_dict.items():
                species.name = names[species_id]

