'''

'''

import logging
import re
from copy import copy

from .pss.config import pss_export_config, pss_schema_config
from .pss.pss_reaction_definitions import edge_types, reaction_classes, participant_roles, reaction_subtypes

logger = logging.getLogger(__name__)

#-------------------------------------
#  Helper classes (for nodes and reactions)
#-------------------------------------

class Reaction:
    """
    This is the "Reaction" for SBML, or the "Transition" for SBMLqual/TabularQual
    """
    def __init__(self, reaction_id, reaction_type, reaction_properties, include_conditions=False, include_genes=False, export_notes=None):
        self.id = reaction_id
        self.reaction_id = reaction_id
        self.reaction_type = reaction_type

        # string attributes
        self.reaction_mechanism = reaction_properties.get('reaction_mechanism', None)
        self.evidence_sentence = reaction_properties.get('evidence_sentence', None)
        self.experimental_techniques = reaction_properties.get('experimental_techniques', None)
        self.reaction_effect = reaction_properties.get('reaction_effect', None)

        # list attributes
        self.external_links = reaction_properties.get('external_links', [])

        # export attributes: notes on changes made at export time (model fixes), and whether the reaction was added
        # by the model fixes (then it is not in PSS: no skm: link)
        self.export_notes = export_notes or ""
        self.added_by_model_fixes = False

        self.substrates = []
        self.products = []
        self.modifiers = []
        # the genes of transcription/translation (include_genes): not consumed, so not substrates; SBML writes them
        # as modifiers with the role template, SBGN as necessary stimulation (SBGN PD L1, Fig. 2.42)
        self.templates = []

        # every participant as collected (incl. conditions and gene templates), with its edge type:
        # for the networks (the reaction graph is lossless); the lists above are the ones the models use
        self.participants = []

        # whether the models (SBML, TabularQual, model fixes) include it (see ignore_in_model)
        self.in_model = True

        # Figure out the roles of the reaction participants based on the reaction type
        # (the subtype and SBO terms depend on the participants, see properties below)
        participant_roles.assign_roles(self)

        # settings for preparing reactions
        self.include_conditions = include_conditions
        self.include_genes = include_genes

    def add_export_note(self, note):
        ''' Add a note on a change made at export time (export_notes: the notes joined with '; ') '''
        notes = [n for n in self.export_notes.split('; ') if n]
        if note not in notes:
            self.export_notes = '; '.join(notes + [note])

    def add_edges(self, edge_list):

        for path in edge_list:

            edge = path.relationships[0]
            edge_type = edge.type # edges only have 1 type

            if edge_type not in edge_types.INPUTS + edge_types.OUTPUTS + edge_types.MODIFIERS:
                logger.warning(f"Reaction: {edge_type}, {self.reaction_id}")
                continue

            # the participant as collected (for the lossless exports)
            output = edge_type in edge_types.OUTPUTS
            key = 'target' if output else 'source'
            node = edge.end_node if output else edge.start_node
            participant = Species(node['name'], edge[f'{key}_form'], edge[f'{key}_location'],
                                  edge.get(f'{key}_organ'), edge.get(f'{key}_identifiers'))
            participant.edge_type = edge_type
            self.participants.append(participant)

            # the participants of the models (SBML, TabularQual, ...): copies, as model fixes change them
            if edge_type in edge_types.INPUTS:
                if self.reaction_type in reaction_classes.TRANSCRIPTIONAL_TRANSLATIONAL:
                    if self.include_genes:
                        self.add_template(copy(participant))
                    continue
                self.add_substrate(copy(participant))
            elif output:
                self.add_product(copy(participant))
            else:
                if participant.form == "condition" and not self.include_conditions:
                    continue
                self.add_modifier(copy(participant))

    # The subtype and SBO terms describe the reaction as exported: they are
    # computed from the current participants (after export settings and model
    # fixes), as downstream tools generate rate laws from them.

    @property
    def reaction_subtype(self):
        """ Subtype based on type, mechanism, effect and current participants. """
        return reaction_subtypes.classify(self)

    @property
    def reaction_type_sbo(self):
        """ The reaction's SBO term (int), or None if not configured.

        By subtype, i.e. its type and participants (the result, e.g. activation), not its mechanism. """
        return self._subtype_SBO_term('reaction_type_SBO')

    @property
    def reaction_mechanism_sbo(self):
        """ SBO term for the reaction's mechanism (int), e.g. phosphorylation, or None. """
        mechanism = (self.reaction_mechanism or "").strip().lower()
        term = pss_export_config.reaction_mechanism_to_SBO.get(mechanism)
        return int(term) if term else None

    @property
    def kinetic_law_sbo(self):
        """ SBO term for the kinetic law (int), or None if not configured. """
        return self._subtype_SBO_term('kinetic_law_SBO')

    def _subtype_SBO_term(self, key):
        terms = pss_export_config.reaction_subtype_to_SBO.get(self.reaction_subtype)
        if terms is None:
            return None
        return int(terms[key])

    def ignore_in_model(self, names):
        ''' Leave the nodes `names` out of the model participants (pss_export_config nodes_to_ignore). If that
        empties a side that had participants (all substrates, or all products), the models leave out the whole
        reaction (in_model = False). The networks keep all participants. Returns why the reaction is left out,
        or None. '''
        before = (self.substrates, self.products, self.modifiers, self.templates)
        self.substrates, self.products, self.modifiers, self.templates = [
            [p for p in side if p.name not in names] for side in before]
        if not (self.substrates or self.products or self.modifiers or self.templates) and any(before):
            reason = "all its edges are to ignored nodes"
        elif (before[0] and not self.substrates) or (before[1] and not self.products):
            reason = "all its substrates or products are ignored nodes"
        else:
            return None
        self.in_model = False
        return reason

    def add_substrate(self, substrate):
        self.substrates.append(substrate)

    def add_product(self, product):
        self.products.append(product)

    def add_modifier(self, modifier):
        self.modifiers.append(modifier)

    def add_template(self, template):
        self.templates.append(template)

    def has_modifiers(self):
        return len(self.modifiers) > 0

    def has_substrates(self):
        return len(self.substrates) > 0

    def gene_clusters(self, nodes):
        ''' The names of its participants that are gene clusters (Node.is_gene_cluster; nodes: {name: Node}) '''
        return {p.name for p in self.participants if p.name in nodes and nodes[p.name].is_gene_cluster}

    def has_genes_in(self, nodes, species, ignore=(), match='any'):
        ''' Whether all its gene clusters, and those among the components of its complexes, have genes in the
        species (a code), or with several (a list of codes) in one of them (match 'any') or in each ('all') (abstract clusters, like metabolites, don't decide a reaction's species; nor do the nodes to
        ignore, as if they weren't there) '''
        participants = [p.name for p in self.participants if p.name in nodes and p.name not in ignore]
        clusters = {name for name in participants if nodes[name].is_gene_cluster} | {
            c for name in participants for c in nodes[name].components
            if c in nodes and c not in ignore and nodes[c].is_gene_cluster}
        codes = [species] if isinstance(species, str) else species
        quantifier = {'any': any, 'all': all}[match]
        return quantifier(all(nodes[name].genes(code) for name in clusters) for code in codes)

    def __repr__(self):
        return (f"Reaction(id={self.id}, "
                f"reaction_type={self.reaction_type}, "
                f"substrates={self.substrates}, "
                f"products={self.products}, "
                f"modifiers={self.modifiers})")

class  SpeciesType:
    def __init__(self, name, form=None):
        '''
        Parameters
        ----------
        name: str
            e.g. 'WRKY11'
        form: str
            e.g. 'protein', 'gene', 'complex'
        '''

        self.name = name
        self.form = form.lower()

        self.set_SBO_term()

    def set_id(self, id_):
        ''' Make a unique, short species type id
        '''
        self.id = id_
        return id_

    def set_SBO_term(self):
        """ Set the SBO term for the species type based on its form. """
        if self.form in pss_export_config.node_form_to_SBO:
            self.sbo_term = int(pss_export_config.node_form_to_SBO[self.form])
        else:
            self.sbo_term = None

    def __repr__(self):
        return f"SpeciesType(name={self.name}, form={self.form})"


class Node:
    """
    A PSS entity (one per name) with its annotations, as collected.
    """
    def __init__(self, name, labels=None, short_name=None, display_label=None, synonyms=None, description=None,
                 additional_information=None, pathway=None, all_pathways=None, external_links=None,
                 functional_cluster_id=None, homologues=None, components=None, mapman=None):
        self.name = name
        self.labels = labels or []
        self.short_name = short_name
        self._display_label = display_label
        self._synonyms = synonyms or []
        self.description = description
        self.additional_information = additional_information
        self.pathway = pathway
        self.all_pathways = all_pathways or []
        self.external_links = external_links or []
        self.functional_cluster_id = functional_cluster_id
        self.homologues = homologues or {}      # {species: [gene ids]}
        self.components = components or []      # a complex's components (node names)
        self.mapman = mapman or []              # MapMan4 bins of its Arabidopsis genes: '<code>_<full name>'

    @property
    def type(self):
        """ The most specific class label (pss_schema_config node_types) """
        return next((label for label in pss_schema_config.node_types if label in self.labels), None)

    @property
    def is_functional_cluster(self):
        return 'FunctionalCluster' in self.labels

    @property
    def is_gene_cluster(self):
        ''' Whether the node is a functional cluster of genes (homologues).

        Abstract clusters (PlantAbstract) have no genes: like metabolites, they are in a species when their
        reactions are (their species property is not kept up to date), and they stay named nodes in the gene
        network. '''
        return self.is_functional_cluster and 'PlantAbstract' not in self.labels

    @property
    def display_label(self):
        """ As in the database (the short name for functional clusters, the name for other nodes);
        if not set, the short name, or the name without [...] """
        return self._display_label or self.short_name or IDTracker.get_display_label(self.name)

    @property
    def synonyms(self):
        """ Its short name and its synonyms (without duplicates) """
        return list(dict.fromkeys(s for s in [self.short_name] + list(self._synonyms) if s))

    def genes(self, species):
        """ Its genes in the species (from its homologue list) """
        return list(self.homologues.get(species) or [])

    def links(self, species):
        """ Its database links, as a new list of identifiers.org CURIEs (as PSS stores them, #42): its
        external links (curated, whatever the species), its functional cluster (skm:) and, for Arabidopsis
        (species: the codes exported for, with 'ath' among them), its genes from the homologue list
        (tair.name:), without duplicates. """
        links = list(self.external_links)
        if self.functional_cluster_id:
            links.append(f"skm:{self.functional_cluster_id}")
        if species is not None and 'ath' in ([species] if isinstance(species, str) else species):
            links += [f"tair.name:{gene}" for gene in self.genes('ath')]
        return list(dict.fromkeys(links))

    def __repr__(self):
        return f"Node(name={self.name}, type={self.type})"


class Species:
    def __init__(self, name, form, compartment, organ=None, identifiers=None):
        '''
        Parameters
        ----------
        name: str
            e.g. 'WRKY11'
        form: str
            e.g. 'protein', 'gene', 'complex'
        compartment: str
            e.g. 'cytoplasm', 'nucleus', 'extracellular'
        organ: str
            e.g. 'leaf', 'putative:leaf'
        identifiers: list
            the participant's own genes, where curated (e.g. ['AT3G03990'] of a functional cluster)
        '''

        self.name = name
        self.form = form

        self.label = self.name.split("[")[0]

        # the location as curated; a "putative:" prefix marks a location that isn't certain
        self.location_putative = bool(compartment) and compartment.startswith("putative:")
        self.location = compartment.removeprefix("putative:") if compartment else None

        # the organ or tissue as curated, also with a "putative:" prefix
        self.organ_putative = bool(organ) and organ.startswith("putative:")
        self.organ = organ.removeprefix("putative:") if organ else None
        self.identifiers = list(identifiers or [])

        # the compartment in the models (SBML, SBGN, ...): without a (known) location, the cytoplasm
        self.compartment = self.location if self.location not in (None, "unknown") else "cytoplasm"

        # the edge type it takes part with (SUBSTRATE, ACTIVATES, ...), set when collected
        self.edge_type = None

        if self.form == "gene":
            self.constant = True
        else:
            self.constant = False

        self.set_SBO_term()

    def set_id(self, id_):
        self.id = id_
        return id_

    def set_SBO_term(self):
        """ Set the SBO term for the species type based on its form. """
        if self.form in pss_export_config.node_form_to_SBO:
            self.sbo_term = int(pss_export_config.node_form_to_SBO[self.form])
        else:
            self.sbo_term = None

    def __repr__(self):
        return f"Species(id={self.id}, name={self.name}, form={self.form}, compartment={self.compartment})"

class SpeciesReference():
    def __init__(self, species, stoichiometry=1, role=None):
        '''
        Parameters
        ----------
        species: Species
            The species object.
        stoichiometry: int
            The stoichiometry of the species in the reaction. // not relevant for modifiers.
            Default is 1.
        '''
        self.species = species
        self.stoichiometry = stoichiometry
        self.role = role

        self.set_SBO_term()

    def set_SBO_term(self):
        """ Set the SBO term for the species role. """
        if self.role in pss_export_config.node_role_to_SBO:
            self.sbo_term = int(pss_export_config.node_role_to_SBO[self.role])
        else:
            self.sbo_term = None

    def __repr__(self):
        return f"SpeciesReference(name={self.name}, form={self.form}, compartment={self.compartment}, stoichiometry={self.stoichiometry}, role={self.role})"


#-------------------------------------
#  Naming/identifier functions
#-------------------------------------

def compartment_id(compartment):
    ''' A compartment's id, the same in every format (SBML, SBGN-ML, TabularQual, BoolNet's node file): its PSS name
    with anything but letters, digits and _ as _, e.g. endoplasmic_reticulum (an SBML SId) '''
    return re.sub('[^0-9a-zA-Z_]', '_', compartment)


class IDTracker:
    """ A class to track and create IDs for species, species_types, and reactions,
    to ensure unique IDs are generated for each.
    """

    def __init__(self, location=True, verbose=False):
        '''
        Parameters
        ----------
        location: bool
            Whether to include location in species IDs.
            Default is True.
        '''

        self.verbose = verbose
        self.location = location

        self.species_ids = {}
        self.reaction_ids = {}

        self.species_types_ids = {}
        self.compartment_ids = {}

        self.counters = {
            'species_type': 0,
            'species':0,
            'reaction': 0,
            'compartment': 0,
        }


    def write_entities_table(self, filename, delim="\t"):
        """ Writes a table of all entities with their IDs and attributes. """

        with open(filename, 'w') as f:
            f.write(f"id{delim}type{delim}name{delim}form{delim}compartment\n")

            for (name, form, compartment), id_ in self.species_ids.items():
                s = delim.join([
                    id_,
                    'species',
                    name,
                    form,
                    compartment,
                ])
                f.write(f"{s}\n")

            for (name, form), id_ in self.species_types_ids.items():
                s = delim.join([
                    id_,
                    'species_type',
                    name,
                    form,
                    '',
                    ''
                ])
                f.write(f"{s}\n")

            for compartment, id_ in self.compartment_ids.items():
                s = delim.join([
                    id_,
                    'compartment',
                    '',
                    '',
                    compartment
                ])
                f.write(f"{s}\n")

            for reaction_id, id_ in self.reaction_ids.items():
                s = delim.join([
                    id_,
                    'reaction',
                    reaction_id,
                    '',
                    ''
                ])
                f.write(f"{s}\n")

            return filename

    def species_names(self, nodes):
        ''' {species id: full name}: the node's display label, form and compartment, e.g. "PP2C (protein_active,
        cytoplasm)" (no compartment when the export has none); two nodes with one display label: the id added, e.g.
        "A (protein, cytoplasm) [s_A_cyt_p_1]", so that each name is unique. nodes: the collected nodes, by name. '''
        names = {}
        for (name, form, compartment), id_ in self.species_ids.items():
            label = (nodes.get(name) or Node(name)).display_label
            details = [form] + ([compartment] if compartment and compartment != 'none' else [])
            names[id_] = f"{label} ({', '.join(details)})"
        counts = {}
        for name in names.values():
            counts[name] = counts.get(name, 0) + 1
        return {id_: name if counts[name] == 1 else f"{name} [{id_}]" for id_, name in names.items()}

    def get_species_id(self, species):
        '''
        Returns the ID of a species.
        If the species already has an ID in the tracker, it returns that ID and a status of 1.
        If the species does not have an ID, it creates a new ID,
        and returns the new ID with a status of 0.
        '''

        if not self.location:
            # ignore compartment for species ID by setting all of them to 'none'
            compartment = 'none'
        else:
            compartment = species.compartment

        if (id_ := self.species_ids.get((species.name, species.form, compartment))) is not None:
            return id_, 1

        # "s_": SBML ids can't start with a digit (e.g. 12-OH-JA-Ile, 4CL)
        id_ = f"s_{self.remove_nonalphanum(self.get_display_label(species.name))}"\
              f"_{pss_export_config.compartment_to_short[compartment]}"\
              f"_{pss_export_config.node_form_to_short[species.form]}"

        # make sure ID does not exist in idtracker.species_ids
        while id_ in self.species_ids.values():

            if self.verbose:
                # print all the species details to see why it possible duplicated
                logger.info(f"Duplicate species ID found: {id_} for species {species}")

                # list the duplicated species
                for (name, form, compartment), existing_id in self.species_ids.items():
                    if existing_id == id_:
                        logger.info("Existing species with same ID:")
                        logger.info(f" - species.name: {name}")
                        logger.info(f" - species.form: {form}")
                        logger.info(f" - species.compartment: {compartment}")

            id_ += '_1'

        return id_, 0

    def get_reaction_id(self, reaction):
        return self.reaction_ids.get(reaction.id)

    def get_species_type_id(self, species_type):

        if (id_ := self.species_types_ids.get((species_type.name, species_type.form))) is not None:
            return id_, 1

        id_ = f"s_{IDTracker.remove_nonalphanum(IDTracker.get_display_label(self.name))}"\
              f"_{pss_export_config.node_form_to_short[self.form]}"

        # make sure ID does not exist in idtracker.species_types_ids
        while id_ in self.species_types_ids.values():

            if self.verbose:
                # print all the species_type details to see why it possible duplicated
                logger.info(f"Duplicate species type ID found: {id_} for species type {species_type}")

                # list the duplicated species types
                for (name, form), existing_id in self.species_types_ids.items():
                    if existing_id == id_:
                        logger.info("Existing species type with same ID:")
                        logger.info(f" - species_type.name: {name}")
                        logger.info(f" - species_type.form: {form}")

            id_ += '_1'

        return id_, 0

    def get_compartment_id(self, compartment):
        '''
        Returns the ID of a compartment.
        If the compartment already has an ID, it returns that ID and a status of 1.
        If the compartment does not have an ID, it creates a new ID,
        and returns the new ID with a status of 0.
        '''
        if (id_ := self.compartment_ids.get(compartment)) is not None:
            return id_, 1
        # create a new compartment ID
        return self.create_compartment_id(compartment), 0

    def set_species_id(self, species, id_):

        if not self.location:
            # ignore compartment for species ID by setting all of them to 'none'
            compartment = 'none'
        else:
            compartment = species.compartment

        self.species_ids[(species.name, species.form, compartment)] = id_
        self.counters['species'] += 1

    def set_reaction_id(self, reaction, id_):
        self.reaction_ids[reaction.id] = id_
        self.counters['reaction'] += 1

    def set_species_type_id(self, species_type, id_):
        self.species_types_ids[(species_type.name, species_type.form)] = id_
        self.counters['species_type'] += 1

    def set_compartment_id(self, compartment, id_):
        self.compartment_ids[compartment] = id_
        self.counters['compartment'] += 1

    @staticmethod
    def get_display_label(name):
        m = re.match(r"(.*)\[(.*)\]$", name)
        if m:
            new_name = m.groups()[0]
        else:
            new_name = name

        return new_name

    @staticmethod
    def remove_nonalphanum(name):
        ''' Remove non-alphanumeric characters from a string.
        Replace them with an underscore.
        This is used to create unique IDs.
        '''
        return re.sub('[^0-9a-zA-Z_]+', '', name)

    def create_compartment_id(self, compartment):
        ''' The compartment's id in every format (compartment_id) '''
        return compartment_id(compartment)


#---------------------
#  Other helper classes
#---------------------

class Person:

    def __init__(self, family_name=None, given_name=None, organization=None, email=None):

        self.family_name = family_name.strip() if family_name else None
        self.given_name = given_name.strip() if given_name else None
        self.organization = organization.strip() if organization else None
        self.email = email.strip() if email else None

    def __repr__(self):
        return f"Person(family_name={self.family_name}, given_name={self.given_name}, organization={self.organization}, email={self.email})"

