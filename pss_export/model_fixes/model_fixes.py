'''
Model fixes: export-time changes that connect the parts of the models that PSS leaves disconnected.

The models made from PSS (SBML, TabularQual, BoolNet, SBGN) have three issues that leave parts of them disconnected:

1) A protein or complex occurs in an inactive and an active form (e.g. ``protein`` made by a translation,
   ``protein_active`` as a modifier downstream), with no reaction between them (e.g. a protein activation).
2) A node occurs in several compartments, as different species, with no transport between them.
3) An active form is only switched off (deactivated, degraded, bound) and never activated, while its inactive form is
   in the model. In the Boolean models it keeps its initial value until it is switched off, and is never switched on
   again.

The fixes, in this order:

1) **Forms.** The unmodified form is taken to be the active one (no activation needed). For a node whose inactive
   and active forms are not connected (in two separate parts; with more, no fix is suggested):

   a) the translation/transcription reactions that make the protein make ``protein_active`` instead;
   b) else, the binding/oligomerisation reactions that use the protein use ``protein_active`` instead;
   c) for a complex, the binding/oligomerisation reactions that make it make ``complex_active`` instead.

   Repeated until nothing is left to fix (at most five rounds).
2) **Compartments.** For each form of a node whose compartments are not connected (not for genes: they are not
   transported), transport reactions are added:

   a) to a compartment where it is used (substrate or modifier) but not made, from the one where it is made;
   b) from a compartment where it is made but not used, to where it is used;
   c) else, for proteins, from the endoplasmic reticulum to the cytoplasm;
   d) as a last resort, from the cytoplasm to where it is used.

   "Made" leaves out transports and deactivations: a deactivation returns the protein to its inactive form where it
   is, and in the Boolean rules only switches its substrate off, so it is no source to transport from (a transport
   from it would replace the inactive pool where the protein is used, an input of the Boolean model, by a copy of a
   pool that nothing makes).

   Repeated until nothing is left to fix (at most five rounds).
3) **Activations.** For each active form (``protein_active``, ``complex_active``) that is the target of an inhibition
   but the product of no activation, and whose inactive form (same compartment) is in the model, an activation from
   the inactive form is added (a protein activation, no modifier). Its Boolean rule is then: the inactive form and
   none of the inhibitions.
'''

from collections import defaultdict
from rich.console import Console
import networkx as nx

from ..pss.pss_reaction_definitions import reaction_types, reaction_classes
from ..pss.config import pss_export_config

from ..entity_classes import IDTracker, Reaction, Species
from .graph import Graph, GraphVisualizer


def _plt():
    ''' matplotlib, only for the interactive mode (the model-fixing-plots extra; the plots are laid out with
    pygraphviz, checked here too, so that a missing one fails before the first question) '''
    try:
        import matplotlib.pyplot as plt
        import pygraphviz  # noqa: F401
    except ImportError as e:
        raise ImportError(f"The interactive model fixing needs matplotlib and pygraphviz ({e.name or e}): "
                          "pip install 'pss-export[model-fixing-plots]' (pygraphviz needs Graphviz)") from e
    return plt


class ModelFixTypes:
    """Class to hold different types of fixes and their explanations."""

    # Define fix types as class attributes
    FORM_PROTEIN_PRODUCT_ACTIVE = "fix-form:protein-product-active"
    FORM_COMPLEX_SUBSTRATE_ACTIVE = "fix-form:complex-substrate-active"
    FORM_COMPLEX_PRODUCT_ACTIVE = "fix-form:complex-product-active"

    LOC_TRANSPORT_TO_CONSUMED = "fix-loc:transport-to-consumed-compartment"
    LOC_TRANSPORT_FROM_PRODUCED = "fix-loc:transport-from-produced-compartment"
    LOC_TRANSPORT_PROTEIN_ER_TO_CYT = "fix-loc:protein-er-to-cyt"
    LOC_TRANSPORT_FROM_CYT = "fix-loc:from-cyt"

    FORM_ACTIVATION_FROM_INACTIVE = "fix-form:activation-from-inactive"

    # Explanations for each fix type
    _explanations = {
        FORM_PROTEIN_PRODUCT_ACTIVE: "Change the output of these transcription/translation reactions from 'protein' to 'protein_active'.",
        FORM_COMPLEX_SUBSTRATE_ACTIVE: "Change the substrate of these binding/oligomerisation reactions to 'protein_active' form. ",
        FORM_COMPLEX_PRODUCT_ACTIVE: "Change the output of these binding/oligomerisation reactions to 'complex_active' form. ",

        LOC_TRANSPORT_TO_CONSUMED: "Based on where node is consumed, add new transport reaction(s), transporting node from where it is produced to where it is consumed.",
        LOC_TRANSPORT_FROM_PRODUCED: "Based on where node is produced, add new transport reaction(s), transporting node from where it is produced to where it is consumed.",
        LOC_TRANSPORT_PROTEIN_ER_TO_CYT: "For proteins, if it exists in the 'endoplasmic reticulum' and is consumed in the 'cytoplasm', transport it from the 'endoplasmic reticulum' to the 'cytoplasm'.",
        LOC_TRANSPORT_FROM_CYT: "As last resort, if node exists in the 'cytoplasm' and is consumed elsewhere, transport if from the 'cytoplasm' to all consuming compartments, where it is not already present.",

        FORM_ACTIVATION_FROM_INACTIVE: "An active form that is only switched off (deactivated, degraded, bound) and never activated, while its inactive form is in the model: add an activation from the inactive form (inactive -> active, no modifier)."
    }

    @classmethod
    def get_explanation(cls, fix_type):
        """Get the explanation for a given fix type."""
        return cls._explanations.get(fix_type, "Unknown fix type.") + f" ({fix_type})"

    # What a fix did, for the notes of the reactions it changed or added (export_notes)
    _notes = {
        FORM_PROTEIN_PRODUCT_ACTIVE: "the product is made in its active form (protein_active), where it is used",
        FORM_COMPLEX_SUBSTRATE_ACTIVE: "the substrate is the active protein form (protein_active)",
        FORM_COMPLEX_PRODUCT_ACTIVE: "the product is the active complex form (complex_active)",
        LOC_TRANSPORT_TO_CONSUMED: "transport to where the node is used, from where it is made",
        LOC_TRANSPORT_FROM_PRODUCED: "transport from where the node is made, to where it is used",
        LOC_TRANSPORT_PROTEIN_ER_TO_CYT: "transport of the protein from the endoplasmic reticulum to the cytoplasm",
        LOC_TRANSPORT_FROM_CYT: "transport from the cytoplasm to where the node is used",
        FORM_ACTIVATION_FROM_INACTIVE: "activation from the inactive form (the active form was only switched off)",
    }

    @classmethod
    def get_note(cls, fix_type, added=False):
        ''' The note of a reaction that a fix changed, or added (then it is not in PSS) '''
        what = 'Added by pss-export (model fix), not in PSS' if added else 'Changed by pss-export (model fix)'
        return f"{what}: {cls._notes.get(fix_type, 'unknown fix')} ({fix_type})"


class ReactionFix:
    '''Hold the info to be able to apply a reaction fix later.'''

    def __init__(self,
                 reaction_id,
                 species_role,
                 name,
                 new_form=None,
                 new_location=None,
                 fix_type='model-fix'):
        '''
        Parameters
        ----------
        reaction_id: str
        species_role: 'substrate', 'product', or 'modifier'
        name: str
        new_form: str or None
        new_location: str or None
        fix_type: str
        '''

        if new_location and new_form:
            raise ValueError("Cannot specify both new_form and new_location.")

        self.reaction_id = reaction_id
        self.species_role = species_role
        self.name = name
        self.new_form = new_form
        self.new_location = new_location
        self.fix_type = fix_type

    def __repr__(self):
        if self.new_form:
            change_str = f"new_form='{self.new_form}'"
        elif self.new_location:
            change_str = f"new_location='{self.new_location}'"
        else:
            change_str = "no change specified"
        return f"""ReactionFix(reaction_id='{self.reaction_id}', species_role='{self.species_role}', name='{self.name.split("[")[0]}', {change_str})"""


class TransportReaction:
    '''Hold the information to create a new transport reaction.'''

    def __init__(self,
                 name,
                 form,
                 source_compartment,
                 target_compartment,
                 fix_type='model-fix'):
        '''
        Parameters
        ----------
        species_name: str
            The name of the node to be transported.
        form: str
            The form of the species (e.g., 'protein', 'protein_active').
        source_compartment: str
            The compartment where the species originates.
        target_compartment: str
            The compartment where the species is transported to.
        '''
        self.name = name
        self.form = form
        self.source_compartment = source_compartment
        self.target_compartment = target_compartment
        self.fix_type = fix_type

    def __repr__(self):
        return (
            f"""TransportReaction(name='{self.name.split("[")[0]}', form='{self.form}', """
            f"""source_compartment='{self.source_compartment}', target_compartment='{self.target_compartment}')"""
        )

class ActivationReaction:
    '''Hold the information to create a new activation reaction, from the inactive to the active form.'''

    inactive_forms = {'protein_active': 'protein', 'complex_active': 'complex'}

    def __init__(self,
                 name,
                 form,
                 compartment,
                 fix_type=ModelFixTypes.FORM_ACTIVATION_FROM_INACTIVE):
        '''
        Parameters
        ----------
        name: str
            The name of the node to be activated.
        form: str
            The active form ('protein_active' or 'complex_active').
        compartment: str
            The compartment of both forms.
        '''
        self.name = name
        self.form = form
        self.inactive_form = self.inactive_forms[form]
        self.compartment = compartment
        self.fix_type = fix_type

    def __repr__(self):
        return (
            f"""ActivationReaction(name='{self.name.split("[")[0]}', form='{self.inactive_form}' -> '{self.form}', """
            f"""compartment='{self.compartment}')"""
        )

class ModelFixer:

    def __init__(self, pss_adapter, interactive=False, apply_fixes=True, quiet=False):
        ''' quiet: print nothing (the fixes applied are in the adapter's model_fixes_report); not with interactive '''
        if quiet and interactive:
            raise ValueError("interactive model fixing can't be quiet")
        self.pss_adapter = pss_adapter
        self.interactive = interactive
        self.apply_fixes = apply_fixes
        self.console = Console(quiet=quiet)

    def identify_model_fixes(self, max_iterations=5):
        ''' Identify and optionally apply model fixes to the collected reactions.
        Parameters
        ----------
        pss_adapter: PSSAdapter
        interactive: bool
            If True, show plots and ask user to confirm fixes.
        apply_fixes: bool
            If True, apply the fixes to the pss_adapter (only relevant if interactive is False).
        '''
        self.console.rule("[bold red]Starting model fixing")

        # 1) Fix protein activation issues, ignoring location for now
        self.console.print(
            "Step 1: Fixing node 'form' issues, ignoring location for now.")

        # rerun the form fixing until no more fixes are found or we reach a max number of iterations
        self.console.print(
            f"Running form fixing until no more fixes are found (max {max_iterations} iterations)."
        )

        if self.interactive:
            _plt().ion()

        num_form_fixes_applied = 0
        for iteration in range(max_iterations):
            if iteration > 0:
                self.console.print("Rerunning to check for more fixes...\n")
            self.console.print(f"Iteration {iteration + 1}:")
            num_form_fixes_applied_here = self._identify_model_fixes(
                part='form')
            if num_form_fixes_applied_here == 0:
                break

            num_form_fixes_applied += num_form_fixes_applied_here
            self.console.print(f"Applied {num_form_fixes_applied} fixes\n")

        if num_form_fixes_applied_here > 0:
            self.console.print("Max iterations reached, stopping.")

        self.console.print(
            f"Step 1 complete, applied {num_form_fixes_applied} fixes to species forms.\n"
        )

        # 2) Fix location issues
        self.console.print("Step 2: Fixing node 'location' issues.")

        # rerun the location fixing until no more fixes are found or we reach a max number of iterations
        self.console.print(
            f"Running location fixing until no more fixes are found (max {max_iterations} iterations)."
        )

        num_location_fixes_applied = 0
        for iteration in range(max_iterations):
            if iteration > 0:
                self.console.print("Rerunning to check for more fixes...\n")
            self.console.print(f"Iteration {iteration + 1}:")
            num_location_fixes_applied_here = self._identify_model_fixes(
                part='location')
            if num_location_fixes_applied_here == 0:
                break

            num_location_fixes_applied += num_location_fixes_applied_here
            self.console.print(f"Applied {num_location_fixes_applied} fixes\n")

        if num_location_fixes_applied_here > 0:
            self.console.print("Max iterations reached, stopping.")

        self.console.print(
            f"Step 2 complete, applied {num_location_fixes_applied} fixes to species locations.\n"
        )

        # 3) Active forms only switched off (after the location step: its transports also activate)
        self.console.print("Step 3: active forms only switched off.")
        num_activation_fixes_applied = 0
        fixes = self._suggest_fixes_activation()
        if not fixes:
            self.console.print("Nothing to fix.")
        else:
            self.console.print(f"[green]Suggestion: {ModelFixTypes.get_explanation(ModelFixTypes.FORM_ACTIVATION_FROM_INACTIVE)}")
            for fix in fixes:
                self.console.print(f" - {fix}")
            if self.interactive:
                action = input("Apply these fixes? (a = apply, s = skip): ").strip().lower()
                if action == 'a':
                    num_activation_fixes_applied = self.apply_model_fixes(fixes)
            elif self.apply_fixes:
                num_activation_fixes_applied = self.apply_model_fixes(fixes)
        self.console.print(
            f"Step 3 complete, applied {num_activation_fixes_applied} fixes adding activations.\n"
        )

        num_fixes_applied = num_form_fixes_applied + num_location_fixes_applied + num_activation_fixes_applied

        # Summary
        self.console.rule(
            f"[bold red]Model fixing complete, applied {num_fixes_applied} fixes."
        )

        if self.interactive:
            _plt().ioff()
            _plt().close('all')

        return num_fixes_applied

    def _suggest_fixes_activation(self):
        ''' An activation from the inactive form for each active form that is switched off by an inhibition but
        activated by no reaction, when its inactive form (same compartment) is in the model. The inhibition targets
        are those of the Boolean rules (pss_export.boolean.boolean). '''
        key = lambda s: (s.name, s.form, s.compartment)
        all_species, activated, switched_off = set(), set(), set()
        for reaction in self.pss_adapter.reactions.values():
            if not reaction.in_model:
                continue
            all_species.update(key(s) for s in reaction.substrates + reaction.products + reaction.modifiers
                               + reaction.templates)
            if reaction.reaction_effect == 'activation':
                activated.update(key(s) for s in reaction.products)
            elif reaction.reaction_effect == 'inhibition':
                if reaction.reaction_type == reaction_types.TRANSCRIPTIONAL_TRANSLATIONAL_REPRESSION:
                    switched_off.update(key(s) for s in reaction.products)
                else:
                    switched_off.update(key(s) for s in reaction.substrates)

        fixes = []
        for name, form, compartment in sorted(switched_off - activated):
            inactive_form = ActivationReaction.inactive_forms.get(form)
            if inactive_form and (name, inactive_form, compartment) in all_species:
                fixes.append(ActivationReaction(name, form, compartment))
        return fixes

    def _identify_model_fixes(self, part='location'):

        num_fixes_applied = 0

        graph = Graph(self.pss_adapter, location=part == 'location')
        problematic_nodes = graph.find_problematic_nodes()
        self.console.print(
            f"Model fixing (considering {part}): Found {len(problematic_nodes)} problematic nodes."
        )

        if len(problematic_nodes) == 0:
            self.console.print("Nothing to fix.")
            return num_fixes_applied

        self.console.print()

        if part == 'location':
            fixing_func = self._suggest_fixes_location
        else:
            fixing_func = self._suggest_fixes_form

        for node_name, data in problematic_nodes.items():
            self.console.rule(f"[bold red]Node {node_name.split('[')[0]}")
            species = data['species']
            subgraph = data['subgraph']
            fixes = fixing_func(node_name, species, subgraph)
            if len(fixes) == 0:
                self.console.print("\nNo automatic fix identified for this node.")
            else:
                self.console.print("\nSuggested fixes:")
                # print the suggested fixes
                for fix in fixes:
                    self.console.print(f" - {fix}")
                self.console.print()

            if self.interactive:
                num_fixes_applied_here = self._interactive_fixing(
                    node_name, species, subgraph, fixes)

                # if returns -1, user chose to quit
                if num_fixes_applied_here == -1:
                    break
                num_fixes_applied += num_fixes_applied_here

            else:
                if fixes and self.apply_fixes:
                    num_fixes_applied += self.apply_model_fixes(fixes)
                else:
                    self.console.print("No fixes applied.")

        self.console.rule()
        return num_fixes_applied

    def _suggest_fixes_form(self, node_name, species, subgraph):

        # suggest fixes by case...
        fixes = []
        fix_identified = False

        forms = {
            s: subgraph.nodes[s].get('form')
            for s in species if subgraph.nodes[s].get('form')
        }
        self.console.print(f"All node forms: {forms}\n")

        # what are the separate components of the subgraph?
        components = list(nx.weakly_connected_components(subgraph))
        self.console.print(f"{len(components)} components found:")

        # which forms are in each component?
        comp_forms = []
        for i, comp in enumerate(components):
            forms_in_comp = {
                subgraph.nodes[n].get('form')
                for n in comp if n in species
            }
            self.console.print(f" - Component {i} has forms: {forms_in_comp}")
            comp_forms.append(forms_in_comp)
        self.console.print()

        # if there are more than two components, too complex to fix automatically
        if len(components) > 2:
            self.console.print(
                "More than two components, too complex to fix automatically.")

        # Multiple components, some with "protein" and some with "protein_active"
        # and the components with "protein" has one or more translation reactions,
        # suggest changing the output of those translation reactions to "protein_active"
        elif ( (protein_alone := {'protein'} in comp_forms) or ({'gene', 'protein'} in comp_forms) ) and \
                       ( ({'protein_active'} in comp_forms) or ({'gene', 'protein_active'} in comp_forms) ):
            # find the component with "protein"
            if protein_alone:
                protein_comp = components[comp_forms.index({'protein'})]
            else:
                protein_comp = components[comp_forms.index({'gene', 'protein'})]

            # option 1 - we can change translation/transcription to output protein active
            # find all translation reactions in this component
            self.console.print(
                "Looking for translation reactions in the 'protein' component..."
            )
            translation_reactions = [
                r for r in protein_comp if subgraph.nodes[r].get('type') == 'reaction' \
                # reaction is translation/transcription
                and subgraph.nodes[r].get('reaction_type') in reaction_classes.TRANSCRIPTIONAL_TRANSLATIONAL \
                # node (node_name) has a 'product' edge from the reaction
                and any(data.get('type') == 'product' and v in species for u, v, data in subgraph.out_edges(r, data=True))
            ]
            if translation_reactions:
                fix_type = ModelFixTypes.FORM_PROTEIN_PRODUCT_ACTIVE
                self.console.print(
                    f"[green]Suggestion: {ModelFixTypes.get_explanation(fix_type)}"
                )
                for reaction_id in translation_reactions:
                    self.console.print(
                        f" - transcription/translation reaction {reaction_id} producing 'protein' form."
                    )
                    fix = ReactionFix(reaction_id=reaction_id,
                                      species_role='product',
                                      name=node_name,
                                      new_form='protein_active',
                                      fix_type=fix_type)
                    fixes.append(fix)
                fix_identified = True
            else:
                self.console.print(
                    "[orange]No translation reactions found in the 'protein' component."
                )

            if not fix_identified:

                # option 2 - we can change binding/oligomerisation to use protein_active as substrate
                # find all binding/oligomerisation reactions in these components
                self.console.print(
                    "Looking for binding/oligomerisation reactions in the 'protein' component..."
                )
                binding_reactions = [
                    r for r in protein_comp if subgraph.nodes[r].get('type') == 'reaction' \
                    # reaction is binding/oligomerisation
                    and subgraph.nodes[r].get('reaction_type') == reaction_types.BINDING_OLIGOMERISATION \
                    # node (node_name) has a 'substrate' edge to the reaction
                    and any(data.get('type') == 'substrate' and u in species for u, v, data in subgraph.in_edges(r, data=True))
                ]
                if binding_reactions:
                    fix_type = ModelFixTypes.FORM_COMPLEX_SUBSTRATE_ACTIVE
                    self.console.print(
                        f"[green]Suggestion: {ModelFixTypes.get_explanation(fix_type)}"
                    )
                    for reaction_id in binding_reactions:
                        self.console.print(
                            f" - binding/oligomerisation reaction {reaction_id} using 'protein' form as substrate."
                        )
                        fix = ReactionFix(reaction_id=reaction_id,
                                          species_role='substrate',
                                          name=node_name,
                                          new_form='protein_active',
                                          fix_type=fix_type)
                        fixes.append(fix)
                    fix_identified = True
                else:
                    self.console.print(
                        "[dark_orange]No binding/oligomerisation reactions found in the 'protein' component, cannot suggest fix."
                    )

        # similarly if we have complex and complex_active (with no link between), then suggest to make all 'complex' to 'complex_active'
        elif {'complex'} in comp_forms and {'complex_active'} in comp_forms:
            self.console.print(
                "Found components with expected forms 'complex' and 'complex_active'."
            )
            # find the components with "complex"
            complex_comps = [
                components[i] for i, forms in enumerate(comp_forms)
                if forms == {'complex'}
            ]
            for complex_comp in complex_comps:
                # find binding/oligomerisation reactions in this component
                binding_reactions = [
                    n for n in complex_comp
                    if subgraph.nodes[n].get('type') == 'reaction'
                    and subgraph.nodes[n].get('reaction_type') ==
                    reaction_types.BINDING_OLIGOMERISATION
                ]
                if binding_reactions:
                    fix_type = ModelFixTypes.FORM_COMPLEX_PRODUCT_ACTIVE
                    self.console.print(
                        f"[green]Suggestion: {ModelFixTypes.get_explanation(fix_type)}"
                    )
                    for reaction_id in binding_reactions:
                        self.console.print(
                            f" - binding/oligomerisation reaction {reaction_id} producing 'complex' form."
                        )
                        fix = ReactionFix(reaction_id=reaction_id,
                                          species_role='product',
                                          name=node_name,
                                          new_form='complex_active',
                                          fix_type=fix_type)
                        fixes.append(fix)
                    fix_identified = True

            if not fix_identified:
                self.console.print(
                    "[dark_orange]No binding/oligomerisation reactions found in the 'complex' component, cannot suggest fix."
                )

        return fixes

    def _suggest_fixes_location(self, node_name, species, subgraph):

        # suggest fixes by case...
        fixes = []
        fix_identified = False

        # in the case of fixing the locations, we have to treat each form of the node separately...
        # collect all the forms of this node {dict form --> list of species ids}
        forms_dict = defaultdict(list)
        for s in species:
            form = subgraph.nodes[s].get('form')
            if form:
                forms_dict[form].append(s)

        # what are the separate components of the subgraph?
        components = list(nx.weakly_connected_components(subgraph))
        self.console.print(f"{len(components)} components found.")

        for form, form_species in forms_dict.items():

            self.console.print(f"[bold blue]\nConsidering form '{form}'")

            if form == 'gene':
                # a modelling rule: genes are not transported (a gene in two compartments is a data error)
                self.console.print("[dark_orange]Genes are not transported, no fix suggested.")
                continue

            locations = {
                s: subgraph.nodes[s].get('compartment')
                for s in form_species if subgraph.nodes[s].get('compartment')
            }

            if len(locations) <= 1:
                self.console.print(
                    f"[dark_orange]Form '{form}' only occurs in one location, no fix suggested."
                )
                continue

            self.console.print(f"All node ('{form}') locations: {locations}")

            # which locations are in each component?
            comp_locations = []
            for i, comp in enumerate(components):
                locations_in_comp = {
                    subgraph.nodes[n].get('compartment')
                    for n in comp if n in form_species
                }
                if locations_in_comp:
                    self.console.print(
                        f" - Component {i} has locations: {locations_in_comp}")
                    comp_locations.append(locations_in_comp)
            self.console.print()

            # (the compartments as sorted lists, not sets: the same reactions always give the same fixes, in the same
            # order; a set's order of strings changes from run to run)

            # find all compartments where the form_species is produced (product of a reaction)
            # (excluding produced by transport reactions, and by deactivations: a deactivation returns the
            # protein to its inactive form where it is, and in the Boolean rules it only switches its substrate
            # off, so its product is no source to transport from: a transport from it would replace the inactive
            # pool where the protein is used by a copy of a pool nothing produces)
            producing_compartments = sorted({
                subgraph.nodes[v].get('compartment')
                for r in subgraph.nodes
                if subgraph.nodes[r].get('type') == 'reaction' and subgraph.
                nodes[r].get('reaction_type') not in (reaction_types.TRANSLOCATION,
                                                      reaction_types.PROTEIN_DEACTIVATION)
                for u, v, data in subgraph.out_edges(r, data=True)
                if data.get('type') == 'product' and v in form_species
            }, key=str)

            # find all places the form_species is produced by transport reactions
            transport_producing_compartments = sorted({
                subgraph.nodes[v].get('compartment')
                for r in subgraph.nodes
                if subgraph.nodes[r].get('type') == 'reaction' and subgraph.
                nodes[r].get('reaction_type') == reaction_types.TRANSLOCATION
                for u, v, data in subgraph.out_edges(r, data=True)
                if data.get('type') == 'product' and v in form_species
            }, key=str)

            # find all compartments where the form_species is consumed (substrate of a reaction)
            # (including consumed by transport reactions)
            consuming_compartments = sorted({
                subgraph.nodes[u].get('compartment')
                for r in subgraph.nodes
                if subgraph.nodes[r].get('type') == 'reaction'
                for u, v, data in subgraph.in_edges(r, data=True)
                if data.get('type') in ['substrate', 'modifier']
                and u in form_species
            }, key=str)

            self.console.print(
                f"Producing compartments: {','.join(list(producing_compartments)) if producing_compartments else 'None'}"
            )
            self.console.print(
                f"Produced by transport into compartments: {','.join(list(transport_producing_compartments)) if transport_producing_compartments else 'None'}"
            )
            self.console.print(
                f"Consuming compartments: {','.join(list(consuming_compartments)) if consuming_compartments else 'None'}"
            )
            self.console.print()

            # check if there are compartments where it is consumed but not
            # produced or transported to. Then we need to figure out how to get
            # it to these compartments from where it is produced (but at the
            # moment don't transport it from where it is transported to).
            need_to_transport_to = []
            for comp in consuming_compartments:
                if (comp in producing_compartments) or (
                        comp in transport_producing_compartments):
                    continue
                self.console.print(
                    f"Node is consumed in '{comp}' but not produced or transported to there."
                )
                need_to_transport_to.append(comp)

            if need_to_transport_to:
                self.console.print()
                # create a transport reaction to transport to these comps
                # first figure out where it comes from...
                if len(producing_compartments) == 0:
                    self.console.print(
                        "[dark_orange]Node is not produced in any compartment, no obvious compartment to transport from.\n"
                    )
                elif len(producing_compartments) > 1:
                    self.console.print(
                        "[dark_orange]Node is produced in multiple compartments, no obvious compartment to transport from.\n"
                    )
                else:
                    source_compartment = producing_compartments.pop()

                    fix_type = ModelFixTypes.LOC_TRANSPORT_TO_CONSUMED
                    self.console.print(
                        f"[green]Suggestion: {ModelFixTypes.get_explanation(fix_type)}"
                    )
                    for comp in need_to_transport_to:
                        self.console.print(
                            f" - transport '{form}' from '{source_compartment}' to '{comp}'"
                        )
                        fix = TransportReaction(name=node_name,
                                                form=form,
                                                source_compartment=source_compartment,
                                                target_compartment=comp,
                                                fix_type=fix_type)
                        fixes.append(fix)
                        fix_identified = True

            # check if there are compartments where it is produced but not
            # consumed. Then we need to figure out how to transport it from
            # these compartments to where it is consumed.
            need_to_transport_from = []
            for comp in producing_compartments:
                if comp in consuming_compartments:
                    continue
                self.console.print(
                    f"Node is produced in '{comp}' but not consumed there.")
                need_to_transport_from.append(comp)

            if need_to_transport_from:
                self.console.print()
                # create a transport reaction to transport from these comps
                # first figure out where it goes to...
                if len(consuming_compartments) == 0:
                    self.console.print(
                        "[dark_orange]Node is not consumed in any compartment, no obvious compartments to transport to.\n"
                    )
                else:
                    target_compartments = [c for c in consuming_compartments
                        # don't bother moving it to places it is already being produced
                        if not ((c in producing_compartments) or (c in transport_producing_compartments))]
                    if target_compartments:
                        fix_type = ModelFixTypes.LOC_TRANSPORT_FROM_PRODUCED
                        self.console.print(
                            f"[green]Suggestion: {ModelFixTypes.get_explanation(fix_type)}"
                        )
                        for target_compartment in target_compartments:
                            for comp in need_to_transport_from:
                                self.console.print(
                                    f" - transport '{form}' from '{comp}' to '{target_compartment}'"
                                )
                                fix = TransportReaction(name=node_name,
                                                        form=form,
                                                        source_compartment=comp,
                                                        target_compartment=target_compartment,
                                                        fix_type=fix_type)
                                fixes.append(fix)
                                fix_identified = True

            if not fix_identified:
                # if it's a protein or protein_active, and it exists in the
                # endoplasmic reticulum suggest transporting it from the er to the cytoplasm
                if form in [
                        'protein', 'protein_active'
                ] and 'endoplasmic reticulum' in locations.values():
                    if 'cytoplasm' in consuming_compartments:
                        fix_type = ModelFixTypes.LOC_TRANSPORT_PROTEIN_ER_TO_CYT
                        self.console.print(
                            f"[green]Suggestion: {ModelFixTypes.get_explanation(fix_type)}"
                        )
                        self.console.print(
                            f" - transport '{form}' from 'endoplasmic reticulum' to 'cytoplasm'."
                        )
                        fix = TransportReaction(name=node_name,
                                                form=form,
                                                source_compartment='endoplasmic reticulum',
                                                target_compartment='cytoplasm',
                                                fix_type=fix_type)
                        fixes.append(fix)
                        fix_identified = True

                # if it exists in the cytoplasm and is consumed in other compartments,
                # suggest transporting from cytoplasm to those compartments
                # if it's not already being transported there
                elif 'cytoplasm' in locations.values():
                    target_compartments = [c for c in consuming_compartments
                        # don't bother moving it to places it is already being produced
                        if not ((c == 'cytoplasm') or (c in transport_producing_compartments))]
                    if target_compartments:
                        fix_type = ModelFixTypes.LOC_TRANSPORT_FROM_CYT
                        self.console.print(
                            f"[green]Suggestion: {ModelFixTypes.get_explanation(fix_type)}"
                        )
                        for comp in target_compartments:
                            self.console.print(
                                f" - transport '{form}' from 'cytoplasm' to '{comp}'."
                            )
                            fix = TransportReaction(name=node_name,
                                                    form=form,
                                                    source_compartment='cytoplasm',
                                                    target_compartment=comp,
                                                    fix_type=fix_type)
                            fixes.append(fix)
                        fix_identified = True
        return fixes

    def _interactive_fixing(self, node_name, species, subgraph, fixes):
        # plot the subgraph
        GraphVisualizer.plot_subgraph(subgraph, species)

        num_applied = 0

        # if no fixes, wait for the user to skip to the next one or quit
        if not fixes:
            action = self.console.input(
                "Enter 's' to skip to the next node, or 'q' to quit: ").strip(
                ).lower()
            _plt().clf()  # close plot once user has made a choice
            if action == 's':
                self.console.print(f"   - Skipping node {node_name.split('[')[0]}")
            elif action == 'q':
                self.console.print("Exiting model fixing.")
                return -1
            else:
                self.console.print("Invalid input, skipping.")

        # ask the user what to do if we found a fix
        else:
            action = self.console.input(
                "Enter 'a' to apply the fix(es), 's' to skip, or 'q' to quit: "
            ).strip().lower()
            _plt().clf()  # close plot once user has made a choice
            if action == 'a':
                num_applied = self.apply_model_fixes(fixes)
            elif action == 's':
                self.console.print(f"   - Skipping node {node_name}")
            elif action == 'q':
                self.console.print("Exiting model fixing.")
                return -1
            else:
                self.console.print("Invalid input, skipping.")

        return num_applied

    def record_fix(self, fix_type, reaction_id, change, node, description):
        ''' Note an applied fix in the adapter's model_fixes_report (a row per fix) '''
        self.pss_adapter.model_fixes_report.append({
            'fix_type': fix_type, 'reaction_id': reaction_id, 'change': change,
            'node': IDTracker.get_display_label(node), 'description': description})

    def apply_model_fixes(self, fixes):
        num_fixes_applied = 0
        for fix in fixes:
            if isinstance(fix, ReactionFix):
                reaction = self.pss_adapter.reactions.get(fix.reaction_id)
                if not reaction:
                    self.console.print(
                        f"Warning: Reaction {fix.reaction_id} not found, cannot apply fix."
                    )
                    continue
                species_list = getattr(reaction, fix.species_role + 's', [])
                for species in species_list:
                    if species.name == fix.name:
                        if fix.new_form:
                            self.console.print(
                                f"Applying fix: Changing form of {species.name} in reaction {reaction.id} from {species.form} to {fix.new_form}."
                            )
                            self.record_fix(fix.fix_type, reaction.id, 'changed', species.name,
                                            f"{fix.species_role} form {species.form} -> {fix.new_form}")
                            species.form = fix.new_form
                        elif fix.new_location:
                            self.console.print(
                                f"Applying fix: Changing location of {species.name} in reaction {reaction.id} from {species.compartment} to {fix.new_location}."
                            )
                            self.record_fix(fix.fix_type, reaction.id, 'changed', species.name,
                                            f"{fix.species_role} location {species.compartment} -> {fix.new_location}")
                            species.compartment = fix.new_location
                        num_fixes_applied += 1
                reaction.add_export_note(ModelFixTypes.get_note(fix.fix_type))

            elif isinstance(fix, TransportReaction):
                # Create a new transport reaction

                node_symbol = IDTracker.remove_nonalphanum(IDTracker.get_display_label(fix.name))
                reaction_id = f"transport_{node_symbol}_{pss_export_config.node_form_to_short[fix.form]}_{pss_export_config.compartment_to_short[fix.source_compartment]}_to_{pss_export_config.compartment_to_short[fix.target_compartment]}"
                if reaction_id in self.pss_adapter.reactions:
                    self.console.print(
                        f"Warning: Transport reaction {reaction_id} already exists, skipping."
                    )
                    continue
                self.console.print(
                    f"Applying fix: Adding transport reaction for {fix.name} from {fix.source_compartment} to {fix.target_compartment}."
                )
                new_reaction = Reaction(
                    reaction_id=reaction_id,
                    reaction_type=reaction_types.TRANSLOCATION,
                    export_notes=ModelFixTypes.get_note(fix.fix_type, added=True),
                    # as the translocations in PSS: without it, no Boolean rule is built (boolnet, TabularQual)
                    reaction_properties={'reaction_effect': 'activation'},
                    include_genes=self.pss_adapter.include_genes
                )
                new_reaction.add_substrate(Species(fix.name, fix.form, fix.source_compartment))
                new_reaction.add_product(Species(fix.name, fix.form, fix.target_compartment))

                new_reaction.added_by_model_fixes = True
                self.pss_adapter.reactions[reaction_id] = new_reaction
                self.pss_adapter.additional_reactions.append(reaction_id)
                self.record_fix(fix.fix_type, reaction_id, 'added', fix.name,
                                f"transport of the {fix.form} form, {fix.source_compartment} -> {fix.target_compartment}")
                num_fixes_applied += 1

            elif isinstance(fix, ActivationReaction):
                # Create a new activation reaction, from the inactive to the active form
                node_symbol = IDTracker.remove_nonalphanum(IDTracker.get_display_label(fix.name))
                reaction_id = f"activation_{node_symbol}_{pss_export_config.node_form_to_short[fix.form]}_{pss_export_config.compartment_to_short[fix.compartment]}"
                if reaction_id in self.pss_adapter.reactions:
                    self.console.print(
                        f"Warning: Activation reaction {reaction_id} already exists, skipping."
                    )
                    continue
                self.console.print(
                    f"Applying fix: Adding activation reaction for {fix.name} ({fix.inactive_form} -> {fix.form}) in {fix.compartment}."
                )
                new_reaction = Reaction(
                    reaction_id=reaction_id,
                    reaction_type=reaction_types.PROTEIN_ACTIVATION,
                    export_notes=ModelFixTypes.get_note(fix.fix_type, added=True),
                    reaction_properties={'reaction_effect': 'activation'},
                    include_genes=self.pss_adapter.include_genes
                )
                new_reaction.add_substrate(Species(fix.name, fix.inactive_form, fix.compartment))
                new_reaction.add_product(Species(fix.name, fix.form, fix.compartment))

                new_reaction.added_by_model_fixes = True
                self.pss_adapter.reactions[reaction_id] = new_reaction
                self.pss_adapter.additional_reactions.append(reaction_id)
                self.record_fix(fix.fix_type, reaction_id, 'added', fix.name,
                                f"activation {fix.inactive_form} -> {fix.form}, in the {fix.compartment}")
                num_fixes_applied += 1

        self.console.print("[bold green]Model fixes applied!")
        return num_fixes_applied
