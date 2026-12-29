#!/usr/bin/env python3

import click
import functools
import logging

from .pss.config import pss_schema_config

SPECIES = list(pss_schema_config.species)

from pss_export import PSSAdapter

# click option that converts comma separated string into list
# if no argument is provided, it returns None (instead of empty list)
# (existing options in click do not handle unlimited number of values)
# simple solution found here: https://stackoverflow.com/a/48394085
class ConvertStrToList(click.Option):
    ''' An option whose value is a comma-separated list (None if not given) '''
    def type_cast_value(self, ctx, value):
        ''' The list of the comma-separated values, stripped '''
        try:
            if value is None:
                return None
            else:
                return [v.strip() for v in value.split(",")]
        except Exception:
            raise click.BadParameter(value)


def neo4j_common_params(func):
    @click.option("--neo4j-uri", default=None, help="Neo4j connection URI (default: MY_NEO4J_URI from the environment or .env).")
    @click.option("--neo4j-user", default=None, help="Neo4j username (default: MY_NEO4J_USER from the environment or .env).")
    @click.option("--neo4j-password", default=None, help="Neo4j password (default: MY_NEO4J_PASSWORD from the environment or .env).")
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        return func(*args, **kwargs)
    return wrapper

def export_common_params(func):
    # model_id, model_name, model_description, etc
    @click.option("--model-id", default=None, help="Model ID (default: from the selection, e.g. pss_public_ath_20261224).")
    @click.option("--model-name", default=None, help="Model name (default: from the selection, e.g. 'PSS (public, Arabidopsis thaliana, 2026-12-24)').")
    @click.option("--model-description", default=None, help="Model description (default: exported from PSS, https://skm.nib.si, with pss-export).")
    @click.option("--model-version", default=None, help="Version of the exported model, e.g. the PSS version.")
    @click.option("--creator", default=None, help="Creator of the model, in the format of: familyName | givenName | organization | email. Can be specified multiple times for multiple creators.", multiple=True)
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        return func(*args, **kwargs)
    return wrapper

def parse_nodes_to_ignore(ctx, param, value):
    ''' --nodes-to-ignore, repeated: the node names; not given (or 'default'): the configured list ('default');
    'none': no nodes '''
    names = [name.strip() for name in value]
    if not names or names == ['default']:
        return 'default'
    if names == ['none']:
        return None
    if {'default', 'none'} & set(names):
        raise click.BadParameter("'default' and 'none' can't be combined with node names")
    return names


def modelfixing_common_params(func):
    @click.option("--model-fixes-identify", is_flag=True, help="Run the model fixing module to identify model inconsistencies and suggest automatic fixes.")
    @click.option("--model-fixes-apply", is_flag=True, help="If running the model fixing module, also apply all suggested model fixes")
    @click.option("--model-fixes-interactive", is_flag=True, help="If running the model fixing module, enter interactive mode to visualise and optionally apply fixes per node. Overrides `--model-fixes-apply`. ")
    @click.option("--nodes-to-ignore", multiple=True, callback=parse_nodes_to_ignore, metavar="NODE",
                  help="A node to leave out of the models (SBML, TabularQual, BoolNet, SBGN); repeat it for several (names can contain commas, e.g. 'AHK2,3,4'). 'none': leave none out. Default: the nodes_to_ignore in pss_export_config.yaml.")
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        return func(*args, **kwargs)
    return wrapper

def full_species_names_param(func):
    @click.option("--full-species-names", is_flag=True,
                  help="Name the species in full: display label, form and compartment, e.g. 'PP2C (protein_active, cytoplasm)', unique in the model (default: the display label).")
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        return func(*args, **kwargs)
    return wrapper

def provenance_param(func):
    @click.option("--provenance", default=None, type=click.Path(),
                  help="Also write the export's provenance record (JSON): pss-export version, database, selection, model fixes applied, export time, and the sha256 of each file written.")
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        return func(*args, **kwargs)
    return wrapper


def parse_species(ctx, param, value):
    ''' --species: one code, several comma-separated codes (see --species-match), or 'all' (None) '''
    if value == 'all':
        return None
    codes = [code.strip() for code in value.split(',')]
    unknown = [code for code in codes if code not in SPECIES]
    if unknown or not all(codes):
        raise click.BadParameter(f"unknown species {', '.join(repr(c) for c in unknown or [''])}: "
                                 f"one or more of {', '.join(SPECIES)} (comma-separated), or 'all'")
    if len(set(codes)) < len(codes):
        raise click.BadParameter(f"species given more than once: {value}")
    return codes[0] if len(codes) == 1 else codes


def reaction_filter_common_params(func):
    @click.option("--reactions", cls=ConvertStrToList, default=None, help="Comma-separated list of reaction IDs to include in export.")
    @click.option("--access", default='public', type=click.Choice(['public', 'restricted', 'all']), help="Data access level: 'public' (default) or 'restricted' (all reactions; 'all' is an alias).")
    @click.option("--species", default='ath', metavar=f"[{'|'.join(SPECIES)}|all]", callback=parse_species,
                  help="Limit to the reactions whose functional clusters all have genes in this species (default: ath), or in several, comma-separated (e.g. ath,stu; see --species-match); gene annotations (tair: when ath is among them) are for these species and the gene network for the one species (not for several). 'all': no species filter (not for the gene network).")
    @click.option("--species-match", default='any', show_default=True, type=click.Choice(['any', 'all']),
                  help="With several species: 'any', the reactions of any of them (whose functional clusters all have genes in one of the species: the reactions of each species' export together); 'all', the reactions of all of them (whose functional clusters all have genes in each species).")
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        return func(*args, **kwargs)
    return wrapper

@click.group()
def cli():
    """Write the PSS exports from the Neo4j database (connection: the --neo4j-* options, or the environment / .env)."""
    # the package logs, it doesn't print: the command shows its progress and warnings (on stderr)
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter("%(message)s"))
    package_logger = logging.getLogger("pss_export")
    if not any(isinstance(h, logging.StreamHandler) for h in package_logger.handlers):
        package_logger.addHandler(handler)
    package_logger.setLevel(logging.INFO)

@cli.command()
@neo4j_common_params
@export_common_params
@reaction_filter_common_params
@modelfixing_common_params
@click.argument("filename", type=click.Path())
@click.option("-v", "--verbose", is_flag=True, help="Enable verbose output.")
@click.option("--include-genes", is_flag=True, help="Include genes as species (transcription reactions).")
@click.option("--entities-table", default=None, type=click.Path(), help="Path to also export a table of entities in model.")
@click.option("--kinetic-laws", is_flag=True, help="Include kinetic laws (SBO term only) in SBML output.")
@click.option("--pathway-groups/--no-pathway-groups", default=True, show_default=True,
              help="The pathways as groups (SBML Groups package); the species' pathway notes are written either way.")
@full_species_names_param
@provenance_param
def to_sbml(neo4j_uri, neo4j_user, neo4j_password,
            model_id, model_name, model_description, model_version, creator,
            access, species, species_match, reactions,
            model_fixes_identify, model_fixes_apply, model_fixes_interactive,
            nodes_to_ignore,
            filename,
            verbose,
            include_genes,
            entities_table,
            kinetic_laws,
            pathway_groups,
            full_species_names,
            provenance):
    """
    Export model to SBML.
    """
    if verbose:
        click.echo(f"Exporting to SBML...")
        click.echo(f"  Access: {access}")
        click.echo(f"  Neo4j URI: {neo4j_uri}")
        click.echo(f"  Output file: {filename}")

    try:

        # build adapter (connects to PSS in neo4j only while collecting)
        adapter = PSSAdapter(neo4j_uri=neo4j_uri,
                    neo4j_user=neo4j_user,
                    neo4j_password=neo4j_password,
                    model_id=model_id,
                    model_name=model_name,
                    model_description=model_description,
                    model_version=model_version,
                    creator=creator,
                    full_species_names=full_species_names)
        adapter.collect_reactions(reactions=reactions, access=access, species=species, species_match=species_match, include_genes=include_genes, nodes_to_ignore=nodes_to_ignore)
        if model_fixes_identify:
            adapter.model_fixes(apply_fixes=model_fixes_apply, interactive=model_fixes_interactive)

        adapter.create_sbml(filename=filename,
                    entities_table=entities_table,
                    kinetic_laws=kinetic_laws,
                    pathway_groups=pathway_groups)
        if provenance:
            adapter.write_provenance(provenance, 'sbml', [filename, entities_table])

        if verbose:
            click.secho("SBML export complete.", fg="green")

    except Exception as e:
        click.secho(f"Error: {e}", fg="red", err=True)
        raise click.Abort()


@cli.command()
@neo4j_common_params
@export_common_params
@reaction_filter_common_params
@modelfixing_common_params
@click.argument("filename", type=click.Path())
@click.option("-v", "--verbose", is_flag=True, help="Enable verbose output.")
@full_species_names_param
@provenance_param
def to_tabularqual(neo4j_uri, neo4j_user, neo4j_password,
            model_id, model_name, model_description, model_version, creator,
            access, species, species_match, reactions,
            model_fixes_identify, model_fixes_apply, model_fixes_interactive,
            nodes_to_ignore,
            filename,
            verbose,
            full_species_names,
            provenance
            ):
    """
    Export model to TabularQual.
    """

    if verbose:
        click.echo(f"Exporting to TabularQual...")
        click.echo(f"  Access: {access}")
        click.echo(f"  Neo4j URI: {neo4j_uri}")
        click.echo(f"  Output file: {filename}")

    # build adapter (connects to PSS in neo4j only while collecting)
    adapter = PSSAdapter(neo4j_uri=neo4j_uri,
                    neo4j_user=neo4j_user,
                    neo4j_password=neo4j_password,
                    model_id=model_id,
                    model_name=model_name,
                    model_description=model_description,
                    model_version=model_version,
                    creator=creator,
                    full_species_names=full_species_names)
    adapter.collect_reactions(reactions=reactions, access=access, species=species, species_match=species_match, nodes_to_ignore=nodes_to_ignore)
    if model_fixes_identify:
        adapter.model_fixes(apply_fixes=model_fixes_apply, interactive=model_fixes_interactive)

    adapter.create_tabularqual(filename=filename)
    if provenance:
        adapter.write_provenance(provenance, 'tabularqual', [filename])

    click.echo(f"Wrote spreadsheet to {filename}")


@cli.command()
@neo4j_common_params
@reaction_filter_common_params
@modelfixing_common_params
@click.argument("filename", type=click.Path())
@click.option("--nodes-file", default=None, type=click.Path(), help="Also write the node file (TSV): per species its name, PSS node, form, compartment and genes.")
@full_species_names_param
@provenance_param
def to_boolnet(neo4j_uri, neo4j_user, neo4j_password,
               access, species, species_match, reactions,
               model_fixes_identify, model_fixes_apply, model_fixes_interactive,
               nodes_to_ignore,
               filename, nodes_file, full_species_names, provenance):
    """
    Export the Boolean model in the BoolNet format (the TabularQual model's rules).
    """
    adapter = PSSAdapter(neo4j_uri=neo4j_uri, neo4j_user=neo4j_user, neo4j_password=neo4j_password,
                         full_species_names=full_species_names)
    adapter.collect_reactions(reactions=reactions, access=access, species=species, species_match=species_match, nodes_to_ignore=nodes_to_ignore)
    if model_fixes_identify:
        adapter.model_fixes(apply_fixes=model_fixes_apply, interactive=model_fixes_interactive)
    n = adapter.create_boolnet(filename, nodes_file)
    if provenance:
        adapter.write_provenance(provenance, 'boolnet', [filename, nodes_file])
    click.echo(f"Wrote {n} rules to {filename}" + (f", nodes to {nodes_file}" if nodes_file else ""))


@cli.command()
@neo4j_common_params
@export_common_params
@reaction_filter_common_params
@modelfixing_common_params
@click.argument("filename", type=click.Path())
@click.option("--newt", is_flag=True, help="The Newt variant: with Newt's custom properties and colours.")
@provenance_param
def to_sbgn(neo4j_uri, neo4j_user, neo4j_password,
            model_id, model_name, model_description, model_version, creator,
            access, species, species_match, reactions,
            model_fixes_identify, model_fixes_apply, model_fixes_interactive,
            nodes_to_ignore,
            filename, newt, provenance):
    """
    Export the model reactions to SBGN-ML (Process Description), laid out with Graphviz.
    """
    adapter = PSSAdapter(neo4j_uri=neo4j_uri, neo4j_user=neo4j_user, neo4j_password=neo4j_password,
                         model_id=model_id, model_name=model_name, model_description=model_description,
                         model_version=model_version, creator=creator)
    adapter.collect_reactions(reactions=reactions, access=access, species=species, species_match=species_match, nodes_to_ignore=nodes_to_ignore)
    if model_fixes_identify:
        adapter.model_fixes(apply_fixes=model_fixes_apply, interactive=model_fixes_interactive)
    n = adapter.create_sbgn_newt(filename) if newt else adapter.create_sbgn(filename)
    if provenance:
        adapter.write_provenance(provenance, 'sbgn-newt' if newt else 'sbgn', [filename])
    click.echo(f"Wrote {n} reactions to {filename}")


def _collect_for_network(neo4j_uri, neo4j_user, neo4j_password, access, species, species_match, reactions):
    # the networks keep every node: nodes_to_ignore is for the models only
    adapter = PSSAdapter(neo4j_uri=neo4j_uri, neo4j_user=neo4j_user, neo4j_password=neo4j_password)
    adapter.collect_reactions(reactions=reactions, access=access, species=species, species_match=species_match, nodes_to_ignore=None)
    return adapter


def network_params(func):
    @neo4j_common_params
    @reaction_filter_common_params
    @click.argument("edges_file", type=click.Path())
    @click.argument("nodes_file", type=click.Path())
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        return func(*args, **kwargs)
    return wrapper


@cli.command()
@network_params
def to_reaction_graph(neo4j_uri, neo4j_user, neo4j_password, access, species, species_match, reactions, edges_file, nodes_file):
    """
    Export the reaction graph (extended SIF edges and nodes): entities and reactions.
    """
    adapter = _collect_for_network(neo4j_uri, neo4j_user, neo4j_password, access, species, species_match, reactions)
    n = adapter.create_reaction_graph(edges_file, nodes_file)
    click.echo(f"Wrote {n} edges to {edges_file}, nodes to {nodes_file}")


@cli.command()
@neo4j_common_params
@reaction_filter_common_params
@click.argument("filename", type=click.Path())
def to_reaction_graph_json(neo4j_uri, neo4j_user, neo4j_password, access, species, species_match, reactions, filename):
    """
    Export the reaction graph as one JSON file (nodes and edges): the data of the PSS Explorer
    (use --species all).
    """
    adapter = _collect_for_network(neo4j_uri, neo4j_user, neo4j_password, access, species, species_match, reactions)
    n = adapter.create_reaction_graph_json(filename)
    click.echo(f"Wrote {n} edges to {filename}")


@cli.command()
@network_params
def to_interaction_network(neo4j_uri, neo4j_user, neo4j_password, access, species, species_match, reactions, edges_file, nodes_file):
    """
    Export the interaction network (extended SIF edges and nodes): entity -> entity influences.
    """
    adapter = _collect_for_network(neo4j_uri, neo4j_user, neo4j_password, access, species, species_match, reactions)
    n = adapter.create_interaction_network(edges_file, nodes_file)
    click.echo(f"Wrote {n} edges to {edges_file}, nodes to {nodes_file}")


@cli.command()
@network_params
def to_gene_network(neo4j_uri, neo4j_user, neo4j_password, access, species, species_match, reactions, edges_file, nodes_file):
    """
    Export the gene network (extended SIF edges and nodes): the interaction network with functional
    clusters expanded into their genes in --species (one species, not 'all' or several).
    """
    if species is None or not isinstance(species, str):
        raise click.UsageError("A gene network needs one species (--species), not 'all' or several.")
    adapter = _collect_for_network(neo4j_uri, neo4j_user, neo4j_password, access, species, species_match, reactions)
    n = adapter.create_gene_network(edges_file, nodes_file)
    click.echo(f"Wrote {n} edges to {edges_file}, nodes to {nodes_file}")


@cli.command()
@neo4j_common_params
@click.option("--access", default="public", type=click.Choice(["public", "restricted"]), help="Access level of the reactions described.")
@click.argument("filename", type=click.Path())
def to_faidare(neo4j_uri, neo4j_user, neo4j_password, access, filename):
    """
    Export the FAIDARE data discovery file (JSON): an entry per gene and species.
    """
    adapter = PSSAdapter(neo4j_uri=neo4j_uri, neo4j_user=neo4j_user, neo4j_password=neo4j_password)
    adapter.collect_reactions(access=access, species=None, nodes_to_ignore=None)
    n = adapter.create_faidare(filename)
    click.echo(f"Wrote {n} entries to {filename}")


@cli.command()
def formats():
    """
    List the export formats: key, title, files and documentation.
    """
    from .formats import FORMATS
    for fmt in FORMATS.values():
        files = ", ".join(f"{f.name} (.{f.extension})" for f in fmt.files)
        click.echo(f"{fmt.key}: {fmt.title} -- {files}" + (f" -- {fmt.docs_url}" if fmt.docs_url else ""))


if __name__ == "__main__":
    cli()
