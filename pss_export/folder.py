'''
Exports into a folder, under the file names of the SKM web app's downloads:

    <folder>/<format>/<file>.<ext>                       e.g. tabularqual/model.xlsx, boolnet/nodes.tsv
    <folder>/<format>/<file>-with-model-fixes.<ext>      the "with model fixes" variant of a model
    <folder>/gene-network/<species>/<file>.<ext>
    <folder>/<format>/provenance[-with-model-fixes].json the provenance record of the format's files (export_to_folder)

:func:`file_path` and :func:`format_paths` give the paths, :func:`write_format` writes one format of a collection there, and
:func:`export_to_folder` collects a selection and writes several formats, collecting each format as the registry says
(:meth:`~pss_export.formats.ExportFormat.collect_options`: the networks keep every node).
'''

import logging
from pathlib import Path

from .formats import FORMATS, get_format
from .pss.pss_adapter import PSSAdapter

logger = logging.getLogger(__name__)

MODEL_FIXES_SUFFIX = '-with-model-fixes'
GENE_NETWORK = 'gene-network'


def _format_folder(folder, format_key, species=None):
    path = Path(folder) / format_key
    return path / species if species else path


def file_path(folder, format_key, file_name, species=None, model_fixes=False):
    ''' The path of a format's file (format_key and file_name as in pss_export.formats, e.g. 'sbml', 'model') in an
    export folder; species: the gene network's species (its subfolder) '''
    fmt = get_format(format_key)
    extension = next(f.extension for f in fmt.files if f.name == file_name)
    return _format_folder(folder, format_key, species) / f"{file_name}{MODEL_FIXES_SUFFIX if model_fixes else ''}.{extension}"


def format_paths(folder, format_key, species=None, model_fixes=False):
    ''' The paths of a format's files in an export folder: {file name: path} (file_path of each) '''
    return {f.name: file_path(folder, format_key, f.name, species=species, model_fixes=model_fixes)
            for f in get_format(format_key).files}


def provenance_path(folder, format_key, species=None, model_fixes=False):
    ''' The path of a format's provenance record in an export folder '''
    return _format_folder(folder, format_key, species) / f"provenance{MODEL_FIXES_SUFFIX if model_fixes else ''}.json"


def write_format(adapter, folder, format_key, model_fixes=False, species=None):
    ''' Write a format of an adapter's collection into folder, under file_path's names (folders made as needed,
    files overwritten); only the format's files, nothing else. species: the gene network's species, its subfolder
    (required for the gene network). Returns {file name: path}. '''
    fmt = get_format(format_key)
    if format_key == GENE_NETWORK and not species:
        raise ValueError("the gene network is written for one species: give species")
    paths = format_paths(folder, format_key, species=species if format_key == GENE_NETWORK else None,
                         model_fixes=model_fixes)
    for path in paths.values():
        path.parent.mkdir(parents=True, exist_ok=True)
    adapter.export(format_key, model_fixes=model_fixes, **{f.argument: str(paths[f.name]) for f in fmt.files})
    return paths


def export_to_folder(folder, formats, *, access='public', species=None, species_match='any', reactions=None,
                     pathways=None, nodes_to_ignore='default', model_fixes=False, provenance=True, note=None,
                     **adapter_options):
    ''' Collect a selection of PSS and write formats of it into folder (the layout in the module's description).

    Parameters
    ----------
    folder : str or Path
        Made if missing; files there are overwritten.
    formats : iterable of str
        Format keys (pss_export.formats.FORMATS), e.g. ['tabularqual', 'interaction-network'].
    access, species, species_match, reactions, pathways
        The selection, as PSSAdapter.collect_reactions takes them. species: None (the default, as the web app's
        downloads: no species filter) or a species, e.g. 'ath' for the Arabidopsis genes; the gene network needs one.
    nodes_to_ignore
        For the models, as collect_reactions takes it (default: the configured list); the networks keep every node
        (ExportFormat.collect_options). One collection per set of options: with None, one for all formats.
    model_fixes : bool or iterable of bool
        For the models (the formats with a "with model fixes" variant): False (exactly PSS), True (with model fixes)
        or both, (False, True). The other formats are written once, without.
    provenance : bool
        Write a provenance record (PSSAdapter.provenance) per format and variant, next to its files.
    note : str, optional
        Free text for the provenance records, e.g. that the database holds curation not yet confirmed.
    **adapter_options
        For PSSAdapter: the connection (neo4j_uri, neo4j_user, neo4j_password; else the environment or .env) and the
        model's details (model_id, model_name, full_species_names, ...).

    Returns
    -------
    dict
        {'<format>' or '<format>-with-model-fixes': {file name: path, ..., 'provenance': path}}
    '''
    formats = list(formats)
    unknown = [key for key in formats if key not in FORMATS]
    if unknown:
        raise ValueError(f"unknown format(s): {', '.join(unknown)}")
    variants = (model_fixes,) if isinstance(model_fixes, bool) else tuple(dict.fromkeys(model_fixes))
    selection = dict(access=access, species=species, species_match=species_match, reactions=reactions,
                     pathways=pathways)
    gene_network_species = species if isinstance(species, str) else None

    # one collection per set of collect options (ExportFormat.collect_options), each only if needed
    adapters = {}

    def adapter_for(fmt):
        options = fmt.collect_options(nodes_to_ignore)
        key = repr(sorted(options.items()))
        if key not in adapters:
            adapter = PSSAdapter(**adapter_options)
            adapter.collect_reactions(**selection, **options)
            if not adapter.reaction_ids:
                raise ValueError(f"no {access} reactions match the selection "
                                 f"({reactions or pathways or 'all reactions'}, species {species})")
            adapters[key] = adapter
        return adapters[key]

    written = {}
    for key in formats:
        fmt = get_format(key)
        subfolder = gene_network_species if key == GENE_NETWORK else None
        for fixes in (variants if fmt.model_fixes else (False,)):
            adapter = adapter_for(fmt)
            paths = write_format(adapter, folder, key, model_fixes=fixes, species=subfolder)
            if provenance:
                source = adapter.with_model_fixes() if fixes else adapter
                record = provenance_path(folder, key, species=subfolder, model_fixes=fixes)
                source.write_provenance(record, key, list(paths.values()), note=note)
                paths['provenance'] = record
            written[key + (MODEL_FIXES_SUFFIX if fixes else '')] = paths
            logger.info(f"{key}{' (with model fixes)' if fixes else ''}: {', '.join(str(p) for p in paths.values())}")
    return written
