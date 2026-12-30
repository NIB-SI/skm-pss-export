'''
Exports into a folder, under the file names of the SKM web app's downloads:

    <folder>/<format>/<file>.<ext>                       e.g. tabularqual/model.xlsx, boolnet/nodes.tsv
    <folder>/<format>/<file>-with-model-fixes.<ext>      the "with model fixes" variant of a model
    <folder>/gene-network/<species>/<file>.<ext>
    <folder>/ro-crate-metadata.json                      where the files come from: an RO-Crate (export_to_folder)
    <folder>/model-fixes.tsv                             the model fixes applied (with a "with model fixes" variant)

:func:`file_path` and :func:`format_paths` give the paths, :func:`write_format` writes one format of a collection there, and
:func:`export_to_folder` collects a selection and writes several formats, collecting each format as the registry says
(:meth:`~pss_export.formats.ExportFormat.collect_options`: the networks keep every node).
'''

import hashlib
import logging
from pathlib import Path

from rocrate.model.contextentity import ContextEntity
from rocrate.model.softwareapplication import SoftwareApplication
from rocrate.rocrate import ROCrate

from .formats import FORMATS, get_format
from .pss.pss_adapter import PSSAdapter, pss_export_version
from .utils import write_tsv

logger = logging.getLogger(__name__)

MODEL_FIXES_SUFFIX = '-with-model-fixes'
GENE_NETWORK = 'gene-network'
CRATE_FILE = 'ro-crate-metadata.json'
MODEL_FIXES_FILE = 'model-fixes.tsv'
MODEL_FIXES_COLUMNS = ['fix_type', 'reaction_id', 'change', 'node', 'description']
PSS_LICENSE = 'https://creativecommons.org/licenses/by-nc/4.0/'
PSS_EXPORT_URL = 'https://github.com/NIB-SI/skm-pss-export'
ROOT_STRUCTURE = {'@id', '@type', 'hasPart', 'mentions'}     # write_crate's root can't set them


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
                     pathways=None, nodes_to_ignore='default', model_fixes=False, crate=True, note=None, root=None,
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
    crate : bool
        Describe the files in an RO-Crate (ro-crate-metadata.json in folder, see write_crate), with the model fixes
        applied as model-fixes.tsv. One call per folder: a later call replaces the crate.
    note : str, optional
        Free text for the crate's description, e.g. that the database holds curation not yet confirmed.
    root : dict, optional
        More properties of the crate's folder, e.g. its publisher (see write_crate).
    **adapter_options
        For PSSAdapter: the connection (neo4j_uri, neo4j_user, neo4j_password; else the environment or .env) and the
        model's details (model_id, model_name, full_species_names, ...).

    Returns
    -------
    dict
        {'<format>' or '<format>-with-model-fixes': {file name: path}}
    '''
    formats = list(formats)
    if not formats:
        raise ValueError("no formats to export")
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

    written, runs = {}, {}          # runs: collection -> what it wrote
    for key in formats:
        fmt = get_format(key)
        subfolder = gene_network_species if key == GENE_NETWORK else None
        for fixes in (variants if fmt.model_fixes else (False,)):
            adapter = adapter_for(fmt)
            paths = write_format(adapter, folder, key, model_fixes=fixes, species=subfolder)
            variant = key + (MODEL_FIXES_SUFFIX if fixes else '')
            written[variant] = runs.setdefault(id(adapter), (adapter, {}))[1][variant] = paths
            logger.info(f"{key}{' (with model fixes)' if fixes else ''}: {', '.join(str(p) for p in paths.values())}")
    if crate:
        write_crate(folder, list(runs.values()), note=note, root=root)
    return written


def single(values):
    ''' A list, or its one value (RO-Crate: no singleton arrays) '''
    return values[0] if isinstance(values, list) and len(values) == 1 else values


def write_crate(folder, runs, note=None, root=None):
    ''' Describe the files written into folder as an RO-Crate (ro-crate-metadata.json).

    runs: a (collection, files) pair per collection the files were made from: a PSSAdapter and what it wrote,
    {'<format>' or '<format>-with-model-fixes': {file name: path}} (export_to_folder's result, or write_format's per
    format), e.g. the main formats from one collection and each species' gene network from its own.

    The crate has the folder (the first collection's model name, version and description; the note as
    disambiguatingDescription; the license; the latest export time), each file (media type, size, sha256; a "with
    model fixes" file is based on its plain variant), the model fixes applied (model-fixes.tsv, per collection that
    wrote a "with model fixes" file; after the first, model-fixes-<n>.tsv, n the run's position as in '#export-<n>'), and
    an export run per collection (CreateAction '#export', or '#export-<n>' with several: pss-export and its version,
    PSS, the selection as PropertyValues access, species, species_match, reactions or pathways, and the files it
    made as its result).

    root: more schema.org properties of the folder (the root Dataset), e.g. publisher, citation, keywords, isPartOf,
    added as given; they replace pss-export's own (name, description, version, license, datePublished, the note), but
    not the crate's structure (ROOT_STRUCTURE: @id, @type, hasPart, mentions). A dict with '@id' and other properties
    (alone or in a list), e.g. {'@id': 'https://ror.org/03s5t0r17', '@type': 'Organization', 'name': 'NIB'}, is added
    as an entity of its own and referenced by its '@id', also within such an entity (e.g. the publisher's
    contactPoint). '''
    if not runs:
        raise ValueError("no files to describe: give a run per collection")
    root = dict(root or {})
    if structural := ROOT_STRUCTURE & root.keys():
        raise ValueError(f"root can't set {', '.join(sorted(structural))}: pss-export sets them from the files")
    folder = Path(folder)
    first = runs[0][0]
    rocrate = ROCrate(gen_preview=False)
    rocrate.name = first.model_name
    rocrate.description = first.model_description
    if note:
        rocrate.root_dataset['disambiguatingDescription'] = note
    if 'license' not in root:
        rocrate.license = rocrate.add(ContextEntity(rocrate, PSS_LICENSE, properties={
            '@type': 'CreativeWork', 'name': 'CC BY-NC 4.0',
            'description': 'Creative Commons Attribution-NonCommercial 4.0 International'}))
    rocrate.datePublished = max(adapter.export_datetime for adapter, _ in runs)
    if first.model_version:
        rocrate.root_dataset['version'] = first.model_version

    def add_file(path, media_type, **properties):
        return rocrate.add_file(path, dest_path=Path(path).relative_to(folder).as_posix(), properties={
            'encodingFormat': media_type, 'contentSize': str(Path(path).stat().st_size),
            'sha256': hashlib.sha256(Path(path).read_bytes()).hexdigest(), **properties})

    software = rocrate.add(SoftwareApplication(rocrate, PSS_EXPORT_URL, properties={
        'name': 'pss-export', 'url': PSS_EXPORT_URL, 'version': pss_export_version(),
        'softwareVersion': pss_export_version()}))
    # (a CreativeWork: a Dataset would be a data entity of the crate)
    pss = rocrate.add(ContextEntity(rocrate, 'https://skm.nib.si', properties={
        '@type': 'CreativeWork', 'name': 'PSS, the Plant Stress Signalling knowledge graph',
        'url': 'https://skm.nib.si'}))

    actions, fixes_files = [], 0
    for n, (adapter, written) in enumerate(runs, start=1):
        files, fixed = [], []
        for variant, paths in written.items():
            key = variant.removesuffix(MODEL_FIXES_SUFFIX)
            fmt = get_format(key)
            format_files = {f.name: f for f in fmt.files}
            for name, path in paths.items():
                properties = {'name': f"{fmt.key} {name}{' (with model fixes)' if variant != key else ''}",
                              'description': format_files[name].description or name}
                if variant != key:
                    properties['description'] += '; with model fixes: reactions inferred by pss-export, not in PSS'
                    if name in written.get(key, {}):     # the plain variant of the same collection
                        properties['isBasedOn'] = {'@id': Path(written[key][name]).relative_to(folder).as_posix()}
                entity = add_file(path, format_files[name].media_type, **properties)
                files.append(entity)
                if variant != key:
                    fixed.append(entity)
        if fixed:
            fixes_files += 1
            fixes_path = folder / (MODEL_FIXES_FILE if fixes_files == 1 else
                                   MODEL_FIXES_FILE.replace('.tsv', f'-{n}.tsv'))
            write_tsv(fixes_path, MODEL_FIXES_COLUMNS, adapter.with_model_fixes().model_fixes_report)
            files.append(add_file(fixes_path, 'text/tab-separated-values', name='model fixes applied',
                                  description='a row per fix applied to the files with model fixes',
                                  about=single([{'@id': entity.id} for entity in fixed])))

        action_id = '#export' if len(runs) == 1 else f'#export-{n}'
        # the selection, as PropertyValues among the run's objects (as RO-Crate's process run crates give parameters)
        selection = {'access': adapter.access, 'species': sorted(adapter.species or []) or None,
                     'species_match': adapter.species_match, **adapter.requested}
        parameters = [rocrate.add(ContextEntity(rocrate, f'{action_id}-{name}', properties={
            '@type': 'PropertyValue', 'name': name, 'value': single(value)})) for name, value in selection.items() if value]
        requested = '; '.join(f"{k}: {', '.join(v) if isinstance(v, list) else v}"
                              for k, v in (adapter.requested or {'reactions': 'all'}).items())
        actions.append(rocrate.add_action(software, identifier=action_id, object=[pss, *parameters], result=single(files),
                                          properties={
            'name': 'pss-export run', 'endTime': adapter.export_datetime,
            'description': f"access: {adapter.access}; species: {adapter.species_description}"
                           f" ({adapter.species_match}); {requested}"}))
    rocrate.root_dataset['mentions'] = single(actions)
    rocrate.root_dataset['hasPart'] = single(rocrate.root_dataset['hasPart'])

    def entity(value):
        ''' a dict with '@id' and more: an entity of its own, referenced; also within an entity's properties '''
        if isinstance(value, list):
            return single([entity(v) for v in value])
        if isinstance(value, dict) and '@id' in value and len(value) > 1:
            rocrate.add(ContextEntity(rocrate, value['@id'], properties={
                k: entity(v) for k, v in value.items() if k != '@id'}))
            return {'@id': value['@id']}
        return value
    for key, value in root.items():
        rocrate.root_dataset[key] = entity(value)
    rocrate.metadata.write(folder)
    return folder / CRATE_FILE
