"""
Tests for export_to_folder (no database: the adapter is faked) and pss-export's logging.
"""
import json
import logging

import pytest

import pss_export
import pss_export.folder as folder_module
from pss_export.folder import export_to_folder, file_path


class FakeAdapter:
    """ Records how it was collected; export writes each file argument; the details write_crate reads """
    made = []

    model_name, model_description, model_version = 'PSS (test)', 'A test.', None
    export_datetime, access, species_description, species_match = '2026-12-29T00:00:00Z', 'public', 'all', 'any'
    requested, model_fixes_report, species = {'reactions': ['rx1', 'rx2']}, [], ['ath']

    def __init__(self, **options):
        self.options, self.collected, self.fixed = options, None, False
        FakeAdapter.made.append(self)

    def collect_reactions(self, **selection):
        self.collected = selection
        self.reaction_ids = ['rx1']

    def with_model_fixes(self, quiet=True):
        fixed = FakeAdapter.__new__(FakeAdapter)
        fixed.__dict__.update(self.__dict__, fixed=True)
        return fixed

    def export(self, format_key, model_fixes=False, **arguments):
        for path in arguments.values():
            with open(path, 'w') as out:
                out.write(f"{format_key} {model_fixes}\n")


@pytest.fixture
def fake(monkeypatch):
    FakeAdapter.made = []
    monkeypatch.setattr(folder_module, 'PSSAdapter', FakeAdapter)
    return FakeAdapter


class TestExportToFolder:

    def test_layout_and_variants(self, fake, tmp_path):
        written = export_to_folder(tmp_path, ['tabularqual', 'interaction-network'], species='ath',
                                   reactions=['rx1'], model_fixes=(False, True), note='provisional',
                                   neo4j_uri='bolt://x')
        assert sorted(written) == ['interaction-network', 'tabularqual', 'tabularqual-with-model-fixes']
        assert written['tabularqual-with-model-fixes']['model'] == tmp_path / 'tabularqual' / 'model-with-model-fixes.xlsx'
        assert list(written['tabularqual']) == ['model']
        assert written['interaction-network']['edges'] == tmp_path / 'interaction-network' / 'edges.tsv'
        for paths in written.values():
            assert all(p.exists() for p in paths.values())
        graph = {e['@id']: e for e in json.loads((tmp_path / 'ro-crate-metadata.json').read_text())['@graph']}
        assert graph['./']['description'] == 'A test.'
        assert graph['./']['disambiguatingDescription'] == 'provisional'
        # two collections (the models leave out the nodes to ignore, the networks don't): an export run each
        assert graph['./']['mentions'] == [{'@id': '#export-1'}, {'@id': '#export-2'}]
        assert graph['#export-1-reactions']['value'] == ['rx1', 'rx2'] and graph['#export-1-species']['value'] == 'ath'
        assert {'@id': '#export-1-reactions'} in graph['#export-1']['object']
        assert {'@id': 'tabularqual/model-with-model-fixes.xlsx'} in graph['#export-1']['result']
        assert graph['#export-2']['result'] == [{'@id': 'interaction-network/edges.tsv'},
                                                {'@id': 'interaction-network/nodes.tsv'}]
        assert graph['tabularqual/model-with-model-fixes.xlsx']['isBasedOn'] == {'@id': 'tabularqual/model.xlsx'}
        assert 'model-fixes.tsv' in graph and 'interaction-network/edges.tsv' in graph

    def test_networks_keep_every_node(self, fake, tmp_path):
        """ one collection for the models, one (nodes_to_ignore=None) for the networks (ExportFormat.collect_options) """
        export_to_folder(tmp_path, ['tabularqual', 'interaction-network', 'boolnet'], reactions=['rx1'],
                         neo4j_uri='bolt://x')
        assert len(fake.made) == 2
        model, network = fake.made
        assert model.collected['nodes_to_ignore'] == 'default' and network.collected['nodes_to_ignore'] is None
        assert model.collected['reactions'] == ['rx1'] and model.options == {'neo4j_uri': 'bolt://x'}

    def test_no_nodes_to_ignore_one_collection(self, fake, tmp_path):
        """ as the web app in production: nothing left out, so one collection makes every format """
        export_to_folder(tmp_path, ['sbml', 'interaction-network'], nodes_to_ignore=None)
        assert len(fake.made) == 1 and fake.made[0].collected['nodes_to_ignore'] is None

    def test_gene_network_in_species_folder(self, fake, tmp_path):
        written = export_to_folder(tmp_path, ['gene-network'], species='stu', crate=False)
        assert written['gene-network']['edges'] == tmp_path / 'gene-network' / 'stu' / 'edges.tsv'
        assert not (tmp_path / 'ro-crate-metadata.json').exists()

    def test_unknown_format(self, fake, tmp_path):
        with pytest.raises(ValueError, match='unknown format'):
            export_to_folder(tmp_path, ['nope'])
        assert fake.made == []

    def test_empty_selection(self, fake, tmp_path, monkeypatch):
        monkeypatch.setattr(FakeAdapter, 'collect_reactions',
                            lambda self, **s: setattr(self, 'reaction_ids', []))
        with pytest.raises(ValueError, match='no public reactions'):
            export_to_folder(tmp_path, ['sbml'], reactions=['rx999'])

    def test_gene_network_needs_a_species(self, fake, tmp_path):
        with pytest.raises(ValueError, match='one species'):
            export_to_folder(tmp_path, ['gene-network'])

    def test_format_paths(self, tmp_path):
        from pss_export.folder import format_paths
        assert format_paths(tmp_path, 'interaction-network') == {
            'edges': tmp_path / 'interaction-network' / 'edges.tsv',
            'nodes': tmp_path / 'interaction-network' / 'nodes.tsv'}

    def test_file_path_as_the_web_app(self, tmp_path):
        assert file_path(tmp_path, 'sbml', 'model', model_fixes=True) == tmp_path / 'sbml' / 'model-with-model-fixes.xml'


class TestWriteFormat:

    def test_only_the_format_files(self, tmp_path):
        """ for the web app's temporary folders: the format's files and nothing else """
        from pss_export.folder import write_format
        adapter = FakeAdapter()
        paths = write_format(adapter, tmp_path, 'boolnet', model_fixes=True)
        assert paths == {'model': tmp_path / 'boolnet' / 'model-with-model-fixes.bnet',
                         'nodes': tmp_path / 'boolnet' / 'nodes-with-model-fixes.tsv'}
        assert sorted(p.relative_to(tmp_path) for p in tmp_path.rglob('*') if p.is_file()) == \
            sorted(p.relative_to(tmp_path) for p in paths.values())

    def test_gene_network_needs_a_species(self, tmp_path):
        from pss_export.folder import write_format
        with pytest.raises(ValueError, match='one species'):
            write_format(FakeAdapter(), tmp_path, 'gene-network')
        assert write_format(FakeAdapter(), tmp_path, 'gene-network', species='ath')['edges'] == \
            tmp_path / 'gene-network' / 'ath' / 'edges.tsv'


class TestCollectOptions:

    def test_models_leave_out_the_nodes_networks_keep_them(self):
        from pss_export.formats import FORMATS
        for key, fmt in FORMATS.items():
            expected = 'default' if fmt.model_fixes else None
            assert fmt.collect_options() == {'nodes_to_ignore': expected}, key
            assert fmt.collect_options(None) == {'nodes_to_ignore': None}, key


class TestLogging:

    def test_package_is_silent_by_default(self, capsys):
        """ a NullHandler on the package logger: no output, not even warnings through logging's last resort """
        assert any(isinstance(h, logging.NullHandler) for h in logging.getLogger('pss_export').handlers)
        logging.getLogger('pss_export.boolean.tabularqual_api').warning('a warning')
        captured = capsys.readouterr()
        assert captured.out == '' and captured.err == ''

    def test_no_print_in_the_package(self):
        """ the package logs; only the command line (cli.py) prints """
        import ast
        from pathlib import Path
        root = Path(pss_export.__file__).parent
        printing = []
        for path in sorted(root.rglob('*.py')):
            if path.name == 'cli.py' or 'external' in path.parts:   # external/: work in progress
                continue
            for node in ast.walk(ast.parse(path.read_text())):
                if isinstance(node, ast.Call) and getattr(node.func, 'id', None) == 'print':
                    printing.append(f"{path.relative_to(root)}:{node.lineno}")
        assert printing == []


class TestWriteCrate:

    def test_several_collections(self, fake, tmp_path):
        """ each species' gene network from its own collection, with the main formats in one crate """
        from pss_export.folder import write_crate, write_format
        main, ath, stu = FakeAdapter(), FakeAdapter(), FakeAdapter()
        stu.export_datetime = '2026-12-30T00:00:00Z'
        runs = [(main, {'tabularqual': write_format(main, tmp_path, 'tabularqual')}),
                (ath, {'gene-network': write_format(ath, tmp_path, 'gene-network', species='ath')}),
                (stu, {'gene-network': write_format(stu, tmp_path, 'gene-network', species='stu')})]
        write_crate(tmp_path, runs, note='live')
        graph = {e['@id']: e for e in json.loads((tmp_path / 'ro-crate-metadata.json').read_text())['@graph']}
        assert [m['@id'] for m in graph['./']['mentions']] == ['#export-1', '#export-2', '#export-3']
        assert graph['./']['datePublished'] == '2026-12-30T00:00:00Z'        # the latest
        assert graph['#export-3']['result'] == [{'@id': 'gene-network/stu/edges.tsv'},
                                                {'@id': 'gene-network/stu/nodes.tsv'}]
        assert len(graph['./']['hasPart']) == 5

    def test_fixed_file_based_on_its_own_collection(self, fake, tmp_path):
        """ isBasedOn: the plain variant written by the same collection; none if that collection wrote none """
        from pss_export.folder import write_crate, write_format
        one, two = FakeAdapter(), FakeAdapter()
        runs = [(one, {'tabularqual': write_format(one, tmp_path, 'tabularqual')}),
                (two, {'tabularqual-with-model-fixes': write_format(two, tmp_path, 'tabularqual', model_fixes=True)})]
        write_crate(tmp_path, runs)
        graph = {e['@id']: e for e in json.loads((tmp_path / 'ro-crate-metadata.json').read_text())['@graph']}
        assert 'isBasedOn' not in graph['tabularqual/model-with-model-fixes.xlsx']
        assert graph['#export-2']['result'] == [{'@id': 'tabularqual/model-with-model-fixes.xlsx'},
                                                {'@id': 'model-fixes.tsv'}]

    def test_nothing_to_describe(self, fake, tmp_path):
        from pss_export.folder import write_crate
        with pytest.raises(ValueError, match='no files'):
            write_crate(tmp_path, [])
        with pytest.raises(ValueError, match='no formats'):
            export_to_folder(tmp_path, [])

    def test_root_properties(self, fake, tmp_path):
        """ root: more properties of the folder; dicts with '@id' become entities; pss-export's own replaced """
        from pss_export.folder import write_crate, write_format
        from rocrate.rocrate import ROCrate
        one = FakeAdapter()
        nib = {'@id': 'https://ror.org/03s5t0r17', '@type': 'Organization', 'name': 'National Institute of Biology',
               'contactPoint': {'@id': '#contact', '@type': 'ContactPoint', 'contactType': 'data'}}
        root = {'publisher': nib, 'keywords': ['plant stress', 'signalling'], 'isPartOf': {'@id': 'https://skm.nib.si/#pss'},
                'citation': [{'@id': 'https://doi.org/10.1093/nar/gkae1063', '@type': 'ScholarlyArticle', 'name': 'SKM'}],
                'license': {'@id': 'https://creativecommons.org/licenses/by-nc/4.0/', '@type': 'CreativeWork',
                            'name': 'CC BY-NC 4.0, commercial use by agreement'},
                'name': 'PSS 2026.12'}
        write_crate(tmp_path, [(one, {'tabularqual': write_format(one, tmp_path, 'tabularqual')})], root=root)
        graph = {e['@id']: e for e in json.loads((tmp_path / 'ro-crate-metadata.json').read_text())['@graph']}
        folder = graph['./']
        assert folder['publisher'] == {'@id': 'https://ror.org/03s5t0r17'}
        assert graph['https://ror.org/03s5t0r17']['name'] == 'National Institute of Biology'
        assert graph['https://ror.org/03s5t0r17']['contactPoint'] == {'@id': '#contact'}     # nested: flat too
        assert graph['#contact']['@type'] == 'ContactPoint'
        assert folder['citation'] == {'@id': 'https://doi.org/10.1093/nar/gkae1063'}       # no singleton arrays
        assert folder['keywords'] == ['plant stress', 'signalling'] and folder['name'] == 'PSS 2026.12'
        assert graph['https://creativecommons.org/licenses/by-nc/4.0/']['name'].endswith('by agreement')
        assert folder['hasPart'] == {'@id': 'tabularqual/model.xlsx'} and folder['mentions'] == {'@id': '#export'}
        assert 'https://skm.nib.si/#pss' not in graph                                    # a reference only
        assert ROCrate(tmp_path).root_dataset['publisher'].id == 'https://ror.org/03s5t0r17'

    def test_root_cannot_change_the_structure(self, fake, tmp_path):
        from pss_export.folder import write_crate, write_format
        one = FakeAdapter()
        runs = [(one, {'tabularqual': write_format(one, tmp_path, 'tabularqual')})]
        with pytest.raises(ValueError, match='hasPart'):
            write_crate(tmp_path, runs, root={'hasPart': []})
