''' The pss-export commands, without a database (a stand-in PSSAdapter) '''

import pytest
from click.testing import CliRunner

import pss_export.cli
from pss_export.cli import cli


def test_to_boolnet_command(monkeypatch, tmp_path):
    ''' to-boolnet collects as the other model commands (nodes_to_ignore, model fixes) and writes the model '''
    calls = {}

    class FakeAdapter:
        def __init__(self, **kwargs):
            calls['init'] = kwargs

        def collect_reactions(self, **kwargs):
            calls['collect'] = kwargs

        def model_fixes(self, **kwargs):
            calls['fixes'] = kwargs

        def create_boolnet(self, filename, nodes_file=None):
            calls['boolnet'] = (filename, nodes_file)
            return 3

    monkeypatch.setattr(pss_export.cli, 'PSSAdapter', FakeAdapter)
    model, nodes = str(tmp_path / 'model.bnet'), str(tmp_path / 'nodes.tsv')
    result = CliRunner().invoke(cli, ['to-boolnet', model, '--nodes-file', nodes, '--species', 'stu',
                                      '--model-fixes-identify', '--model-fixes-apply'])
    assert result.exit_code == 0, result.output
    assert calls['boolnet'] == (model, nodes)
    assert calls['collect']['species'] == 'stu' and calls['collect']['nodes_to_ignore'] == 'default'
    assert calls['fixes'] == {'apply_fixes': True, 'interactive': False}
    assert 'Wrote 3 rules' in result.output


@pytest.mark.parametrize('apply_fixes,interactive,recorded', [
    (True, False, 2), (False, True, 2), (False, False, None)])
def test_model_fixes_recorded(monkeypatch, apply_fixes, interactive, recorded):
    ''' the fixes applied, also those accepted interactively (without apply_fixes), are recorded for the
    models' notes; only identifying them records nothing '''
    pytest.importorskip('networkx')
    import pss_export.model_fixes
    from pss_export import PSSAdapter

    class FakeFixer:
        def __init__(self, adapter, apply_fixes, interactive, quiet=False):
            pass

        def identify_model_fixes(self):
            return 2

    monkeypatch.setattr(pss_export.model_fixes, 'ModelFixer', FakeFixer)
    adapter = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="")
    adapter.model_fixes(apply_fixes=apply_fixes, interactive=interactive)
    assert adapter.model_fixes_applied == recorded


@pytest.mark.parametrize('arguments,expected', [
    ([], 'default'),
    (['--nodes-to-ignore', 'default'], 'default'),
    (['--nodes-to-ignore', 'none'], None),
    (['--nodes-to-ignore', 'AHK2,3,4', '--nodes-to-ignore', ' ABA '], ['AHK2,3,4', 'ABA']),
])
def test_nodes_to_ignore(monkeypatch, tmp_path, arguments, expected):
    ''' --nodes-to-ignore: repeated for several nodes (names with commas kept whole), 'none', or the default '''
    collected = {}

    class FakeAdapter:
        def __init__(self, **kwargs):
            pass

        def collect_reactions(self, **kwargs):
            collected.update(kwargs)

        def create_boolnet(self, filename, nodes_file=None):
            return 0

    monkeypatch.setattr(pss_export.cli, 'PSSAdapter', FakeAdapter)
    result = CliRunner().invoke(cli, ['to-boolnet', str(tmp_path / 'model.bnet')] + arguments)
    assert result.exit_code == 0, result.output
    assert collected['nodes_to_ignore'] == expected


def test_nodes_to_ignore_none_with_names(tmp_path):
    result = CliRunner().invoke(cli, ['to-boolnet', str(tmp_path / 'm.bnet'), '--nodes-to-ignore', 'none',
                                      '--nodes-to-ignore', 'ABA'])
    assert result.exit_code != 0 and "can't be combined" in result.output
