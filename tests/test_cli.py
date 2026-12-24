''' The pss-export commands, without a database (a stand-in PSSAdapter) '''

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
