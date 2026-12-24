''' The BoolNet file: the header, the model notes as comments, a rule per target and the inputs '''

from types import SimpleNamespace

from pss_export.boolean.boolnet_api import create_boolnet


def fake_model(model_fixes_applied=None):
    adapter = SimpleNamespace(model_name='PSS', model_description='A model\nof PSS', model_version='1.0',
                              access='public', species_description='ath (Arabidopsis thaliana)',
                              export_datetime='2026-12-24T10:00:00', model_fixes_applied=model_fixes_applied)
    adapter.reactions = {'rx00001': SimpleNamespace(reaction_id='rx00001', added_by_model_fixes=False, export_notes='')}
    return SimpleNamespace(pss_adapter=adapter, species_dict={'s_a': None, 's_b': None},
                           transitions=[SimpleNamespace(target='s_b', rule='s_a')],
                           rules_rx={'s_b': ['rx00001']})


def test_notes_as_comments(tmp_path):
    filename = tmp_path / 'model.bnet'
    assert create_boolnet(fake_model(), filename) == 2
    lines = filename.read_text().splitlines()
    assert lines[0] == 'targets, factors'
    assert '# description: A model of PSS' in lines
    assert '# species: ath (Arabidopsis thaliana)' in lines
    assert not any(line.startswith('# model fixes') for line in lines)
    assert lines[-4:] == ['# rx00001', 's_b, s_a', '# inputs: no rule from PSS, they keep their value', 's_a, s_a']


def test_model_fixes_noted(tmp_path):
    filename = tmp_path / 'model.bnet'
    create_boolnet(fake_model(model_fixes_applied=3), filename)
    assert any(line.startswith('# model fixes: 3 applied by pss-export') for line in filename.read_text().splitlines())
