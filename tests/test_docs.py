'''
The documentation (docs/source, README.md) against the code: commands, options, methods and formats that it names
exist, every format has a page, and the registry's Markdown is what the docs and the web app can show.
'''

import re
import shlex
import sys
from pathlib import Path

import pytest

from pss_export import PSSAdapter
from pss_export.cli import cli
from pss_export.formats import FORMATS

REPO = Path(__file__).resolve().parent.parent
DOCS = REPO / 'docs' / 'source'
DOC_FILES = sorted(p for p in DOCS.rglob('*.rst') if 'autoapi' not in p.parts) + [REPO / 'README.md']

sys.path.insert(0, str(DOCS / '_ext'))
from pss_docs_text import cli_command, markdown_to_plain, markdown_to_rst  # noqa: E402


def doc_text():
    ''' {file name: text}, with shell line continuations joined '''
    return {p.relative_to(REPO).as_posix(): p.read_text().replace('\\\n', ' ') for p in DOC_FILES}


def command_lines():
    ''' (file, pss-export command line) in the docs '''
    for name, text in doc_text().items():
        for match in re.finditer(r'pss-export (to-[\w-]+|formats)\b[^\n`]*', text):
            yield name, match.group(0)


@pytest.mark.parametrize('name,line', list(command_lines()))
def test_documented_commands_and_options_exist(name, line):
    words = shlex.split(line.split('#')[0])
    command = cli.commands.get(words[1])
    assert command, f'{name}: no command {words[1]!r}'
    options = {opt for param in command.params for opt in param.opts + param.secondary_opts}
    unknown = [w.split('=')[0] for w in words[2:] if w.startswith('--') and w.split('=')[0] not in options]
    assert not unknown, f'{name}: {words[1]} has no {unknown}'


def test_documented_methods_exist():
    for name, text in doc_text().items():
        for method in re.findall(r'\badapter\.(\w+)\(', text):
            assert hasattr(PSSAdapter, method), f'{name}: PSSAdapter has no {method}()'
        for method in re.findall(r':meth:`~?[\w.]*PSSAdapter\.(\w+)`', text):
            assert hasattr(PSSAdapter, method), f'{name}: PSSAdapter has no {method}'


def test_documented_export_calls_match_the_registry():
    for name, text in doc_text().items():
        for key, arguments in re.findall(r'\badapter\.export\("([\w-]+)",?([^)]*)\)', text):
            assert key in FORMATS, f'{name}: no format {key!r}'
            allowed = {f.argument for f in FORMATS[key].files} | {'model_fixes', 'provenance', 'quiet'}
            used = set(re.findall(r'(\w+)=', arguments))
            assert used <= allowed, f'{name}: export("{key}") takes no {used - allowed}'


def test_every_format_has_a_page():
    documented = set(re.findall(r'^\.\. pss-format:: ([\w-]+)$', '\n'.join(doc_text().values()), re.MULTILINE))
    assert documented == set(FORMATS)


def test_every_command_is_for_a_format():
    ''' a new to-... command is documented by its format (and listed by sphinx-click) '''
    commands = {cli_command(key) for key in FORMATS} - {None}
    assert {c.split()[0] for c in commands} | {'formats'} == set(cli.commands)


def section_ids(text):
    ''' The ids of a reST page's sections (as Sphinx makes them) and labels '''
    titles = re.findall(r'^(.+)\n[=\-~]{3,}$', text, re.MULTILINE)
    labels = re.findall(r'^\.\. _([\w-]+):$', text, re.MULTILINE)
    return {re.sub(r'[^a-z0-9]+', '-', t.lower()).strip('-') for t in titles} | set(labels)


@pytest.mark.parametrize('key', [key for key in FORMATS if FORMATS[key].docs])
def test_registry_docs_link_to_the_format(key):
    ''' ExportFormat.docs (shown by the web app) is the page, and section, with the format's summary '''
    page, _, anchor = FORMATS[key].docs.partition('#')
    source = DOCS / page.replace('.html', '.rst')
    assert source.exists(), f'{key}: no page {page}'
    text = source.read_text()
    assert f'.. pss-format:: {key}\n' in text, f'{key}: not on {page}'
    if anchor:
        # the last section title above the summary
        above = text[:text.index(f'.. pss-format:: {key}\n')]
        title = re.findall(r'^(.+)\n[=\-~]{3,}$', above, re.MULTILINE)[-1]
        assert section_ids(f'{title}\n===') == {anchor}, f'{key}: #{anchor} is not the section of its summary'


def test_every_format_has_docs():
    assert all(fmt.docs for fmt in FORMATS.values())


@pytest.mark.parametrize('key', list(FORMATS))
def test_registry_markdown_is_links_and_code_only(key):
    ''' the web app renders titles and descriptions as Markdown, the docs convert them to reST: links and inline
    code only; a title has at most one link (a table cell in the web app); file descriptions are plain text (a
    tooltip in the web app) '''
    fmt = FORMATS[key]
    for text in (fmt.title, fmt.description):
        without_code = re.sub(r'`[^`]+`', '', text)
        assert not re.search(r'[\[\]`*_<>]|^#', markdown_to_plain(without_code)), f'{key}: {text!r}'
    assert fmt.title.count('](') <= 1
    for f in fmt.files:
        assert not re.search(r'[\[\]`*_]', f.description), f'{key}: {f.description!r}'


def test_markdown_to_rst():
    assert markdown_to_rst('[SBML](https://sbml.org) as `a [b](c)`') == '`SBML <https://sbml.org>`__ as ``a [b](c)``'


def test_cli_command_of_a_variant():
    assert cli_command('sbgn') == 'to-sbgn'
    assert cli_command('sbgn-newt') == 'to-sbgn --newt'
    assert cli_command('boolnet') == 'to-boolnet'

