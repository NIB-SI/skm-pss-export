'''
Sphinx directives that write parts of the documentation from the code, so that they stay in step with it:

- ``.. pss-format:: <key>``: a format of the registry (pss_export.formats.FORMATS): its description, files,
  Python and CLI calls, access levels, and whether it has a "with model fixes" variant.
- ``.. pss-columns:: <module>.<NAME>`` (or the role ``:pss-columns:``): a list of column names (e.g. the network
  files' columns).
- ``.. pss-interaction-rules::``: the edges each reaction type gives in the interaction network
  (interaction_rules in pss_export_config.yaml).
- ``.. pss-docstring:: <module>``: a module's docstring, as reST (``:no-summary:``: without its first paragraph).

The text itself is made in pss_docs_text.py (no Sphinx needed there, for the tests).
'''

import ast
import importlib
import importlib.util
import os

from docutils import nodes
from docutils.parsers.rst import directives
from docutils.statemachine import StringList
from sphinx.util.docutils import SphinxDirective

from pss_docs_text import format_lines

def attribute(path, env=None):
    ''' The object at module.NAME (and, with env, the module's file as a dependency of the page) '''
    module_name, name = path.rsplit('.', 1)
    module = importlib.import_module(module_name)
    if env is not None:
        env.note_dependency(module.__file__)
    return getattr(module, name)


class Lines(SphinxDirective):
    ''' A directive whose content is reST lines (lines()) '''

    def run(self):
        content = StringList(self.lines(), source=self.get_source_info()[0])
        container = nodes.container()
        self.state.nested_parse(content, self.content_offset, container)
        return container.children


class FormatDirective(Lines):
    required_arguments = 1

    def lines(self):
        from pss_export.formats import get_format
        self.env.note_dependency(importlib.import_module('pss_export.formats').__file__)
        return format_lines(get_format(self.arguments[0]))


class ColumnsDirective(Lines):
    required_arguments = 1

    def lines(self):
        columns = attribute(self.arguments[0], self.env)
        return [', '.join(f'``{c}``' for c in columns), '']


class InteractionRulesDirective(Lines):

    def lines(self):
        from pss_export.pss import config
        from pss_export.pss.config import pss_export_config
        self.env.note_dependency(os.path.join(os.path.dirname(config.__file__), 'pss_export_config.yaml'))
        influences = pss_export_config.influences
        lines = ['.. list-table::', '   :header-rows: 1', '',
                 '   * - Reaction type', '     - Effect', '     - From', '     - To', '     - Interaction',
                 '     - Direction']
        for reaction_type, effects in pss_export_config.interaction_rules.items():
            for effect, rules in effects.items():
                for source, target, influence, direction in rules:
                    lines += [f'   * - {reaction_type}', f'     - {effect}', f'     - {source}', f'     - {target}',
                              f'     - ``{influences[influence]["interaction"]}``', f'     - {direction}']
        return lines + ['']


class DocstringDirective(Lines):
    ''' A module's docstring, read from its file without importing it (no optional dependencies needed);
    :no-summary: leaves out its first paragraph (when the page says it already) '''
    required_arguments = 1
    option_spec = {'no-summary': directives.flag}

    def lines(self):
        package, *names = self.arguments[0].split('.')
        folder = importlib.util.find_spec(package).submodule_search_locations[0]
        filename = os.path.join(folder, *names) + '.py'
        if not os.path.exists(filename):
            filename = os.path.join(folder, *names, '__init__.py')
        self.env.note_dependency(filename)
        with open(filename) as f:
            docstring = ast.get_docstring(ast.parse(f.read()))
        docstring = docstring or ''
        if 'no-summary' in self.options:
            docstring = docstring.partition('\n\n')[2]
        return docstring.splitlines() + ['']


def columns_role(name, rawtext, text, lineno, inliner, options=None, content=None):
    ''' :pss-columns:`module.NAME`: the column names, inline '''
    result = []
    for i, column in enumerate(attribute(text, inliner.document.settings.env)):
        if i:
            result.append(nodes.Text(', '))
        result.append(nodes.literal(column, column))
    return result, []


def setup(app):
    app.add_role('pss-columns', columns_role)
    app.add_directive('pss-format', FormatDirective)
    app.add_directive('pss-columns', ColumnsDirective)
    app.add_directive('pss-interaction-rules', InteractionRulesDirective)
    app.add_directive('pss-docstring', DocstringDirective)
    return {'parallel_read_safe': True, 'parallel_write_safe': True}
