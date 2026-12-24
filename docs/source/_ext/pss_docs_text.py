'''
The text that the Sphinx directives of pss_docs.py write from the code, without Sphinx (tests/test_docs.py uses it).

The registry's titles and descriptions are Markdown (the SKM web app's downloads page shows them), with links and
inline code only (tests/test_docs.py checks this); markdown_to_rst converts these.
'''

import re

MARKDOWN_LINK = re.compile(r'\[([^\]]+)\]\(([^)\s]+)\)')
MARKDOWN_CODE = re.compile(r'`([^`]+)`')


def markdown_to_rst(text):
    ''' Markdown with links and inline code only, as reST (anonymous links: the same text can link twice) '''
    parts = []
    position = 0
    # code first, so that brackets in code are no links
    for match in MARKDOWN_CODE.finditer(text):
        parts.append(MARKDOWN_LINK.sub(r'`\1 <\2>`__', text[position:match.start()]))
        parts.append(f'``{match.group(1)}``')
        position = match.end()
    parts.append(MARKDOWN_LINK.sub(r'`\1 <\2>`__', text[position:]))
    return ''.join(parts)


def markdown_to_plain(text):
    ''' The text of Markdown with links and inline code only '''
    return MARKDOWN_CODE.sub(r'\1', MARKDOWN_LINK.sub(r'\1', text))


def cli_command(key):
    ''' The pss-export command that writes a format: to-<key>, or to-<base> --<variant> for a key <base>-<variant>
    (sbgn-newt: to-sbgn --newt); None if there is none '''
    from pss_export.cli import cli
    if f'to-{key}' in cli.commands:
        return f'to-{key}'
    base, _, variant = key.rpartition('-')
    command = cli.commands.get(f'to-{base}')
    if command and any(f'--{variant}' in option.opts for option in command.params):
        return f'to-{base} --{variant}'
    return None


def format_lines(fmt):
    ''' A format of the registry, as reST lines '''
    arguments = ', '.join(f'{f.argument}="{f.name}.{f.extension}"' for f in fmt.files)
    files = [f'``{f.name}.{f.extension}`` ({f.media_type}){": " + f.description if f.description else ""}'
             for f in fmt.files]
    command = cli_command(fmt.key)
    rows = [
        ('Files', '; '.join(files)),
        ('Python', f'``adapter.export("{fmt.key}", {arguments})``, or '
                   f':meth:`~pss_export.pss.pss_adapter.PSSAdapter.{fmt.method}`'),
        ('CLI', f'``pss-export {command}`` (see :doc:`/cli`)' if command else 'none (Python only)'),
        ('Access levels', ', '.join(fmt.access)),
        ('With model fixes', 'also (``model_fixes=True``, see :ref:`model-fixes`)' if fmt.model_fixes else 'no'),
    ]
    lines = [markdown_to_rst(fmt.description), '', '.. list-table::', '   :stub-columns: 1', '']
    for name, value in rows:
        lines += [f'   * - {name}', f'     - {value}']
    return lines + ['']
