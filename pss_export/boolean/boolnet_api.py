'''
BoolNet: the Boolean model in the BoolNet format ("targets, factors", one rule per line), readable by BoolNet
(R), pyboolnet and BoolDog. The rules are the TabularQual model's (pss_export.boolean.TabularQual: the same
machinery, species ids and rules); species without a rule of their own (inputs) keep their value ("x, x"),
as BoolNet needs every variable defined. Comments after the header give the model's notes (as the SBML and
TabularQual models' notes: description, version, access, species, source, export date, model fixes), and a comment
above each rule lists the reactions it is built from (marked if the model fixes added or changed them).
Optionally a node file: per species id its PSS node, display label, form, location and type.
'''
from ..entity_classes import Node
from ..utils import MODEL_FIXES_NOTE, write_tsv
from .boolean import reaction_label

NODE_COLUMNS = ['id', 'display_label', 'name', 'node_type', 'form', 'location']


def model_notes(adapter):
    ''' The model's notes, as lines ("<key>: <value>"; one line each) '''
    notes = [('model', adapter.model_name), ('description', adapter.model_description),
             ('version', adapter.model_version), ('access', adapter.access),
             ('species', adapter.species_description), ('source', 'https://skm.nib.si'),
             ('export date', adapter.export_datetime)]
    if adapter.model_fixes_applied is not None:
        notes.append(('model fixes', MODEL_FIXES_NOTE.format(n=adapter.model_fixes_applied, marked="marked in the rules' comments")))
    return [f"{key}: {' '.join(str(value).split())}" for key, value in notes if value]


def create_boolnet(tabqual, filename, nodes_file=None):
    ''' Write the BoolNet file (and the node file) of a TabularQual model (create_transitions() done); returns
    the number of rules (inputs included) '''
    transitions = {t.target: t for t in tabqual.transitions}
    targets = sorted(tabqual.species_dict)
    lines = ['targets, factors'] + [f'# {line}' for line in model_notes(tabqual.pss_adapter)]
    for target in targets:
        if target in transitions:
            reactions = [reaction_label(tabqual.pss_adapter.reactions[r]) for r in tabqual.rules_rx[target]]
            lines += [f"# {', '.join(reactions)}", f'{target}, {transitions[target].rule}']
    inputs = [t for t in targets if t not in transitions]
    if inputs:
        lines.append('# inputs: no rule from PSS, they keep their value')
        lines += [f'{target}, {target}' for target in inputs]
    with open(filename, 'w', encoding='utf-8') as out:
        out.write('\n'.join(lines) + '\n')

    if nodes_file:
        nodes = tabqual.pss_adapter.nodes
        rows = []
        for (name, form, compartment), species_id in tabqual.species_ids.items():
            node = nodes.get(name) or Node(name)
            rows.append({'id': species_id, 'display_label': node.display_label, 'name': name,
                         'node_type': node.type, 'form': form, 'location': compartment})
        write_tsv(nodes_file, NODE_COLUMNS, sorted(rows, key=lambda r: r['id']))
    return len(targets)
