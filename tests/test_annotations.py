''' The qualifiers of the annotations: per kind of id (registry), and by context (genes of a family, complexes'
components, reactions added by the model fixes, transitions of several reactions); the model fixes' notes. '''

from types import SimpleNamespace

import pytest

from pss_export.annotations.annotation_manager import (annotation_manager, node_annotations, reaction_links,
                                                       transition_annotations)
from pss_export.boolean.boolean import reaction_label
from pss_export.entity_classes import Node, Reaction


def qualified(annotations):
    return {(a.namespace, a.qualifier, a.curie) for a in annotations}


@pytest.mark.parametrize('link,qualifier', [
    ('kegg:map00908', 'isPartOf'), ('kegg:ath04075', 'isPartOf'),           # pathways
    ('kegg:R00699', 'isVersionOf'), ('kegg:C00235', 'isVersionOf'), ('kegg:K14502', 'isVersionOf'),
    ('biocyc:META:PWY-4203', 'isPartOf'), ('biocyc:META:SUCSYN-PWY', 'isPartOf'),
    ('biocyc:META:RXN-2002', 'isVersionOf'), ('biocyc:META:CPD-728', 'isVersionOf'),
    ('aracyc:ETHYL-PWY', 'isPartOf'), ('aracyc:RXN-2003', 'isVersionOf'),
    ('doi:10.1/x', 'isDescribedBy'), ('pubmed:1', 'isDescribedBy'), ('skm:rx00001', 'is'),
])
def test_qualifier_per_kind_of_id(link, qualifier):
    (annotation,), skipped = annotation_manager.process_node([link])
    assert (annotation.namespace, annotation.qualifier) == ('bqbiol', qualifier) and not skipped


def test_skm_ids_as_identifiers_org():
    ''' only ids that identifiers.org accepts for skm: (rx/fc and five digits) '''
    annotations, skipped = annotation_manager.process_node(['skm:fc00313', 'skm:activation_PP2C_pa_cyt', 'skm:rx1'])
    assert [a.curie for a in annotations] == ['skm:fc00313']
    assert skipped == ['skm:activation_PP2C_pa_cyt', 'skm:rx1']


def cluster(name, fc, genes):
    return Node(name, labels=['FunctionalCluster', 'PlantCoding'], functional_cluster_id=fc,
                homologues={'ath': genes})


def test_genes_of_a_family_are_versions():
    node = cluster('PYL[fc00313]', 'fc00313', ['AT5G46790', 'AT4G17870'])
    annotations, _ = node_annotations(node, {}, 'ath')
    assert qualified(annotations) == {('bqbiol', 'is', 'skm:fc00313'),
                                      ('bqbiol', 'hasVersion', 'tair.name:AT5G46790'),
                                      ('bqbiol', 'hasVersion', 'tair.name:AT4G17870')}


def test_one_gene_is_the_cluster():
    node = cluster('ABI1[fc00001]', 'fc00001', ['AT4G26080'])
    annotations, _ = node_annotations(node, {}, 'ath')
    assert ('bqbiol', 'is', 'tair.name:AT4G26080') in qualified(annotations)


def test_complex_has_its_components_as_parts():
    nodes = {'PYL[fc00313]': cluster('PYL[fc00313]', 'fc00313', ['AT5G46790', 'AT4G17870']),
             'ABA': Node('ABA', external_links=['CHEBI:2365', 'doi:10.1/x'])}
    complex_ = Node('PYL|ABA', components=['PYL[fc00313]', 'ABA', 'unknown'])
    annotations, _ = node_annotations(complex_, nodes, 'ath')
    # the components' identities, not their genes or papers
    assert qualified(annotations) == {('bqbiol', 'hasPart', 'skm:fc00313'), ('bqbiol', 'hasPart', 'CHEBI:2365')}


def reaction(reaction_id, links=(), added=False, notes=''):
    r = Reaction(reaction_id, 'protein activation', {'external_links': list(links)}, export_notes=notes)
    r.added_by_model_fixes = added
    return r


def test_reactions_added_by_the_model_fixes_have_no_skm_link():
    assert reaction_links(reaction('rx00475', ['doi:10.1/x'])) == ['skm:rx00475', 'doi:10.1/x']
    assert reaction_links(reaction('activation_PP2C_pa_cyt', added=True)) == []


def test_transition_of_several_reactions_has_them_as_parts():
    one, _ = transition_annotations([reaction('rx00475', ['doi:10.1/x'])])
    assert qualified(one) == {('bqbiol', 'is', 'skm:rx00475'), ('bqbiol', 'isDescribedBy', 'doi:10.1/x')}
    several, _ = transition_annotations([reaction('rx00475', ['doi:10.1/x']), reaction('rx00476', ['doi:10.1/x']),
                                         reaction('activation_PP2C_pa_cyt', added=True)])
    assert qualified(several) == {('bqbiol', 'hasPart', 'skm:rx00475'), ('bqbiol', 'hasPart', 'skm:rx00476'),
                                  ('bqbiol', 'isDescribedBy', 'doi:10.1/x')}


def test_export_notes_joined_once():
    r = reaction('rx00001')
    r.add_export_note('a')
    r.add_export_note('b')
    r.add_export_note('a')
    assert r.export_notes == 'a; b'


def test_reaction_label_marks_the_model_fixes():
    assert reaction_label(reaction('rx00001')) == 'rx00001'
    assert reaction_label(reaction('rx00002', notes='Changed by pss-export (model fix): …')) == \
        'rx00002 (changed by the model fixes)'
    assert reaction_label(reaction('activation_PP2C_pa_cyt', added=True)) == \
        'activation_PP2C_pa_cyt (added by the model fixes)'


def test_model_fix_notes():
    pytest.importorskip('networkx')
    from pss_export.model_fixes.model_fixes import ModelFixTypes
    assert ModelFixTypes.get_note(ModelFixTypes.LOC_TRANSPORT_FROM_PRODUCED, added=True) == (
        'Added by pss-export (model fix), not in PSS: transport from where the node is made, to where it is used '
        '(fix-loc:transport-from-produced-compartment)')
    assert ModelFixTypes.get_note(ModelFixTypes.FORM_PROTEIN_PRODUCT_ACTIVE).startswith('Changed by pss-export')


@pytest.mark.parametrize('species,taxa', [
    ('ath', ['taxonomy:3702']), (('ath', 'stu'), ['taxonomy:3702', 'taxonomy:4113'])])
def test_taxa_of_the_species_exported_for(species, taxa):
    from pss_export import PSSAdapter
    adapter = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="")
    adapter.species = species
    assert adapter.taxa == taxa


def test_every_species_has_a_taxon():
    ''' all species without a species filter; every species of the config has its NCBI Taxonomy id '''
    from pss_export import PSSAdapter
    from pss_export.pss.config import pss_schema_config
    adapter = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="")
    adapter.species = None
    assert len(adapter.taxa) == len(pss_schema_config.species)
    assert all(isinstance(s['taxonomy'], int) for s in pss_schema_config.species.values())


def collected(access='public', species='ath', match='any', selection=None, **kwargs):
    ''' an adapter as after a collection (no database) '''
    from pss_export import PSSAdapter
    adapter = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="", **kwargs)
    adapter.access, adapter.species, adapter.species_match, adapter.selection = access, species, match, selection
    adapter.export_datetime = '2026-12-24T10:00:00'
    return adapter


@pytest.mark.parametrize('kwargs,model_id,model_name', [
    ({}, 'pss_public_ath_20261224', 'PSS (public, Arabidopsis thaliana, 2026-12-24)'),
    ({'species': ('ath', 'stu'), 'match': 'all'}, 'pss_public_ath_stu_20261224',
     'PSS (public, Arabidopsis thaliana and Solanum tuberosum, 2026-12-24)'),
    ({'access': 'restricted', 'species': None, 'selection': 'reactions'}, 'pss_restricted_all_selection_20261224',
     'PSS (restricted, all species, selected reactions, 2026-12-24)'),
])
def test_default_model_id_and_name_from_the_selection(kwargs, model_id, model_name):
    adapter = collected(**kwargs)
    assert (adapter.model_id, adapter.model_name) == (model_id, model_name)


def test_model_id_and_name_given():
    adapter = collected(model_id='pss', model_name='PSS (Plant Stress Signalling)')
    assert (adapter.model_id, adapter.model_name) == ('pss', 'PSS (Plant Stress Signalling)')
    adapter.model_name = 'Other'
    assert adapter.model_name == 'Other'


def test_reference_is_the_url_without_identifiers_org_namespace():
    ''' TabularQual's reference: the CURIE, or the url (SBML's link) for databases without an identifiers.org
    namespace (#28) '''
    (aracyc,), _ = annotation_manager.process_node(['aracyc:HOMO-CYS'])
    (kegg,), _ = annotation_manager.process_node(['kegg:C00155'])
    assert aracyc.reference == aracyc.url == 'https://pmn.plantcyc.org/ARA/new-image?object=HOMO-CYS'
    assert kegg.reference == 'kegg:C00155' and kegg.url == 'http://identifiers.org/kegg:C00155'
