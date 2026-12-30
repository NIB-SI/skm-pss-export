"""
Tests for pss-export Python API (no database connection required).

Covers:
  - Config loading
  - Species / Reaction / IDTracker entity classes
  - Reaction subtype and role assignment
  - AnnotationManager reference processing
  - PSSCollector access levels and nodes_to_ignore
  - Connection settings and connection lifecycle
"""

import os
import re
import tempfile
import pytest

import pss_export.pss.config
import pss_export.pss.pss_reaction_definitions as rdef
import pss_export.entity_classes as ec
from pss_export.pss.config import Config, pss_export_config
from pss_export.annotations.annotation_manager import AnnotationManager, Annotation
from pss_export.pss.collectors import PSSCollector
from pss_export.graph_db import resolve_connection_settings
import pss_export.pss.pss_adapter as pss_adapter_module
from pss_export import PSSAdapter


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

class TestConfig:

    def test_kwargs_override(self):
        """Config accepts arbitrary keyword arguments as attributes."""
        c = Config(filename=None, foo="bar", count=42)
        assert c.foo == "bar"
        assert c.count == 42

    def test_pss_export_config_loaded(self):
        """pss_export_config loads the YAML and exposes expected keys."""
        assert isinstance(pss_export_config.nodes_to_ignore, list)
        assert len(pss_export_config.nodes_to_ignore) > 0
        assert hasattr(pss_export_config, "compartment_to_short")
        assert hasattr(pss_export_config, "node_form_to_SBO")
        assert hasattr(pss_export_config, "reaction_subtype_to_SBO")

    def test_compartment_short_codes(self):
        """Key compartments map to their expected short codes."""
        m = pss_export_config.compartment_to_short
        assert m["cytoplasm"] == "cyt"
        assert m["nucleus"] == "nuc"
        assert m["chloroplast"] == "chl"


# ---------------------------------------------------------------------------
# Species
# ---------------------------------------------------------------------------

class TestSpecies:

    def test_basic_construction(self):
        s = ec.Species("WRKY33", "protein", "nucleus")
        assert s.name == "WRKY33"
        assert s.form == "protein"
        assert s.compartment == "nucleus"

    def test_gene_is_constant(self):
        assert ec.Species("WRKY33", "gene", "nucleus").constant is True

    def test_non_gene_not_constant(self):
        assert ec.Species("WRKY33", "protein", "nucleus").constant is False

    def test_none_compartment_defaults_to_cytoplasm(self):
        assert ec.Species("X", "protein", None).compartment == "cytoplasm"

    def test_unknown_compartment_defaults_to_cytoplasm(self):
        assert ec.Species("X", "protein", "unknown").compartment == "cytoplasm"

    def test_putative_prefix_stripped(self):
        assert ec.Species("X", "protein", "putative:nucleus").compartment == "nucleus"

    def test_sbo_term_set_for_known_form(self):
        s = ec.Species("X", "protein", "cytoplasm")
        assert s.sbo_term == 297  # SBO:0000297 — protein complex

    def test_sbo_term_none_for_unknown_form(self):
        s = ec.Species("X", "unknown_form_xyz", "cytoplasm")
        assert s.sbo_term is None

    def test_label_strips_locus_tag(self):
        s = ec.Species("WRKY33[AT2G38470]", "protein", "cytoplasm")
        assert s.label == "WRKY33"


# ---------------------------------------------------------------------------
# Reaction subtype and role assignment
# ---------------------------------------------------------------------------

class TestReaction:

    def _make(self, rtype, props=None):
        return ec.Reaction("rx", rtype, props or {})

    def test_catalysis_no_participants(self):
        r = self._make(rdef.reaction_types.CATALYSIS)
        assert r.reaction_subtype == rdef.reaction_subtypes.CATALYSIS_WITHOUT_SUBSTRATE_AND_WITHOUT_MODIFIER
        assert r.modifier_role == rdef.participant_roles.CATALYST

    def test_binding_without_modifier(self):
        r = self._make(rdef.reaction_types.BINDING_OLIGOMERISATION)
        assert r.reaction_subtype == rdef.reaction_subtypes.BINDING_WITHOUT_MODIFIER
        assert r.substrate_role == rdef.participant_roles.INTERACTOR

    def test_translocation_without_modifier(self):
        r = self._make(rdef.reaction_types.TRANSLOCATION)
        assert r.reaction_subtype == rdef.reaction_subtypes.TRANSLOCATION_WITHOUT_MODIFIER
        assert r.modifier_role == rdef.participant_roles.TRANSPORTER

    def test_transcriptional_activation(self):
        r = self._make(
            rdef.reaction_types.TRANSCRIPTIONAL_TRANSLATIONAL_ACTIVATION,
            {"reaction_mechanism": "transcription"},
        )
        assert r.reaction_subtype == rdef.reaction_subtypes.TRANSCRIPTIONAL_ACTIVATION_WITH_MODIFIER
        assert r.modifier_role == rdef.participant_roles.STIMULATOR
        assert r.substrate_role == rdef.participant_roles.TEMPLATE

    def test_transcriptional_repression(self):
        r = self._make(
            rdef.reaction_types.TRANSCRIPTIONAL_TRANSLATIONAL_REPRESSION,
            {"reaction_mechanism": "transcription"},
        )
        assert r.reaction_subtype == rdef.reaction_subtypes.TRANSCRIPTIONAL_REPRESSION_WITH_MODIFIER
        assert r.modifier_role == rdef.participant_roles.INHIBITOR

    def test_unknown_activation(self):
        r = self._make(rdef.reaction_types.UNKNOWN, {"reaction_effect": "activation"})
        assert r.reaction_subtype == rdef.reaction_subtypes.UNKNOWN_ACTIVATION_WITHOUT_MODIFIER

    def test_sbo_term_assigned(self):
        r = self._make(rdef.reaction_types.CATALYSIS)
        assert r.reaction_type_sbo == 176  # SBO:0000176 — biochemical reaction
        assert r.kinetic_law_sbo == 29     # SBO:0000029 — Henri-Michaelis-Menten

    def test_add_substrate_product_modifier(self):
        r = self._make(rdef.reaction_types.CATALYSIS)
        r.add_substrate(ec.Species("MPK4", "protein", "cytoplasm"))
        r.add_product(ec.Species("WRKY33", "protein_active", "nucleus"))
        r.add_modifier(ec.Species("MPK3", "protein_active", "cytoplasm"))
        assert r.has_substrates()
        assert r.has_modifiers()
        assert len(r.substrates) == 1
        assert len(r.products) == 1
        assert len(r.modifiers) == 1

    def test_subtype_follows_participants(self):
        """Subtype describes the reaction as it currently is, including
        participants added after construction (e.g. by model fixes)."""
        r = self._make(rdef.reaction_types.CATALYSIS)
        assert r.reaction_subtype == rdef.reaction_subtypes.CATALYSIS_WITHOUT_SUBSTRATE_AND_WITHOUT_MODIFIER
        r.add_substrate(ec.Species("X", "protein", "cytoplasm"))
        assert r.reaction_subtype == rdef.reaction_subtypes.CATALYSIS_WITH_SUBSTRATE_AND_WITHOUT_MODIFIER
        r.add_modifier(ec.Species("E", "protein_active", "cytoplasm"))
        assert r.reaction_subtype == rdef.reaction_subtypes.CATALYSIS_WITH_SUBSTRATE_AND_WITH_MODIFIER
        r.substrates.clear()
        assert r.reaction_subtype == rdef.reaction_subtypes.CATALYSIS_WITHOUT_SUBSTRATE_AND_WITH_MODIFIER

    def test_sbo_follows_participants(self):
        """Translocation with a transporter is active transport, without passive."""
        r = self._make(rdef.reaction_types.TRANSLOCATION)
        assert r.reaction_type_sbo == 658  # SBO:0000658 — passive transport
        r.add_modifier(ec.Species("T", "protein_active", "cytoplasm"))
        assert r.reaction_type_sbo == 657  # SBO:0000657 — active transport

    def test_dissociation_sbo_with_and_without_modifier(self):
        """Both variants are SBO:0000180 dissociation (0000015 is the
        participant role 'substrate', not a process)."""
        r = self._make(rdef.reaction_types.DISSOCIATION)
        assert r.reaction_type_sbo == 180
        r.add_modifier(ec.Species("M", "protein_active", "cytoplasm"))
        assert r.reaction_type_sbo == 180

    def test_subtype_is_read_only(self):
        r = self._make(rdef.reaction_types.CATALYSIS)
        with pytest.raises(AttributeError):
            r.reaction_subtype = "something"

    def test_every_subtype_has_sbo_terms(self):
        """Every subtype has both SBO terms configured (else they'd be None)."""
        configured = pss_export_config.reaction_subtype_to_SBO
        missing = [s for s in rdef.ALL_REACTION_SUBTYPES if s not in configured]
        assert missing == []
        for subtype in rdef.ALL_REACTION_SUBTYPES:
            assert int(configured[subtype]["reaction_type_SBO"]) > 0
            assert int(configured[subtype]["kinetic_law_SBO"]) > 0


# ---------------------------------------------------------------------------
# IDTracker
# ---------------------------------------------------------------------------

class TestIDTracker:

    def test_new_species_gets_unique_id(self):
        tracker = ec.IDTracker()
        s = ec.Species("WRKY33", "protein", "nucleus")
        id_, status = tracker.get_species_id(s)
        assert status == 0  # new
        assert "WRKY33" in id_
        assert "nuc" in id_

    @pytest.mark.parametrize("name", ["WRKY33", "12-OH-JA-Ile", "4CL", "6K2"])
    def test_species_id_is_a_valid_sbml_id(self, name):
        ''' SBML ids start with a letter or _ (names like 4CL don't) '''
        id_, _ = ec.IDTracker().get_species_id(ec.Species(name, "protein", "cytoplasm"))
        assert id_.startswith("s_")
        assert re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", id_)

    def test_same_species_returns_existing_id(self):
        tracker = ec.IDTracker()
        s = ec.Species("WRKY33", "protein", "nucleus")
        id1, _ = tracker.get_species_id(s)
        tracker.set_species_id(s, id1)
        id2, status = tracker.get_species_id(s)
        assert status == 1  # existing
        assert id1 == id2

    def test_different_form_gets_different_id(self):
        tracker = ec.IDTracker()
        s1 = ec.Species("WRKY33", "protein", "nucleus")
        s2 = ec.Species("WRKY33", "protein_active", "nucleus")
        id1, _ = tracker.get_species_id(s1)
        tracker.set_species_id(s1, id1)
        id2, _ = tracker.get_species_id(s2)
        assert id1 != id2

    def test_counters_increment(self):
        tracker = ec.IDTracker()
        s = ec.Species("X", "protein", "cytoplasm")
        id_, _ = tracker.get_species_id(s)
        tracker.set_species_id(s, id_)
        assert tracker.counters["species"] == 1

    def test_write_entities_table(self, tmp_path):
        tracker = ec.IDTracker()

        s1 = ec.Species("MPK4", "protein", "cytoplasm")
        id1, _ = tracker.get_species_id(s1)
        tracker.set_species_id(s1, id1)

        s2 = ec.Species("WRKY33", "protein_active", "nucleus")
        id2, _ = tracker.get_species_id(s2)
        tracker.set_species_id(s2, id2)

        r = ec.Reaction("r1", rdef.reaction_types.CATALYSIS, {})
        tracker.set_reaction_id(r, "r_cat_1")

        outfile = str(tmp_path / "entities.tsv")
        tracker.write_entities_table(outfile)

        with open(outfile) as f:
            lines = f.readlines()

        assert lines[0].strip() == "id\ttype\tname\tform\tcompartment"
        assert len(lines) == 4  # header + 2 species + 1 reaction
        ids = {line.split("\t")[0] for line in lines[1:]}
        assert id1 in ids
        assert id2 in ids
        assert "r_cat_1" in ids


# ---------------------------------------------------------------------------
# AnnotationManager
# ---------------------------------------------------------------------------

class TestAnnotationManager:

    @pytest.fixture
    def am(self):
        return AnnotationManager()

    def test_registry_loaded(self, am):
        assert "uniprot" in am._registry
        assert "chebi" in am._registry

    def test_known_ref_is_valid(self, am):
        result, invalid = am.process_node(["uniprot:P12345"])
        assert invalid == []
        assert result == [Annotation("bqbiol", "is", "uniprot", "P12345")]
        assert result[0].curie == "uniprot:P12345"
        assert result[0].url == "http://identifiers.org/uniprot:P12345"

    def test_canonical_prefix_and_paper_qualifier(self, am):
        result, _ = am.process_node(["tair.name:AT2G38470", "doi:10.1/x"])
        assert result[0].curie == "tair.name:AT2G38470"
        assert (result[1].namespace, result[1].qualifier) == ("bqbiol", "isDescribedBy")

    def test_identifiers_org_curies(self, am):
        """ the links as PSS stores them (#42): CURIEs, with their prefix's case in the url """
        result, invalid = am.process_node(["CHEBI:15653", "biocyc:META:CPD-728", "pubmed:29934298",
                                           "GO:0019005", "kegg:ath:AT5G15070", "chebi:2365"])
        assert invalid == []
        assert [a.url for a in result] == [
            "http://identifiers.org/CHEBI:15653", "http://identifiers.org/biocyc:META:CPD-728",
            "http://identifiers.org/pubmed:29934298", "http://identifiers.org/GO:0019005",
            "http://identifiers.org/kegg:ath:AT5G15070", "http://identifiers.org/CHEBI:2365"]

    def test_databases_without_identifiers_org(self, am):
        result, invalid = am.process_node(["aracyc:RXN-20153", "skm:rx00001", "skm:fc00166", "pmid:123", "gmm:27.3"])
        assert [a.url for a in result] == [
            "https://pmn.plantcyc.org/ARA/new-image?object=RXN-20153",
            "http://identifiers.org/skm:rx00001", "http://identifiers.org/skm:fc00166"]   # skm is in identifiers.org
        assert invalid == ["pmid:123", "gmm:27.3"]      # old prefixes are no annotations any more

    def test_ref_without_colon_is_invalid(self, am):
        result, invalid = am.process_node(["BADREF"])
        assert result == []
        assert "BADREF" in invalid

    def test_unknown_prefix_is_invalid(self, am):
        result, invalid = am.process_node(["notadb:XYZ"])
        assert result == []
        assert "notadb:XYZ" in invalid

    def test_mixed_refs(self, am):
        refs = ["uniprot:P12345", "NOCODON", "CHEBI:12345", "ghost:000"]
        result, invalid = am.process_node(refs)
        assert len(result) == 2
        assert len(invalid) == 2

# ---------------------------------------------------------------------------
# PSSCollector access levels
# ---------------------------------------------------------------------------

class TestCollectorAccess:

    @pytest.mark.parametrize("access, expected", [
        ("public", "public"),
        ("restricted", "restricted"),
        ("all", "restricted"),   # legacy alias
    ])
    def test_access_levels(self, access, expected):
        collector = PSSCollector(None, access=access)
        assert collector.access == expected

    def test_default_is_public(self):
        assert PSSCollector(None).access == "public"

    @pytest.mark.parametrize("access", ["Restricted", "private", "", None])
    def test_invalid_access_raises(self, access):
        with pytest.raises(ValueError, match="Invalid access"):
            PSSCollector(None, access=access)

    def test_public_filters_external_links(self):
        where, args = PSSCollector(None, access="public", nodes_to_ignore=None)._build_where_clause()
        assert "external_links" in where
        assert "invented_reason_allowlist" in args

    def test_pathway_filter_selects_whole_reactions(self):
        """The pathway filter selects reactions (EXISTS on a participant);
        it must not filter the collected edges (n)."""
        collector = PSSCollector(None, pathways=["Hormone - Abscisic acid (ABA)"], nodes_to_ignore=None)
        where, args = collector._build_where_clause()
        assert "EXISTS" in where
        assert "n." not in where
        assert args["pathways"] == ["Hormone - Abscisic acid (ABA)"]

    def test_species_filter(self):
        collector = PSSCollector(None, species="stu", nodes_to_ignore=None)
        where, args = collector._build_where_clause()
        assert "FunctionalCluster" in where and args["homologues_keys"] == ["stu_homologues"]
        assert collector.species == ("stu",)

    @pytest.mark.parametrize("match", ["any", "all"])
    def test_several_species_filter(self, match):
        collector = PSSCollector(None, species=["ath", "stu"], species_match=match, nodes_to_ignore=None)
        where, args = collector._build_where_clause()
        assert args["homologues_keys"] == ["ath_homologues", "stu_homologues"]
        assert f"{match}(key IN $homologues_keys" in where
        assert collector.species == ("ath", "stu")

    def test_species_match_defaults_to_any_and_is_checked(self):
        assert PSSCollector(None, species=["ath", "stu"], nodes_to_ignore=None).species_match == "any"
        with pytest.raises(ValueError, match="species_match"):
            PSSCollector(None, species=["ath", "stu"], species_match="some")

    @pytest.mark.parametrize("species", [[], ["ath", "ath"], ["ath", "xyz"]])
    def test_bad_species_lists_raise(self, species):
        with pytest.raises(ValueError):
            PSSCollector(None, species=species)

    def test_no_species_filter(self):
        where, args = PSSCollector(None, species=None, access="restricted", nodes_to_ignore=None)._build_where_clause()
        assert "homologues_keys" not in args and where == ""

    def test_unknown_species_raises(self):
        with pytest.raises(ValueError, match="Unknown species"):
            PSSCollector(None, species="xyz")

    def test_restricted_has_no_external_links_filter(self):
        where, args = PSSCollector(None, access="restricted", nodes_to_ignore=None)._build_where_clause()
        assert "external_links" not in where
        assert "invented_reason_allowlist" not in args


# ---------------------------------------------------------------------------
# PSSCollector nodes_to_ignore
# ---------------------------------------------------------------------------

class FakeEdge(dict):
    """Stands in for a neo4j Relationship (type, start/end nodes, properties)."""
    def __init__(self, type_, start_node, end_node, **props):
        super().__init__(**props)
        self.type = type_
        self.start_node = start_node
        self.end_node = end_node


class FakePath:
    """Stands in for a neo4j Path p=(r)-[]-(n): end_node is the participant."""
    def __init__(self, edge, participant):
        self.relationships = [edge]
        self.end_node = participant


REACTION_NODE = {"name": "rx"}


def substrate(name):
    node = {"name": name}
    return FakePath(FakeEdge("SUBSTRATE", node, REACTION_NODE,
                             source_location="cytoplasm", source_form="protein"), node)


def product(name):
    node = {"name": name}
    return FakePath(FakeEdge("PRODUCT", REACTION_NODE, node,
                             target_location="cytoplasm", target_form="protein"), node)


def modifier(name):
    node = {"name": name}
    return FakePath(FakeEdge("ACTIVATES", node, REACTION_NODE,
                             source_location="cytoplasm", source_form="protein_active"), node)


class TestCollectorIgnoreNodes:

    @pytest.fixture
    def collector(self):
        return PSSCollector(None, nodes_to_ignore=["SCF"])

    def _build(self, collector, paths, reaction_type=rdef.reaction_types.BINDING_OLIGOMERISATION):
        return collector._build_reaction("rx00001", {"reaction_type": reaction_type}, paths)

    def test_nodes_to_ignore_not_in_cypher(self, collector):
        where, args = collector._build_where_clause()
        assert "nodes_to_ignore" not in where
        assert "nodes_to_ignore" not in args

    def test_other_substrate_left_keeps_reaction(self, collector):
        r = self._build(collector, [substrate("A"), substrate("SCF"), product("A|SCF")])
        assert [s.name for s in r.substrates] == ["A"]
        assert [p.name for p in r.products] == ["A|SCF"]
        assert r.in_model

    def test_networks_keep_ignored_nodes(self, collector):
        """ the ignored nodes are only left out of the models: participants keep them """
        r = self._build(collector, [substrate("A"), substrate("SCF"), product("A|SCF")])
        assert [p.name for p in r.participants] == ["A", "SCF", "A|SCF"]

    def test_only_substrate_ignored_leaves_reaction_out_of_the_models(self, collector):
        r = self._build(collector, [substrate("SCF"), product("B")])
        assert not r.in_model and [p.name for p in r.participants] == ["SCF", "B"]

    def test_only_product_ignored_leaves_reaction_out_of_the_models(self, collector):
        assert not self._build(collector, [substrate("A"), product("SCF")]).in_model

    def test_modifier_ignored_keeps_reaction(self, collector):
        r = self._build(collector, [substrate("X"), product("Y"), modifier("SCF")],
                        rdef.reaction_types.CATALYSIS)
        assert r.modifiers == []
        assert len(r.substrates) == 1 and len(r.products) == 1
        assert r.in_model

    def test_all_edges_ignored_leaves_reaction_out_of_the_models(self, collector):
        assert not self._build(collector, [modifier("SCF")], rdef.reaction_types.CATALYSIS).in_model

    def test_empty_side_by_design_keeps_reaction(self, collector):
        """Gene substrate is skipped (include_genes=False), so an empty
        substrate side is not caused by ignoring and must not drop it."""
        r = self._build(collector, [substrate("GENE"), product("P"), modifier("SCF")],
                        rdef.reaction_types.TRANSCRIPTIONAL_TRANSLATIONAL_ACTIVATION)
        assert r.in_model
        assert r.substrates == []
        assert [p.name for p in r.products] == ["P"]

    def test_nothing_ignored(self):
        collector = PSSCollector(None, nodes_to_ignore=None)
        r = self._build(collector, [substrate("SCF"), product("B")])
        assert [s.name for s in r.substrates] == ["SCF"]


# ---------------------------------------------------------------------------
# Connection settings
# ---------------------------------------------------------------------------

ENV_VARS = ("MY_NEO4J_URI", "MY_NEO4J_USER", "MY_NEO4J_PASSWORD")


@pytest.fixture
def clean_env(monkeypatch, tmp_path):
    """No connection settings in the environment, and no .env file."""
    for v in ENV_VARS:
        monkeypatch.delenv(v, raising=False)
    monkeypatch.chdir(tmp_path)
    return tmp_path


class TestConnectionSettings:

    def test_arguments(self, clean_env):
        s = resolve_connection_settings(uri="bolt://a:7687", user="u", pwd="p")
        assert s == {"uri": "bolt://a:7687", "user": "u", "pwd": "p"}

    def test_empty_strings_are_valid(self, clean_env):
        s = resolve_connection_settings(uri="bolt://a:7687", user="", pwd="")
        assert s["user"] == "" and s["pwd"] == ""

    def test_environment(self, clean_env, monkeypatch):
        monkeypatch.setenv("MY_NEO4J_URI", "bolt://env:7687")
        monkeypatch.setenv("MY_NEO4J_USER", "env_user")
        monkeypatch.setenv("MY_NEO4J_PASSWORD", "env_pwd")
        s = resolve_connection_settings()
        assert s == {"uri": "bolt://env:7687", "user": "env_user", "pwd": "env_pwd"}

    def test_dotenv_file(self, clean_env):
        (clean_env / ".env").write_text(
            "MY_NEO4J_URI=bolt://file:7687\nMY_NEO4J_USER=file_user\nMY_NEO4J_PASSWORD=file_pwd\n")
        s = resolve_connection_settings()
        assert s == {"uri": "bolt://file:7687", "user": "file_user", "pwd": "file_pwd"}

    def test_precedence(self, clean_env, monkeypatch):
        """argument > environment > .env file"""
        (clean_env / ".env").write_text(
            "MY_NEO4J_URI=bolt://file:7687\nMY_NEO4J_USER=file_user\nMY_NEO4J_PASSWORD=file_pwd\n")
        monkeypatch.setenv("MY_NEO4J_USER", "env_user")
        s = resolve_connection_settings(uri="bolt://arg:7687")
        assert s == {"uri": "bolt://arg:7687", "user": "env_user", "pwd": "file_pwd"}

    def test_missing_raises(self, clean_env):
        with pytest.raises(ValueError, match="MY_NEO4J_USER, MY_NEO4J_PASSWORD"):
            resolve_connection_settings(uri="bolt://a:7687")

    def test_adapter_fails_early_on_missing_settings(self, clean_env):
        with pytest.raises(ValueError, match="Missing database connection settings"):
            PSSAdapter()


# ---------------------------------------------------------------------------
# Connection lifecycle
# ---------------------------------------------------------------------------

class FakeGraphDB:
    """Records connections; returns no data, or raises on query if asked to."""
    instances = []

    def __init__(self, uri, user, pwd, fail=False):
        self.closed = False
        self.fail = fail
        FakeGraphDB.instances.append(self)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.closed = True

    def run_query(self, query_function, *args):
        if self.fail:
            raise RuntimeError("query failed")
        return []


@pytest.fixture
def fake_collector(monkeypatch):
    """ Replace the database and the collector: install(reactions=..., nodes=...) makes the
    collector return these; returns the arguments the collector was made with. """
    def install(reactions=None, nodes=None):
        seen = {}

        class Collector:
            include_genes = False
            access = "public"
            nodes_to_ignore = []
            reaction_filter = pathway_filter = False

            def __init__(self, graph_db, species=None, **kwargs):
                seen.update(kwargs, species=species)
                self.species = species

            def collect_reactions(self): return dict(reactions or {})
            def collect_nodes(self): return dict(nodes or {})
            def collect_reaction_pathways(self, ids): return {}

        monkeypatch.setattr(pss_adapter_module, "GraphDB", FakeGraphDB)
        monkeypatch.setattr(pss_adapter_module, "PSSCollector", Collector)
        return seen
    return install


class TestConnectionLifecycle:

    @pytest.fixture(autouse=True)
    def fake_db(self, monkeypatch):
        FakeGraphDB.instances = []
        monkeypatch.setattr(pss_adapter_module, "GraphDB", FakeGraphDB)

    def _adapter(self):
        return PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="")

    def test_no_connection_at_construction(self):
        self._adapter()
        assert FakeGraphDB.instances == []

    def test_connection_closed_after_collect(self):
        self._adapter().collect_reactions(nodes_to_ignore=None)
        assert len(FakeGraphDB.instances) == 1
        assert FakeGraphDB.instances[0].closed

    def test_connection_closed_on_error(self, monkeypatch):
        monkeypatch.setattr(pss_adapter_module, "GraphDB",
                            lambda **kw: FakeGraphDB(**kw, fail=True))
        with pytest.raises(RuntimeError, match="query failed"):
            self._adapter().collect_reactions(nodes_to_ignore=None)
        assert FakeGraphDB.instances[0].closed


# ---------------------------------------------------------------------------
# SBML: annotations, notes, metadata (no database)
# ---------------------------------------------------------------------------

class TestSBMLExport:

    @pytest.fixture
    def adapter(self):
        a = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="",
                       model_id="pss_test", model_name="PSS test", model_version="v9.9.9",
                       creator=["Doe | Jane | NIB | jane@example.org"])
        a.access = "public"
        a.species = "ath"
        a.export_datetime = "2026-09-30T12:00:00"
        a.nodes = {
            "ABA": ec.Node("ABA", external_links=["CHEBI:2365", "kegg:C06082", "invented:x"],
                           description="Abscisic acid <hormone>", pathway="Hormone - Abscisic acid (ABA)",
                           all_pathways=["Hormone - Abscisic acid (ABA)", "Stress - Drought"]),
            "PYL[AT5G46790]": ec.Node("PYL[AT5G46790]", functional_cluster_id="fc00001",
                                      homologues={"ath": ["AT5G46790"]}, pathway="Hormone - Abscisic acid (ABA)",
                                      all_pathways=["Hormone - Abscisic acid (ABA)"]),
        }
        r = ec.Reaction("rx00001", rdef.reaction_types.BINDING_OLIGOMERISATION,
                        {"evidence_sentence": "ABA binds PYL.", "external_links": ["doi:10.1/x"]})
        r.add_substrate(ec.Species("ABA", "metabolite", "cytoplasm"))
        r.add_substrate(ec.Species("PYL[AT5G46790]", "protein", "cytoplasm"))
        r.add_product(ec.Species("ABA|PYL", "complex", "cytoplasm"))
        a.reactions = {"rx00001": r}
        a.reaction_ids = ["rx00001"]
        return a

    @pytest.fixture
    def model(self, adapter):
        import libsbml
        doc = libsbml.readSBMLFromString(adapter.create_sbml(filename=None))
        assert doc.getNumErrors(libsbml.LIBSBML_SEV_ERROR) == 0
        return doc.getModel()

    def test_species_annotations(self, model):
        import libsbml
        def resources(species_id):
            sp = model.getSpecies(species_id)
            return {(cv.getBiologicalQualifierType(), cv.getResourceURI(i))
                    for cv in sp.getCVTerms() for i in range(cv.getNumResources())}
        aba = resources("s_ABA_cyt_m")
        assert (libsbml.BQB_IS, "http://identifiers.org/CHEBI:2365") in aba
        assert (libsbml.BQB_IS_VERSION_OF, "http://identifiers.org/kegg:C06082") in aba
        assert not any("invented" in url for _, url in aba)
        pyl = {url for _, url in resources("s_PYL_cyt_p")}
        assert pyl == {"http://identifiers.org/skm:fc00001", "http://identifiers.org/tair.name:AT5G46790"}

    def test_reaction_annotations(self, model):
        import libsbml
        rxn = model.getReaction("rx00001")
        terms = {(cv.getQualifierType(), cv.getResourceURI(i))
                 for cv in rxn.getCVTerms() for i in range(cv.getNumResources())}
        assert terms == {(libsbml.BIOLOGICAL_QUALIFIER, "http://identifiers.org/skm:rx00001"),
                         (libsbml.BIOLOGICAL_QUALIFIER, "http://identifiers.org/doi:10.1/x")}

    def test_tair_links_only_for_ath(self, adapter):
        import libsbml
        adapter.species = "stu"
        model = libsbml.readSBMLFromString(adapter.create_sbml(filename=None)).getModel()
        assert "tair" not in libsbml.XMLNode.convertXMLNodeToString(model.getSpecies("s_PYL_cyt_p").getAnnotation())

    def test_species_note(self, model):
        assert "species:Arabidopsis thaliana (ath)" in model.getNotesString()

    def test_taxon(self, model):
        import libsbml
        terms = [(cv.getBiologicalQualifierType(), cv.getResourceURI(i))
                 for cv in model.getCVTerms() for i in range(cv.getNumResources())]
        assert terms == [(libsbml.BQB_HAS_TAXON, "http://identifiers.org/taxonomy:3702")]

    @pytest.mark.parametrize("match, joiner", [("any", "or"), ("all", "and")])
    def test_several_species(self, adapter, match, joiner):
        """ several species: both in the note (any: or, all: and), TAIR links as ath is among them """
        import libsbml
        adapter.species, adapter.species_match = ("ath", "stu"), match
        model = libsbml.readSBMLFromString(adapter.create_sbml(filename=None)).getModel()
        assert f"species:Arabidopsis thaliana (ath) {joiner} Solanum tuberosum (stu)" in model.getNotesString()
        assert "tair.name:AT5G46790" in libsbml.XMLNode.convertXMLNodeToString(model.getSpecies("s_PYL_cyt_p").getAnnotation())

    def test_species_notes_escaped(self, model):
        notes = model.getSpecies("s_ABA_cyt_m").getNotesString()
        assert "description:Abscisic acid &lt;hormone&gt;" in notes
        assert "species form:metabolite" in notes

    def test_reaction_notes_and_no_kinetic_law(self, model):
        rxn = model.getReaction("rx00001")
        assert "evidence_sentence:ABA binds PYL." in rxn.getNotesString()
        assert "curator_notes" not in rxn.getNotesString()
        assert not rxn.isSetKineticLaw()

    def test_kinetic_laws_optional(self, adapter):
        import libsbml
        model = libsbml.readSBMLFromString(adapter.create_sbml(filename=None, kinetic_laws=True)).getModel()
        assert model.getReaction("rx00001").isSetKineticLaw()

    def test_model_metadata(self, model):
        assert model.getName() == "PSS test"
        notes = model.getNotesString()
        for text in ["version:v9.9.9", "access:public", "source:https://skm.nib.si", "export date:2026-09-30T12:00:00"]:
            assert text in notes
        history = model.getModelHistory()
        assert history.getCreator(0).getFamilyName() == "Doe"
        assert history.getCreatedDate().getYear() == 2026

    def test_transporter_role_is_a_modifier_role(self):
        assert pss_export_config.node_role_to_SBO["transporter"] == "0000013"

    def test_groups_package_not_required(self, model):
        doc = model.getSBMLDocument()
        assert doc.isPackageEnabled("groups")
        assert not doc.getPackageRequired("groups")

    def test_pathway_groups(self, model):
        import libsbml
        groups = model.getPlugin("groups")
        found = {}
        for i in range(groups.getNumGroups()):
            g = groups.getGroup(i)
            assert g.getKind() == libsbml.GROUP_KIND_CLASSIFICATION
            found[g.getId()] = (g.getName(), [g.getMember(j).getIdRef() for j in range(g.getNumMembers())])
        # sorted by label; ABA (two pathways) in both groups; the complex (no pathway) in none
        assert found == {
            "pathway_Hormone_Abscisic_acid_ABA": ("Hormone - Abscisic acid (ABA)", ["s_ABA_cyt_m", "s_PYL_cyt_p"]),
            "pathway_Stress_Drought": ("Stress - Drought", ["s_ABA_cyt_m"]),
        }
        assert list(found) == sorted(found)

    def test_pathway_notes(self, model):
        notes = model.getSpecies("s_ABA_cyt_m").getNotesString()
        assert "pathway:Hormone - Abscisic acid (ABA)" in notes
        assert "all pathways:Hormone - Abscisic acid (ABA)|Stress - Drought" in notes
        assert "pathway" not in model.getSpecies("s_ABAPYL_cyt_c").getNotesString()

    def test_without_pathway_groups(self, adapter):
        ''' pathway_groups=False: no Groups package, the pathway notes stay '''
        import libsbml
        text = adapter.create_sbml(filename=None, pathway_groups=False)
        doc = libsbml.readSBMLFromString(text)
        assert doc.getNumErrors(libsbml.LIBSBML_SEV_ERROR) == 0
        assert not doc.isPackageEnabled("groups") and "groups" not in text
        assert "pathway:Hormone - Abscisic acid (ABA)" in doc.getModel().getSpecies("s_ABA_cyt_m").getNotesString()

    def test_compartments_part_of(self, adapter):
        ''' containment as bqbiol:isPartOf to the containing compartment (added to the model); no 'outside' '''
        import libsbml
        r = ec.Reaction("rx00002", rdef.reaction_types.TRANSLOCATION, {})
        r.add_substrate(ec.Species("ABA", "metabolite", "apoplast"))
        r.add_product(ec.Species("ABA", "metabolite", "nucleolus"))
        adapter.reactions["rx00002"] = r
        adapter.reaction_ids.append("rx00002")
        model = libsbml.readSBMLFromString(adapter.create_sbml(filename=None)).getModel()

        def part_of(comp_id):
            c = model.getCompartment(comp_id)
            return [cv.getResourceURI(i) for cv in c.getCVTerms()
                    if cv.getBiologicalQualifierType() == libsbml.BQB_IS_PART_OF for i in range(cv.getNumResources())]

        assert part_of("nucleolus") == ["#metaid_nucleus"]
        assert part_of("nucleus") == ["#metaid_cytoplasm"]
        assert part_of("apoplast") == ["#metaid_extracellular"]
        assert part_of("cytoplasm") == [] and part_of("extracellular") == []
        assert model.getCompartment("extracellular").getMetaId() == "metaid_extracellular"

    def test_consistent_and_deterministic(self, adapter):
        import libsbml
        first = adapter.create_sbml(filename=None)
        doc = libsbml.readSBMLFromString(first)
        doc.checkConsistency()
        errors = [doc.getError(i).getMessage() for i in range(doc.getNumErrors())
                  if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR]
        assert errors == []
        assert adapter.create_sbml(filename=None) == first


class TestGeneTemplates:
    """ With include_genes, the gene of a transcription/translation is a template: not consumed, so a modifier in
    SBML (role template, after the regulators), not a substrate (SBGN PD L1, Fig. 2.42: source -> mRNA) """

    @staticmethod
    def gene(name):
        node = {"name": name}
        return FakePath(FakeEdge("SUBSTRATE", node, REACTION_NODE,
                                 source_location="nucleus", source_form="gene"), node)

    def _build(self, include_genes, ignore=None, gene="WRKY33",
               reaction_type=rdef.reaction_types.TRANSCRIPTIONAL_TRANSLATIONAL_REPRESSION):
        collector = PSSCollector(None, include_genes=include_genes, nodes_to_ignore=ignore)
        return collector._build_reaction("rx00002", {"reaction_type": reaction_type},
                                         [self.gene(gene), modifier("TF"), product("WRKY33")])

    def test_gene_is_a_template(self):
        r = self._build(include_genes=True)
        assert r.substrates == [] and [t.name for t in r.templates] == ["WRKY33"]
        assert [m.name for m in r.modifiers] == ["TF"]

    def test_without_genes(self):
        r = self._build(include_genes=False)
        assert r.substrates == [] and r.templates == []

    def test_ignored_template_keeps_reaction(self):
        r = self._build(include_genes=True, ignore=["G"], gene="G")
        assert r.templates == [] and r.in_model

    def test_subtype_unchanged(self):
        assert self._build(True).reaction_subtype == self._build(False).reaction_subtype

    def test_boolean_rule_without_the_gene(self):
        from pss_export.boolean.boolean import transcriptional_translational_repression
        r = self._build(include_genes=True)
        for i, s in enumerate(r.modifiers + r.products + r.templates):
            s.set_id(f"s_{i}_{s.form}")
        assert transcriptional_translational_repression(r) == {"s_1_protein": "!(s_0_protein_active)"}

    def test_sbml_template_is_a_modifier(self):
        import libsbml
        a = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="")
        a.access, a.species, a.export_datetime, a.nodes = "public", "ath", "2026-11-18T12:00:00", {}
        a.include_genes = True
        r = self._build(include_genes=True)
        a.reactions, a.reaction_ids = {"rx00002": r}, ["rx00002"]
        doc = libsbml.readSBMLFromString(a.create_sbml(filename=None))
        assert doc.getNumErrors(libsbml.LIBSBML_SEV_ERROR) == 0
        rxn = doc.getModel().getReaction("rx00002")
        assert rxn.getNumReactants() == 0 and rxn.getNumProducts() == 1
        modifiers = [rxn.getModifier(i) for i in range(rxn.getNumModifiers())]
        assert [m.getSpecies() for m in modifiers] == ["s_TF_cyt_pa", "s_WRKY33_nuc_g"]
        assert modifiers[1].getSBOTermID() == "SBO:" + pss_export_config.node_role_to_SBO["template"]


class TestCLI:
    """The CLI commands run end to end (fake database, no reactions)."""

    @pytest.fixture(autouse=True)
    def fake_db(self, monkeypatch):
        FakeGraphDB.instances = []
        monkeypatch.setattr(pss_adapter_module, "GraphDB", FakeGraphDB)

    @pytest.mark.parametrize("command, filename", [("to-sbml", "out.sbml"), ("to-tabularqual", "out.xlsx")])
    def test_command_writes_file(self, tmp_path, command, filename):
        from click.testing import CliRunner
        from pss_export.cli import cli

        out = tmp_path / filename
        result = CliRunner().invoke(cli, [command, str(out), "--model-version", "v1",
                                          "--neo4j-uri", "bolt://x:7687", "--neo4j-user", "u", "--neo4j-password", "p"])
        assert result.exit_code == 0, result.output
        assert out.exists()

    def test_gene_network_needs_a_species(self, tmp_path):
        from click.testing import CliRunner
        from pss_export.cli import cli
        for species in ("all", "ath,stu"):
            result = CliRunner().invoke(cli, ["to-gene-network", str(tmp_path / "e.tsv"), str(tmp_path / "n.tsv"), "--species", species,
                                              "--neo4j-uri", "bolt://x:7687", "--neo4j-user", "u", "--neo4j-password", "p"])
            assert result.exit_code != 0 and "needs one species" in result.output

    @pytest.mark.parametrize("command, options", [("to-reaction-graph", []), ("to-interaction-network", []),
                                                  ("to-gene-network", ["--species", "stu"]),
                                                  ("to-interaction-network", ["--species", "all"])])
    def test_network_commands_write_files(self, tmp_path, command, options):
        from click.testing import CliRunner
        from pss_export.cli import cli

        edges, nodes = tmp_path / "edges.tsv", tmp_path / "nodes.tsv"
        result = CliRunner().invoke(cli, [command, str(edges), str(nodes), *options,
                                          "--neo4j-uri", "bolt://x:7687", "--neo4j-user", "u", "--neo4j-password", "p"])
        assert result.exit_code == 0, result.output
        middle = "role" if command == "to-reaction-graph" else "interaction"
        assert edges.read_text().startswith(f"source\t{middle}\ttarget") and nodes.exists()


class TestBooleanRulesSorted:
    """The same reaction always gives the same rule (species sorted)."""

    def test_binding_rule_sorted(self):
        from pss_export.boolean.boolean import binding_oligomerisation
        r = ec.Reaction("rx", rdef.reaction_types.BINDING_OLIGOMERISATION, {})
        for name in ["Z", "A", "M"]:
            s = ec.Species(name, "protein", "cytoplasm")
            s.set_id(f"s_{name}")
            r.add_substrate(s)
        product = ec.Species("AMZ", "complex", "cytoplasm")
        product.set_id("s_AMZ")
        r.add_product(product)
        assert binding_oligomerisation(r) == {"s_AMZ": "s_A & s_M & s_Z"}

    def test_reaction_ids_sorted(self, fake_collector):
        fake_collector(reactions={"rx00003": None, "rx00001": None, "rx00002": None})
        a = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="")
        a.collect_reactions(species=None)
        assert a.reaction_ids == ["rx00001", "rx00002", "rx00003"]

    def test_species_passed_to_collector(self, fake_collector):
        seen = fake_collector()
        a = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="")
        a.collect_reactions()                      # default: ath
        assert seen["species"] == a.species == "ath"
        a.collect_reactions(species=None)
        assert seen["species"] is None and a.species is None


class TestModelFixTransport:
    """Transport reactions added by the model fixes get a Boolean rule."""

    def test_transport_reaction_has_rule(self):
        pytest.importorskip("matplotlib")
        from types import SimpleNamespace
        from pss_export.model_fixes.model_fixes import ModelFixer, TransportReaction
        from pss_export.boolean.boolean import reaction_rule_constructor

        adapter = SimpleNamespace(reactions={}, additional_reactions=[], model_fixes_report=[], include_genes=False)
        fix = TransportReaction("AREB/ABF[AT1G45249]", "protein_active", "cytoplasm", "nucleus")
        assert ModelFixer(adapter).apply_model_fixes([fix]) == 1

        reaction = adapter.reactions[adapter.additional_reactions[0]]
        assert reaction.reaction_type == rdef.reaction_types.TRANSLOCATION
        assert reaction.reaction_effect == "activation"
        assert reaction_rule_constructor(reaction) is not None
        # the fix is reported as data (PSSAdapter.model_fixes_report)
        assert adapter.model_fixes_report == [{
            "fix_type": "model-fix", "reaction_id": "transport_AREBABF_pa_cyt_to_nuc", "change": "added",
            "node": "AREB/ABF", "description": "transport of the protein_active form, cytoplasm -> nucleus"}]


class TestModelFixQuiet:
    """quiet model fixing prints nothing; the fixes are in model_fixes_report"""

    def _adapter(self):
        pytest.importorskip("matplotlib")
        from types import SimpleNamespace
        return SimpleNamespace(reactions={}, additional_reactions=[], model_fixes_report=[], include_genes=False)

    def test_quiet(self, capsys):
        from pss_export.model_fixes.model_fixes import ModelFixer, TransportReaction
        adapter = self._adapter()
        fix = TransportReaction("AREB/ABF[AT1G45249]", "protein_active", "cytoplasm", "nucleus")
        assert ModelFixer(adapter, quiet=True).apply_model_fixes([fix]) == 1
        assert capsys.readouterr().out == ""
        assert len(adapter.model_fixes_report) == 1

    def test_not_quiet(self, capsys):
        from pss_export.model_fixes.model_fixes import ModelFixer, TransportReaction
        fix = TransportReaction("AREB/ABF[AT1G45249]", "protein_active", "cytoplasm", "nucleus")
        ModelFixer(self._adapter()).apply_model_fixes([fix])
        assert "Adding transport reaction" in capsys.readouterr().out

    def test_not_quiet_and_interactive(self):
        from pss_export.model_fixes.model_fixes import ModelFixer
        with pytest.raises(ValueError, match="interactive"):
            ModelFixer(self._adapter(), interactive=True, quiet=True)


class TestModelFixTransportGenes:
    """ Genes are not transported (a modelling rule): not even a gene made in one compartment (a data error) and
    used in another; other forms are """

    def _fixes(self, form):
        pytest.importorskip("matplotlib")
        from types import SimpleNamespace
        from pss_export.model_fixes.model_fixes import ModelFixer
        made = ec.Reaction("rx1", rdef.reaction_types.UNKNOWN, {"reaction_effect": "activation"})
        made.add_substrate(ec.Species("X", "metabolite", "cytoplasm"))
        made.add_product(ec.Species("G", form, "cytoplasm"))
        used = ec.Reaction("rx2", rdef.reaction_types.UNKNOWN, {"reaction_effect": "activation"})
        used.add_substrate(ec.Species("G", form, "nucleus"))
        used.add_product(ec.Species("Y", "metabolite", "nucleus"))
        a = SimpleNamespace(reactions={"rx1": made, "rx2": used}, additional_reactions=[], model_fixes_report=[], include_genes=True,
                            reaction_ids=["rx1", "rx2"], nodes={})
        ModelFixer(a, apply_fixes=True).identify_model_fixes()
        return [r for r in a.additional_reactions if r.startswith("transport_")]

    def test_gene_not_transported(self):
        assert self._fixes("gene") == []

    def test_protein_transported(self):
        assert self._fixes("protein_active") == ["transport_G_pa_cyt_to_nuc"]


class TestModelFixTransportDeactivation:
    """ A deactivation's product is no source to transport from: P is activated in the cytoplasm and switched off
    in the nucleus; the active form is moved to the nucleus, the inactive form not back (that would replace the
    cytoplasm's inactive pool, an input of the Boolean model, by a copy of the nucleus' pool, which nothing makes) """

    def test_inactive_form_not_transported_back(self):
        pytest.importorskip("matplotlib")
        from types import SimpleNamespace
        from pss_export.model_fixes.model_fixes import ModelFixer
        on = ec.Reaction("rx1", rdef.reaction_types.PROTEIN_ACTIVATION, {"reaction_effect": "activation"})
        on.add_substrate(ec.Species("P", "protein", "cytoplasm"))
        on.add_product(ec.Species("P", "protein_active", "cytoplasm"))
        off = ec.Reaction("rx2", rdef.reaction_types.PROTEIN_DEACTIVATION, {"reaction_effect": "inhibition"})
        off.add_substrate(ec.Species("P", "protein_active", "nucleus"))
        off.add_product(ec.Species("P", "protein", "nucleus"))
        a = SimpleNamespace(reactions={"rx1": on, "rx2": off}, additional_reactions=[], model_fixes_report=[],
                            include_genes=True, reaction_ids=["rx1", "rx2"], nodes={})
        ModelFixer(a, apply_fixes=True, quiet=True).identify_model_fixes()
        assert [r for r in a.additional_reactions if r.startswith("transport_")] == ["transport_P_pa_cyt_to_nuc"]


class TestModelFixActivation:
    """An active form that is only switched off, with its inactive form in the model, gets an activation from it."""

    @staticmethod
    def adapter(*reactions):
        from types import SimpleNamespace
        return SimpleNamespace(reactions={r.id: r for r in reactions}, additional_reactions=[], model_fixes_report=[], include_genes=False)

    @staticmethod
    def reaction(reaction_id, reaction_type, effect, substrates=(), products=(), modifiers=()):
        """participants as (name, form)"""
        r = ec.Reaction(reaction_id, reaction_type, {"reaction_effect": effect})
        for name, form in substrates:
            r.add_substrate(ec.Species(name, form, "nucleus"))
        for name, form in products:
            r.add_product(ec.Species(name, form, "nucleus"))
        for name, form in modifiers:
            r.add_modifier(ec.Species(name, form, "nucleus"))
        return r

    def deactivation(self):
        """JAZ -| MYC2 (as rx00047): MYC2 active -> MYC2"""
        return self.reaction("rx00047", rdef.reaction_types.PROTEIN_DEACTIVATION, "inhibition",
                             substrates=[("MYC2", "protein_active")], products=[("MYC2", "protein")],
                             modifiers=[("JAZ", "protein_active")])

    def test_activation_added(self):
        pytest.importorskip("matplotlib")
        from pss_export.model_fixes.model_fixes import ModelFixer, ActivationReaction
        from pss_export.boolean.boolean import reaction_rule_constructor

        adapter = self.adapter(self.deactivation())
        fixer = ModelFixer(adapter)
        fixes = fixer._suggest_fixes_activation()
        assert [(f.name, f.inactive_form, f.form, f.compartment) for f in fixes] == \
            [("MYC2", "protein", "protein_active", "nucleus")]
        assert isinstance(fixes[0], ActivationReaction)
        assert fixer.apply_model_fixes(fixes) == 1

        reaction = adapter.reactions[adapter.additional_reactions[0]]
        assert reaction.reaction_type == rdef.reaction_types.PROTEIN_ACTIVATION
        assert reaction.reaction_effect == "activation"
        assert [(s.form, s.compartment) for s in reaction.substrates] == [("protein", "nucleus")]
        assert [(s.form, s.compartment) for s in reaction.products] == [("protein_active", "nucleus")]
        reaction.substrates[0].set_id("s_MYC2_nuc_p")
        reaction.products[0].set_id("s_MYC2_nuc_pa")
        assert reaction_rule_constructor(reaction)(reaction) == {"s_MYC2_nuc_pa": "s_MYC2_nuc_p"}

        # nothing left to fix, and applying it again adds nothing
        assert fixer._suggest_fixes_activation() == []
        assert fixer.apply_model_fixes(fixes) == 0

    def test_not_when_activated(self):
        pytest.importorskip("matplotlib")
        from pss_export.model_fixes.model_fixes import ModelFixer
        activation = self.reaction("rx00002", rdef.reaction_types.PROTEIN_ACTIVATION, "activation",
                                   substrates=[("MYC2", "protein")], products=[("MYC2", "protein_active")],
                                   modifiers=[("K", "protein_active")])
        assert ModelFixer(self.adapter(self.deactivation(), activation))._suggest_fixes_activation() == []

    def test_not_without_inactive_form(self):
        """MYC2 bound by JAZ (binding inhibition, as before rx00047's curation): no inactive MYC2 in the model"""
        pytest.importorskip("matplotlib")
        from pss_export.model_fixes.model_fixes import ModelFixer
        binding = self.reaction("rx00047", rdef.reaction_types.BINDING_OLIGOMERISATION, "inhibition",
                                substrates=[("MYC2", "protein_active"), ("JAZ", "protein_active")],
                                products=[("JAZ|MYC2", "complex")])
        assert ModelFixer(self.adapter(binding))._suggest_fixes_activation() == []

    def test_not_in_model(self):
        """reactions left out of the models are not looked at"""
        pytest.importorskip("matplotlib")
        from pss_export.model_fixes.model_fixes import ModelFixer
        reaction = self.deactivation()
        reaction.in_model = False
        assert ModelFixer(self.adapter(reaction))._suggest_fixes_activation() == []


class TestFormats:
    """The format registry: every format's method and file arguments exist."""

    def test_methods_and_arguments(self):
        import inspect
        from pss_export.formats import FORMATS
        for fmt in FORMATS.values():
            method = getattr(PSSAdapter, fmt.method)
            parameters = inspect.signature(method).parameters
            for f in fmt.files:
                assert f.argument in parameters, (fmt.key, f.argument)

    def test_export_checks_arguments(self):
        a = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="")
        with pytest.raises(ValueError, match="Unknown export format"):
            a.export("sif-edges")
        with pytest.raises(ValueError, match="not filename"):
            a.export("interaction-network", filename="x")

    def test_export_writes(self, tmp_path):
        a = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="", neo4j_password="")
        a.export("interaction-network", edges_file=str(tmp_path / "e.tsv"), nodes_file=str(tmp_path / "n.tsv"))
        assert (tmp_path / "e.tsv").read_text().startswith("source\tinteraction\ttarget")

    def test_cli_lists_formats(self):
        from click.testing import CliRunner
        from pss_export.cli import cli
        result = CliRunner().invoke(cli, ["formats"])
        assert result.exit_code == 0 and "gene-network" in result.output


class TestSpeciesOption:
    """ --species: one code, several comma-separated (see --species-match), or 'all' """

    @pytest.mark.parametrize("value, expected", [("ath", "ath"), ("ath,stu", ["ath", "stu"]),
                                                 ("stu, ath", ["stu", "ath"]), ("all", None)])
    def test_parse(self, value, expected):
        from pss_export.cli import parse_species
        assert parse_species(None, None, value) == expected

    @pytest.mark.parametrize("value", ["xyz", "ath,xyz", "ath,,stu", "ath,ath", "ath,all"])
    def test_bad_values(self, value):
        import click
        from pss_export.cli import parse_species
        with pytest.raises(click.BadParameter):
            parse_species(None, None, value)

    @pytest.mark.parametrize("value", ["any", "all"])
    def test_species_match_option(self, value, monkeypatch):
        """ --species-match reaches collect_reactions """
        from click.testing import CliRunner
        from pss_export import cli as cli_module
        seen = {}
        def collect(self, **kwargs):
            seen.update(kwargs)
            raise SystemExit(0)
        monkeypatch.setattr(cli_module.PSSAdapter, "collect_reactions", collect)
        CliRunner().invoke(cli_module.cli, ["to-interaction-network", "--species", "ath,stu", "--species-match", value,
                                            "e.tsv", "n.tsv", "--neo4j-uri", "bolt://x:7687", "--neo4j-user", "u",
                                            "--neo4j-password", "p"])
        assert (seen["species"], seen["species_match"]) == (["ath", "stu"], value)


class TestSpeciesNames:
    """Full species names (PSSAdapter(full_species_names=True), IDTracker.species_names): display label, form and
    compartment, unique in a model"""

    def _names(self, *species, nodes=None, location=True):
        tracker = ec.IDTracker()
        tracker.location = location
        for name, form, compartment in species:
            s = ec.Species(name, form, compartment)
            tracker.set_species_id(s, tracker.get_species_id(s)[0])
        return sorted(tracker.species_names(nodes or {}).values())

    def test_label_form_compartment(self):
        assert self._names(("ABA", "metabolite", "cytoplasm")) == ["ABA (metabolite, cytoplasm)"]
        assert self._names(("ABF[fc1]", "protein", "cytoplasm"), ("ABF[fc1]", "protein_active", "nucleus")) == \
            ["ABF (protein, cytoplasm)", "ABF (protein_active, nucleus)"]

    def test_without_compartments(self):
        assert self._names(("X", "protein", "cytoplasm"), location=False) == ["X (protein)"]

    def test_display_label_from_the_node(self):
        nodes = {"AREB/ABF[fc00397]": ec.Node("AREB/ABF[fc00397]", short_name="ABF")}
        assert self._names(("AREB/ABF[fc00397]", "protein", "cytoplasm"), nodes=nodes) == ["ABF (protein, cytoplasm)"]

    def test_two_nodes_with_one_label_get_the_id(self):
        nodes = {"A[fc1]": ec.Node("A[fc1]", short_name="A"), "A[fc2]": ec.Node("A[fc2]", short_name="A")}
        names = self._names(("A[fc1]", "protein", "cytoplasm"), ("A[fc2]", "protein", "cytoplasm"), nodes=nodes)
        assert names == ["A (protein, cytoplasm) [s_A_cyt_p]", "A (protein, cytoplasm) [s_A_cyt_p_1]"]


class TestBooleanModelFiles:
    """BoolNet's node file, the TabularQual export (one file) and the RO-Crate (no database)"""

    def _adapter(self, fake_collector, **options):
        activation = ec.Reaction("rx00001", rdef.reaction_types.PROTEIN_ACTIVATION, {"reaction_effect": "activation"})
        activation.add_substrate(ec.Species("ABF[fc1]", "protein", "cytoplasm"))
        activation.add_product(ec.Species("ABF[fc1]", "protein_active", "cytoplasm"))
        activation.add_modifier(ec.Species("SNRK2[fc2]", "protein_active", "cytoplasm"))
        nodes = {"ABF[fc1]": ec.Node("ABF[fc1]", labels=["PlantCoding", "FunctionalCluster"], short_name="ABF",
                                     functional_cluster_id="fc1", homologues={"ath": ["AT1G45249", "AT1G49720"]})}
        fake_collector(reactions={"rx00001": activation}, nodes=nodes)
        adapter = PSSAdapter(neo4j_uri="bolt://x:7687", neo4j_user="u", neo4j_password="secret", **options)
        adapter.collect_reactions(nodes_to_ignore=None)
        return adapter

    def _node_rows(self, adapter, tmp_path):
        adapter.export("boolnet", filename=str(tmp_path / "model.bnet"), nodes_file=str(tmp_path / "nodes.tsv"))
        lines = [line.split("\t") for line in (tmp_path / "nodes.tsv").read_text().splitlines()]
        return {row[0]: dict(zip(lines[0], row)) for row in lines[1:]}

    def test_full_species_names(self, fake_collector, tmp_path):
        """ default: the label, shared by the node's species; full_species_names: label, form, compartment """
        default = self._node_rows(self._adapter(fake_collector), tmp_path)
        assert default["s_ABF_cyt_pa"]["name"] == default["s_ABF_cyt_p"]["name"] == "ABF"
        full = self._node_rows(self._adapter(fake_collector, full_species_names=True), tmp_path)
        assert (full["s_ABF_cyt_p"]["name"], full["s_ABF_cyt_pa"]["name"]) == \
            ("ABF (protein, cytoplasm)", "ABF (protein_active, cytoplasm)")

    def test_tabularqual_has_no_node_file(self):
        """ the TabularQual spreadsheet carries the species' annotations itself """
        from pss_export.formats import get_format
        assert [f.argument for f in get_format("tabularqual").files] == ["filename"]

    def test_node_file(self, fake_collector, tmp_path):
        adapter = self._adapter(fake_collector)
        adapter.export("boolnet", filename=str(tmp_path / "model.bnet"), nodes_file=str(tmp_path / "nodes.tsv"))
        lines = [line.split("\t") for line in (tmp_path / "nodes.tsv").read_text().splitlines()]
        header, rows = lines[0], {row[0]: dict(zip(lines[0], row)) for row in lines[1:]}
        assert header[:2] == ["id", "name"] and header[-1] == "genes"
        abf = rows["s_ABF_cyt_pa"]
        assert (abf["name"], abf["node"], abf["functional_cluster"], abf["form"], abf["compartment"]) == \
            ("ABF", "ABF[fc1]", "fc1", "protein_active", "cytoplasm")
        assert (abf["input"], abf["reactions"], abf["genes"]) == ("False", "rx00001", "AT1G45249|AT1G49720")
        assert rows["s_SNRK2_cyt_pa"]["input"] == "True"

    def test_crate(self, fake_collector, tmp_path):
        """ export_to_folder's RO-Crate: the folder, each file (sha256, the variant it is based on), the model fixes,
        the export run; no database URI or credentials """
        import hashlib, json
        from pss_export import export_to_folder
        self._adapter(fake_collector)       # the fake collection
        export_to_folder(tmp_path, ["boolnet"], model_fixes=(False, True), note="Provisional.", model_version="v9",
                         neo4j_uri="bolt://x:7687", neo4j_user="u", neo4j_password="secret")
        text = (tmp_path / "ro-crate-metadata.json").read_text()
        assert "secret" not in text and "bolt://" not in text
        graph = {e["@id"]: e for e in json.loads(text)["@graph"]}
        root = graph["./"]
        assert root["version"] == "v9" and root["disambiguatingDescription"] == "Provisional."
        assert "Provisional." not in root["description"]
        assert root["license"] == {"@id": "https://creativecommons.org/licenses/by-nc/4.0/"}
        model = graph["boolnet/model.bnet"]
        assert model["sha256"] == hashlib.sha256((tmp_path / "boolnet" / "model.bnet").read_bytes()).hexdigest()
        assert graph["boolnet/model-with-model-fixes.bnet"]["isBasedOn"] == {"@id": "boolnet/model.bnet"}
        assert {"@id": "boolnet/model-with-model-fixes.bnet"} in graph["model-fixes.tsv"]["about"]
        assert (tmp_path / "model-fixes.tsv").read_text().startswith("fix_type\treaction_id")
        run = graph["#export"]
        assert run["@type"] == "CreateAction" and run["endTime"].endswith("Z") and "rx00001" not in run["description"]
        assert graph[run["instrument"]["@id"]]["name"] == "pss-export"
        values = {graph[o["@id"]]["name"]: graph[o["@id"]]["value"] for o in run["object"]
                  if graph[o["@id"]]["@type"] == "PropertyValue"}
        assert values["species_match"] == "any" and "reactions" not in values  # all reactions: none asked for


def test_compartment_ids_shared():
    ''' a compartment's id is the same in every format: its name as an SBML SId (#28) '''
    from pss_export.entity_classes import compartment_id
    assert compartment_id('endoplasmic reticulum') == 'endoplasmic_reticulum'
    assert compartment_id('cytoplasm') == 'cytoplasm'
