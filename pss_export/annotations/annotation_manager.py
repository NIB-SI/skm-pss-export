import logging
import re
import yaml
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Dict, Any, Tuple, List, Optional

logger = logging.getLogger(__name__)

IDENTIFIERS_ORG = "http://identifiers.org"


@dataclass(frozen=True)
class Annotation:
    """A database reference of a node, with its qualifier, the same for all formats.

    Each format writes it in its own way: SBML and SBGN-ML as an RDF resource (url), TabularQual as
    (qualifier, reference).
    """
    namespace: str      # "bqbiol" or "bqmodel"
    qualifier: str      # e.g. "is", "isVersionOf"
    prefix: str         # identifiers.org prefix as in the CURIE, e.g. "CHEBI"
    local_id: str       # e.g. "2365"
    url_template: Optional[str] = None      # for databases without an identifiers.org namespace

    @property
    def curie(self) -> str:
        return f"{self.prefix}:{self.local_id}"

    @property
    def url(self) -> str:
        if self.url_template:
            return self.url_template.format(id=self.local_id)
        return f"{IDENTIFIERS_ORG}/{self.curie}"

    @property
    def reference(self) -> str:
        ''' The reference for formats that take CURIEs (TabularQual): the CURIE for databases with an identifiers.org
        namespace, the url (the same link as SBML's) for the others, e.g. AraCyc's PMN page '''
        return self.url if self.url_template else self.curie


class AnnotationManager:
    """Parses PSS external links (identifiers.org CURIEs, <prefix>:<id>) into Annotations, driven by a YAML
    registry of databases."""

    DEFAULT_QUALIFIER = "bqbiol:isVersionOf"

    def __init__(self, yaml_filepath: Optional[Path] = None):
        self._registry: Dict[str, Dict[str, Any]] = {}
        self.load_from_yaml(yaml_filepath)

    def load_from_yaml(self, yaml_filepath: Optional[Path] = None):
        """Loads the database registry."""
        if yaml_filepath is None:
            yaml_filepath = Path(__file__).with_name("annotation_registry.yaml")

        if not yaml_filepath.exists():
            logger.warning(f"Annotation mapping config not found at '{yaml_filepath}'. Running empty.")
            return

        with open(yaml_filepath, "r", encoding="utf-8") as file:
            config = yaml.safe_load(file)

        # store the whole metadata dictionary as-is
        for prefix, meta in config.get("databases", {}).items():
            self._registry[prefix.lower()] = meta
            # ensure a canonical prefix exists
            if "canonical_prefix" not in self._registry[prefix.lower()]:
                self._registry[prefix.lower()]["canonical_prefix"] = prefix.lower()

    def process_node(self, db_references: List[str]) -> Tuple[List[Annotation], List[str]]:
        """Annotations for the references of a node, and the references that
        could not be parsed or whose database is not in the registry."""

        annotations: List[Annotation] = []
        invalid_refs: List[str] = []

        for ref in db_references:
            if ":" not in ref:
                invalid_refs.append(ref)
                continue

            prefix, local_id = ref.split(":", 1)
            meta = self._registry.get(prefix.strip().lower())

            if meta is None:
                invalid_refs.append(ref)
                continue

            local_id = local_id.strip()
            if "pattern" in meta and not re.fullmatch(meta["pattern"], local_id):
                invalid_refs.append(ref)         # not an id of the database, e.g. skm:activation_PP2C_pa_cyt
                continue
            qualifier = next((q["qualifier"] for q in meta.get("qualifiers", []) if re.fullmatch(q["pattern"], local_id)),
                             meta.get("qualifier", self.DEFAULT_QUALIFIER))
            namespace, qualifier = qualifier.split(":", 1)
            templates = meta.get("url_templates", [])
            url_template = next((t["url"] for t in templates if re.fullmatch(t["pattern"], local_id)), None)
            if templates and url_template is None:
                invalid_refs.append(ref)
                continue
            annotations.append(Annotation(
                namespace=namespace,
                qualifier=qualifier,
                prefix=meta["canonical_prefix"],
                local_id=local_id,
                url_template=url_template,
            ))

        return annotations, invalid_refs

# shared instance
annotation_manager = AnnotationManager()


# The annotations of the model elements: the links of the registry, with the qualifiers that depend on the context.

def as_qualifier(annotations, qualifier):
    return [replace(a, namespace="bqbiol", qualifier=qualifier) for a in annotations]


def node_annotations(node, nodes, species):
    """ The annotations of an entity (its links, see Node.links) and the links that could not be used.

    The genes of a functional cluster (tair.name) are versions of it when there are several (hasVersion), the
    cluster itself when there is one (is). A complex has its components' identities as parts (hasPart: their
    skm: functional cluster, ChEBI, ... links with the qualifier is, not their genes). """
    annotations, skipped = annotation_manager.process_node(node.links(species))
    genes = [a for a in annotations if a.prefix == "tair.name"]
    if len(genes) > 1:
        annotations = [a for a in annotations if a.prefix != "tair.name"] + as_qualifier(genes, "hasVersion")
    for name in node.components:
        component = nodes.get(name)
        if component is None:
            continue
        identities, _ = annotation_manager.process_node(component.links(None))
        annotations += as_qualifier([a for a in identities if a.qualifier == "is" and a.prefix != "tair.name"],
                                    "hasPart")
    return list(dict.fromkeys(annotations)), skipped


def reaction_links(reaction):
    """ A reaction's links: the reaction in SKM (skm:rx…, not for the reactions the model fixes add: they are not
    in PSS) and its curated external links """
    own = [] if reaction.added_by_model_fixes else [f"skm:{reaction.reaction_id}"]
    return own + list(reaction.external_links or [])


def reaction_annotations(reaction):
    """ The annotations of a reaction, and the links that could not be used """
    return annotation_manager.process_node(reaction_links(reaction))


def transition_annotations(reactions):
    """ The annotations of a Boolean rule (a TabularQual transition) made from reactions, and the links that
    could not be used: the reactions' links, the reactions in SKM as its parts (hasPart) when there are several """
    links = list(dict.fromkeys(link for reaction in reactions for link in reaction_links(reaction)))
    annotations, skipped = annotation_manager.process_node(links)
    if len(reactions) > 1:
        own = [a for a in annotations if a.prefix == "skm"]
        annotations = as_qualifier(own, "hasPart") + [a for a in annotations if a.prefix != "skm"]
    return annotations, skipped
