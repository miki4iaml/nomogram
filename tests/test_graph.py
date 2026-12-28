# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the node-link documents of nomogram.graph."""

import functools
import json
import re
from pathlib import Path
from typing import Any

import pytest

import nomogram
from nomogram.catalog import catalog
from nomogram.graph import FORMAT, kind_graph, system_graph, system_references

#: A copy of the JSON schema of the format, the file protee 0.5.0 ships
#: (protee/schemas/protee-node-link-0.schema.json in its wheel), and its
#: SHA-256: protee stays outside nomogram's lock.
SCHEMA = Path(__file__).parent / "data" / "protee-node-link-0.schema.json"
SCHEMA_SHA256 = "fa8f7dc76983996f01118a744505c29a57f07a7c0ef7f8761201528362ea00ee"


@functools.cache
def _format_keys() -> dict[str, frozenset[str]]:
    """The keys the format defines, by part of a document (from its schema)."""
    definitions = json.loads(SCHEMA.read_text(encoding="utf-8"))["$defs"]
    return {
        part: frozenset(definitions[part]["properties"])
        for part in ("graph", "node", "edge")
    }


def _deviations(document: dict[str, Any]) -> list[str]:
    """The deviations of a document from the rules of protee-node-link/0."""
    found: list[str] = []
    if document["directed"] is not True or not isinstance(document["multigraph"], bool):
        found.append("directed, multigraph")
    graph = document["graph"]
    if graph["format"] != FORMAT:
        found.append("format")
    prefixes = graph.get("prefixes", {})
    keys = _format_keys()
    for key in graph:
        if ":" in key:
            if key.split(":", 1)[0] not in prefixes:
                found.append(f"undeclared prefix of a graph key: {key}")
        elif key not in keys["graph"]:
            found.append(f"graph key outside the format: {key}")
    declared: dict[str, dict[str, str]] = {}
    for attribute, values in graph.get("vocabulary", {}).items():
        declared[attribute] = {}
        for value in values:
            if not {"id", "on", "label"} <= set(value) or value["on"] not in {
                "node",
                "edge",
            }:
                found.append(f"vocabulary {attribute}: {value}")
            if ":" in value["id"] and value["id"].split(":", 1)[0] not in prefixes:
                found.append(f"undeclared prefix: {value['id']}")
            for mapping in value.get("mappings", ()):
                terms = (
                    mapping["predicate"],
                    mapping["object"],
                    mapping.get("justification"),
                )
                for term in terms:
                    if term and term.split(":", 1)[0] not in prefixes:
                        found.append(f"undeclared prefix in a mapping: {term}")
            if "symmetric" in value and value["on"] != "edge":
                found.append(f"symmetric node value: {value['id']}")
            declared[attribute][value["id"]] = value["on"]
    ids = [node["id"] for node in document["nodes"]]
    if len(ids) != len(set(ids)):
        found.append("duplicate id")
    pairs: set[tuple[str, str, int]] = set()
    for on, items in (("node", document["nodes"]), ("edge", document["edges"])):
        for item in items:
            for attribute, values in declared.items():
                if attribute in item and values.get(item[attribute]) != on:
                    found.append(f"{on} {attribute}={item[attribute]} undeclared")
            if any(value is None for value in item.values()):
                found.append(f"null in {item}")
            # A key with a prefix is a producer's own, its prefix declared; a
            # key without is the format's, or an attribute the document declares.
            for key in item:
                if ":" in key:
                    if key.split(":", 1)[0] not in prefixes:
                        found.append(f"undeclared prefix of a key: {key}")
                elif key not in keys[on] and key not in declared:
                    found.append(f"{on} key outside the format: {key}")
    namespaces = [iri for iri in prefixes.values() if iri]
    for node in document["nodes"]:
        for name in ("iri", "url"):
            if name in node and re.search(r"[\s<>\"{}|\\^`]", node[name]):
                found.append(f"invalid {name}: {node[name]}")
        # An IRI from a vocabulary nomogram knows has its prefix declared; an
        # external concept of another vocabulary keeps its IRI in full.
        if (
            "iri" in node
            and node["type"] != "skos:Concept"
            and not any(node["iri"].startswith(ns) for ns in namespaces)
        ):
            found.append(f"node IRI with no declared prefix: {node['iri']}")
    for edge in document["edges"]:
        if edge["source"] not in ids or edge["target"] not in ids:
            found.append(f"edge to no node: {edge}")
        pair = (edge["source"], edge["target"], edge["key"])
        if pair in pairs:
            found.append(f"duplicate key: {pair}")
        pairs.add(pair)
    json.dumps(document, allow_nan=False)
    return found


def test_kind_graph_of_a_branch() -> None:
    document = kind_graph(["RelativeHumidity", "RelativeHumidityWithRespectToIce"])
    assert _deviations(document) == []
    graph = document["graph"]
    assert graph["producer"] == {"name": "nomogram", "version": nomogram.__version__}
    assert graph["language"] == "en"
    assert graph["prefixes"] == {
        "qudt": "http://qudt.org/schema/qudt/",
        "skos": "http://www.w3.org/2004/02/skos/core#",
        "wikibase": "http://wikiba.se/ontology#",
        "nomogram": None,
        "quantitykind": "http://qudt.org/vocab/quantitykind/",
        "cf-standard-name": "http://vocab.nerc.ac.uk/standard_name/",
        "wd": "http://www.wikidata.org/entity/",
    }
    assert [v["id"] for v in graph["vocabulary"]["origin"]] == ["qudt", "nomogram"]
    cf = "http://vocab.nerc.ac.uk/standard_name/relative_humidity/"
    wikidata = "http://www.wikidata.org/entity/Q2499617"
    assert document["nodes"] == [
        {
            "id": "kinds.RelativeHumidity",
            "label": "Relative Humidity",
            "type": "qudt:QuantityKind",
            "origin": "qudt",
            "iri": "http://qudt.org/vocab/quantitykind/RelativeHumidity",
        },
        {
            "id": "kinds.RelativePartialPressure",
            "label": "Relative Partial Pressure",
            "type": "qudt:QuantityKind",
            "origin": "qudt",
            "iri": "http://qudt.org/vocab/quantitykind/RelativePartialPressure",
        },
        {
            "id": "kinds.RelativeHumidityWithRespectToIce",
            "label": "Relative Humidity with respect to Ice",
            "type": "qudt:QuantityKind",
            "origin": "nomogram",
            "family": "moist-air",
        },
        {"id": wikidata, "label": "Q2499617", "type": "wikibase:Item", "iri": wikidata},
        {
            "id": cf,
            "label": "relative_humidity",
            "type": "nomogram:cfStandardName",
            "iri": cf,
        },
    ]
    assert document["edges"] == [
        {
            "source": "kinds.RelativeHumidity",
            "target": "kinds.RelativePartialPressure",
            "key": 0,
            "type": "qudt:specializationOf",
        },
        {
            "source": "kinds.RelativeHumidity",
            "target": wikidata,
            "key": 0,
            "type": "skos:closeMatch",
            "nomogram:verified": "2026-12-26",
        },
        {
            "source": "kinds.RelativeHumidity",
            "target": cf,
            "key": 0,
            "type": "skos:exactMatch",
            "nomogram:verified": "2026-12-26",
        },
        {
            "source": "kinds.RelativeHumidityWithRespectToIce",
            "target": "kinds.RelativePartialPressure",
            "key": 0,
            "type": "qudt:specializationOf",
        },
    ]


def test_kind_graph_takes_names_references_and_entries() -> None:
    c = catalog()
    entry = next(e for e in c.search("relative", "humidity") if e.section == "kinds")
    one = kind_graph("RelativeHumidity")
    assert kind_graph("kinds.RelativeHumidity") == one
    assert kind_graph(entry) == kind_graph(entry.key)
    assert kind_graph(["RelativeHumidity"], catalog=c) == one
    assert [n["id"] for n in one["nodes"][:2]] == [
        "kinds.RelativeHumidity",
        "kinds.RelativePartialPressure",
    ]


def test_kind_graph_refuses_what_is_not_a_kind() -> None:
    formulation = next(
        e for e in catalog().search("magnus") if e.section == "formulations"
    )
    with pytest.raises(ValueError, match="not an entry of kinds"):
        kind_graph(formulation)
    with pytest.raises(KeyError, match="no quantity kind 'Humidness'"):
        kind_graph(["RelativeHumidity", "Humidness"])
    with pytest.raises(TypeError, match="expected a key"):
        kind_graph([3])  # type: ignore[list-item]


def test_kind_graph_without_matches() -> None:
    document = kind_graph(["RelativeHumidity"], matches=False)
    assert _deviations(document) == []
    assert [n["id"] for n in document["nodes"]] == [
        "kinds.RelativeHumidity",
        "kinds.RelativePartialPressure",
    ]
    assert document["graph"]["prefixes"] == {
        "qudt": "http://qudt.org/schema/qudt/",
        "nomogram": None,
        "quantitykind": "http://qudt.org/vocab/quantitykind/",
    }


def test_kind_graph_of_every_kind() -> None:
    c = catalog()
    document = kind_graph()
    assert _deviations(document) == []
    kinds = [n for n in document["nodes"] if n["type"] == "qudt:QuantityKind"]
    assert [n["id"] for n in kinds] == [f"kinds.{name}" for name in c.kinds]
    # No provisional kind since QUDT 3.5.5; the next test makes one.
    assert {"qudt", "nomogram"} == {n["origin"] for n in kinds}
    assert all("iri" not in n for n in kinds if n["origin"] != "qudt")
    relations = {e["type"] for e in document["edges"]}
    assert {"skos:exactMatch", "skos:closeMatch", "skos:narrowMatch"} <= relations


def test_a_provisional_kind_gives_its_pull_request() -> None:
    import dataclasses
    import datetime

    from nomogram.graph import _kind_node
    from nomogram.semantics import PendingPullRequest

    # None is left since QUDT 3.5.5: one made from a kind of QUDT.
    pending = PendingPullRequest(
        "https://github.com/qudt/qudt-public-repo/pull/1612", datetime.date(2026, 11, 8)
    )
    kind = dataclasses.replace(
        catalog().kinds["KinematicHeatFlux"],
        origin="provisional",
        iri=None,
        pending=pending,
    )
    node = _kind_node("KinematicHeatFlux", kind, None)
    assert node["origin"] == "provisional"
    assert node["nomogram:pending"] == pending.pull_request
    assert "iri" not in node


def test_kind_graph_labels_si_quantities_by_their_code() -> None:
    document = kind_graph(["Pressure"])
    si = "https://si-digital-framework.org/quantities/PRES"
    (node,) = [n for n in document["nodes"] if n["id"] == si]
    assert node == {"id": si, "label": "PRES", "type": "skos:Concept", "iri": si}
    (edge,) = [e for e in document["edges"] if e["target"] == si]
    assert edge["type"] == "skos:exactMatch"
    # The vocabulary of the IRI is declared, under QUDT's own prefix.
    assert document["graph"]["prefixes"]["si-quantity"] == (
        "https://si-digital-framework.org/quantities/"
    )


def test_kind_graph_labels_other_external_concepts_by_iri() -> None:
    from nomogram.graph import _external_node
    from nomogram.semantics import ExternalMatch, MatchRelation

    iri = "https://example.org/concept/7"
    node = _external_node(
        ExternalMatch(
            iri,
            MatchRelation.CLOSE,
            catalog().kinds["RelativeHumidity"].matches[0].verified,
        )
    )
    assert node == {"id": iri, "label": iri, "type": "skos:Concept", "iri": iri}


def test_system_graph_of_coare() -> None:
    c = catalog()
    system = c.systems["coare36_surface_layer"]
    document = system_graph("coare36_surface_layer")
    assert _deviations(document) == []
    graph = document["graph"]
    assert graph["label"] == system.label
    assert graph["description"] == system.note
    assert graph["nomogram:reference"] == "references.coare36"
    drivers = [n for n in document["nodes"] if n["type"] == "nomogram:driver"]
    equations = [n for n in document["nodes"] if n["type"] == "nomogram:equation"]
    variables = [n for n in document["nodes"] if n["type"] == "nomogram:variable"]
    sources = [n for n in document["nodes"] if n["type"] == "nomogram:reference"]
    assert document["nodes"] == drivers + equations + variables + sources
    assert [n["id"] for n in equations] == [
        f"equations.{e.output}" for e in system.equations
    ]
    assert [n["nomogram:rank"] for n in equations] == list(range(1, 14))
    assert (
        equations[1]["nomogram:formulation"]
        == "formulations.edson2013_roughness_length_momentum"
    )
    assert equations[1]["nomogram:outside"] == "ignore"
    assert "nomogram:outside" not in equations[0]
    roles = {n["label"]: n["role"] for n in variables}
    assert [name for name, role in roles.items() if role == "nomogram:unknown"] == [
        "u_s",
        "T_s",
        "q_s",
        "alpha",
        "S",
    ]
    assert {name for name, role in roles.items() if role == "nomogram:input"} == set(
        system.inputs
    )
    assert {
        name for name, role in roles.items() if role == "nomogram:intermediate"
    } == set(system.intermediates)
    u_s = next(n for n in variables if n["id"] == "variables.u_s")
    assert u_s["nomogram:kind"] == "kinds.FrictionVelocity"
    assert u_s["nomogram:unit"] == "M-PER-SEC"
    assert u_s["nomogram:unit_symbol"] == "m/s"
    assert u_s["description"]
    reads = [e for e in document["edges"] if e["type"] == "nomogram:reads"]
    gives = [e for e in document["edges"] if e["type"] == "nomogram:gives"]
    assert len(reads) == sum(len(e.reads) for e in system.equations)
    assert [(e["source"], e["target"]) for e in gives] == [
        (f"equations.{e.output}", f"variables.{e.output}") for e in system.equations
    ]
    assert [(v["id"], v["on"]) for v in graph["vocabulary"]["role"]] == [
        ("nomogram:input", "node"),
        ("nomogram:unknown", "node"),
        ("nomogram:intermediate", "node"),
        ("nomogram:closing", "edge"),
    ]
    rank = {e.output: i for i, e in enumerate(system.equations)}
    closing = {
        (name, e.output)
        for i, e in enumerate(system.equations)
        for name in e.reads
        if rank.get(name, -1) >= i
    }
    assert {
        (e["source"].removeprefix("variables."), e["target"].removeprefix("equations."))
        for e in reads
        if e.get("role") == "nomogram:closing"
    } == closing
    assert ("u_s", "L") in closing
    assert ("u_s", "Q_0v") not in closing
    assert {name for name, _ in closing} == set(system.unknowns)


def test_system_graph_has_its_driver_its_sources_and_their_citations() -> None:
    document = system_graph("coare36_surface_layer")
    graph = document["graph"]
    assert graph["prefixes"] == {
        "skos": "http://www.w3.org/2004/02/skos/core#",
        "nomogram": None,
        "cito": "http://purl.org/spar/cito/",
        "p-plan": "http://purl.org/net/p-plan#",
        "semapv": "https://w3id.org/semapv/vocab/",
        "doi": "https://doi.org/",
    }
    # The loop driver comes first: the passes of the code, Newton's method.
    assert document["nodes"][0] == {
        "id": "drivers.coare36_surface_layer",
        "label": "loop driver: 10 passes in the source, Newton's method in nomogram",
        "type": "nomogram:driver",
        "nomogram:rank": 0,
        "nomogram:iterations": 10,
        "nomogram:method": "Newton",
    }
    iterated = [
        e["target"] for e in document["edges"] if e["type"] == "nomogram:iterates"
    ]
    assert iterated == [
        f"variables.{name}" for name in ("u_s", "T_s", "q_s", "alpha", "S")
    ]
    # The sources, in the order a text numbers them, cited as a text cites them.
    sources = [n for n in document["nodes"] if n["type"] == "nomogram:reference"]
    assert [n["label"] for n in sources] == [
        "NOAA Physical Sciences Laboratory (2026)",
        "Edson et al. (2013)",
        "Fairall et al. (2003)",
        "Businger (1985)",
        "Fairall et al. (1996)",
    ]
    edson = sources[1]
    assert edson["id"] == "references.edson2013"
    assert edson["description"] == "On the exchange of momentum over the open ocean"
    assert edson["iri"] == edson["url"] == "https://doi.org/10.1175/JPO-D-12-0173.1"
    # A DOI is encoded as an IRI holds it; a source without DOI has its
    # address alone, which no vocabulary covers.
    assert (
        sources[2]["iri"]
        == sources[2]["url"]
        == ("https://doi.org/10.1175/1520-0442(2003)016%3C0571:BPOASF%3E2.0.CO;2")
    )
    assert sources[0]["url"].startswith("https://github.com/NOAA-PSL/COARE-algorithm/")
    assert "iri" not in sources[0]
    cites = [e for e in document["edges"] if e["type"] == "cito:cites"]
    located = {
        (e["source"], e["target"], e["locator"]) for e in cites if "locator" in e
    }
    assert located == {
        ("equations.z_0M", "references.edson2013", "11"),
        ("equations.S", "references.fairall1996", "15"),
    }
    # Every equation of the loop comes from the code.
    assert {e["source"] for e in cites if e["target"] == "references.coare36"} == {
        n["id"] for n in document["nodes"] if n["type"] == "nomogram:equation"
    }
    # What the edges of a system correspond to in P-Plan.
    types = {v["id"]: v for v in graph["vocabulary"]["type"]}
    assert types["nomogram:gives"]["mappings"] == [
        {
            "predicate": "skos:exactMatch",
            "object": "p-plan:hasOutputVar",
            "justification": "semapv:ManualMappingCuration",
        }
    ]
    assert types["nomogram:reads"]["mappings"][0]["predicate"] == "skos:closeMatch"
    assert types["nomogram:reads"]["mappings"][0]["object"] == "p-plan:isInputVarOf"


def test_a_document_does_not_share_the_declared_mappings() -> None:
    first = system_graph("coare36_surface_layer")
    types = {v["id"]: v for v in first["graph"]["vocabulary"]["type"]}
    types["nomogram:gives"]["mappings"].clear()
    second = system_graph("coare36_surface_layer")
    again = {v["id"]: v for v in second["graph"]["vocabulary"]["type"]}
    assert again["nomogram:gives"]["mappings"]


def test_a_system_without_a_loop_has_no_driver() -> None:
    document = system_graph("schumann1996_threshold_temperature")
    assert _deviations(document) == []
    assert not [n for n in document["nodes"] if n["type"] == "nomogram:driver"]
    assert not [e for e in document["edges"] if e["type"] == "nomogram:iterates"]
    assert [n for n in document["nodes"] if n["type"] == "nomogram:reference"]


def test_a_driver_without_stated_passes() -> None:
    import dataclasses

    from nomogram.graph import _driver_node

    system = dataclasses.replace(
        catalog().systems["coare36_surface_layer"], iterations=None
    )
    node = _driver_node(system)
    assert node["label"] == "loop driver: Newton's method in nomogram"
    assert "nomogram:iterations" not in node
    assert node["nomogram:method"] == "Newton"


def test_a_source_without_an_address_has_no_iri() -> None:
    import dataclasses

    from nomogram.graph import _reference_node

    reference = dataclasses.replace(catalog().references["coare36"], doi=None, url=None)
    node = _reference_node(reference)
    assert "iri" not in node
    assert "url" not in node
    assert node["label"] == "NOAA Physical Sciences Laboratory (2026)"
    # An address without DOI is followed, not an identifier.
    node = _reference_node(dataclasses.replace(reference, url="https://example.org/r"))
    assert "iri" not in node
    assert node["url"] == "https://example.org/r"


def test_a_system_cites_each_source_once_and_only_those_the_catalog_holds() -> None:
    import dataclasses

    system = catalog().systems["coare36_surface_layer"]
    equation = system.equations[1]
    formulation = equation.formulation
    cited = formulation.citations[0]
    formulation = dataclasses.replace(
        formulation,
        citations=(
            *formulation.citations,
            cited,
            dataclasses.replace(cited, reference="mine2026"),
        ),
    )
    mine = dataclasses.replace(
        system,
        equations=(
            system.equations[0],
            dataclasses.replace(equation, formulation=formulation),
            *system.equations[2:],
        ),
        reference="mine2026",
    )
    document = system_graph(mine)
    assert _deviations(document) == []
    assert [
        (e["target"], e.get("locator"))
        for e in document["edges"]
        if e["source"] == "equations.z_0M" and e["type"] == "cito:cites"
    ] == [("references.edson2013", "11"), ("references.coare36", None)]
    # A personal reference of the system is no node: the graph does not name it.
    assert "nomogram:reference" not in document["graph"]


def test_system_references_number_the_sources_in_order() -> None:
    import dataclasses

    c = catalog()
    keys = [r.key for r in system_references("coare36_surface_layer")]
    assert keys == [
        "coare36",
        "edson2013",
        "fairall2003",
        "businger1985",
        "fairall1996",
    ]
    # The reference of the system itself, if no equation cites it, comes last.
    system = dataclasses.replace(
        c.systems["coare36_surface_layer"], reference="buck1981"
    )
    assert [r.key for r in system_references(system)][-1] == "buck1981"
    # A reference the catalog does not hold is left out.
    elsewhere = dataclasses.replace(
        c.systems["coare36_surface_layer"], reference="nowhere"
    )
    assert "nowhere" not in [r.key for r in system_references(elsewhere)]
    with pytest.raises(KeyError, match="no system 'coare99'"):
        system_references("coare99")


def test_system_graph_takes_a_system_a_reference_or_an_entry() -> None:
    c = catalog()
    document = system_graph("coare36_surface_layer", catalog=c)
    entry = next(e for e in c.search("coare") if e.section == "systems")
    assert system_graph(c.systems["coare36_surface_layer"]) == document
    assert system_graph("systems.coare36_surface_layer") == document
    assert system_graph(entry) == document
    with pytest.raises(KeyError, match="no system 'coare99'"):
        system_graph("coare99")


def test_system_graph_without_note_or_reference() -> None:
    import dataclasses

    system = dataclasses.replace(
        catalog().systems["coare36_surface_layer"], note="", reference=None
    )
    graph = system_graph(system)["graph"]
    assert "description" not in graph
    assert "nomogram:reference" not in graph


def test_edges_are_grouped_by_source_in_the_order_of_the_nodes() -> None:
    for document in (kind_graph(), system_graph("coare36_surface_layer")):
        rank = {node["id"]: i for i, node in enumerate(document["nodes"])}
        sources = [rank[edge["source"]] for edge in document["edges"]]
        assert sources == sorted(sources)


def test_graphs_guide_code_runs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    guide = Path(__file__).parents[1] / "docs" / "graphs.md"
    blocks = re.findall(
        r"```python\n(.*?)```", guide.read_text(encoding="utf-8"), re.DOTALL
    )
    monkeypatch.chdir(tmp_path)
    namespace: dict[str, object] = {}
    for block in blocks:
        exec(compile(block, str(guide), "exec"), namespace)  # noqa: S102
    shown = re.search(
        r"```json\n(.*?)```", guide.read_text(encoding="utf-8"), re.DOTALL
    )
    assert shown is not None
    assert json.loads("{" + shown.group(1) + "}") == {
        key: namespace["branch"][key]  # type: ignore[index]
        for key in ("nodes", "edges")
    }
    written = json.loads((tmp_path / "coare36.json").read_text(encoding="utf-8"))
    assert written == namespace["coare"]


def test_documents_follow_the_schema_of_the_format() -> None:
    # The format belongs to protee (protee-node-link/0): its JSON schema,
    # checked against the copy's digest, and the rules that cross parts of a
    # document (_deviations), for the tree of every kind and every system.
    import hashlib

    jsonschema = pytest.importorskip("jsonschema")
    data = SCHEMA.read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(data).hexdigest() == SCHEMA_SHA256
    schema = json.loads(data)
    for document in (kind_graph(), *map(system_graph, catalog().systems)):
        jsonschema.validate(document, schema)
        assert _deviations(document) == [], document["graph"].get("label")
