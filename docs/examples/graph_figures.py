# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Figures of four graphs of the catalog, the loop of COARE 3.6, a branch
of the tree of kinds, and the kinds and the chain of formulations of the
family of contrails, each in a light and a dark variant.

They are drawn by protee from the documents of ``data/graphs/``, which
``graph_documents.py`` writes from ``nomogram.graph``, once protee has
checked that each follows the format; this script only chooses what each
figure shows and its styles. In the loop, protee contracts each equation
with the variable it gives (``contract``), and the script labels it as in
the table of ``docs/coare-system.md``; the driver keeps the label of the
export, which says how the loop is iterated, and the script adds a line
naming the unknowns it iterates. These labels belong to the view. protee
lays out (the orthogonal routing of the loop in a process of its own),
applies the theme of the variant, and places the legend below on the left
and the logo below on the right.

Run outside nomogram's lock, with the version of protee the documentation
is drawn with::

    uv run --isolated --with "protee[viz]==0.5.0" python docs/examples/graph_figures.py docs/images

Graphviz measures text with the fonts of the workstation: the figures are
drawn on one workstation, as CONTRIBUTING says.
"""

import json
import re
import sys
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from protee import viz
from protee.io import check_node_link

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "graphs"
LOGO = HERE.parent / "images" / "logo.svg"
#: The colours of each variant: background, ink, ink on a filled node,
#: muted ink, and the links of the driver.
THEMES: Mapping[str, Mapping[str, str]] = {
    "light": {
        "background": "#ffffff",
        "ink": "#1f2937",
        "on_fill": "#1f2937",
        "muted": "#6b7280",
        "driver": "#4b5563",
    },
    "dark": {
        "background": "#0d1117",
        "ink": "#e6edf3",
        "on_fill": "#0d1117",
        "muted": "#8b949e",
        "driver": "#c9d1d9",
    },
}
#: The colours of the roles and of the reads, the same in every figure.
UNKNOWN, INTERMEDIATE, READS = "#56B4E9", "#009E73", "#E69F00"
#: The height of the logo below the figure, in points.
LOGO_HEIGHT = 36.0

type Styles = dict[str, dict[tuple[str, str], dict[str, str]]]


def load(name: str) -> dict[str, Any]:
    """A document of ``data/graphs/``, checked by protee against the format."""
    document: dict[str, Any] = json.loads(
        (DATA / f"{name}.json").read_text(encoding="utf-8")
    )
    departures = check_node_link(document)
    if departures:
        raise ValueError(
            f"{name}.json departs from the format: {'; '.join(departures)}"
        )
    return document


def without(document: Mapping[str, Any], dropped: set[str]) -> dict[str, Any]:
    """The document without some nodes, and without the edges that touch them."""
    return {
        **document,
        "nodes": [n for n in document["nodes"] if n["id"] not in dropped],
        "edges": [
            e
            for e in document["edges"]
            if e["source"] not in dropped and e["target"] not in dropped
        ],
    }


def loop_view(document: Mapping[str, Any]) -> dict[str, Any]:
    """The loop alone, without its inputs and the sources: each equation
    contracted with the variable it gives, labelled with its rank, which
    numbers the table of the guide, its variable and its unit; the driver
    keeps the label of the export, and a second line names the unknowns it
    iterates."""
    dropped = {
        n["id"]
        for n in document["nodes"]
        if n.get("role") == "nomogram:input" or n["type"] == "nomogram:reference"
    }
    loop: dict[str, Any] = viz.contract(
        without(document, dropped), edge_type="nomogram:gives", keep="source"
    )
    unknowns: list[str] = []
    for node in loop["nodes"]:
        if node["type"] == "nomogram:equation":
            name = node["id"].split(".", 1)[1]
            unit = node.get("nomogram:unit_symbol")
            node["description"] = node["label"]
            node["label"] = f"({node['nomogram:rank']}) {name}" + (
                "" if unit in (None, "1") else f", {unit}"
            )
            if node.get("role") == "nomogram:unknown":
                unknowns.append(name)
    for node in loop["nodes"]:
        if node["type"] == "nomogram:driver":
            node["label"] += f"\niterates {', '.join(unknowns)}"
    return loop


def chain_view(document: Mapping[str, Any]) -> dict[str, Any]:
    """The chain of the guide to contrails, without the sources it cites."""
    return without(
        document,
        {n["id"] for n in document["nodes"] if n["type"] == "nomogram:reference"},
    )


def loop_styles(theme: str) -> Styles:
    """The styles of the loop and of the chain: rounded boxes, the roles in
    fixed colours, the reads that close the loop dashed and free of the
    ranks, the links of the driver dotted, filled arrowheads."""
    colours = THEMES[theme]
    return {
        "node": {
            ("type", "nomogram:equation"): {"shape": "box", "style": "rounded"},
            ("type", "nomogram:driver"): {
                "shape": "box",
                "style": "rounded,bold",
                "penwidth": "2",
            },
            ("role", "nomogram:unknown"): {
                "style": "rounded,filled",
                "fillcolor": UNKNOWN,
                "penwidth": "2.5",
                "fontcolor": colours["on_fill"],
            },
            ("role", "nomogram:intermediate"): {
                "style": "rounded,filled,dashed",
                "fillcolor": INTERMEDIATE,
                "penwidth": "1",
                "fontcolor": colours["on_fill"],
            },
        },
        "edge": {
            ("type", "nomogram:reads"): {
                "color": READS,
                "fontcolor": READS,
                "arrowhead": "normal",
            },
            ("role", "nomogram:closing"): {
                "style": "dashed",
                "constraint": "false",
                "color": READS,
                "arrowhead": "normal",
            },
            ("type", "nomogram:iterates"): {
                "style": "dotted",
                "penwidth": "1.6",
                "constraint": "false",
                "color": colours["driver"],
                "arrowhead": "normal",
            },
        },
    }


def branch_styles(theme: str) -> Styles:
    """The styles of a tree of kinds: protee's colours of the origins, with
    the ink of a filled node."""
    on_fill = THEMES[theme]["on_fill"]
    return {
        "node": {
            ("origin", "qudt"): {"fontcolor": on_fill},
            ("origin", "nomogram"): {"fontcolor": on_fill},
        },
        "edge": {},
    }


def logo(theme: str) -> bytes:
    """The logo in the colours of the variant's background rather than of
    the reader's browser, embedded by protee below the figure."""
    text = LOGO.read_text(encoding="utf-8")
    dark = re.search(
        r"@media \(prefers-color-scheme: dark\) \{(.*?)\n  \}", text, re.DOTALL
    )
    if dark is None:
        raise ValueError("the logo has a dark variant")
    themed = (
        text[: dark.start()]
        + (dark.group(1) if theme == "dark" else "")
        + text[dark.end() :]
    )
    return themed.encode("utf-8")


def draw(
    document: Mapping[str, Any], styles: Styles, theme: str, **options: Any
) -> str:
    """A figure in a variant: protee's theme, the legend below on the left
    with the values present, the logo below on the right."""
    colours = THEMES[theme]
    svg: str = viz.render_svg(
        document,
        styles=styles,
        theme=viz.Theme(
            background=colours["background"], ink=colours["ink"], muted=colours["muted"]
        ),
        legend="below-left",
        legend_values="present",
        footer=logo(theme),
        footer_height=LOGO_HEIGHT,
        **options,
    )
    return svg


def figures() -> dict[str, str]:
    """The eight figures, by file name: light, then dark."""
    loop = loop_view(load("coare36-surface-layer"))
    chain = chain_view(load("contrail-chain"))
    branch = load("kinds-relative-humidity")
    contrail = load("kinds-contrail")
    ortho = {"graph": {"splines": "ortho"}, "node": {"fontsize": "11"}}
    polyline = {"graph": {"splines": "polyline"}, "node": {"fontsize": "11"}}
    found: dict[str, str] = {}
    for theme in THEMES:
        suffix = "" if theme == "light" else "-dark"
        found[f"coare-loop{suffix}.svg"] = draw(
            loop, loop_styles(theme), theme, order_by="nomogram:rank", attributes=ortho
        )
        found[f"kinds-relative-humidity{suffix}.svg"] = draw(
            branch, branch_styles(theme), theme, attributes=polyline
        )
        found[f"kinds-contrail{suffix}.svg"] = draw(
            contrail, branch_styles(theme), theme, direction="LR", attributes=polyline
        )
        found[f"contrail-chain{suffix}.svg"] = draw(
            chain,
            loop_styles(theme),
            theme,
            order_by="nomogram:rank",
            attributes=polyline,
        )
    return found


def main(directory: str) -> None:
    for name, svg in figures().items():
        (Path(directory) / name).write_text(svg, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main(sys.argv[1])
