# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Mark as optional the components of the release SBOM that only an extra installs.

The release workflow exports the lock as a CycloneDX 1.5 software bill of
materials (``uv export --format cyclonedx1.5 --all-extras``), so that it
also covers the extras of the package. uv lists the dependencies of an
extra as dependencies of the project, without telling them apart, and
CycloneDX takes a component without a scope as required. This script
gives the scope ``optional`` to each component that the project reaches
only through an extra (``[project.optional-dependencies]`` of
``pyproject.toml``); the others stay required, including a component
that an extra and the core both need.

Usage::

    python scripts/sbom_scope.py sbom/nomogram.cdx.json

The file is changed in place (in the release runner, never committed).
The script fails if a dependency of an extra is not a direct dependency
of the project in the SBOM: the export then lacks ``--all-extras``.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import tomllib
from collections.abc import Iterable
from pathlib import Path
from typing import Any

#: The name at the start of a requirement (PEP 508), before its extras,
#: version specifiers or markers.
_NAME = re.compile(r"\s*([A-Za-z0-9](?:[A-Za-z0-9._-]*[A-Za-z0-9])?)")


def normalize(name: str) -> str:
    """Return the normalized form of a package name (PyPA name normalization)."""
    return re.sub(r"[-_.]+", "-", name).lower()


def requirement_name(requirement: str) -> str:
    """Return the normalized name of the package a requirement names."""
    match = _NAME.match(requirement)
    if match is None:
        message = f"not a requirement: {requirement!r}"
        raise ValueError(message)
    return normalize(match.group(1))


def extras_only(project: dict[str, Any]) -> set[str]:
    """Return the names of the packages that only an extra requires.

    ``project`` is the ``[project]`` table of ``pyproject.toml``. A
    package that the core also requires is left out: it stays required.
    """
    core = {requirement_name(r) for r in project.get("dependencies", [])}
    extras = {
        requirement_name(r)
        for requirements in project.get("optional-dependencies", {}).values()
        for r in requirements
    }
    return extras - core


def _reachable(graph: dict[str, list[str]], starts: Iterable[str]) -> set[str]:
    """Return the references reachable from ``starts``, ``starts`` included."""
    seen: set[str] = set()
    todo = list(starts)
    while todo:
        ref = todo.pop()
        if ref not in seen:
            seen.add(ref)
            todo.extend(graph.get(ref, []))
    return seen


def mark_optional(bom: dict[str, Any], extras: set[str]) -> list[str]:
    """Give the scope ``optional`` to the components only ``extras`` reach.

    ``bom`` is a CycloneDX document whose ``metadata.component`` is the
    project; ``extras`` names the packages that only an extra requires
    (``extras_only``). Returns the names of the components marked, in the
    order of the document.
    """
    root = bom["metadata"]["component"]["bom-ref"]
    graph = {
        d["ref"]: list(d.get("dependsOn", [])) for d in bom.get("dependencies", [])
    }
    names = {c["bom-ref"]: normalize(c["name"]) for c in bom.get("components", [])}
    direct = graph.get(root, [])
    through_extras = [ref for ref in direct if names.get(ref) in extras]
    missing = sorted(set(extras) - {names[ref] for ref in through_extras})
    if missing:
        message = (
            f"not a dependency of the project in the SBOM: {', '.join(missing)}"
            " (export with --all-extras)"
        )
        raise ValueError(message)
    required = _reachable(graph, [ref for ref in direct if ref not in through_extras])
    optional = _reachable(graph, through_extras) - required
    marked = []
    for component in bom.get("components", []):
        if component["bom-ref"] in optional:
            component["scope"] = "optional"
            marked.append(component["name"])
    return marked


def main(argv: list[str] | None = None) -> int:
    """Mark the optional components of an SBOM file, in place."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("sbom", type=Path, help="CycloneDX JSON file, changed in place")
    parser.add_argument(
        "--pyproject",
        type=Path,
        default=Path("pyproject.toml"),
        help="the project's pyproject.toml",
    )
    args = parser.parse_args(argv)
    with args.pyproject.open("rb") as file:
        project = tomllib.load(file)["project"]
    bom = json.loads(args.sbom.read_text(encoding="utf-8"))
    try:
        marked = mark_optional(bom, extras_only(project))
    except ValueError as error:
        print(f"{args.sbom}: {error}", file=sys.stderr)
        return 1
    args.sbom.write_text(
        json.dumps(bom, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(
        f"{args.sbom}: {len(marked)} optional component(s): {', '.join(marked) or 'none'}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
