# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the release script ``scripts/sbom_scope.py``."""

import copy
import importlib.util
import json
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).parents[1]
SCRIPT = ROOT / "scripts" / "sbom_scope.py"
SPEC = importlib.util.spec_from_file_location("sbom_scope", SCRIPT)
assert SPEC is not None
assert SPEC.loader is not None
sbom_scope = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(sbom_scope)

PROJECT = {
    "name": "pkg",
    "dependencies": ["numpy>=2.0", "SymPy>=1.14"],
    "optional-dependencies": {
        "viz": ["matplotlib>=3.10.7"],
        "fast": ["numpy[simd]>=2.1 ; python_version >= '3.13'", "Python_Dateutil"],
    },
}


def _component(name: str, ref: str) -> dict[str, Any]:
    return {"type": "library", "bom-ref": ref, "name": name, "version": "1.0"}


def _bom() -> dict[str, Any]:
    """The shape of ``uv export --format cyclonedx1.5 --all-extras``, trimmed."""
    return {
        "bomFormat": "CycloneDX",
        "specVersion": "1.5",
        "metadata": {"component": _component("pkg", "pkg-1@1.0")},
        "components": [
            _component("matplotlib", "matplotlib-2@1.0"),
            _component("mpmath", "mpmath-3@1.0"),
            _component("numpy", "numpy-4@1.0"),
            _component("pillow", "pillow-5@1.0"),
            _component("python-dateutil", "python-dateutil-6@1.0"),
            _component("six", "six-7@1.0"),
            _component("sympy", "sympy-8@1.0"),
        ],
        "dependencies": [
            {
                "ref": "matplotlib-2@1.0",
                "dependsOn": ["numpy-4@1.0", "pillow-5@1.0", "python-dateutil-6@1.0"],
            },
            {"ref": "mpmath-3@1.0"},
            {"ref": "numpy-4@1.0"},
            {"ref": "pillow-5@1.0"},
            {
                "ref": "pkg-1@1.0",
                "dependsOn": [
                    "matplotlib-2@1.0",
                    "numpy-4@1.0",
                    "python-dateutil-6@1.0",
                    "sympy-8@1.0",
                ],
            },
            {"ref": "python-dateutil-6@1.0", "dependsOn": ["six-7@1.0"]},
            {"ref": "six-7@1.0"},
            {"ref": "sympy-8@1.0", "dependsOn": ["mpmath-3@1.0"]},
        ],
    }


def _scopes(bom: dict[str, Any]) -> dict[str, str]:
    return {c["name"]: c.get("scope", "required") for c in bom["components"]}


@pytest.mark.parametrize(
    ("requirement", "name"),
    [
        ("numpy>=2.0", "numpy"),
        ("SymPy", "sympy"),
        ("Python_Dateutil", "python-dateutil"),
        ("zope.interface[docs] ; extra == 'x'", "zope-interface"),
        ("  pint (>=0.24)", "pint"),
    ],
)
def test_requirement_name_is_normalized(requirement: str, name: str) -> None:
    assert sbom_scope.requirement_name(requirement) == name


def test_requirement_name_refuses_a_text_without_name() -> None:
    with pytest.raises(ValueError, match="not a requirement"):
        sbom_scope.requirement_name(">=1.0")


def test_extras_only_leaves_out_what_the_core_requires() -> None:
    # numpy is in an extra too, with its own extra and marker: still core.
    assert sbom_scope.extras_only(PROJECT) == {"matplotlib", "python-dateutil"}
    assert sbom_scope.extras_only({"dependencies": ["numpy"]}) == set()


def test_components_only_an_extra_reaches_are_optional() -> None:
    bom = _bom()
    marked = sbom_scope.mark_optional(bom, {"matplotlib", "python-dateutil"})
    # python-dateutil is a direct dependency of the project, through an extra
    # only; numpy is shared with the core; six only follows python-dateutil.
    assert marked == ["matplotlib", "pillow", "python-dateutil", "six"]
    assert _scopes(bom) == {
        "matplotlib": "optional",
        "mpmath": "required",
        "numpy": "required",
        "pillow": "optional",
        "python-dateutil": "optional",
        "six": "optional",
        "sympy": "required",
    }
    assert all(
        "scope" not in c
        for c in bom["components"]
        if c["name"] in {"mpmath", "numpy", "sympy"}
    )


def test_marking_twice_changes_nothing() -> None:
    bom = _bom()
    sbom_scope.mark_optional(bom, {"matplotlib"})
    once = copy.deepcopy(bom)
    sbom_scope.mark_optional(bom, {"matplotlib"})
    assert bom == once


def test_an_export_without_the_extras_is_refused() -> None:
    bom = _bom()
    bom["components"] = [c for c in bom["components"] if c["name"] != "matplotlib"]
    for dependency in bom["dependencies"]:
        if dependency["ref"] == "pkg-1@1.0":
            dependency["dependsOn"].remove("matplotlib-2@1.0")
    with pytest.raises(ValueError, match=r"matplotlib \(export with --all-extras\)"):
        sbom_scope.mark_optional(bom, {"matplotlib"})


def test_main_marks_the_file_in_place(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text(
        '[project]\nname = "pkg"\ndependencies = ["numpy>=2.0", "sympy"]\n'
        '[project.optional-dependencies]\nviz = ["matplotlib>=3.10.7"]\n',
        encoding="utf-8",
    )
    sbom = tmp_path / "pkg.cdx.json"
    sbom.write_text(json.dumps(_bom()), encoding="utf-8")
    assert sbom_scope.main([str(sbom), "--pyproject", str(pyproject)]) == 0
    assert _scopes(json.loads(sbom.read_text(encoding="utf-8")))["pillow"] == "optional"
    assert "2 optional component(s): matplotlib, pillow" in capsys.readouterr().out


def test_main_reports_an_export_without_the_extras(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text(
        '[project]\nname = "pkg"\ndependencies = []\n'
        '[project.optional-dependencies]\nplot = ["bokeh"]\n',
        encoding="utf-8",
    )
    sbom = tmp_path / "pkg.cdx.json"
    text = json.dumps(_bom())
    sbom.write_text(text, encoding="utf-8")
    assert sbom_scope.main([str(sbom), "--pyproject", str(pyproject)]) == 1
    assert "bokeh (export with --all-extras)" in capsys.readouterr().err
    assert sbom.read_text(encoding="utf-8") == text


def test_the_release_workflow_marks_the_sbom_it_attests() -> None:
    workflow = (ROOT / ".github" / "workflows" / "release.yml").read_text(
        encoding="utf-8"
    )
    export = "uv export --format cyclonedx1.5 --no-dev --all-extras --frozen --output-file sbom/nomogram.cdx.json"
    mark = "uv run --no-project scripts/sbom_scope.py sbom/nomogram.cdx.json"
    assert export in workflow
    assert mark in workflow
    assert (
        workflow.index(export)
        < workflow.index(mark)
        < workflow.index("sbom-path: sbom/nomogram.cdx.json")
    )
