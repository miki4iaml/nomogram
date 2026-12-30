# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the spectral band of a variable, on catalogs written here."""

import pytest

from nomogram.catalog import CatalogError, load_catalog
from nomogram.comparison import compare, compose, kind_and_band
from nomogram.graph import system_graph
from nomogram.relations import match_inputs, signature
from nomogram.semantics import SPECTRAL_BANDS
from nomogram.units import Q_

INDEX = """
[formulations.{key}]
label = "An index"
expression = "{expression}"
fixed_units = false
output = {{ identifier = "x", kind = "IndexOfBands", unit = "UNITLESS", description = "out" }}
inputs = [
  {{ identifier = "a", kind = "Reflected", unit = "UNITLESS", description = "in"{a} }},
  {{ identifier = "b", kind = "Reflected", unit = "UNITLESS", description = "in"{b} }},
]
"""
KIND = """
[kinds.Reflected]
label = "Reflected part"
specialization_of = "DimensionlessRatio"

[kinds.IndexOfBands]
label = "Index of two bands"
specialization_of = "DimensionlessRatio"
"""
CALIBRATION = """
[formulations.calibration]
label = "Calibration"
expression = "2 * c"
fixed_units = false
output = { identifier = "r", kind = "Reflected", unit = "UNITLESS", description = "out" }
inputs = [
  { identifier = "c", kind = "DimensionlessRatio", unit = "UNITLESS", description = "in" },
]
"""


def index(
    key: str, a: str = "", b: str = "", expression: str = "(a - b) / (a + b)"
) -> str:
    a, b = (f', band = "{x}"' if x else "" for x in (a, b))
    return INDEX.format(key=key, a=a, b=b, expression=expression)


def test_two_indices_of_one_form_differ_by_their_bands() -> None:
    both = load_catalog(
        [KIND + index("vegetation", "nir", "red") + index("water", "green", "nir")]
    ).formulations
    assert signature(both["vegetation"]) != signature(both["water"])
    # Without bands, or with the same ones, they are one formulation.
    for bands in (("", ""), ("nir", "red")):
        with pytest.raises(CatalogError, match="identical to"):
            load_catalog([KIND + index("one", *bands) + index("two", *bands)])


def test_an_unknown_band_is_refused() -> None:
    with pytest.raises(CatalogError, match="unknown spectral band 'infrared'"):
        load_catalog([KIND + index("f", "infrared")])
    with pytest.raises(ValueError, match="unknown spectral band 'infrared'"):
        kind_and_band("Reflected:infrared")


def test_the_bands_have_ordered_ranges() -> None:
    assert SPECTRAL_BANDS["red"].label == "red"
    for name, band in SPECTRAL_BANDS.items():
        assert band.name == name
        assert 0.4 <= band.low < band.high <= 12.5


def test_formulations_compare_by_kind_and_band() -> None:
    found = load_catalog(
        [
            KIND
            + index("ratio", "nir", "red")
            + index("difference", "nir", "red", "a - b")
        ]
    )
    f = [found.formulations[key] for key in ("ratio", "difference")]
    values = {"Reflected:nir": Q_(0.4, ""), "Reflected:red": Q_(0.1, "")}
    compared = compare(f, f[0], values)
    assert float(compared.values["difference"].magnitude) == pytest.approx(0.3)
    with pytest.raises(ValueError, match="would feed a, b; fix all but one"):
        compare([], f[0], {"Reflected": Q_(0.4, "")})


def test_a_band_feeds_only_itself_or_a_formula_for_any_band() -> None:
    f = load_catalog(
        [
            KIND
            + index("nir_red", "nir", "red")
            + index("green_red", "green", "red", "a - b")
            + CALIBRATION
            + """
[formulations.red]
label = "Red"
expression = "a * b"
fixed_units = false
output = { identifier = "r", kind = "Reflected", unit = "UNITLESS", description = "out", band = "red" }
inputs = [
  { identifier = "a", kind = "DimensionlessRatio", unit = "UNITLESS", description = "in" },
  { identifier = "b", kind = "DimensionlessRatio", unit = "UNITLESS", description = "in" },
]
"""
        ]
    ).formulations
    assert compose(f["nir_red"], {"b": f["red"]}).inputs[0].band == "nir"
    with pytest.raises(
        ValueError, match="gives the band red, but a is in the band nir"
    ):
        compose(f["nir_red"], {"a": f["red"]})
    # A formula that holds in any band feeds every one.
    compose(f["nir_red"], {"a": f["calibration"]})
    # Inputs of different names are matched by their band.
    reversed_names = load_catalog(
        [KIND + index("red_nir", "red", "nir", "(b - a) / (a + b)")]
    ).formulations["red_nir"]
    assert match_inputs(reversed_names, f["nir_red"]) == {"a": "b", "b": "a"}


def test_a_call_keeps_the_bands() -> None:
    wrong = KIND + index("inner", "nir", "red")
    outer = """
[formulations.outer]
label = "Outer"
expression = "2 * index(a=u, b=v)"
fixed_units = false
output = {{ identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }}
inputs = [
  {{ identifier = "u", kind = "Reflected", unit = "UNITLESS", description = "in", band = "{u}" }},
  {{ identifier = "v", kind = "Reflected", unit = "UNITLESS", description = "in", band = "red" }},
]
calls = {{ index = "inner" }}
"""
    load_catalog([wrong + outer.format(u="nir")])
    with pytest.raises(CatalogError, match="u is in the band green"):
        load_catalog([wrong + outer.format(u="green")])


def test_a_band_is_searched_and_drawn() -> None:
    found = load_catalog(
        [
            KIND
            + index("dry", "swir16", "red")
            + index("green", "nir", "red")
            + CALIBRATION.replace('"r"', '"a"')
            + """
[systems.one]
label = "One"
equations = [
  { formulation = "calibration" },
  { formulation = "dry" },
]
"""
        ]
    )
    assert {entry.key for entry in found.search(input="swir16")} == {"dry"}
    assert {entry.key for entry in found.search(input="shortwave infrared")} == {"dry"}
    nodes = system_graph("one", catalog=found)["nodes"]
    bands = {n["id"]: n.get("nomogram:band") for n in nodes}
    assert (bands["variables.b"], bands["variables.x"]) == ("red", None)


def test_the_axis_of_a_plot_names_the_band() -> None:
    pytest.importorskip("matplotlib")
    from nomogram.plot import _kind_name

    assert _kind_name("MassFraction:nir") == "Mass fraction, near infrared"
