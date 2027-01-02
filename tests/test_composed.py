# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for composed formulations: catalog entries built from others."""

from collections.abc import Mapping
from typing import Any

import numpy as np
import pytest
import sympy

from nomogram.catalog import CatalogError, catalog, load_catalog
from nomogram.comparison import Composition, compose
from nomogram.inversion import invert
from nomogram.model import Basis, Formulation, ScaleBasis, UnitBasis, Variable
from nomogram.relations import report
from nomogram.units import Q_

CATALOG = catalog()

PARTS = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[constants.g1]
identifier = "g"
value = 1.5
unit = "UNITLESS"
description = "A constant"
reference = "src"
nature = "conventional"

[constants.g2]
identifier = "g"
value = 2.0
unit = "UNITLESS"
description = "Another value of it"
reference = "src"
nature = "conventional"

[formulations.outer]
label = "Outer"
expression = "k * e"
fixed_units = false
output = { identifier = "y", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [
  { identifier = "k", kind = "DimensionlessRatio", unit = "UNITLESS", description = "factor" },
  { identifier = "e", kind = "VapourPressure", unit = "HectoPA", description = "pressure" },
]
domains = [{ bounds = { e = [0.0, 1000.0] } }, { bounds = { k = [0.5, 2.0] } }]

[formulations.pressure]
label = "Pressure"
expression = "a * exp(b * t)"
fixed_units = true
output = { identifier = "e_s", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 6.0, b = 0.07 }
domains = [{ bounds = { t = [-100.0, 100.0] } }]

[formulations.factor]
label = "Factor"
expression = "1 + c * t"
fixed_units = true
output = { identifier = "f", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { c = 1e-3 }
"""

BOTH = """
[formulations.both]
label = "Both"
composition = { outer = "outer", inner = { k = "factor", e = "pressure" } }
citations = [{ reference = "src", domains = [{ bounds = { t = [-40.0, 50.0] } }] }]
"""

HALF = """
[formulations.half]
label = "Half"
composition = { outer = "outer", inner = { e = "pressure" } }
"""


def test_a_composition_substitutes_the_expressions() -> None:
    both = load_catalog([PARTS, BOTH]).formulations["both"]
    assert both.expression == "(1 + c * t) * (a * exp(b * t))"
    symbols = {s.name: s for s in both.sympy_expression.free_symbols}
    a, b, c, t = (symbols[n] for n in "abct")
    assert (
        sympy.simplify(both.sympy_expression - (1 + c * t) * a * sympy.exp(b * t)) == 0
    )
    assert [v.identifier for v in both.inputs] == ["t"]
    assert [c.identifier for c in both.coefficients] == ["c", "a", "b"]
    assert both.fixed_units
    assert both.output.kind == "VapourPressure"
    assert both.derivation is not None
    assert (both.derivation.source, both.derivation.method) == ("outer", "composition")
    assert dict(both.derivation.parts) == {"k": "factor", "e": "pressure"}
    assert both.coefficient_units["c"].unit == "1 / delta_degree_Celsius"


def test_a_composition_evaluates_as_the_chain() -> None:
    built = load_catalog([PARTS, BOTH])
    f = built.formulations
    chain = compose(f["outer"], {"k": f["factor"], "e": f["pressure"]})
    t = Q_(np.linspace(-40.0, 50.0, 19), "degC")
    expected = chain.evaluate(t=t).to("hPa").magnitude
    assert f["both"].evaluate(t=t).to("hPa").magnitude == pytest.approx(expected)
    outside = f["both"].evaluate(t=Q_(np.array([-50.0, 60.0]), "degC"))
    assert np.isnan(outside.magnitude).all()


def test_physical_domains_travel_with_their_inputs() -> None:
    both = load_catalog([PARTS, BOTH]).formulations["both"]
    assert [dict(d.bounds) for d in both.physical_domains] == [{"t": (-100.0, 100.0)}]
    half = load_catalog([PARTS, HALF]).formulations["half"]
    assert [v.identifier for v in half.inputs] == ["k", "t"]
    assert [dict(d.bounds) for d in half.physical_domains] == [
        {"k": (0.5, 2.0)},
        {"t": (-100.0, 100.0)},
    ]


def test_a_composition_may_use_another_one_written_after_it() -> None:
    chain = """
[formulations.chain]
label = "Chain"
composition = { outer = "outer", inner = { e = "half" } }
"""
    f = load_catalog([PARTS, chain, HALF]).formulations
    assert list(f)[-2:] == ["chain", "half"]
    assert [v.identifier for v in f["chain"].inputs] == ["k", "t"]
    k, t = Q_(1.5, ""), Q_(20.0, "degC")
    assert f["chain"].evaluate(k=k, t=t).magnitude == pytest.approx(
        1.5 * f["half"].evaluate(k=k, t=t).magnitude
    )


def test_bind_renames_an_input_of_an_inner_formulation() -> None:
    theta = """
[formulations.factor_theta]
label = "Factor of theta"
expression = "1 + c * theta"
fixed_units = true
output = { identifier = "f", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "theta", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { c = 2e-3 }

[formulations.bound]
label = "Bound"
composition = { outer = "outer", inner = { k = "factor_theta", e = "pressure" }, bind = { theta = "t" } }
"""
    bound = load_catalog([PARTS, theta]).formulations["bound"]
    assert bound.expression == "(1 + c * t) * (a * exp(b * t))"
    assert [v.identifier for v in bound.inputs] == ["t"]


def test_a_quantity_equation_keeps_its_unit_in_a_fixed_composition() -> None:
    pascal = """
[formulations.outer_pa]
label = "Outer in pascals"
expression = "k * e"
fixed_units = false
output = { identifier = "y", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [
  { identifier = "k", kind = "DimensionlessRatio", unit = "UNITLESS", description = "factor" },
  { identifier = "e", kind = "VapourPressure", unit = "HectoPA", description = "pressure" },
]

[formulations.scaled]
label = "Scaled"
composition = { outer = "outer_pa", inner = { e = "pressure" } }
"""
    f = load_catalog([PARTS, pascal]).formulations
    assert f["scaled"].expression == "100.0 * (k * (a * exp(b * t)))"
    k, t = Q_(1.5, ""), Q_(20.0, "degC")
    chain = compose(f["outer_pa"], {"e": f["pressure"]})
    assert f["scaled"].evaluate(k=k, t=t).to("Pa").magnitude == pytest.approx(
        chain.evaluate(k=k, t=t).to("Pa").magnitude
    )


def test_a_part_reached_twice_is_one_part() -> None:
    # The ratio feeds the outer formulation directly and through the factor:
    # its coefficient q is one coefficient, as in Dickson et al. (2007).
    twice = """
[formulations.ratio]
label = "Ratio"
expression = "q * t"
fixed_units = true
output = { identifier = "r", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { q = 0.01 }

[formulations.of_ratio]
label = "Of the ratio"
expression = "1 + s * r"
fixed_units = true
output = { identifier = "f", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "r", kind = "DimensionlessRatio", unit = "UNITLESS", description = "in" }]
coefficients = { s = 0.5 }

[formulations.of_t]
label = "Of t"
composition = { outer = "of_ratio", inner = { r = "ratio" } }

[formulations.outer_two]
label = "Outer of two"
expression = "f * r * e"
fixed_units = false
output = { identifier = "y", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [
  { identifier = "f", kind = "DimensionlessRatio", unit = "UNITLESS", description = "f" },
  { identifier = "r", kind = "DimensionlessRatio", unit = "UNITLESS", description = "r" },
  { identifier = "e", kind = "VapourPressure", unit = "HectoPA", description = "e" },
]

[formulations.twice]
label = "Twice"
composition = { outer = "outer_two", inner = { f = "of_t", r = "ratio", e = "pressure" } }
"""
    built = load_catalog([PARTS, twice]).formulations
    found = built["twice"]
    assert sorted(c.identifier for c in found.coefficients) == ["a", "b", "q", "s"]
    t = Q_(10.0, "degC")
    r = built["ratio"].evaluate(t=t)
    chain = (
        built["of_ratio"].evaluate(r=r).magnitude
        * r.magnitude
        * built["pressure"].evaluate(t=t).magnitude
    )
    assert found.evaluate(t=t).magnitude == pytest.approx(chain)


def test_a_part_reached_twice_keeps_the_unit_a_citation_states() -> None:
    # Pressure reaches c2 directly and through c1, whose source states the
    # unit of its coefficient a: one coefficient, with that unit, in any order.
    extra = """
[formulations.c1]
label = "C1"
composition = { outer = "outer", inner = { e = "pressure" } }
citations = [{ reference = "src", units = { a = "HectoPA" } }]

[formulations.diff]
label = "Diff"
expression = "e1 - e2"
fixed_units = false
output = { identifier = "d", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [
  { identifier = "e1", kind = "VapourPressure", unit = "HectoPA", description = "p1" },
  { identifier = "e2", kind = "VapourPressure", unit = "HectoPA", description = "p2" },
]

[formulations.c2]
label = "C2"
composition = { outer = "diff", inner = { e1 = "{A}", e2 = "{B}" } }
"""
    for first, second in (("c1", "pressure"), ("pressure", "c1")):
        document = extra.replace("{A}", first).replace("{B}", second)
        c2 = load_catalog([PARTS, document]).formulations["c2"]
        (a,) = [c for c in c2.coefficients if c.identifier == "a"]
        assert a.unit == "HectoPA", (first, second)
    clash = (
        extra.replace("{A}", "c1").replace("{B}", "c3")
        + """
[formulations.c3]
label = "C3"
composition = { outer = "outer", inner = { e = "pressure" } }
citations = [{ reference = "src", units = { a = "PA" } }]
"""
    )
    with pytest.raises(CatalogError, match="coefficient a of pressure is in HectoPA"):
        load_catalog([PARTS, clash])


def test_parts_may_share_a_constant() -> None:
    shared = """
[formulations.outer_g]
label = "Outer with g"
expression = "g * k * e"
fixed_units = false
constants = ["g1"]
output = { identifier = "y", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [
  { identifier = "k", kind = "DimensionlessRatio", unit = "UNITLESS", description = "factor" },
  { identifier = "e", kind = "VapourPressure", unit = "HectoPA", description = "pressure" },
]

[formulations.factor_g{n}]
label = "Factor with g"
expression = "g + c * t"
fixed_units = true
constants = ["g{n}"]
output = { identifier = "f", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { c = 1e-3 }

[formulations.with_g]
label = "With g"
composition = { outer = "outer_g", inner = { k = "factor_g{n}" } }
"""
    built = load_catalog([PARTS, shared.replace("{n}", "1")])
    with_g = built.formulations["with_g"]
    assert [k.key for k in with_g.constants] == ["g1"]
    # Its table writes no constant: it links to those of its parts.
    unit = f"units.{with_g.constants[0].unit}"
    assert {"constants.g1", unit} <= set(built.uses("formulations.with_g").refs)
    with pytest.raises(CatalogError, match="constant g is g1 in one part and g2"):
        load_catalog([PARTS, shared.replace("{n}", "2")])


COMPOSED = """
[formulations.x]
label = "X"
composition = {composition}
{extra}
"""

PRESSURE_PA = """
[formulations.pressure_pa]
label = "Pressure in pascals"
expression = "a * exp(b * t)"
fixed_units = true
output = { identifier = "e_s", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 600.0, b = 0.07 }

[formulations.factor_kelvin]
label = "Factor of a thermodynamic temperature"
expression = "u * t"
fixed_units = true
output = { identifier = "f", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "t", kind = "ThermodynamicTemperature", unit = "K", description = "in" }]
coefficients = { u = 0.004 }

[formulations.factor_a]
label = "Factor with a coefficient a"
expression = "1 + a * t"
fixed_units = true
output = { identifier = "f", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 1e-3 }

[formulations.factor_same]
label = "Factor with a coefficient a of the same value as that of pressure"
expression = "1 + a * t"
fixed_units = true
output = { identifier = "f", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 6.0 }
"""

BOTH_PARTS = '{ outer = "outer", inner = { k = "factor", e = "pressure" } }'


@pytest.mark.parametrize(
    ("composition", "extra", "message"),
    [
        (BOTH_PARTS, 'expression = "k"', "takes expression from its parts"),
        ('"outer"', "", "composition: expected a table"),
        (
            '{ outer = "nope", inner = { e = "pressure" } }',
            "",
            "unknown formulation 'nope'",
        ),
        ('{ outer = "outer", inner = {} }', "", "expected a table of input identifier"),
        (
            '{ outer = "outer", inner = { e = "nope" } }',
            "",
            "unknown formulation 'nope'",
        ),
        (
            '{ outer = "outer", inner = { z = "pressure" } }',
            "",
            "outer has no input 'z'",
        ),
        (
            '{ outer = "outer", inner = { k = "pressure" } }',
            "",
            "pressure computes VapourPressure, but k is DimensionlessRatio",
        ),
        (
            '{ outer = "outer", inner = { e = "pressure_pa" } }',
            "",
            "pressure_pa gives PA, but e is in HectoPA",
        ),
        (
            '{ outer = "outer", inner = { e = "pressure" }, bind = { zz = "t" } }',
            "",
            "'zz' is not an input of an inner formulation",
        ),
        (
            '{ outer = "outer", inner = { e = "pressure" }, bind = { t = "e" } }',
            "",
            "'e' is computed by pressure",
        ),
        (
            '{ outer = "outer", inner = { k = "factor_kelvin", e = "pressure" } }',
            "",
            "input t of pressure differs in kind, unit, band or scale",
        ),
        (
            '{ outer = "outer", inner = { k = "factor_a", e = "pressure" } }',
            "",
            "coefficient a in both factor_a and pressure",
        ),
        # Equal values do not make two coefficients one.
        (
            '{ outer = "outer", inner = { k = "factor_same", e = "pressure" } }',
            "",
            "coefficient a in both factor_same and pressure",
        ),
        (
            BOTH_PARTS,
            'output = { identifier = "w", kind = "Pressure", unit = "HectoPA", description = "w" }',
            "Pressure is not a specialization of VapourPressure",
        ),
        (
            BOTH_PARTS,
            'output = { identifier = "w", kind = "VapourPressure", unit = "PA", description = "w" }',
            "the unit is that of outer's output, HectoPA",
        ),
        (BOTH_PARTS, 'note = 1\nunknown = "x"', "unknown keys: unknown"),
    ],
)
def test_invalid_compositions_are_refused(
    composition: str, extra: str, message: str
) -> None:
    document = COMPOSED.format(composition=composition, extra=extra)
    with pytest.raises(CatalogError, match=message):
        load_catalog([PARTS, PRESSURE_PA, document])


STATED_IN_PART = """
[scales.ref]
label = "Reference scale"
kinds = ["CelsiusTemperature"]

[scales.old]
label = "Old scale"
kinds = ["CelsiusTemperature"]
reference_scale = "ref"
unit = "DEG_C"
differences = [[-100.0, 0.0], [100.0, 0.01]]

[scales.older]
label = "Older scale"
kinds = ["CelsiusTemperature"]
reference_scale = "ref"
unit = "DEG_C"
differences = [[-100.0, 0.0], [100.0, 0.02]]

[formulations.pressure_old]
label = "Pressure on the old scale"
expression = "a * exp(b * t)"
fixed_units = true
output = { identifier = "e_s", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 6.5, b = 0.07 }
citations = [{ reference = "src", scales = { t = "old" }, units = { a = "HectoPA" } }]

[formulations.half_old]
label = "Half, on the old scale"
composition = { outer = "outer", inner = { e = "pressure_old" } }
citations = [{ reference = "src", scales = { t = "{scale}" }, units = { a = "{unit}" } }]
"""


def stated_in_part(scale: str = "old", unit: str = "HectoPA") -> str:
    return STATED_IN_PART.replace("{scale}", scale).replace("{unit}", unit)


def test_a_composition_may_restate_what_the_source_of_a_part_states() -> None:
    half = load_catalog([PARTS, stated_in_part()]).formulations["half_old"]
    t = next(v for v in half.inputs if v.identifier == "t")
    assert t.scale is not None
    assert (t.scale.key, t.scale_basis) == ("old", ScaleBasis.STATED)
    a = next(c for c in half.coefficients if c.identifier == "a")
    assert (a.unit, a.unit_basis) == ("HectoPA", UnitBasis.STATED)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        (
            {"scale": "older"},
            r"states the scale older for t, but pressure_old gives old \(stated\)",
        ),
        (
            {"unit": "PA"},
            r"states the unit PA for a, but pressure_old gives HectoPA \(stated\)",
        ),
    ],
)
def test_a_composition_cannot_contradict_a_part(
    changes: dict[str, str], message: str
) -> None:
    with pytest.raises(CatalogError, match=message):
        load_catalog([PARTS, stated_in_part(**changes)])


TWO_LEVELS = """
[formulations.difference]
label = "Difference"
expression = "x - y"
fixed_units = true
output = { identifier = "d", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [
  { identifier = "x", kind = "VapourPressure", unit = "HectoPA", description = "x" },
  { identifier = "y", kind = "VapourPressure", unit = "HectoPA", description = "y" },
]

[formulations.between]
label = "Between two levels"
composition = { outer = "difference", inner = { x = "pressure", y = "pressure" }, bind = {bind} }
"""


def test_bind_may_rename_the_inputs_of_one_part() -> None:
    bind = '{ x = { t = "t_1" }, y = { t = "t_2" } }'
    f = load_catalog([PARTS, TWO_LEVELS.replace("{bind}", bind)]).formulations
    between = f["between"]
    assert [v.identifier for v in between.inputs] == ["t_1", "t_2"]
    t_1, t_2 = Q_(20.0, "degC"), Q_(5.0, "degC")
    expected = f["pressure"].evaluate(t=t_1) - f["pressure"].evaluate(t=t_2)
    assert between.evaluate(t_1=t_1, t_2=t_2).magnitude == pytest.approx(
        expected.magnitude
    )
    # One part, reached twice: its coefficients count once.
    assert [c.identifier for c in between.coefficients] == ["a", "b"]


@pytest.mark.parametrize(
    ("bind", "message"),
    [
        ('{ z = { t = "u" } }', "no inner formulation computes 'z'"),
        ('{ x = { zz = "u" } }', "'zz' is not an input of pressure"),
        ('{ x = { t = "y" } }', "'y' is computed by pressure"),
        ("{ x = { t = 1 } }", "expected the identifier of an input"),
        ('"t"', "bind: expected a table"),
    ],
)
def test_invalid_bindings_of_one_part_are_refused(bind: str, message: str) -> None:
    with pytest.raises(CatalogError, match=message):
        load_catalog([PARTS, TWO_LEVELS.replace("{bind}", bind)])


def test_an_input_of_a_part_computed_by_another_is_refused() -> None:
    # One identifier would name two quantities, as a bind to it would.
    clash = """
[formulations.doubled]
label = "Doubled"
expression = "2 * x"
fixed_units = true
output = { identifier = "d", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [{ identifier = "x", kind = "VapourPressure", unit = "HectoPA", description = "x" }]

[formulations.clash]
label = "A part whose input another part computes"
composition = { outer = "difference", inner = { x = "pressure", y = "doubled" } }
"""
    bind = '{ x = { t = "t_1" }, y = { t = "t_2" } }'
    with pytest.raises(
        CatalogError, match="input 'x' of doubled is computed by pressure"
    ):
        load_catalog([PARTS, TWO_LEVELS.replace("{bind}", bind), clash])


SCALE_FREE = """
[formulations.interpolated]
label = "A temperature between two levels"
expression = "t_1 + (t_2 - t_1) * w"
fixed_units = true
output = { identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "out" }
inputs = [
  { identifier = "t_1", kind = "CelsiusTemperature", unit = "DEG_C", description = "first" },
  { identifier = "t_2", kind = "CelsiusTemperature", unit = "DEG_C", description = "second" },
  { identifier = "w", kind = "DimensionlessRatio", unit = "UNITLESS", description = "weight" },
]

[formulations.interpolated_old]
label = "A temperature between two levels, on the old scale"
expression = "t_1 * (1 - w) + t_2 * w"
fixed_units = true
output = { identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "out" }
inputs = [
  { identifier = "t_1", kind = "CelsiusTemperature", unit = "DEG_C", description = "first" },
  { identifier = "t_2", kind = "CelsiusTemperature", unit = "DEG_C", description = "second" },
  { identifier = "w", kind = "DimensionlessRatio", unit = "UNITLESS", description = "weight" },
]
citations = [{ reference = "src", scales = { t_1 = "older" } }]

[formulations.pressure_ref]
label = "Pressure on the reference scale"
expression = "a * exp(b * t)"
fixed_units = true
output = { identifier = "e_s", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 6.5, b = 0.07 }
citations = [{ reference = "src", scales = { t = "ref" } }]

[formulations.fed]
label = "Fed by a part on no scale"
composition = { outer = "{outer}", inner = { t = "{inner}" } }
"""


def scale_free(inner: str, outer: str = "pressure_ref") -> str:
    return SCALE_FREE.replace("{inner}", inner).replace("{outer}", outer)


def test_a_part_on_no_scale_takes_the_reference_scale_it_feeds() -> None:
    document = scale_free("interpolated")
    fed = load_catalog([PARTS, stated_in_part(), document]).formulations["fed"]
    scales = {v.identifier: getattr(v.scale, "key", None) for v in fed.inputs}
    assert scales == {"t_1": "ref", "t_2": "ref", "w": None}


@pytest.mark.parametrize(
    "inner",
    [
        # Converting the inputs of a part would not convert what it computes.
        "interpolated",
        "interpolated_old",
    ],
)
def test_a_part_feeds_another_scale_only_from_that_scale(inner: str) -> None:
    document = scale_free(inner, outer="pressure_old")
    with pytest.raises(
        CatalogError, match="gives a value on scale None, but t is on old"
    ):
        load_catalog([PARTS, stated_in_part(), document])


SHARED = """
[formulations.shared]
label = "A factor and a pressure of the same temperature"
composition = { outer = "outer", inner = { k = "factor", e = "{pressure}" } }
"""


def test_an_input_on_no_scale_meets_the_same_input_on_the_reference_scale() -> None:
    shared = SHARED.replace("{pressure}", "pressure_ref")
    built = load_catalog(
        [PARTS, stated_in_part(), scale_free("interpolated"), shared]
    ).formulations["shared"]
    (t,) = built.inputs
    assert t.scale is not None
    assert t.scale.key == "ref"


def test_an_input_on_no_scale_never_meets_one_on_another_scale() -> None:
    # The part on no scale would receive the value converted for the other.
    shared = SHARED.replace("{pressure}", "pressure_old")
    with pytest.raises(CatalogError, match="differs in kind, unit, band or scale"):
        load_catalog([PARTS, stated_in_part(), shared])


def test_a_factor_that_cancels_between_two_calls_of_a_part_stays_declared() -> None:
    ratio = """
[formulations.ratio]
label = "Ratio of a pressure at two temperatures"
expression = "e(t=t_1) / e(t=t_2)"
calls = { e = "pressure" }
fixed_units = true
output = { identifier = "k", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [
  { identifier = "t_1", kind = "CelsiusTemperature", unit = "DEG_C", description = "first" },
  { identifier = "t_2", kind = "CelsiusTemperature", unit = "DEG_C", description = "second" },
]

[formulations.scaled_ratio]
label = "A pressure times that ratio"
composition = { outer = "outer", inner = { k = "ratio" } }
"""
    f = load_catalog([PARTS, ratio]).formulations["scaled_ratio"]
    # SymPy simplifies a away, the substituted expression keeps it.
    assert "a__pressure" in {c.identifier for c in f.coefficients}
    assert "a__pressure" not in {s.name for s in f.sympy_expression.free_symbols}


def test_a_composition_links_to_the_kinds_and_scales_of_its_variables() -> None:
    built = load_catalog([PARTS, stated_in_part()])
    # Its table writes no variable: they come from its parts.
    assert {
        "kinds.DimensionlessRatio",
        "kinds.CelsiusTemperature",
        "kinds.VapourPressure",
        "scales.old",
    } <= set(built.uses("formulations.half_old").refs)
    assert "formulations.half_old" in built.used_by("kinds.CelsiusTemperature").refs
    assert "formulations.half_old" in built.used_by("scales.old").refs
    sea_water = CATALOG.used_by("kinds.SeaWaterSalinity").refs
    assert {
        "formulations.ittc2011_vapour_pressure",
        "formulations.dickson2007_vapour_pressure",
    } <= set(sea_water)


def test_a_cycle_of_compositions_is_refused() -> None:
    cycle = """
[formulations.p]
label = "P"
composition = { outer = "q", inner = { e = "pressure" } }

[formulations.q]
label = "Q"
composition = { outer = "outer", inner = { e = "p" } }
"""
    with pytest.raises(CatalogError, match="compositions form a cycle: p -> q -> p"):
        load_catalog([PARTS, cycle])


def test_a_composition_identical_to_a_written_formulation_is_refused() -> None:
    written = """
[formulations.written]
label = "Written"
expression = "(1 + c * t) * a * exp(b * t)"
fixed_units = true
output = { identifier = "y", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 6.0, b = 0.07, c = 1e-3 }
"""
    with pytest.raises(CatalogError, match="identical to formulations"):
        load_catalog([PARTS, written, BOTH])


def test_parts_come_from_the_family_or_its_requires() -> None:
    base = '[catalog]\nname = "base"\nformat = 2\n' + PARTS
    user = '[catalog]\nname = "user"\nformat = 2\n{requires}\n' + HALF
    with pytest.raises(CatalogError, match=r"half uses formulations\.outer"):
        load_catalog([base, user.replace("{requires}", "")])
    built = load_catalog([base, user.replace("{requires}", 'requires = ["base"]')])
    assert built.formulations["half"].family == "user"


def test_the_legend_says_what_a_formulation_is_composed_of() -> None:
    both = load_catalog([PARTS, BOTH]).formulations["both"]
    assert "Composed of factor (k) and pressure (e) in outer." in both.render().markdown
    assert (
        "Composed of"
        not in load_catalog([PARTS]).formulations["pressure"].render().markdown
    )


def test_a_composition_can_be_inverted() -> None:
    both = load_catalog([PARTS, BOTH]).formulations["both"]
    inverse = invert(
        both,
        "t",
        output=Variable("t", "CelsiusTemperature", "DEG_C", "Celsius temperature"),
        input=Variable("y", "VapourPressure", "HectoPA", "Vapour pressure"),
        method="numerical",
    )
    y = both.evaluate(t=Q_(20.0, "degC"))
    assert inverse.evaluate(y=y).to("degC").magnitude == pytest.approx(20.0)


# --- ITU-R P.453, equation 9 ------------------------------------------


@pytest.mark.parametrize(
    ("key", "factor", "pure", "bounds"),
    [
        ("itu_r_p453_es_water", "itu_r_p453_ef_water", "buck1996", (-40.0, 50.0)),
        ("itu_r_p453_es_ice", "itu_r_p453_ef_ice", "buck1996_ice", (-80.0, 0.0)),
    ],
)
def test_itu_r_p453_equation_9_is_the_enhancement_factor_times_buck_1996(
    key: str, factor: str, pure: str, bounds: tuple[float, float]
) -> None:
    f = CATALOG.formulations
    es = f[key]
    assert es.derivation is not None
    assert dict(es.derivation.parts) == {"EF": factor, "e_s": pure}
    assert [v.identifier for v in es.inputs] == ["p", "t"]
    assert es.citations[0].reference == "itu_r_p453_14"
    assert es.citations[0].equation == "9"
    assert dict(es.citations[0].domains[0].bounds) == {"t": bounds}
    t = Q_(np.linspace(*bounds, 13), "degC")
    p = Q_(1013.25, "hPa")
    chain = compose(
        f["saturation_vapour_pressure_in_moist_air"], {"EF": f[factor], "e_s": f[pure]}
    )
    assert es.evaluate(p=p, t=t).magnitude == pytest.approx(
        chain.evaluate(p=p, t=t).magnitude
    )


def test_itu_r_p453_enhancement_factor_by_hand() -> None:
    # EF_water = 1 + 1e-4 [7.2 + P (0.0320 + 5.9e-6 t^2)], P.453-14 eq. 9.
    ef = CATALOG.formulations["itu_r_p453_ef_water"]
    value = ef.evaluate(p=Q_(1000.0, "hPa"), t=Q_(10.0, "degC")).magnitude
    assert value == pytest.approx(1 + 1e-4 * (7.2 + 1000.0 * (0.0320 + 5.9e-6 * 100.0)))
    kind = CATALOG.kinds["EnhancementFactor"]
    assert kind.specialization_of == "DimensionlessRatio"


def test_itu_r_p453_notation() -> None:
    es = CATALOG.formulations["itu_r_p453_es_water"]
    latex = es.latex(es.citations[0].notation)
    assert latex.startswith("e_s = a \\times")
    assert "P \\times" in latex


# --- Validity domains: never more permissive than the chain -----------

DOMAINS = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.outer]
label = "Outer"
expression = "k * e"
fixed_units = false
output = { identifier = "y", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [
  { identifier = "k", kind = "DimensionlessRatio", unit = "UNITLESS", description = "factor" },
  { identifier = "e", kind = "VapourPressure", unit = "HectoPA", description = "pressure" },
]
domains = [{ bounds = { e = [0.0, 100.0] } }]
{outer_citations}

[formulations.pressure]
label = "Pressure"
expression = "a * exp(b * t)"
fixed_units = true
output = { identifier = "e_s", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 6.0, b = 0.07 }
domains = [{ bounds = { t = [-100.0, 100.0] } }]
citations = [{ reference = "src", domains = [{ bounds = { t = [-40.0, 50.0] } }] }]

[formulations.factor]
label = "Factor"
expression = "1 + c * t"
fixed_units = true
output = { identifier = "f", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { c = 1e-3 }
citations = [{ reference = "src", domains = [{ bounds = { t = [-20.0, 80.0] } }] }]

[formulations.half]
label = "Half"
composition = { outer = "outer", inner = { e = "pressure" } }

[formulations.nested]
label = "Nested"
# Half takes a factor of its own: bound apart from the k that factor computes.
composition = { outer = "outer", inner = { k = "factor", e = "half" }, bind = { e = { k = "g" } } }
"""

BOTH_DOMAINS = """
[formulations.both]
label = "Both"
composition = { outer = "outer", inner = { k = "factor", e = "pressure" } }
"""

OWN = """
[formulations.own]
label = "With a domain of its own"
composition = { outer = "outer", inner = { k = "factor", e = "pressure" } }
citations = [
  { reference = "src", equation = "1" },
  { reference = "src", equation = "2", domains = [{ bounds = { t = [-60.0, 60.0] } }] },
]
"""

GRID = Q_(np.arange(-110.0, 110.5, 0.5), "degC")


def valid(values: Any) -> tuple[float, float]:
    kept = GRID.magnitude[~np.isnan(np.asarray(values.magnitude))]
    return float(kept.min()), float(kept.max())


def domains(extra: str, outer_citations: str = "") -> Mapping[str, Formulation]:
    document = DOMAINS.replace("{outer_citations}", outer_citations)
    return load_catalog([document, extra]).formulations


@pytest.mark.parametrize(
    ("basis", "expected"),
    [("all", (-20.0, 40.0)), ("physical", (-100.0, 40.0))],
)
def test_without_a_domain_of_its_own_a_composition_is_the_chain(
    basis: Basis, expected: tuple[float, float]
) -> None:
    # Stated: [-40, 50] and [-20, 80]; physical: t in [-100, 100] and
    # e = 6 exp(0.07 t) <= 100 hPa, that is t <= 40.19 degC.
    f = domains(BOTH_DOMAINS)
    chain = compose(f["outer"], {"k": f["factor"], "e": f["pressure"]})
    half = compose(f["outer"], {"e": f["pressure"]})
    nested_chain = compose(f["outer"], {"k": f["factor"], "e": half})
    # The factor of half: g in the catalog, which binds it apart, k in the chain.
    cases: list[tuple[Formulation, dict[str, Any], Composition, dict[str, Any]]] = [
        (f["both"], {"t": GRID}, chain, {"t": GRID}),
        (
            f["nested"],
            {"g": Q_(1.0, ""), "t": GRID},
            nested_chain,
            {"k": Q_(1.0, ""), "t": GRID},
        ),
    ]
    for composed, own, reference, inputs in cases:
        assert valid(composed.evaluate(basis=basis, **own)) == expected
        assert valid(reference.evaluate(basis=basis, **inputs)) == expected


@pytest.mark.parametrize(
    ("basis", "expected"),
    [("all", (-60.0, 40.0)), ("physical", (-100.0, 40.0))],
)
def test_a_domain_of_its_own_replaces_the_stated_domains_of_the_parts(
    basis: Basis, expected: tuple[float, float]
) -> None:
    own = domains(OWN)["own"]
    assert valid(own.evaluate(basis=basis, t=GRID)) == expected


OWN_K = """
[formulations.own_k]
label = "Factor only, with a domain of its own"
composition = { outer = "outer", inner = { k = "factor" } }
citations = [{ reference = "src", domains = [{ bounds = { t = [-10.0, 60.0] } }] }]
"""


def test_the_report_points_out_a_domain_beyond_those_of_the_parts() -> None:
    outer_citations = (
        'citations = [{ reference = "src", domains = '
        "[{ bounds = { e = [0.0, 90.0], k = [0.5, 2.0] } }] }]"
    )
    document = DOMAINS.replace("{outer_citations}", outer_citations)
    built = load_catalog([document, OWN, OWN_K])
    own, own_k, nested = (
        report(built, [key], budget=100) for key in ("own", "own_k", "nested")
    )
    assert (
        "stated domain beyond that of factor on t: [-60, 60] against [-20, 80]" in own
    )
    assert (
        "stated domain beyond that of pressure on t: [-60, 60] against [-40, 50]" in own
    )
    assert "domain stated for outer on e, a computed value, replaced" in own
    assert "domain stated for outer on k, a computed value, replaced" in own_k
    assert "beyond that of factor" not in own_k
    assert (
        "stated domain beyond that of outer on e: [-inf, inf] against [0, 90]" in own_k
    )
    assert "domain" not in nested


GATED = """
[formulations.gated]
label = "Gated"
expression = "piecewise((0, k <= 0), (k * e, k > 0))"
fixed_units = false
output = { identifier = "y", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [
  { identifier = "k", kind = "DimensionlessRatio", unit = "UNITLESS", description = "factor" },
  { identifier = "e", kind = "VapourPressure", unit = "HectoPA", description = "pressure" },
]

[formulations.gated_pressure]
label = "Gated pressure"
composition = { outer = "gated", inner = { e = "pressure" } }
"""


@pytest.mark.parametrize("basis", ["physical", "all"])
def test_a_part_outside_its_domain_counts_only_where_it_is_used(basis: Basis) -> None:
    # The pressure holds up to 100 degC; the first piece does without it.
    f = load_catalog([PARTS, GATED]).formulations
    k = Q_(np.array([-1.0, 0.0, 1.0, 1.0, -1.0]), "")
    t = Q_(np.array([150.0, 150.0, 150.0, 20.0, 20.0]), "degC")
    composed = f["gated_pressure"].evaluate(basis=basis, k=k, t=t)
    chain = compose(f["gated"], {"e": f["pressure"]}).evaluate(basis=basis, k=k, t=t)
    given = np.isnan(composed.magnitude).tolist()
    assert given == [False, False, True, False, False]
    np.testing.assert_array_equal(composed.magnitude, chain.magnitude)
    assert composed.magnitude[:2].tolist() == [0.0, 0.0]


def test_a_condition_without_a_value_gives_none() -> None:
    f = load_catalog([PARTS, GATED]).formulations["gated_pressure"]
    assert np.isnan(f.evaluate(k=Q_(np.nan, ""), t=Q_(20.0, "degC")).magnitude)
