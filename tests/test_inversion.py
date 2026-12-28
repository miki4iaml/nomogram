# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for :mod:`nomogram.inversion`: dew point by symbolic or numerical inversion."""

import math
import re
from typing import Any, Literal

import numpy as np
import pytest
import sympy

from nomogram.catalog import catalog, load_catalog
from nomogram.comparison import compose
from nomogram.inversion import InversionError, NumericalInverse, dew_point, invert
from nomogram.model import (
    Formulation,
    OutOfDomainError,
    RootWarning,
    ValidityWarning,
    Variable,
)
from nomogram.monotonicity import monotonicity
from nomogram.units import Q_

CATALOG = catalog()
FORMULATIONS = CATALOG.formulations
SATURATION = CATALOG.formulations_of("SaturationVapourPressureOverWater")
MAGNUS = (
    "sonntag1990_magnus",
    "alduchov_eskridge1996",
    "buck1981_magnus",
    "bolton1980",
)
NUMERICAL = (
    "iapws_sr1_86",
    "sonntag1990",
    "hyland_wexler1983",
    "goff_gratch1946",
    "goff1957",
)


@pytest.mark.parametrize("key", MAGNUS)
def test_magnus_forms_invert_to_the_classical_dew_point_formula(key: str) -> None:
    inverse = dew_point(FORMULATIONS[key])
    assert isinstance(inverse, Formulation)
    assert inverse.expression == "B*ln(e/C)/(A - ln(e/C))"
    assert inverse.derivation is not None
    assert inverse.derivation.method == "symbolic inversion"
    assert inverse.derivation.source == key
    assert inverse.output.kind == "DewPointTemperature"
    assert inverse.references == FORMULATIONS[key].references


@pytest.mark.parametrize("key", NUMERICAL)
def test_formulations_without_closed_form_invert_numerically(key: str) -> None:
    inverse = dew_point(FORMULATIONS[key])
    assert isinstance(inverse, NumericalInverse)
    assert inverse.derivation.method == "numerical inversion"


@pytest.mark.parametrize("formulation", SATURATION, ids=lambda f: f.key)
def test_round_trip_through_the_dew_point(formulation: Formulation) -> None:
    (temperature,) = formulation.inputs
    temperatures = Q_(np.array([0.5, 20.0, 40.0]), "degC")
    arguments: dict[str, Any] = {temperature.identifier: temperatures}
    vapour = formulation.evaluate(outside="ignore", **arguments).to("hPa")
    inverse = dew_point(formulation)
    back = inverse.evaluate(e=vapour, outside="ignore")
    assert back.to("degC").magnitude == pytest.approx([0.5, 20.0, 40.0], abs=1e-6)
    # And the other way, f(f^-1(e)) = e, between those values.
    grid = Q_(np.linspace(vapour.magnitude[0], vapour.magnitude[-1], 9), "hPa")
    arguments = {temperature.identifier: inverse.evaluate(e=grid, outside="ignore")}
    again = formulation.evaluate(outside="ignore", **arguments)
    assert again.to("hPa").magnitude == pytest.approx(grid.magnitude, rel=1e-9)


def test_a_quantity_equation_keeps_the_unit_of_its_temperature() -> None:
    # Clausius-Clapeyron with a constant latent heat: T in K, and no
    # 273.15 offset coefficient, which only a numerical value equation needs.
    source = FORMULATIONS[
        "bechtold2015_saturation_vapour_pressure_constant_latent_heat"
    ]
    inverse = dew_point(source)
    assert isinstance(inverse, Formulation)
    assert not inverse.fixed_units
    assert inverse.output.unit == "K"
    assert "T_celsius_zero" not in inverse.expression
    found = inverse.evaluate(e=Q_(6.112, "hPa"))
    assert found.to("K").magnitude == pytest.approx(273.16)


def test_iapws_inverse_reproduces_table_1_of_the_release() -> None:
    # 101325 Pa at 373.1243 K (IAPWS SR1-86(1992), Table 1).
    inverse = dew_point(FORMULATIONS["iapws_sr1_86"])
    result = inverse.evaluate(e=Q_(101325, "Pa")).to("K").magnitude
    assert result == pytest.approx(373.1243, abs=1e-4)


def test_buck_picks_the_right_branch_of_its_quadratic_solution() -> None:
    inverse = dew_point(FORMULATIONS["buck1981"])
    assert isinstance(inverse, Formulation)
    assert "sqrt(" in inverse.expression
    vapour = FORMULATIONS["buck1981"].evaluate(t=Q_(25, "degC"))
    assert inverse.evaluate(e=vapour).magnitude == pytest.approx(25.0, abs=1e-6)


#: The offset added when a result changes from K to degC or back.
T0 = sympy.Symbol("T_celsius_zero", real=True)


def test_kelvin_formulation_gets_an_explicit_celsius_offset() -> None:
    inverse = dew_point(FORMULATIONS["murray1967"])
    assert isinstance(inverse, Formulation)
    offset = next(c for c in inverse.coefficients if c.identifier == "T_celsius_zero")
    assert offset.value == 273.15
    assert "SI Brochure" in (offset.note or "")
    # t = T - T0.
    assert inverse.sympy_expression.coeff(T0) == -1


def test_validity_domain_is_carried_through_the_function() -> None:
    source = FORMULATIONS["alduchov_eskridge1996"]
    inverse = dew_point(source)
    assert isinstance(inverse, Formulation)
    low, high = inverse.domains[0].bounds["e"]
    ends = source.evaluate(t=Q_(np.array([-40.0, 50.0]), "degC")).magnitude
    assert (low, high) == pytest.approx(tuple(ends))
    assert "Carried by inversion" in (inverse.domains[0].criterion or "")
    assert math.isnan(inverse.evaluate(e=Q_(200, "hPa")).magnitude)


def test_scale_of_the_source_is_kept_and_undone() -> None:
    bolton = FORMULATIONS["bolton1980"]  # IPTS-68, inferred from the date
    inverse = dew_point(bolton)
    assert inverse.output.scale is bolton.inputs[0].scale
    numerical = dew_point(bolton, method="numerical")
    vapour = bolton.evaluate(t=Q_(20, "degC"))
    for candidate in (inverse, numerical):
        assert candidate.evaluate(e=vapour).magnitude == pytest.approx(20.0, abs=1e-6)
    # Without conversion, the IPTS-68 temperature comes out (0.005 K higher).
    raw = numerical.evaluate(e=vapour, scale="ignore").magnitude
    assert raw == pytest.approx(20.005, abs=1e-6)


def test_dew_point_from_temperature_and_relative_humidity() -> None:
    source = FORMULATIONS["alduchov_eskridge1996"]
    vapour = compose(
        FORMULATIONS["vapour_pressure_from_relative_humidity"], {"e_s": source}
    )
    dew = compose(dew_point(source), {"e": vapour})
    assert [v.identifier for v in dew.inputs] == ["RH", "t"]
    saturated = dew.evaluate(RH=Q_(100, "percent"), t=Q_(20, "degC"))
    assert saturated.magnitude == pytest.approx(20.0, abs=1e-9)
    half = dew.evaluate(RH=Q_(50, "percent"), t=Q_(20, "degC"))
    assert 9.2 < half.magnitude < 9.3


def test_numerical_inverse_outside_policies() -> None:
    inverse = dew_point(FORMULATIONS["iapws_sr1_86"])
    below = Q_(np.array([500.0, 2000.0]), "Pa")  # 500 Pa is below the triple point
    assert np.isnan(inverse.evaluate(e=below).magnitude[0])
    beyond = dew_point(FORMULATIONS["goff_gratch1946"], search=(200.0, 400.0))
    high = Q_(1100.0, "hPa")  # above 102 degC, outside the stated domain
    with pytest.raises(OutOfDomainError):
        beyond.evaluate(e=high, outside="raise")
    with pytest.warns(ValidityWarning):
        beyond.evaluate(e=high, outside="warn")
    assert not math.isnan(beyond.evaluate(e=high, outside="ignore").magnitude)
    assert math.isnan(beyond.evaluate(e=high).magnitude)
    with pytest.raises(TypeError, match="expected the input e"):
        inverse.evaluate(T=high)


DECREASING = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.down]
label = "Decreasing test formulation"
expression = "a - b * t"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 1000.0, b = 10.0 }

[[formulations.down.domains]]
bounds = {}

[[formulations.down.citations]]
reference = "src"

[[formulations.down.citations.domains]]
bounds = { t = [0.0, 50.0] }

[formulations.unsolvable]
label = "SymPy finds no algorithm"
expression = "exp(t) + t ** 2"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.unsolvable.citations]]
reference = "src"

[[formulations.unsolvable.citations.domains]]
bounds = { t = [0.5, 3.0] }

[formulations.square]
label = "Square, positive branch only"
expression = "t ** 2"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.square.citations]]
reference = "src"

[[formulations.square.citations.domains]]
bounds = { t = [-5.0, -1.0] }

[formulations.lambert]
label = "Needs the Lambert W function"
expression = "t * exp(t)"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.lambert.citations]]
reference = "src"

[[formulations.lambert.citations.domains]]
bounds = { t = [0.5, 3.0] }

[formulations.euler]
label = "Inverse holding Euler's number"
expression = "t * exp(-1)"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.euler.citations]]
reference = "src"

[[formulations.euler.citations.domains]]
bounds = { t = [0.5, 3.0] }

[formulations.offset_name]
label = "A coefficient named like the Celsius offset"
expression = "T_celsius_zero * T"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "T", kind = "ThermodynamicTemperature", unit = "K", description = "in" }]
coefficients = { T_celsius_zero = 2.0 }

[[formulations.offset_name.citations]]
reference = "src"

[[formulations.offset_name.citations.domains]]
bounds = { T = [250.0, 320.0] }

[formulations.cube]
label = "Increasing, its derivative zero at 0"
expression = "t ** 3"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.cube.citations]]
reference = "src"

[formulations.dependency]
label = "Increasing, (t - 1)^3 + 1 expanded: its derivative, bounded term by term, has both signs near 1"
expression = "t ** 3 - 3 * t ** 2 + 3 * t"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.dependency.citations]]
reference = "src"

[formulations.pole]
label = "Decreasing on either side of a pole"
expression = "1 / t"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.pole.citations]]
reference = "src"

[formulations.pole_off]
label = "Decreasing on either side of a pole between samples"
expression = "1 / (t - pi / 10)"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.pole_off.citations]]
reference = "src"

[formulations.root_of]
label = "Undefined below -1"
expression = "sqrt(t + 1)"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.root_of.citations]]
reference = "src"

[formulations.gap]
label = "No branch between 0 and 1"
expression = "piecewise((t, t < 0), (t + 1, t >= 1))"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.gap.citations]]
reference = "src"

[formulations.back_at_end]
label = "A step back at t = 1"
expression = "piecewise((t + 100, t < 1), (t, t >= 1))"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.back_at_end.citations]]
reference = "src"

[formulations.jump]
label = "A step forward at t = 1"
expression = "piecewise((t, t < 1), (t + 1, t >= 1))"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]

[[formulations.jump.citations]]
reference = "src"
"""
TESTS = load_catalog([DECREASING]).formulations
TEMPERATURE = Variable("t", "CelsiusTemperature", "DEG_C", "temperature")
PRESSURE = Variable("p", "VapourPressure", "PA", "pressure")


def test_decreasing_function_inverts_numerically() -> None:
    inverse = invert(
        TESTS["down"], "t", output=TEMPERATURE, input=PRESSURE, method="numerical"
    )
    assert inverse.evaluate(p=Q_(700.0, "Pa")).magnitude == pytest.approx(
        30.0, abs=1e-9
    )
    assert inverse.key == "down_inverse"
    assert inverse.label.startswith("Inverse of:")


def test_a_numerical_inverse_records_the_proof_of_its_monotonicity() -> None:
    inverse = dew_point(FORMULATIONS["goff_gratch1946"])
    assert isinstance(inverse, NumericalInverse)
    proof = inverse.monotonicity
    assert proof is not None
    assert (proof.status, proof.direction) == ("proven", "increasing")
    assert dict(proof.over) == {inverse.source.inputs[0].identifier: inverse.search}


def test_without_a_proof_monotonicity_is_found_on_samples() -> None:
    # The bounds of the derivative have both signs near 1: no proof.
    inverse = invert(
        TESTS["dependency"],
        "t",
        output=TEMPERATURE,
        input=PRESSURE,
        method="numerical",
        search=(-1.0, 4.0),
    )
    assert isinstance(inverse, NumericalInverse)
    assert inverse.monotonicity is not None
    assert inverse.monotonicity.status == "unproven"
    assert re.search(r"monotonic on \d+ samples", inverse.monotonicity.method)
    assert inverse.evaluate(p=Q_(9.0, "Pa")).magnitude == pytest.approx(3.0, abs=1e-9)


def test_no_numerical_inverse_where_samples_show_no_monotonicity() -> None:
    with pytest.raises(
        InversionError, match=r"not monotonic in t over .* on \d+ samples"
    ):
        invert(
            TESTS["pole_off"],
            "t",
            output=TEMPERATURE,
            input=PRESSURE,
            method="numerical",
            search=(-1.0, 1.0),
        )


@pytest.mark.parametrize(
    ("key", "search", "message"),
    [
        # Infinite at the sample t = 0.
        ("pole", (-1.0, 1.0), r"undefined at 1 of \d+ samples over"),
        ("gap", (-1.0, 2.0), r"undefined at \d+ of \d+ samples over"),
        ("root_of", (-2.0, 3.0), "undefined at an end of the search interval"),
        # The end t = 1 belongs to the second branch, 100 below.
        ("back_at_end", (0.0, 1.0), "steps back by 0.99 of its value at t = 1.0"),
    ],
)
def test_no_numerical_inverse_where_its_source_is_undefined_or_steps_back(
    key: str, search: tuple[float, float], message: str
) -> None:
    with pytest.raises(InversionError, match=message):
        invert(
            TESTS[key],
            "t",
            output=TEMPERATURE,
            input=PRESSURE,
            method="numerical",
            search=search,
        )


@pytest.mark.parametrize("search", [(1.0, 1.0), (2.0, 1.0), (0.0, math.inf)])
def test_a_search_interval_is_finite_and_increasing(
    search: tuple[float, float],
) -> None:
    # An empty or reversed interval is refused before any method is tried.
    with pytest.raises(InversionError, match="must be (finite and )?increasing"):
        invert(
            TESTS["down"],
            "t",
            output=TEMPERATURE,
            input=PRESSURE,
            method="numerical",
            search=search,
        )


def test_no_solution_in_a_gap_of_the_image() -> None:
    # The source jumps forward from 1 to 2 at t = 1: 1.5 has no solution.
    inverse = invert(
        TESTS["jump"],
        "t",
        output=TEMPERATURE,
        input=PRESSURE,
        method="numerical",
        search=(0.0, 2.0),
    )
    assert isinstance(inverse, NumericalInverse)
    assert inverse.monotonicity is not None
    assert inverse.monotonicity.status == "proven"
    with pytest.warns(RootWarning, match="1 within a gap of the image of jump"):
        found = inverse.evaluate(p=Q_([0.5, 1.5, 2.5], "Pa")).magnitude
    assert found[0] == pytest.approx(0.5, abs=1e-12)
    assert math.isnan(found[1])
    assert found[2] == pytest.approx(1.5, abs=1e-12)
    # A source of the catalog: the profile coefficient of Paulus (1989),
    # 0.06452 below Ri_b = -0.12 and 0.06496 above.
    paulus = FORMULATIONS["paulus1989_profile_coefficient"]
    ri_b, gamma = paulus.inputs[0], paulus.output
    coefficient = invert(
        paulus,
        "Ri_b",
        output=Variable("Ri_b", ri_b.kind, ri_b.unit, "Ri_b"),
        input=Variable("Gamma_e", gamma.kind, gamma.unit, "Gamma_e"),
        method="numerical",
        search=(-5.0, 0.0),
    )
    with pytest.warns(RootWarning, match="2 within a gap"):
        within = coefficient.evaluate(
            outside="ignore", Gamma_e=Q_([0.0647, 0.0649], "")
        )
    assert np.isnan(within.magnitude).all()
    # Beyond the image, NaN without a warning, as before.
    beyond = inverse.evaluate(p=Q_([5.0], "Pa")).magnitude
    assert math.isnan(beyond[0])


def test_dew_point_passes_step_back_on() -> None:
    with pytest.raises(InversionError, match="step_back must be positive or zero"):
        dew_point(FORMULATIONS["goff_gratch1946"], step_back=-1.0)


def test_a_numerical_inverse_built_directly_has_no_proof() -> None:
    checked = invert(
        TESTS["down"], "t", output=TEMPERATURE, input=PRESSURE, method="numerical"
    )
    assert isinstance(checked, NumericalInverse)
    direct = NumericalInverse(
        key="direct",
        label="direct",
        output=checked.output,
        input=checked.input,
        source=checked.source,
        search=checked.search,
        derivation=checked.derivation,
    )
    assert direct.monotonicity is None
    assert direct.evaluate(p=Q_(700.0, "Pa")).magnitude == pytest.approx(30.0, abs=1e-9)


SCALED = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[scales.t0]
label = "Reference temperature scale"
kinds = ["CelsiusTemperature"]

[scales.t1]
label = "Bounded temperature scale"
kinds = ["CelsiusTemperature"]
reference_scale = "t0"
unit = "DEG_C"
conversion = "x"
bounds = [-2.0, 30.0]

[scales.p0]
label = "Reference pressure scale"
kinds = ["VapourPressure"]

[scales.p1]
label = "Bounded pressure scale"
kinds = ["VapourPressure"]
reference_scale = "p0"
unit = "PA"
conversion = "x"
bounds = [0.0, 500.0]

[formulations.scaled]
label = "On bounded scales"
expression = "a * t"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out", scale = "p1", scale_basis = "inferred-from-numbers" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in", scale = "t1", scale_basis = "inferred-from-date" }]
coefficients = { a = 10.0 }
citations = [{ reference = "src", domains = [{ bounds = { t = [0.0, 40.0] } }] }]
"""


@pytest.mark.parametrize(
    ("pressures", "identifier"),
    [
        # 350 Pa gives 35 degC on the bounded scale: no reference value.
        ([200.0, 350.0], "t"),
        # 600 Pa is beyond the bounded pressure scale.
        ([200.0, 600.0], "p"),
    ],
)
def test_numerical_inverse_values_beyond_a_scale_conversion_follow_outside(
    pressures: list[float], identifier: str
) -> None:
    source = load_catalog([SCALED]).formulations["scaled"]
    inverse = invert(
        source, "t", output=TEMPERATURE, input=PRESSURE, method="numerical"
    )
    assert isinstance(inverse, NumericalInverse)
    p = Q_(np.array(pressures), "Pa")
    message = f"1 value\\(s\\) of {identifier} beyond the conversion of scale"
    default = inverse.evaluate(p=p).magnitude
    assert default[0] == pytest.approx(20.0)
    assert np.isnan(default[1])
    assert np.isnan(inverse.evaluate(p=p, outside="ignore").magnitude[1])
    with pytest.raises(OutOfDomainError, match=message):
        inverse.evaluate(p=p, outside="raise")
    with pytest.warns(ValidityWarning, match=message):
        inverse.evaluate(p=p, outside="warn")


@pytest.mark.parametrize(
    "option", [{"scale": "Convert"}, {"outside": "nans"}, {"basis": "stat"}]
)
def test_numerical_inverse_refuses_a_misspelt_option(option: dict[str, str]) -> None:
    inverse = dew_point(FORMULATIONS["iapws_sr1_86"])
    name = next(iter(option))
    with pytest.raises(ValueError, match=f"{name}: expected one of"):
        inverse.evaluate(e=Q_(2000.0, "Pa"), **option)  # type: ignore[arg-type]


@pytest.mark.parametrize("key", ["square", "lambert", "unsolvable"])
def test_no_usable_closed_form_falls_back_or_refuses(
    key: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    # What SymPy answers is refused too, where it is asked.
    monkeypatch.setattr("nomogram.inversion._mixes", lambda *_: False)
    # x ** 2 on negative x: the solution found is the positive branch;
    # t * exp(t): the closed form needs a function outside the syntax.
    with pytest.raises(InversionError, match="no closed form"):
        invert(TESTS[key], "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")
    fallback = invert(TESTS[key], "t", output=TEMPERATURE, input=PRESSURE)
    assert isinstance(fallback, NumericalInverse)


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        (
            {"formulation": "mass_concentration_ideal_gas"},
            "only formulations of one input",
        ),
        ({"solve_for": "T"}, "has no input 'T'"),
        ({"input_unit": "PA"}, "must keep the unit"),
        ({"output_unit": "HectoPA"}, "HectoPA does not apply to DewPointTemperature"),
        ({"output_unit": "DEG_F"}, "cannot express a result solved in DEG_C in DEG_F"),
        (
            {"output_kind": "TemperatureDifference", "output_unit": "K"},
            "temperature differences",
        ),
    ],
)
def test_invalid_inversions_are_refused(kwargs: dict[str, str], message: str) -> None:
    formulation = FORMULATIONS[kwargs.get("formulation", "sonntag1990_magnus")]
    output = Variable(
        "t_d",
        kwargs.get("output_kind", "DewPointTemperature"),
        kwargs.get("output_unit", "DEG_C"),
        "x",
    )
    vapour = Variable("e", "VapourPressure", kwargs.get("input_unit", "HectoPA"), "e")
    with pytest.raises(InversionError, match=message):
        invert(formulation, kwargs.get("solve_for", "t"), output=output, input=vapour)


def test_a_dew_point_may_be_solved_in_kelvins() -> None:
    # The same point as in degC: the closed form adds T0 = 273.15 K.
    formulation = FORMULATIONS["sonntag1990_magnus"]
    output = Variable("t_d", "DewPointTemperature", "K", "x")
    vapour = Variable("e", "VapourPressure", "HectoPA", "e")
    in_kelvins = invert(formulation, "t", output=output, input=vapour)
    assert isinstance(in_kelvins, Formulation)
    # T = t + T0.
    assert in_kelvins.sympy_expression.coeff(T0) == 1
    offset = next(
        c for c in in_kelvins.coefficients if c.identifier == "T_celsius_zero"
    )
    assert offset.value == 273.15
    e = Q_([6.112, 12.27, 23.37], "hPa")
    expected = dew_point(formulation).evaluate(e=e).to("degC").magnitude
    assert in_kelvins.evaluate(e=e).to("degC").magnitude == pytest.approx(expected)


def test_a_closed_form_may_hold_eulers_number() -> None:
    # t = e p: SymPy prints E, which the syntax writes exp(1).
    inverse = invert(TESTS["euler"], "t", output=TEMPERATURE, input=PRESSURE)
    assert isinstance(inverse, Formulation)
    assert inverse.evaluate(p=Q_(1.0, "Pa")).magnitude == pytest.approx(math.e)


def test_the_celsius_offset_takes_a_name_free_in_the_formulation() -> None:
    inverse = invert(TESTS["offset_name"], "T", output=TEMPERATURE, input=PRESSURE)
    assert isinstance(inverse, Formulation)
    offset = next(c for c in inverse.coefficients if c.value == 273.15)
    assert offset.identifier == "T_celsius_zero_"
    # p = 2 T: 600 Pa is 300 K.
    assert inverse.evaluate(p=Q_(600.0, "Pa")).magnitude == pytest.approx(26.85)


def test_a_solver_recursing_without_end_falls_back_to_the_numerical_inverse(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def recursing(*_args: Any, **_kwargs: Any) -> Any:
        raise RecursionError

    monkeypatch.setattr(sympy, "solve", recursing)
    with pytest.raises(InversionError, match="no closed form"):
        invert(
            TESTS["down"], "t", output=TEMPERATURE, input=PRESSURE, method="symbolic"
        )
    fallback = invert(TESTS["down"], "t", output=TEMPERATURE, input=PRESSURE)
    assert isinstance(fallback, NumericalInverse)


@pytest.mark.parametrize(
    ("key", "unit", "search"),
    [
        # A quartic in the cube root of 1 + zeta, whose radicals SymPy
        # simplified without end.
        ("grachev2007_gradient_function_momentum_stable", "", (0.0, 10.0)),
        # T outside of the exponent and inside: SymPy searched without end.
        ("iso2533_thermal_conductivity", "K", (200.0, 350.0)),
    ],
)
def test_no_closed_form_is_sought_without_end(
    key: str, unit: str, search: tuple[float, float], monkeypatch: pytest.MonkeyPatch
) -> None:
    solve = sympy.solve

    def bounded(*args: Any, **options: Any) -> Any:
        # A failure, rather than a test that never ends.
        assert key.startswith("grachev")
        assert options["quartics"] is False
        return solve(*args, **options)

    monkeypatch.setattr(sympy, "solve", bounded)
    source = FORMULATIONS[key]
    (x,) = source.inputs
    inverse = invert(source, x.identifier, output=x, input=source.output, search=search)
    assert isinstance(inverse, NumericalInverse)
    values = np.linspace(*search, 7)[1:-1]
    arguments: dict[str, Any] = {x.identifier: Q_(values, unit)}
    images: dict[str, Any] = {
        source.output.identifier: source.evaluate(outside="ignore", **arguments)
    }
    back = inverse.evaluate(outside="ignore", **images)
    assert back.magnitude == pytest.approx(values, rel=1e-9)


@pytest.mark.parametrize(
    ("expression", "mixes"),
    [
        ("x*exp(x)", True),
        ("x**1.5/(x + b*10**(-c/x))", True),
        ("sqrt(x + ln(x))", True),
        ("C*exp(A*x/(B + x))", False),
        ("a + b*ln(x) + c*ln(x)**2", False),
        ("a*x*(1 + x)**(1/3)/(1 + b*x)", False),
        ("x*exp(a)", False),
    ],
)
def test_an_unknown_under_a_function_and_outside(expression: str, mixes: bool) -> None:
    from nomogram.expression import parse_expression
    from nomogram.inversion import _mixes

    parsed = parse_expression(expression, ("x", "a", "b", "c", "A", "B", "C"))
    assert _mixes(parsed, sympy.Symbol("x", real=True)) is mixes


@pytest.mark.parametrize(
    "expression",
    [
        "t*exp(-b*ln(t)**2)",
        "exp(-ln(t/400)**2/(2*b))/t",
        "t**4 + b*t**2",
        "t*sqrt(b + t**2)",
    ],
)
def test_a_closed_form_is_still_sought(expression: str) -> None:
    f = celsius(expression, "b = 0.05")
    (t,) = f.inputs
    found = invert(
        f, "t", output=t, input=f.output, method="symbolic", search=(5.0, 35.0)
    )
    assert isinstance(found, Formulation)


def test_forced_symbolic_without_closed_form_is_refused() -> None:
    with pytest.raises(InversionError, match="no closed form"):
        dew_point(FORMULATIONS["sonntag1990"], method="symbolic")


def test_numerical_inversion_needs_a_search_interval() -> None:
    output = Variable("T_d", "ThermodynamicTemperature", "K", "x")
    vapour = Variable("e", "VapourPressure", "HectoPA", "e")
    with pytest.raises(InversionError, match="give a search interval"):
        invert(
            FORMULATIONS["metpy171_saturation_vapour_pressure"],
            "T",
            output=output,
            input=vapour,
        )


def test_symbolic_inversion_into_kelvin() -> None:
    output = Variable("T_d", "ThermodynamicTemperature", "K", "Dew point, in kelvin")
    vapour = Variable("e", "VapourPressure", "HectoPA", "e")
    inverse = invert(
        FORMULATIONS["alduchov_eskridge1996"], "t", output=output, input=vapour
    )
    assert isinstance(inverse, Formulation)
    saturated = FORMULATIONS["alduchov_eskridge1996"].evaluate(t=Q_(20, "degC"))
    assert inverse.evaluate(e=saturated).magnitude == pytest.approx(293.15, abs=1e-9)


def test_numerical_inverse_composes() -> None:
    source = FORMULATIONS["iapws_sr1_86"]
    vapour = compose(
        FORMULATIONS["vapour_pressure_from_relative_humidity"], {"e_s": source}
    )
    dew = compose(dew_point(source), {"e": vapour})
    assert [v.identifier for v in dew.inputs] == ["RH", "T"]
    result = dew.evaluate(RH=Q_(100, "percent"), T=Q_(20, "degC"))
    assert result.magnitude == pytest.approx(20.0, abs=1e-6)


def test_its90_back_conversion_is_the_identity() -> None:
    its90 = CATALOG.scales["its90"]
    assert its90.to_reference([12.3]).tolist() == [12.3]


def test_only_domains_bounding_the_unknown_are_carried() -> None:
    # The interval of the solved input becomes that of the output, and its
    # image that of the new input.
    inverse = invert(TESTS["down"], "t", output=TEMPERATURE, input=PRESSURE)
    assert isinstance(inverse, Formulation)
    assert inverse.expression == "(a - p)/b"
    assert [dict(d.bounds) for d in inverse.domains] == [
        {"t": (0.0, 50.0), "p": (500.0, 1000.0)}
    ]


ICE = CATALOG.formulations_of("SaturationVapourPressureOverIce")
FROST_POINT = Variable("t_f", "CelsiusTemperature", "DEG_C", "Frost point temperature")


def _frost_point(formulation: Formulation) -> Formulation | NumericalInverse:
    temperature = formulation.inputs[0]
    search = (-100.0, 0.01) if temperature.unit == "DEG_C" else (173.15, 273.16)
    return invert(
        formulation,
        temperature.identifier,
        output=FROST_POINT,
        input=Variable("e", "VapourPressure", formulation.output.unit, "Vapour"),
        search=search,
    )


@pytest.mark.parametrize("formulation", ICE, ids=lambda f: f.key)
def test_round_trip_through_the_frost_point(formulation: Formulation) -> None:
    temperatures = Q_(np.array([-60.0, -30.0, -5.0]), "degC")
    arguments: dict[str, Any] = {formulation.inputs[0].identifier: temperatures}
    vapour = formulation.evaluate(outside="ignore", **arguments)
    back = _frost_point(formulation).evaluate(e=vapour, outside="ignore")
    assert back.to("degC").magnitude == pytest.approx([-60.0, -30.0, -5.0], abs=1e-6)


def test_iapws_frost_point_reproduces_table_3_of_the_release() -> None:
    # 8.94735e-6 MPa at 230 K (IAPWS R14-08(2011), Table 3).
    inverse = _frost_point(FORMULATIONS["iapws_r14_08_sublimation"])
    assert isinstance(inverse, NumericalInverse)
    result = inverse.evaluate(e=Q_(8.94735, "Pa")).to("K").magnitude
    assert result == pytest.approx(230.0, abs=1e-5)


def test_frost_point_lies_above_the_dew_point() -> None:
    # For the same vapour pressure, ice saturates at a higher temperature.
    vapour = Q_(np.array([0.5, 2.0, 5.0]), "hPa")
    frost = _frost_point(FORMULATIONS["iapws_r14_08_sublimation"])
    dew = dew_point(FORMULATIONS["sonntag1990"], method="numerical")
    t_f = frost.evaluate(e=vapour.to("Pa")).to("degC").magnitude
    t_d = dew.evaluate(e=vapour, outside="ignore").to("degC").magnitude
    assert (t_f > t_d).all()


def test_no_closed_form_where_the_images_of_branches_overlap() -> None:
    # Each branch is monotonic, the first increasing, the second
    # decreasing: their images (-inf, 1) and (-inf, 2] overlap.
    source = load_catalog(
        [
            DECREASING.replace("[formulations.jump]", "[formulations.overlap]")
            .replace("(t + 1, t >= 1)", "(3 - t, t >= 1)")
            .replace("formulations.jump.citations", "formulations.overlap.citations")
        ]
    ).formulations["overlap"]
    with pytest.raises(InversionError, match="no closed form"):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


def test_the_direction_of_a_branch() -> None:
    from nomogram.inversion import _branch_direction

    inside = np.linspace(-1.0, 1.0, 9)
    # Proven, though its derivative vanishes at 0.
    cube = TESTS["cube"]
    assert _branch_direction(cube, "t", -1.0, 1.0, inside, lambda x: x**3) == (1, "")
    # Unproven, its derivative bounded term by term having both signs near
    # 1: the samples decide.
    dependency = TESTS["dependency"]
    assert monotonicity(dependency, "t", (0.0, 2.0)).status == "unproven"
    found = _branch_direction(
        dependency, "t", 0.0, 2.0, inside + 1.0, lambda x: (x - 1) ** 3 + 1
    )
    assert found == (1, "")
    # Refuted: a step back at t = 1.
    back = TESTS["back_at_end"]
    direction, why = _branch_direction(back, "t", 0.0, 2.0, inside, lambda x: x)
    assert direction is None
    assert why.startswith("not monotonic in t over [0.0, 2.0] (refuted: ")
    # No interval to prove over: the samples alone.
    assert _branch_direction(cube, "t", 1.0, 1.0, inside, lambda x: -x) == (-1, "")
    direction, why = _branch_direction(cube, "t", 1.0, 1.0, inside, lambda x: x**2)
    assert direction is None
    assert why == "not strictly monotonic in t on 9 samples over [-1.0, 1.0]"


def test_a_domain_open_on_one_side_is_carried_as_it_is() -> None:
    # The loader takes finite bounds on an input; a domain built otherwise
    # may leave one end open, which has no image to carry.
    from types import MappingProxyType

    from nomogram.inversion import _carried_domains
    from nomogram.model import DomainBasis, ValidityDomain

    domain = ValidityDomain(
        DomainBasis.STATED,
        MappingProxyType({"t": (0.0, math.inf), "p": (1.0, 8.0)}),
        "stated",
        None,
    )
    (carried,) = _carried_domains(
        (domain,),
        TESTS["cube"],
        "p",
        "t",
        lambda x: x**3,
        0.0,
        (-math.inf, math.inf),
    )
    assert dict(carried.bounds) == {"t": (0.0, math.inf), "p": (1.0, 8.0)}
    assert not carried.tolerance


DOME = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[references.other]
authors = "Other, O."
title = "Another title"
status = "verified"

[formulations.d]
label = "Quadratic dome"
expression = "r0 * (1 - a / 2 * (t - tm) ** 2)"
fixed_units = true
output = {{ identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }}
inputs = [{{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }}]
coefficients = {{ r0 = 999.98, a = 1.6509e-5, tm = {top!r} }}
{domains}"""


def dome(
    top: float,
    *bounds: str,
    other: tuple[str, ...] = (),
    physical: tuple[str, ...] = (),
) -> Formulation:
    """A quadratic dome highest at ``top`` degC (at 3.98, the density of
    fresh water, Mironov 2008, equation 20): with these stated domains in a
    first citation, those of ``other`` in a second, and these physical
    domains."""

    def tables(name: str, items: tuple[str, ...]) -> str:
        return "".join(f"\n[[{name}]]\nbounds = {{ t = {b} }}\n" for b in items)

    domains = tables("formulations.d.domains", physical)
    for reference, items in (("src", bounds), ("other", other)):
        if reference == "src" or items:
            domains += f'\n[[formulations.d.citations]]\nreference = "{reference}"\n'
            domains += tables("formulations.d.citations.domains", items)
    return load_catalog([DOME.format(top=top, domains=domains)]).formulations["d"]


def refused_over(interval: str) -> str:
    """The message of a closed form refused over an interval, as a pattern."""
    return (
        r"d: the closed form found for t is refused, d being not monotonic in "
        rf"t over {re.escape(interval)} \(refuted: "
    )


def test_a_closed_form_needs_a_monotonic_source() -> None:
    # SymPy solves the dome, but below its top each value has two
    # solutions over the stated domain: no closed form, and the numerical
    # inverse refuses the source too.
    source = dome(3.98, "[0.0, 30.0]")
    with pytest.raises(InversionError, match=refused_over("[0.0, 30.0]")):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")
    with pytest.raises(
        InversionError, match=r"d is not monotonic in t over .*changes sign"
    ):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE)
    # Stated above its top, where it decreases: the closed form stays.
    warm = invert(dome(3.98, "[5.0, 30.0]"), "t", output=TEMPERATURE, input=PRESSURE)
    assert isinstance(warm, Formulation)
    target = Q_(999.98 * (1 - 1.6509e-5 / 2 * 36), "Pa")
    assert float(warm.evaluate(p=target).magnitude) == pytest.approx(9.98)


@pytest.mark.parametrize(
    ("top", "bounds", "other", "physical", "search", "interval"),
    [
        # A domain open on one side: checked as far as the ordinary values
        # beyond its end, or as the search interval.
        (3.98, ("[0.0, inf]",), (), (), None, "[0.0, 35.0]"),
        (900.0, ("[0.0, inf]",), (), (), (0.0, 1000.0), "[0.0, 1000.0]"),
        # Two citations: the closed form carries both, checked over their union.
        (3.98, ("[5.0, 30.0]",), ("[0.0, 30.0]",), (), None, "[0.0, 30.0]"),
        # A physical domain alone.
        (3.98, (), (), ("[0.0, 30.0]",), None, "[0.0, 30.0]"),
        # No domain: over the ordinary values, which the search interval
        # widens, never narrows; and so an open end.
        (3.98, (), (), (), (0.0, 30.0), "[0.0, 35.0]"),
        (3.98, (), (), (), (0.0, math.inf), "[0.0, 35.0]"),
        (32.0, ("[0.0, inf]",), (), (), (0.0, 10.0), "[0.0, 35.0]"),
    ],
)
def test_where_a_closed_form_is_checked(
    top: float,
    bounds: tuple[str, ...],
    other: tuple[str, ...],
    physical: tuple[str, ...],
    search: tuple[float, float] | None,
    interval: str,
) -> None:
    source = dome(top, *bounds, other=other, physical=physical)
    with pytest.raises(InversionError, match=refused_over(interval)):
        invert(
            source,
            "t",
            output=TEMPERATURE,
            input=PRESSURE,
            method="symbolic",
            search=search,
        )


def test_a_closed_form_checked_over_the_ordinary_values() -> None:
    # No domain and no search: over the ordinary values, from 5 to 35
    # degC, all above the top; and so with a search interval open above.
    for search in (None, (0.0, math.inf)):
        found = invert(
            dome(-10.0), "t", output=TEMPERATURE, input=PRESSURE, search=search
        )
        assert isinstance(found, Formulation)
    assert isinstance(
        invert(dome(3.98), "t", output=TEMPERATURE, input=PRESSURE), Formulation
    )


def test_the_domains_of_one_citation_apply_together() -> None:
    # From 5 degC, above the top: the closed form stays.
    warm = dome(3.98, "[0.0, 30.0]", "[5.0, 30.0]")
    assert isinstance(
        invert(warm, "t", output=TEMPERATURE, input=PRESSURE), Formulation
    )


def test_the_solution_is_picked_where_the_closed_form_is_checked() -> None:
    # Above 100 degC, far from the ordinary values: the solution is picked
    # there, the branch above the top.
    hot = dome(50.0, "[100.0, inf]")
    found = invert(hot, "t", output=TEMPERATURE, input=PRESSURE)
    assert isinstance(found, Formulation)
    target = hot.evaluate(t=Q_(120.0, "degC"))
    assert float(found.evaluate(p=target).magnitude) == pytest.approx(120.0)


@pytest.mark.parametrize("method", ["auto", "symbolic", "numerical"])
@pytest.mark.parametrize(
    ("bounds", "physical", "which"),
    [
        # A stated domain and a physical one that do not meet, and two
        # domains of one citation that do not.
        pytest.param(
            ("[-10.0, 20.0]",),
            ("[30.0, inf]",),
            "no value of it",
            id="stated and physical",
        ),
        pytest.param(
            ("[0.0, 10.0]", "[20.0, 30.0]"), (), "no value of it", id="one citation"
        ),
        # A stated domain and a physical one that meet at one value.
        pytest.param(
            ("[20.0, 30.0]",), ("[30.0, inf]",), "only t = 30.0", id="one value"
        ),
    ],
)
def test_no_closed_form_where_the_domains_admit_no_value(
    bounds: tuple[str, ...],
    physical: tuple[str, ...],
    which: str,
    method: Literal["auto", "symbolic", "numerical"],
) -> None:
    # Nor a numerical inverse without a search interval, the domains being
    # all it would search.
    empty = dome(3.98, *bounds, physical=physical)
    none = "no closed form" if method == "symbolic" else "no inverse"
    why = f"d: {none} for t: the validity domains of d admit {which}"
    with pytest.raises(InversionError, match=f"^{re.escape(why)}$"):
        invert(empty, "t", output=TEMPERATURE, input=PRESSURE, method=method)
    if method == "auto":
        # Given one, it searches there.
        found = invert(
            empty, "t", output=TEMPERATURE, input=PRESSURE, search=(5.0, 30.0)
        )
        assert isinstance(found, NumericalInverse)


def one_input(
    expression: str,
    *citations: str,
    unit: str = "UNITLESS",
    kind: str = "DimensionlessRatio",
    out: str = "DimensionlessRatio",
) -> Formulation:
    """y = expression in t, with a citation for each table of domains."""
    text = f"""
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.f]
label = "f"
expression = "{expression}"
fixed_units = true
output = {{ identifier = "y", kind = "{out}", unit = "UNITLESS", description = "y" }}
inputs = [{{ identifier = "t", kind = "{kind}", unit = "{unit}", description = "t" }}]
"""
    for table in citations or ("",):
        text += '\n[[formulations.f.citations]]\nreference = "src"\n'
        if citations.index(table) if table else 0:
            text += f'equation = "{citations.index(table) + 1}"\n'
        if table:
            text += f'[[formulations.f.citations.domains]]\n{table}\ncriterion = "c"\n'
    return load_catalog([text]).formulations["f"]


def inverse(f: Formulation, **options: Any) -> Formulation | NumericalInverse:
    return invert(f, "t", output=f.inputs[0], input=f.output, **options)


def test_the_default_search_joins_the_domains_of_the_citations() -> None:
    # Each source holds on its own interval: a value one of them admits.
    f = one_input(
        "t + exp(t)", "bounds = { t = [0.0, 2.0] }", "bounds = { t = [1.0, 4.0] }"
    )
    found = inverse(f)
    assert isinstance(found, NumericalInverse)
    assert found.search == (0.0, 4.0)
    for t in (0.5, 3.5):
        y = f.evaluate(t=Q_(t, ""))
        assert found.evaluate(y=y).magnitude == pytest.approx(t, rel=1e-12)


@pytest.mark.parametrize(
    "tables",
    [
        # The image of a bound on t is no bound on y that a source states.
        ("bounds = { t = [0.0, 1.0] }", "bounds = { y = [1.0, 20.0] }"),
        # A value admitted where one citation leaves t open has no image to
        # stand in.
        ("bounds = { t = [0.0, inf] }", "bounds = { t = [-5.0, 1.0] }"),
        ("bounds = { t = [-inf, -2.0], y = [-8.0, 9.0] }", "bounds = { t = [0, 3] }"),
        # Each has an image: carried, as from one citation.
        ("bounds = { t = [0.0, 1.0] }", "bounds = { t = [3.0, 4.0] }"),
        ("bounds = { t = [0.0, 3.0], y = [1.0, 20.0] }",),
        # A relative bound on y holds for its own citation only.
        ("bounds = { t = [0.0, 1.0] }", 'at_most = { y = "t" }'),
    ],
)
def test_an_inverse_admits_what_the_citations_admit(tables: tuple[str, ...]) -> None:
    f = one_input("2 * t", *tables)
    t = np.linspace(-6.0, 12.0, 73)
    y = 2 * t
    outside = f.outside_mask({"t": t, "y": y})
    assert outside.any()
    assert not outside.all()
    expected = np.where(outside, np.nan, t)
    found = inverse(f, search=(-6.0, 12.0))
    relative = "at_most" in "".join(tables)
    assert isinstance(found, NumericalInverse if relative else Formulation)
    np.testing.assert_allclose(found.evaluate(y=Q_(y, "")).magnitude, expected)


@pytest.mark.parametrize(
    ("expression", "tables", "beyond"),
    [
        ("1 - sqrt(t)", ("t = [0.0, 4.0]", "t = [1.0, inf]"), (3.0,)),
        ("sqrt(t)", ("t = [0.0, 4.0]", "t = [1.0, inf]"), (-1.0,)),
        ("sqrt(t)", ("t = [0.0, inf]",), (-1.0,)),
        ("sqrt(t)", ("t = [0.0, 4.0]", "y = [-5.0, 5.0]"), (-1.0, 3.0)),
        ("sqrt(t)", ("t = [0.0, inf]", "y = [-5.0, 1.8]"), (-1.0, 1.9)),
    ],
)
def test_a_closed_form_has_no_value_beyond_the_range_of_its_source(
    expression: str, tables: tuple[str, ...], beyond: tuple[float, ...]
) -> None:
    f = one_input(expression, *(f"bounds = {{ {table} }}" for table in tables))
    found = inverse(f, method="symbolic")
    inside = f.evaluate(t=Q_(2.25, ""))
    assert found.evaluate(y=inside).magnitude == pytest.approx(2.25)
    assert np.isnan(found.evaluate(y=Q_(np.array(beyond), "")).magnitude).all()


def test_a_pole_at_an_end_leaves_the_image_open_there() -> None:
    # 1 / (1 - t) comes to 1 from above: -inf, where floats give +inf at 1.
    tables = ("bounds = { t = [1.0, 3.0] }", "bounds = { t = [2.0, inf] }")
    f = one_input("1 / (1 - t)", *tables)
    found = inverse(f, method="symbolic")
    t = Q_(np.array([1.001, 1.5, 2.5, 50.0]), "")
    np.testing.assert_allclose(found.evaluate(y=f.evaluate(t=t)).magnitude, t.magnitude)
    assert np.isnan(found.evaluate(y=Q_(1.0, "")).magnitude)


def test_a_relative_bound_among_citations_is_said_to_refuse_the_closed_form() -> None:
    f = one_input("2 * t", "bounds = { t = [0.0, 1.0] }", 'at_most = { y = "t" }')
    with pytest.raises(InversionError, match="bounds y relative to t"):
        inverse(f, method="symbolic")


@pytest.mark.parametrize("other", ["[6.0, 9.0]", "[6.0, inf]"])
def test_a_tolerance_is_kept_at_one_end_without_a_value_at_the_other(
    other: str,
) -> None:
    # The square root has no value at -0.1.
    first = "bounds = { t = [0.0, 4.0] }\ntolerance = { t = 0.1 }"
    f = one_input("sqrt(t)", first, f"bounds = {{ t = {other} }}")
    back = inverse(f, method="symbolic").evaluate(y=Q_([2.02, 2.03, -1.0], ""))
    np.testing.assert_allclose(back.magnitude, [4.0804, np.nan, np.nan])


def composed(part: str, whole: str = "", bind: str = "") -> Formulation:
    """y = g(u(t)), u = 2 t with the domains ``part``, y with ``whole``;
    ``bind`` renames t."""

    def table(key: str, body: str) -> str:
        head = f"[[formulations.{key}.citations"
        return f'\n{head}]]\nreference = "src"\n' + (
            f'{head}.domains]]\n{body}\ncriterion = "c"\n' if body else ""
        )

    def variable(name: str) -> str:
        return (
            f'{{ identifier = "{name}", kind = "DimensionlessRatio", '
            f'unit = "UNITLESS", description = "{name}" }}'
        )

    text = f"""
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.u]
label = "u"
expression = "2 * t"
fixed_units = true
output = {variable("u")}
inputs = [{variable("t")}]
{table("u", part)}
[formulations.g]
label = "g"
expression = "u + 1"
fixed_units = true
output = {variable("y")}
inputs = [{variable("u")}]

[formulations.f]
label = "f"
composition = {{ outer = "g", inner = {{ u = "u" }}{bind} }}
{table("f", whole)}
"""
    return load_catalog([text]).formulations["f"]


@pytest.mark.parametrize(
    ("part", "whole", "kind"),
    [
        ("bounds = { t = [0.0, 1.0] }", "", NumericalInverse),
        # A domain stated for the composition replaces that of its part.
        (
            "bounds = { t = [0.0, 1.0] }",
            "bounds = { t = [-2.0, 3.0] }",
            Formulation,
        ),
        ("", "", Formulation),
    ],
)
def test_an_inverse_keeps_the_domains_of_the_parts(
    part: str, whole: str, kind: type
) -> None:
    f = composed(part, whole)
    found = inverse(f)
    assert isinstance(found, kind)
    t = np.linspace(-4.0, 4.0, 33)
    y = 2 * t + 1
    expected = np.where(f.outside_mask({"t": t, "y": y}), np.nan, t)
    np.testing.assert_allclose(
        found.evaluate(y=Q_(y, "")).magnitude, expected, atol=1e-12
    )


def test_the_domains_of_a_part_bound_the_search_under_the_name_given() -> None:
    f = composed("bounds = { t = [0.0, 1.0] }", bind=', bind = { t = "v" }')
    found = invert(f, "v", output=f.inputs[0], input=f.output)
    assert isinstance(found, NumericalInverse)
    assert found.search == (0.0, 1.0)


def test_a_closed_form_that_would_leave_out_the_domains_of_a_part_is_refused() -> None:
    with pytest.raises(InversionError, match="leave out the domains of u, which f"):
        inverse(composed("bounds = { t = [0.0, 1.0] }"), method="symbolic")


def test_the_richardson_number_of_dyer_and_hicks_inverts_within_its_parts() -> None:
    f = catalog().formulations["dyer_hicks1970_richardson_number_unstable"]
    found = invert(f, "zeta", output=f.inputs[0], input=f.output)
    assert isinstance(found, NumericalInverse)
    assert found.search == (-1.0, 0.0)
    back = found.evaluate(Ri=Q_([-3.0, -0.5, -0.005, 0.5], "")).magnitude
    np.testing.assert_allclose(back, [np.nan, -0.5, -0.005, np.nan])


def test_the_regime_of_a_branch_keeps_its_closed_form() -> None:
    # Each branch holds for its regime, which is its condition too.
    f = catalog().formulations["fairall1978_gradient_function_heat"]
    assert all(b.formulation.domains for b in f.branches)
    found = invert(f, "zeta", output=f.inputs[0], input=f.output)
    assert isinstance(found, Formulation)
    zeta = np.array([-2.0, -0.1, 0.1, 2.0])
    given = {f.output.identifier: f.evaluate(zeta=Q_(zeta, ""))}
    np.testing.assert_allclose(found.evaluate(**given).magnitude, zeta)


def test_the_image_of_a_bound_is_carried_where_it_says_what_the_source_says() -> None:
    def on_y(*tables: str) -> list[Any]:
        found = inverse(one_input("2 * t", *tables))
        assert isinstance(found, Formulation)
        return [d.bounds.get("y") for c in found.citations for d in c.domains]

    first = "bounds = { t = [0.0, 1.0] }"
    assert on_y(first, "bounds = { t = [3.0, 4.0] }") == [(0.0, 2.0), (6.0, 8.0)]
    assert on_y(first, "bounds = { y = [1.0, 9.0] }") == [
        None,
        (1.0, 9.0),
        (0.0, 2.0),
    ]
    assert on_y(first, "bounds = { t = [3.0, inf] }") == [
        None,
        (0.0, math.inf),
        None,
        (0.0, math.inf),
    ]


def test_the_fit_of_schumann_inverts_within_the_bounds_of_its_output() -> None:
    f = catalog().formulations["schumann1996_maximum_threshold_temperature_fit"]
    found = invert(f, "G", output=f.inputs[0], input=f.output)
    slopes = Q_(np.array([0.24, 0.25, 22.7, 23.0]), "Pa/K")
    temperatures = f.evaluate(G=slopes, outside="ignore")
    back = found.evaluate(T_LM=temperatures).to("Pa/K").magnitude
    assert np.isnan(f.evaluate(G=slopes).magnitude).tolist() == [1, 0, 0, 1]
    assert np.isnan(back).tolist() == [1, 0, 0, 1]


@pytest.mark.parametrize(
    ("key", "search", "value"),
    [
        ("goff1957_ice", (173.15, 273.16), Q_(175.0, "K")),
        ("wmo2008_ice", (-65.0, 0.01), Q_(0.005, "degC")),
    ],
)
def test_the_inverses_over_ice_hold_over_every_domain_stated(
    key: str, search: tuple[float, float], value: Any
) -> None:
    f = catalog().formulations[key]
    (x,) = f.inputs
    found = invert(f, x.identifier, output=x, input=f.output, method="numerical")
    assert isinstance(found, NumericalInverse)
    assert found.search == pytest.approx(search)
    back = found.evaluate(**{f.output.identifier: f.evaluate(**{x.identifier: value})})
    assert back.to("K").magnitude == pytest.approx(value.to("K").magnitude, abs=1e-9)


def test_the_temperature_of_the_standard_atmosphere_has_no_inverse() -> None:
    f = catalog().formulations["iso2533_temperature"]
    options: dict[str, Any] = {"output": f.inputs[0], "input": f.output}
    with pytest.raises(InversionError, match=r"not monotonic in H over \[-5.0, 80.0\]"):
        invert(f, "H", **options)
    found = invert(f, "H", **options, search=(-2.0, 11.0))
    assert found.evaluate(T=Q_(268.65, "K")).to("km").magnitude == pytest.approx(3.0)


@pytest.mark.parametrize("domain", ["[900.0, 1000.0]", "[900.0, inf]"])
def test_a_domain_on_the_output_says_where_a_closed_form_is_checked(
    domain: str,
) -> None:
    from nomogram.inversion import _admitted

    # 975 comes from 75 and from 85, far from the ordinary values 5 to 35.
    hump = one_input("1000 - (t - 80)**2", f"bounds = {{ y = {domain} }}")
    assert _admitted(hump, "t") == pytest.approx((70.0, 90.0), rel=1e-12)
    with pytest.raises(InversionError, match="no closed form"):
        inverse(hump, method="symbolic")
    with pytest.raises(InversionError, match="give a search interval.*no closed form"):
        inverse(hump)
    # On one side of the top, one solution.
    half = one_input(
        "1000 - (t - 80)**2", f"bounds = {{ y = {domain}, t = [80.0, inf] }}"
    )
    found = inverse(half)
    assert isinstance(found, Formulation)
    assert found.evaluate(y=Q_(975.0, "")).magnitude == pytest.approx(85.0)


def test_an_image_passed_over_between_two_samples_is_still_found() -> None:
    from nomogram.inversion import _admitted

    # The output crosses the narrow domain within one cell of the grid.
    f = one_input("3 * t", "bounds = { y = [300.0, 300.003] }")
    assert _admitted(f, "t") == pytest.approx((100.0, 100.001), rel=1e-12)
    # No value reaches this one: the domains leave t open.
    never = one_input("exp(t)", "bounds = { y = [-2.0, -1.0] }")
    assert _admitted(never, "t") == (-math.inf, math.inf)


def test_a_fraction_is_checked_from_0_to_1() -> None:
    # 0.91 comes from 0.2 and from 0.8.
    f = one_input("1 - (t - 0.5)**2", kind="SpecificHumidity")
    with pytest.raises(InversionError, match="no closed form"):
        inverse(f, method="symbolic")
    # Off the middle, the picking of the solution no longer shows it: the
    # monotonicity does.
    f = one_input("1 - (t - 0.1)**2", kind="SpecificHumidity")
    with pytest.raises(InversionError, match=r"refused.*over \[0.0, 1.0\]"):
        inverse(f, method="symbolic")


def test_an_angle_in_radians_is_checked_on_ordinary_degrees() -> None:
    from nomogram.inversion import _admitted, _check_window

    f = one_input("2 * t", kind="PlaneAngle", unit="RAD")
    window = _check_window(_admitted(f, "t"), None, f.inputs[0])
    assert window == pytest.approx((math.radians(5), math.radians(35)))


@pytest.mark.parametrize("method", ["symbolic", "numerical"])
@pytest.mark.parametrize("expression", ["2 * t", "-2 * t"])
def test_an_inverse_admits_the_tolerance_of_the_domain(
    expression: str, method: Literal["symbolic", "numerical"]
) -> None:
    f = one_input(
        expression, "bounds = { t = [0.0, 10.0] }\ntolerance = { t = [0.0, 0.5] }"
    )
    found = inverse(f, method=method)
    for t, admitted in ((10.2, True), (10.7, False), (-0.2, False)):
        y = f.evaluate(t=Q_(t, ""), outside="ignore")
        value = float(found.evaluate(y=y).magnitude)
        if admitted:
            assert value == pytest.approx(t, rel=1e-12)
        else:
            assert math.isnan(value)


def test_a_bound_on_the_output_and_an_image_each_keep_their_tolerance() -> None:
    # 0.6 is the image of -0.2, within the tolerance of t, but below 0.9.
    f = one_input(
        "2 * t + 1",
        "bounds = { t = [0.0, 4.0], y = [0.9, 20.0] }\n"
        "tolerance = { t = [0.25, 0.25] }",
    )
    for method in ("symbolic", "numerical"):
        found = inverse(f, method=method)
        assert math.isnan(found.evaluate(y=Q_(0.6, "")).magnitude)
        assert found.evaluate(y=Q_(0.94, "")).magnitude == pytest.approx(-0.03)
        assert found.evaluate(y=Q_(9.4, "")).magnitude == pytest.approx(4.2)


def test_the_image_of_a_domain_stops_at_the_bounds_of_the_kind() -> None:
    # A pole at a mass fraction of 1, inside the domain written.
    for expression, sign in (("t / (1 - t)", 1), ("t / (t - 1)", -1)):
        f = one_input(expression, "bounds = { t = [0.0, 1.2] }", kind="MassFraction")
        found = inverse(f, method="symbolic")
        value = found.evaluate(y=Q_(sign * 0.3 / 0.7, "")).magnitude
        assert value == pytest.approx(0.3)


@pytest.mark.parametrize(
    ("expression", "domain", "kind", "t"),
    [
        ("1 - (t / 647)**2", "[0.0, inf]", "ThermodynamicTemperature", 300.0),
        ("t**2", "[0.0, 90000.0]", "ThermodynamicTemperature", 250.0),
        ("t**2 + 1", "[0.0, 1e6]", "VapourPressure", 20.0),
    ],
)
def test_no_value_is_sought_below_the_bound_of_a_kind(
    expression: str, domain: str, kind: str, t: float
) -> None:
    # Negative kelvins or pressures would give a second solution.
    unit = "K" if kind == "ThermodynamicTemperature" else "PA"
    f = one_input(expression, f"bounds = {{ y = {domain} }}", kind=kind, unit=unit)
    found = inverse(f)
    assert isinstance(found, Formulation)
    pint_unit = "K" if unit == "K" else "Pa"
    y = f.evaluate(t=Q_(t, pint_unit))
    assert found.evaluate(y=y).to(pint_unit).magnitude == pytest.approx(t)


@pytest.mark.parametrize("low", [0.0, 0.1])
def test_a_pole_is_no_crossing_of_the_domain_on_the_output(low: float) -> None:
    from nomogram.inversion import _admitted

    # Magnus: a pole at -243.12 degC, beyond which the values fall from
    # infinity.
    f = one_input(
        "6.112 * exp(17.62 * t / (243.12 + t))",
        f"bounds = {{ y = [{low}, 100.0] }}",
        kind="CelsiusTemperature",
        unit="DEG_C",
    )
    assert _admitted(f, "t")[1] == pytest.approx(45.83, abs=0.01)
    if low:
        assert _admitted(f, "t")[0] == pytest.approx(-46.01, abs=0.01)
    found = inverse(f)
    assert isinstance(found, Formulation)
    assert found.evaluate(y=Q_(6.112, "")).to("degC").magnitude == pytest.approx(0.0)


def test_a_refusal_without_domain_says_where_the_form_was_checked() -> None:
    with pytest.raises(InversionError, match="checked on ordinary values"):
        inverse(one_input("(t - 6)**2"), method="symbolic")


OPEN_BRANCH = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.d]
label = "A dome below 0 degC, a decay above"
expression = "piecewise((r0 - (t + c) ** 2, t <= 0), (k * exp(-t), t > 0))"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { r0 = 1000.0, c = 25.0, k = 375.0 }

[[formulations.d.citations]]
reference = "src"
"""


def test_an_open_branch_is_checked_as_far_as_the_window_is_wide() -> None:
    # The branch below 0 degC rises to its top at -25 degC, 30 below the
    # junction as the ordinary values are wide: not strictly monotonic.
    source = load_catalog([OPEN_BRANCH]).formulations["d"]
    with pytest.raises(InversionError, match="no closed form found for t"):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


LOW_OPEN = "piecewise((r0 - (t + c) ** 2, t <= 0), (k * exp(-t), t > 0))"
HIGH_OPEN = "piecewise((k * exp(t), t <= 0), (r0 - (t - c) ** 2, t > 0))"


def open_branch(
    *stated: str, expression: str = LOW_OPEN, c: float = 25.0, r0: float = 1000.0
) -> Formulation:
    """The source of OPEN_BRANCH, or this expression, continuous at 0 degC,
    its top at c degC from 0, with these stated domains."""
    text = OPEN_BRANCH.replace(LOW_OPEN, expression).replace(
        "r0 = 1000.0, c = 25.0, k = 375.0", f"r0 = {r0!r}, c = {c!r}, k = {r0 - c**2!r}"
    )
    text += "".join(
        f"\n[[formulations.d.citations.domains]]\nbounds = {{ t = {b} }}\n"
        for b in stated
    )
    return load_catalog([text]).formulations["d"]


def test_an_open_branch_is_checked_only_where_the_domains_admit_values() -> None:
    # Stated from -10 degC: the branch below 0 degC is checked from there,
    # where it decreases, and not as far as its top at -25 degC.
    source = open_branch("[-10.0, 30.0]")
    found = invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")
    assert isinstance(found, Formulation)
    for t in (-5.0, 10.0):
        target = source.evaluate(t=Q_(t, "degC"))
        assert float(found.evaluate(p=target).magnitude) == pytest.approx(t)


@pytest.mark.parametrize(
    ("expression", "stated"),
    [
        pytest.param(LOW_OPEN, "[-10.0, 30.0]", id="low end"),
        pytest.param(HIGH_OPEN, "[-30.0, 10.0]", id="high end"),
    ],
)
def test_an_open_branch_is_checked_up_to_the_values_admitted(
    expression: str, stated: str
) -> None:
    # The top, 9.9 degC from the junction, lies 0.1 degC from the end the
    # domain sets: -10 and -9.8 degC (or 10 and 9.8) give the same value.
    source = open_branch(stated, expression=expression, c=9.9)
    with pytest.raises(InversionError, match="no closed form found for t"):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


def test_an_open_branch_is_checked_beyond_the_window_where_values_are_admitted() -> (
    None
):
    # Stated from -10 degC with no upper end: the branch above 0 degC is
    # checked as far as the window is wide beyond its junction, to 45 degC,
    # where its top at 40 degC lies, and not only to 35 degC.
    source = open_branch("[-10.0, inf]", expression=HIGH_OPEN, c=40.0, r0=2000.0)
    with pytest.raises(InversionError, match="no closed form found for t"):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


def test_a_branch_holding_no_value_admitted_is_checked_as_wide_as_the_window() -> None:
    # Stated from 2 degC: the branch below 0 degC holds none of it, and is
    # checked over 28 degC below its junction, where its top at -25 degC
    # lies; a top at -100 degC lies beyond, and the branch decreases there.
    source = open_branch("[2.0, 30.0]")
    with pytest.raises(InversionError, match="no closed form found for t"):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")
    source = open_branch("[2.0, 30.0]", c=100.0, r0=20000.0)
    found = invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")
    assert isinstance(found, Formulation)
    target = source.evaluate(t=Q_(10.0, "degC"))
    assert float(found.evaluate(p=target).magnitude) == pytest.approx(10.0)


def celsius(expression: str, coefficients: str, *stated: str) -> Formulation:
    """p in Pa by t in degC, from this expression, with these stated domains."""
    text = OPEN_BRANCH.replace(
        "piecewise((r0 - (t + c) ** 2, t <= 0), (k * exp(-t), t > 0))", expression
    ).replace("r0 = 1000.0, c = 25.0, k = 375.0", coefficients)
    text += "".join(
        f"\n[[formulations.d.citations.domains]]\nbounds = {{ t = {b} }}\n"
        for b in stated
    )
    return load_catalog([text]).formulations["d"]


def test_a_pole_next_to_the_values_admitted_refuses_the_closed_form() -> None:
    # A pole at -9.9 degC, 0.1 from the end the domain sets: no proof
    # concludes, and the samples lie inside the span; the end itself, on
    # the other side of the pole, shows it.
    coefficients = "A = 6.0, a = 0.05, b = 9.9"
    branch = "A * exp(a * t / (b + t))"
    source = celsius(
        f"piecewise(({branch}, t <= 0), (A * exp(t / 10), t > 0))",
        coefficients,
        "[-10.0, 30.0]",
    )
    with pytest.raises(InversionError, match="no closed form found for t"):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")
    # Without pieces, though one to one, it is not monotonic either.
    plain = celsius(branch, coefficients, "[-10.0, 30.0]")
    with pytest.raises(InversionError, match="not strictly monotonic in t on 149"):
        invert(plain, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


def test_a_corner_beyond_the_largest_float_does_not_hide_a_dip() -> None:
    # Above 0 degC, a dip at 0.05 degC, and values beyond the largest float
    # from 9.82 degC to 10, where the domain ends: the proof over the whole
    # branch spends its sub-boxes there; over the part next to the
    # junction, which the samples leave out, it refutes.
    c0, a, m = 41.4, 7.0, 0.05
    g0 = math.exp(c0 + a * m**2)
    source = celsius(
        "piecewise((g0 * exp(t / 10), t <= 0), (exp(c0 + a * (t - m) ** 2), t > 0))",
        f"c0 = {c0!r}, a = {a!r}, m = {m!r}, g0 = {g0!r}",
        "[-30.0, 10.0]",
    )
    with pytest.raises(InversionError, match="no closed form found for t"):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


@pytest.mark.parametrize(
    "expression",
    [
        # Branches in opposite directions: a step back at 0, seen from the
        # middle branch, or none (gaps at 0 and 10); the second is flat at
        # its end, where no proof concludes.
        "piecewise((t / k, t <= 0), (3 - t / k, 0 < t <= k), (4 + t, t > k))",
        (
            "piecewise((t / k, t <= 0), (2 + (t - k) ** 2 / (k * k), 0 < t <= k), "
            "(4 + t, t > k))"
        ),
        (
            "piecewise((t / k, -k <= t <= 0), (50 - t / k, 0 < t < k), "
            "(4 + t, k <= t <= 3 * k))"
        ),
        (
            "piecewise((t / k, -k <= t < 0), (50 - t / k, 0 < t < k), "
            "(4 + t, k < t <= 3 * k))"
        ),
        # One direction, the images out of the order of the intervals.
        (
            "piecewise((t / k, -k <= t < 0), (50 + t / k, 0 < t < k), "
            "(4 + t, k < t <= 3 * k))"
        ),
    ],
)
def test_no_closed_form_for_a_source_one_to_one_but_not_monotonic(
    expression: str,
) -> None:
    # The images of the branches lie apart, but the domain carried onto
    # the inverse, from f(-10) to f(30), would assume a monotonic source:
    # it would leave out the image of the middle branch.
    source = celsius(expression, "k = 10.0", "[-10.0, 30.0]")
    with pytest.raises(InversionError, match="no closed form found for t"):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


@pytest.mark.parametrize(
    ("expression", "coefficients"),
    [
        # A top at m, beyond the largest float from m - 0.0365 to
        # m + 0.0365, where the proof spends its budget; the samples, from
        # 0.2, fall. At m = 0.1, f(0) equals f(0.2).
        ("exp(c0 - a * (t - m) ** 2)", "c0 = 709.796, a = 10.0, m = 0.1"),
        ("exp(c0 - a * (t - m) ** 2)", "c0 = 709.796, a = 10.0, m = 0.095"),
        # A pole between the last sample, 9.8, and the end.
        ("a * t - 1 / (t - c)", "a = 200.0, c = 9.9"),
    ],
)
def test_a_turn_next_to_an_end_refuses_the_closed_form(
    expression: str, coefficients: str
) -> None:
    source = celsius(expression, coefficients, "[0.0, 10.0]")
    why = r"not strictly monotonic in t on 149 samples over \[0\.0, 10\.0\]"
    with pytest.raises(InversionError, match=why):
        invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


def test_an_end_that_rounds_to_the_sample_next_to_it_passes() -> None:
    # The slope of c + t^12 vanishes at 0, where its value rounds to that
    # at the last sample, -0.2 degC.
    source = celsius("c + t ** 12", "c = 1e8", "[-10.0, 0.0]")
    inverse = invert(source, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")
    p = source.evaluate(t=Q_(-5.0, "degC"))
    assert inverse.evaluate(p=p).magnitude == pytest.approx(-5.0, rel=1e-9)


def test_no_closed_form_of_pieces_where_the_domains_admit_no_value() -> None:
    empty = open_branch("[0.0, 10.0]", "[20.0, 30.0]")
    why = "d: no closed form for t: the validity domains of d admit no value of it"
    with pytest.raises(InversionError, match=f"^{re.escape(why)}$"):
        invert(empty, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


PIECES = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.d]
label = "Pieces"
expression = "{expression}"
fixed_units = true
output = {{ identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }}
inputs = [{{ identifier = "t", kind = "ThermodynamicTemperature", unit = "K", description = "in" }}]
coefficients = {{ {coefficients} }}

[[formulations.d.citations]]
reference = "src"
"""


def pieces(expression: str, coefficients: str) -> Formulation:
    """A piecewise definition of p in Pa by t in K."""
    text = PIECES.format(expression=expression, coefficients=coefficients)
    return load_catalog([text]).formulations["d"]


@pytest.mark.parametrize(
    ("sign", "back", "joined"),
    [(1.0, 1e-14, True), (1.0, 1e-9, False), (-1.0, 1e-14, True), (-1.0, 1e-9, False)],
)
def test_the_images_at_a_continuous_junction_may_differ_by_a_rounding(
    sign: float, back: float, joined: bool
) -> None:
    # Continuous at 273.15 K, which no branch holds, but for a step back of
    # the value, relative, increasing (sign 1) or decreasing (-1): within
    # the rounding of a junction, the images of the branches only touch;
    # beyond it, they overlap.
    b1, b2 = 6150.0, 5400.0
    c1 = 3.5e12 if sign > 0 else 1.0
    c2 = c1 * math.exp(sign * (b2 - b1) / 273.15) * (1 - sign * back)
    minus = "-" if sign > 0 else ""
    source = pieces(
        f"piecewise((c1 * exp({minus}b1 / t), t < 273.15), "
        f"(c2 * exp({minus}b2 / t), t > 273.15))",
        f"c1 = {c1!r}, b1 = {b1!r}, c2 = {c2!r}, b2 = {b2!r}",
    )
    x = source.inputs[0]
    if not joined:
        with pytest.raises(InversionError, match="no closed form found for t"):
            invert(source, "t", output=x, input=source.output, method="symbolic")
        return
    found = invert(source, "t", output=x, input=source.output, method="symbolic")
    assert isinstance(found, Formulation)
    for t in (250.0, 300.0):
        target = source.evaluate(t=Q_(t, "K"))
        assert float(found.evaluate(p=target).to("K").magnitude) == pytest.approx(t)


def test_the_images_of_branches_apart_may_not_overlap_by_a_rounding() -> None:
    # The value at 273.15 K comes back, but for a rounding, from 280 K:
    # two temperatures, not one junction.
    b1, b2, c1 = 6150.0, 5400.0, 3.5e12
    c2 = c1 * math.exp(-b1 / 273.15) / math.exp(-b2 / 280.0) * (1 - 1e-14)
    source = pieces(
        "piecewise((c1 * exp(-b1 / t), t <= 273.15), (c2 * exp(-b2 / t), t > 280))",
        f"c1 = {c1!r}, b1 = {b1!r}, c2 = {c2!r}, b2 = {b2!r}",
    )
    x = source.inputs[0]
    with pytest.raises(InversionError, match="no closed form found for t"):
        invert(source, "t", output=x, input=source.output, method="symbolic")


def test_no_closed_form_where_a_branch_rises_without_bound_to_a_junction() -> None:
    # The middle branch rises without bound towards t = 1 K, where the last
    # starts from 6 Pa: their images overlap, though at one junction.
    source = pieces(
        "piecewise((t, t <= 0), (1 / (1 - t), 0 < t < 1), (5 + t, t >= 1))",
        "",
    )
    x = source.inputs[0]
    with pytest.raises(InversionError, match="no closed form found for t"):
        invert(source, "t", output=x, input=source.output, method="symbolic")


@pytest.mark.parametrize("search", [(30.0, 0.0), (5.0, 5.0), (math.nan, 30.0)])
@pytest.mark.parametrize("method", ["auto", "symbolic"])
def test_a_search_interval_must_increase(
    search: tuple[float, float], method: Literal["auto", "symbolic"]
) -> None:
    with pytest.raises(InversionError, match="must be increasing"):
        invert(
            dome(3.98),
            "t",
            output=TEMPERATURE,
            input=PRESSURE,
            method=method,
            search=search,
        )


POLE = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.d]
label = "A pole at t = 10 degC"
expression = "1 / (t - c)"
fixed_units = true
output = { identifier = "p", kind = "VapourPressure", unit = "PA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { c = 10.0 }

[[formulations.d.citations]]
reference = "src"

[[formulations.d.citations.domains]]
bounds = { t = [0.0, 30.0] }
"""


def test_a_closed_form_refused_on_its_samples_says_why() -> None:
    # A pole inside the domain: no proof, and the samples step back across it.
    pole = load_catalog([POLE]).formulations["d"]
    why = (
        r"not strictly monotonic in t on 149 samples over \[0\.0, 30\.0\], "
        r"and unproven over \[0\.0, 30\.0\] \(.*a pole"
    )
    with pytest.raises(InversionError, match=why):
        invert(pole, "t", output=TEMPERATURE, input=PRESSURE, method="symbolic")


# The formulations of one input whose inverse had a closed form before a
# closed form needed a strictly monotonic source (26 December 2026).
CLOSED_FORMS = (
    "alduchov_eskridge1996",
    "ambaum2020_constant_latent_heat",
    "ambaum2020_latent_heat_fusion",
    "ambaum2020_latent_heat_vaporization",
    "bechtold2015_magnus_ice",
    "bechtold2015_magnus_water",
    "bechtold2015_saturation_vapour_pressure_constant_latent_heat",
    "bolton1980",
    "buck1981",
    "buck1981_ice",
    "buck1981_magnus",
    "buck1996",
    "buck1996_ice",
    "businger1985_gradient_function_heat_stable",
    "businger1985_gradient_richardson_number_stable",
    "businger1985_profile_function_heat_stable",
    "businger1985_profile_function_momentum_stable",
    "celsius_temperature_definition",
    "coare36_salinity_factor",
    "cox_salinity_jpots1966",
    "dickson2007_total_molality",
    "dyer_hicks1970_richardson_number_unstable",
    "ecmwf_ifs_geopotential",
    "ecmwf_ifs_gradient_function_heat_stable",
    "ecmwf_ifs_gradient_function_heat_unstable",
    "ecmwf_ifs_gradient_function_momentum_stable",
    "ecmwf_ifs_gradient_function_momentum_unstable",
    "ecmwf_ifs_latent_heat_fusion",
    "ecmwf_ifs_latent_heat_sublimation",
    "ecmwf_ifs_latent_heat_vaporization",
    "ecmwf_ifs_roughness_length_heat_sea",
    "ecmwf_ifs_roughness_length_humidity_sea",
    "ecmwf_ifs_saturation_ice",
    "ecmwf_ifs_saturation_water",
    "ecmwf_ifs_tropopause_critical_lapse_rate",
    "ecmwf_ifs_visibility",
    "edson2013_charnock_coefficient",
    "edson2013_friction_velocity_high_wind",
    "edson2013_neutral_drag_coefficient_high_wind",
    "era5_geometric_altitude",
    "fairall1978_gradient_function_heat",
    "fairall1978_gradient_function_heat_stable",
    "fairall1978_gradient_function_momentum",
    "fairall1978_gradient_function_momentum_stable",
    "fairall1978_mixing_ratio",
    "fairall1996_gustiness_velocity",
    "frederickson1994_gradient_function_scalar",
    "geopotential_height_definition",
    "gierens2021_maximum_threshold_temperature_cubic",
    "gierens2021_maximum_threshold_temperature_low",
    "iso2533_acceleration_of_free_fall",
    "iso2533_speed_of_sound",
    "itu_r_p453_reference_profile",
    "itu_r_p453_refractive_index",
    "itu_r_p453_surface_refractivity",
    "itu_r_p835_geometric_altitude",
    "itu_r_p835_geopotential_height",
    "itu_r_p835_water_vapour_density",
    "knudsen1901_salinity",
    "kramm2013_stability_parameter_webb",
    "lapse_rate_definition",
    "large_yeager2004_latent_heat_flux",
    "large_yeager2004_neutral_transfer_coefficient_humidity",
    "large_yeager2004_profile_function_heat",
    "marti_mauersberger1993",
    "mixing_ratio_from_specific_humidity",
    "murray1967",
    "murray1967_ice",
    "nayar2016_vapour_pressure_ratio",
    "nws_pressure_altitude",
    "paulus1989_evaporation_duct_height_limited",
    "raoult_sharqawy2010",
    "robinson1954_vapour_pressure_ratio",
    "schumann1996_emission_index_water_vapour",
    "schumann1996_maximum_threshold_temperature_fit",
    "schumann1996_maximum_threshold_temperature_ice_fit",
    "sea_surface_saturation_specific_humidity",
    "sonntag1990_magnus",
    "specific_humidity_from_mixing_ratio",
    "sverdrup1942_vapour_pressure_ratio",
    "tetens1930",
    "vaisala2013_ice",
    "vaisala2013_water",
    "vertical_temperature_gradient_definition",
    "webb1970_gradient_function_heat_stable",
    "witting1908_vapour_pressure_ratio",
    "wmo2008_ice",
    "wmo_enhancement_factor",
    "wmo_mole_fraction_from_mixing_ratio",
)


def test_the_closed_forms_of_the_catalog_stay() -> None:
    # The source of each closed form found before the rule is strictly
    # monotonic over the window its closed form is checked on, so that the
    # rule keeps them all; a piecewise definition, already held to the rule
    # branch by branch, still has its closed form. That invert gives the
    # same closed forms was checked by comparing their expressions (26
    # December 2026): the rest of the search costs some 20 seconds.
    from nomogram.inversion import _admitted, _check_window, _not_monotonic

    refused = {}
    for key in CLOSED_FORMS:
        source = FORMULATIONS[key]
        (x,) = source.inputs
        if source.sympy_expression.has(sympy.Piecewise):
            found = invert(
                source, x.identifier, output=x, input=source.output, method="symbolic"
            )
            if not isinstance(found, Formulation):
                refused[key] = "numerical"
            continue
        window = _check_window(_admitted(source, x.identifier), None, x)
        why = _not_monotonic(source, x.identifier, window)
        if why:
            refused[key] = why
    assert refused == {}
