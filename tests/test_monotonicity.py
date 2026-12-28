# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Monotonicity proven, refuted or left unproven by interval arithmetic."""

import itertools
import math
import sys
import threading
import warnings
from typing import NoReturn

import pytest
import sympy

import nomogram.monotonicity as engine
from nomogram.catalog import catalog, load_catalog
from nomogram.inversion import InversionError, invert
from nomogram.model import Formulation, Variable
from nomogram.monotonicity import (
    BOX_BUDGET,
    JUNCTION_TOLERANCE,
    Monotonicity,
    Plateau,
    monotonicity,
)
from nomogram.units import Q_

SOURCE = """
[references.src]
authors = "A."
title = "T"
status = "verified"
"""

T = '{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "t" }'
P = '{ identifier = "p", kind = "Pressure", unit = "HectoPA", description = "p" }'
E = '{ identifier = "e", kind = "VapourPressure", unit = "HectoPA", description = "e" }'
#: The output and input of an inverse of a formulation of one().
OUTPUT = Variable("t", "CelsiusTemperature", "DEG_C", "t")
INPUT = Variable("y", "VapourPressure", "HectoPA", "y")


def one(expression: str, inputs: str = T, extra: str = "") -> Formulation:
    """A formulation of the given expression, in a catalog of its own."""
    document = (
        SOURCE
        + f"""
[formulations.f]
label = "f"
expression = "{expression}"
fixed_units = true
output = {{ identifier = "y", kind = "VapourPressure", unit = "HectoPA", description = "y" }}
inputs = [{inputs}]
{extra}
[[formulations.f.citations]]
reference = "src"
"""
    )
    return load_catalog([document]).formulations["f"]


def test_a_saturation_vapour_pressure_is_proven_increasing() -> None:
    f = catalog().formulations["alduchov_eskridge1996"]
    found = monotonicity(f, "t", (-40.0, 50.0))
    assert isinstance(found, Monotonicity)
    assert found.status == "proven"
    assert found.direction == "increasing"
    assert found.input == "t"
    assert dict(found.over) == {"t": (-40.0, 50.0)}
    assert "mpmath.iv" in found.method
    assert not found.at
    assert not found.steps


@pytest.mark.parametrize(
    ("expression", "interval", "direction"),
    [
        ("1 / t", (1.0, 1e6), "decreasing"),
        ("atan(t)", (-5.0, 5.0), "increasing"),
        ("tanh(t / 10)", (-30.0, 30.0), "increasing"),
        ("-log10(t) + sqrt(t)", (0.01, 0.1), "decreasing"),
        ("sin(t / 10)", (-10.0, 10.0), "increasing"),
        ("cos(t / 10)", (1.0, 20.0), "decreasing"),
        ("exp(1) * t + pi", (0.0, 1.0), "increasing"),
    ],
)
def test_every_function_of_the_syntax_is_bounded(
    expression: str, interval: tuple[float, float], direction: str
) -> None:
    found = monotonicity(one(expression), "t", interval)
    assert (found.status, found.direction) == ("proven", direction)


def test_an_identifier_named_after_eulers_number() -> None:
    found = monotonicity(one("e ** 2 + exp(1)", E), "e", (1.0, 2.0))
    assert (found.status, found.direction) == ("proven", "increasing")


def test_a_derivative_that_changes_sign_refutes() -> None:
    found = monotonicity(one("(t - 1) ** 2"), "t", (0.0, 3.0))
    assert found.status == "refuted"
    assert found.direction is None
    assert "changes sign" in found.method
    assert set(found.at) == {"t"}


@pytest.mark.parametrize(
    ("formulation", "interval"),
    [
        (one("(t - 1) ** 2"), (0.0, 2.0)),
        (one("cos(t)"), (-1.0, 1.0)),
        (catalog().formulations["wmo_normal_gravity_wgs84"], (-1.0, 1.0)),
    ],
)
def test_a_derivative_that_vanishes_where_the_box_is_cut_refutes(
    formulation: Formulation, interval: tuple[float, float]
) -> None:
    # The derivative is 0 at the centre of the box, where it is cut, and
    # changes sign there: each half reaches 0 at one end, which the proof
    # takes in the wide sense, and only their centres show the two signs.
    (x,) = formulation.inputs
    found = monotonicity(formulation, x.identifier, interval)
    assert (found.status, found.direction) == ("refuted", None)
    assert "changes sign" in found.method


@pytest.mark.parametrize(
    ("expression", "interval"),
    [
        ("t ** 3", (-1.0, 1.0)),
        ("t - sin(t)", (-5.0, 5.0)),
        ("(t - 1) ** 2", (0.0, 3.0)),
        ("cos(t / 10)", (1.0, 20.0)),
        ("atan(t) - t / 2", (-3.0, 3.0)),
        ("exp(-t ** 2)", (0.0, 4.0)),
    ],
)
def test_the_verdict_agrees_with_sympy(
    expression: str, interval: tuple[float, float]
) -> None:
    # Oracles: is_increasing and is_decreasing for the wide sense; strict
    # where the derivative vanishes at finitely many points (solveset).
    f = one(expression)
    t = sympy.Symbol("t", real=True)
    within = sympy.Interval(*interval)
    found = monotonicity(f, "t", interval)
    increasing = sympy.is_increasing(f.sympy_expression, within, t)
    decreasing = sympy.is_decreasing(f.sympy_expression, within, t)
    if found.status == "refuted":
        assert not increasing
        assert not decreasing
        return
    assert found.status == "proven"
    assert (increasing, decreasing) == (
        found.direction == "increasing",
        found.direction == "decreasing",
    )
    zeros = sympy.solveset(sympy.diff(f.sympy_expression, t), t, within)
    assert found.strict == bool(zeros.is_finite_set)


def test_a_slope_that_vanishes_on_a_face_is_not_strict() -> None:
    # p * t is constant in t where p = 0, on a face of the box.
    f = one("p * t", inputs=f"{T}, {P}")
    found = monotonicity(f, "t", {"t": (0.0, 1.0), "p": (0.0, 1.0)})
    assert (found.status, found.direction, found.strict) == (
        "proven",
        "increasing",
        False,
    )
    away = monotonicity(f, "t", {"t": (0.0, 1.0), "p": (0.5, 1.0)})
    assert (away.direction, away.strict) == ("increasing", True)


def test_a_derivative_below_the_smallest_float_proves_nothing() -> None:
    # The derivative changes sign at 1, its negative part about -1e-435:
    # rounded outward, never to 0.
    f = one("exp(-1000) * (t - 1) ** 2 / 2 + exp(1000 * (t - 2)) / 1000")
    found = monotonicity(f, "t", (0.0, 2.2))
    assert found.status != "proven"


def test_a_complex_bound_proves_nothing() -> None:
    # (T_0 / T) ** (Delta_c / R_v) has no real value below 0 K: mpmath
    # bounds it by a complex interval, never a sign.
    ambaum = catalog().formulations["ambaum2020"]
    found = monotonicity(ambaum, "T", (-30.0, -20.0))
    assert found.status == "unproven"


@pytest.mark.parametrize(
    ("expression", "interval", "reason"),
    [
        # The derivative is negative everywhere, but the function has a pole.
        ("1 / (t - 1)", (0.0, 2.0), "pole"),
    ],
)
def test_unproven_without_a_counterexample(
    expression: str, interval: tuple[float, float], reason: str
) -> None:
    found = monotonicity(one(expression), "t", interval)
    assert (found.status, found.direction) == ("unproven", None)
    assert reason in found.method


@pytest.mark.parametrize(
    "expression",
    [
        "atan(1 / t)",
        "-atan(2 / t)",
        "atan(1 / t ** 3)",
        "atan(1 / (t - 0.3))",
        "1 / (1 + exp(1 / t))",
        "atan(1 / t) - t / 2",
    ],
)
def test_a_jump_across_a_pole_proves_nothing(expression: str) -> None:
    # Each is monotonic on either side of its pole, where it jumps back
    # by a finite step: its derivative keeps its sign, and its bounds stay
    # finite, but a part of it has none there.
    f = one(expression)
    found = monotonicity(f, "t", (-1.0, 1.0))
    assert (found.status, found.direction) == ("unproven", None)
    with pytest.raises(InversionError, match="not monotonic"):
        invert(f, "t", output=OUTPUT, input=INPUT, method="numerical", search=(-1, 1))


@pytest.mark.parametrize(
    ("expression", "interval"),
    [
        ("t ** 3", (-1.0, 1.0)),
        ("atan(t)", (-1.0, 1.0)),
        ("sqrt(t)", (0.0, 1.0)),
        ("t ** (1 / 3)", (0.0, 1.0)),
        ("exp(-1 / t)", (0.0, 1.0)),
        ("1 / (1 + 1 / t)", (0.0, 1.0)),
    ],
)
def test_a_function_continuous_on_the_box_is_still_proven(
    expression: str, interval: tuple[float, float]
) -> None:
    # A derivative unbounded at an end (sqrt, the cube root), or a part
    # infinite there (1 / t at 0), leaves the proof as it was: the function
    # is continuous inside the box.
    found = monotonicity(one(expression), "t", interval)
    assert (found.status, found.direction, found.strict) == (
        "proven",
        "increasing",
        True,
    )


@pytest.mark.parametrize("key", ["sonntag1990", "murphy_koop2005_ice"])
def test_a_saturation_vapour_pressure_is_proven_from_0_k(key: str) -> None:
    # exp(a / T), a < 0, tends to 0 at 0 K, where a / T is infinite.
    found = monotonicity(catalog().formulations[key], "T", (0.0, 400.0))
    assert (found.status, found.direction, found.strict) == (
        "proven",
        "increasing",
        True,
    )


@pytest.mark.parametrize(
    "expression",
    [
        "atan(1 / t) - t / 2 + 3",
        "1 / (1 + exp(1 / t))",
    ],
)
def test_an_end_where_the_value_is_not_the_limit_is_refused(expression: str) -> None:
    # Proven on [-1, 0] from the limit at 0 of 1 / t, whose value there in
    # floats is that of the other side (atan(1 / 0) = pi / 2): the inverse
    # would miss every target. From 0 upward, the value at 0 is the limit.
    f = one(expression)
    assert monotonicity(f, "t", (-1.0, 0.0)).status == "proven"
    with pytest.raises(InversionError, match=r"steps back at t = 0\.0, an end"):
        invert(f, "t", output=OUTPUT, input=INPUT, method="numerical", search=(-1, 0))
    inverse = invert(
        f, "t", output=OUTPUT, input=INPUT, method="numerical", search=(0, 1)
    )
    found = inverse.evaluate(y=f.evaluate(t=Q_(0.5, "degC")))
    assert found.to("degC").magnitude == pytest.approx(0.5)


@pytest.mark.parametrize(
    "expression",
    [
        # The step back at 0, pi, is small beside the values at -1, 1e5.
        "atan(1 / t) + 2 + 1e5 * t ** 2",
        # ... or beside the values at both ends, about 1e5, but not beside
        # the range of the values at the ends and beside them (pi, 10.8).
        "atan(1 / t) + 1e5",
        "atan(1 / t) + 1e5 - 10 * t",
    ],
)
def test_a_step_back_at_an_end_is_measured_on_the_values_there(
    expression: str,
) -> None:
    f = one(expression)
    assert monotonicity(f, "t", (-1.0, 0.0)).status == "proven"
    with pytest.raises(InversionError, match=r"steps back at t = 0\.0, an end"):
        invert(f, "t", output=OUTPUT, input=INPUT, method="numerical", search=(-1, 0))


def test_an_end_where_the_value_is_the_limit_is_kept() -> None:
    # exp(-1 / t) is 0 at 0 in floats, its limit: as exp(a / T) at 0 K.
    f = one("exp(-1 / t)")
    inverse = invert(
        f, "t", output=OUTPUT, input=INPUT, method="numerical", search=(0, 1)
    )
    found = inverse.evaluate(y=f.evaluate(t=Q_(0.5, "degC")))
    assert found.to("degC").magnitude == pytest.approx(0.5)


@pytest.mark.parametrize(
    ("expression", "step_back"),
    [
        ("piecewise((t + 1, t < 1), (t + 1 - 1e-3, t >= 1))", 0.01),
        ("piecewise((t + 1 + 1e-3, t <= 0), (t + 1, t > 0))", 0.01),
        ("piecewise((3 - t, t < 1), (3 - t + 1e-3, t >= 1))", 0.01),
        ("piecewise((t, t < 1), (1 - 1e-3, t >= 1))", math.inf),
    ],
)
def test_a_junction_at_an_end_is_measured_as_any_other(
    expression: str, step_back: float
) -> None:
    # The value steps back at an end of the search, where a junction lies:
    # step_back accepts it, as it would inside.
    f = one(expression)
    inverse = invert(
        f,
        "t",
        output=OUTPUT,
        input=INPUT,
        method="numerical",
        search=(0, 1),
        step_back=step_back,
    )
    found = inverse.evaluate(y=f.evaluate(t=Q_(0.5, "degC")))
    assert found.to("degC").magnitude == pytest.approx(0.5)


def test_a_value_rounded_to_zero_at_an_end_is_kept() -> None:
    # exp(t) - (1 + t) is 0 in floats at the end, and -1.1e-16 at the float
    # beside it: rounding, not a step back.
    f = one("exp(t) - (1 + t)")
    end = 5.551115123125783e-17
    inverse = invert(
        f, "t", output=OUTPUT, input=INPUT, method="numerical", search=(end, 1)
    )
    found = inverse.evaluate(y=f.evaluate(t=Q_(0.5, "degC")))
    assert found.to("degC").magnitude == pytest.approx(0.5)


@pytest.mark.parametrize(
    ("expression", "inputs", "over"),
    [
        (
            "piecewise((atan(1 / t) - t / 2, t < 0), (-t / 2 - 1, t >= 0))",
            T,
            (-1.0, 1.0),
        ),
        (
            "piecewise((-t / 2 - 1, t <= 0), (atan(1 / t) - t / 2, t > 0))",
            T,
            (-1.0, 1.0),
        ),
        (
            (
                "piecewise((atan(1 / t) - t / 2 + p / 100, t < 0), "
                "(-t / 2 - 1 + p / 100, t >= 0))"
            ),
            f"{T}, {P}",
            {"t": (-1.0, 1.0), "p": (0.0, 1.0)},
        ),
    ],
)
def test_a_junction_without_a_value_cannot_be_bounded(
    expression: str,
    inputs: str,
    over: dict[str, tuple[float, float]] | tuple[float, float],
) -> None:
    # atan(1 / t) at the junction t = 0 is a range of values for SymPy.
    f = one(expression, inputs)
    found = monotonicity(f, "t", over)
    assert (found.status, found.direction) == ("unproven", None)
    assert "the junction t = 0.0 cannot be bounded" in found.method
    if inputs == T:
        with pytest.raises(InversionError, match="not monotonic"):
            invert(
                f, "t", output=OUTPUT, input=INPUT, method="numerical", search=(-1, 1)
            )


def test_the_budget_bounds_the_search() -> None:
    # A slope (t - 1)^2 + 1e-4, whose bounds need many sub-boxes near 1.
    found = monotonicity(
        one("t ** 3 / 3 - t ** 2 + 1.0001 * t"), "t", (0.0, 3.0), budget=3
    )
    assert found.status == "unproven"
    assert "within 3 sub-boxes" in found.method
    assert BOX_BUDGET > 3


#: The liquid fraction of the condensate in mixed phase (IFS), constant
#: below 250.16 K and above 273.16 K.
FRACTION = catalog().formulations["ecmwf_ifs_mixed_phase_fraction"]


@pytest.mark.parametrize(
    ("formulation", "interval"),
    [
        (FRACTION, (250.16, 273.16)),
        (one("t ** 3"), (-1.0, 1.0)),
    ],
)
def test_a_slope_that_vanishes_at_points_is_strict(
    formulation: Formulation, interval: tuple[float, float]
) -> None:
    # The derivative is 0 at an end of the branch, or at 0: the bounds
    # reach 0 there, which the proof takes in the wide sense, and a branch
    # that varies is strictly monotonic.
    (x,) = formulation.inputs
    found = monotonicity(formulation, x.identifier, interval)
    assert (found.status, found.direction, found.strict) == (
        "proven",
        "increasing",
        True,
    )
    assert found.plateaus == ()


def test_plateaus_are_listed() -> None:
    found = monotonicity(FRACTION, "T", (230.0, 290.0))
    assert (found.status, found.direction, found.strict) == (
        "proven",
        "increasing",
        False,
    )
    assert found.plateaus == (
        Plateau(230.0, 250.16, True, True, (0.0, 0.0)),
        Plateau(273.16, 290.0, True, True, (1.0, 1.0)),
    )
    assert not found.jumps


def test_a_plateau_and_a_jump_forward() -> None:
    # Paulus (1989): G_0 up to -3.75, where the next branch joins it, then a
    # jump forward at -0.12, from 0.06452 to 0.06496.
    paulus = catalog().formulations["paulus1989_profile_coefficient"]
    found = monotonicity(paulus, "Ri_b", (-5.0, 0.0))
    assert (found.status, found.direction, found.strict) == (
        "proven",
        "increasing",
        False,
    )
    assert found.plateaus == (Plateau(-5.0, -3.75, True, True, (0.05, 0.05)),)
    assert list(found.jumps) == [-0.12]
    assert found.jumps[-0.12] == pytest.approx(0.00044)


#: Branches typed from their sources, as (expression, start, end), apart
#: from the catalog: the liquid fraction of the IFS, in kelvin, and the
#: profile coefficient of Paulus (1989).
ICE, ZERO = sympy.Rational(25016, 100), sympy.Rational(27316, 100)
X = sympy.Symbol("x", real=True)
TYPED = {
    "ecmwf_ifs_mixed_phase_fraction": [
        (sympy.Integer(0), -sympy.oo, ICE),
        (((X - ICE) / (ZERO - ICE)) ** 2, ICE, ZERO),
        (sympy.Integer(1), ZERO, sympy.oo),
    ],
    "paulus1989_profile_coefficient": [
        (sympy.Rational(5, 100), -sympy.oo, sympy.Rational(-375, 100)),
        (
            sympy.Rational(65, 1000) + sympy.Rational(4, 1000) * X,
            sympy.Rational(-375, 100),
            sympy.Rational(-12, 100),
        ),
        (
            sympy.Rational(109, 1000) + sympy.Rational(367, 1000) * X,
            sympy.Rational(-12, 100),
            sympy.Rational(14, 100),
        ),
        (
            sympy.Rational(155, 1000) + sympy.Rational(21, 1000) * X,
            sympy.Rational(14, 100),
            sympy.oo,
        ),
    ],
}


@pytest.mark.parametrize(
    ("key", "interval"),
    [
        ("ecmwf_ifs_mixed_phase_fraction", (250.16, 273.16)),
        ("ecmwf_ifs_mixed_phase_fraction", (230.0, 290.0)),
        ("paulus1989_profile_coefficient", (-5.0, 0.0)),
    ],
)
def test_the_verdict_on_pieces_agrees_with_sympy(
    key: str, interval: tuple[float, float]
) -> None:
    # Oracles on each branch of the typed definition, over the part of the
    # interval its conditions give: is_increasing and is_decreasing for the
    # wide sense, solveset of the derivative for the strict sense and the
    # plateaus; the step between two branches at a junction within.
    formulation = catalog().formulations[key]
    (x,) = formulation.inputs
    low, high = (sympy.nsimplify(bound) for bound in interval)
    increasing = decreasing = strict = True
    plateaus: list[sympy.Expr] = []
    jumps: dict[float, float] = {}
    branches = TYPED[key]
    for expression, start, end in branches:
        within = sympy.Interval(sympy.Max(start, low), sympy.Min(end, high))
        if within.measure == 0:
            continue
        increasing &= bool(sympy.is_increasing(expression, within, X))
        decreasing &= bool(sympy.is_decreasing(expression, within, X))
        zeros = sympy.solveset(sympy.diff(expression, X), X, within)
        if not zeros.is_finite_set:
            strict = False
            plateaus += [within.start, within.end, expression.subs(X, within.start)]
    for (left, _, junction), (right, _, _) in itertools.pairwise(branches):
        if low < junction < high:
            step = (right - left).subs(X, junction)
            if step != 0:
                jumps[float(junction)] = float(step)
                increasing &= bool(step > 0)
                decreasing &= bool(step < 0)
    assert increasing != decreasing
    found = monotonicity(formulation, x.identifier, interval)
    assert (found.status, found.direction, found.strict) == (
        "proven",
        "increasing" if increasing else "decreasing",
        strict,
    )
    listed = [b for p in found.plateaus for b in (p.low, p.high, p.value[0])]
    assert listed == pytest.approx([float(b) for b in plateaus])
    assert dict(found.jumps) == pytest.approx(jumps)


@pytest.mark.parametrize(("low", "high"), [(0.0, 1.0), (6.0, 7.0)])
def test_a_constant_has_no_direction(low: float, high: float) -> None:
    found = monotonicity(one("piecewise((2, t < 5), (3, t >= 5))"), "t", (low, high))
    assert (found.status, found.direction, found.strict) == ("proven", None, False)
    value = 2.0 if high < 5 else 3.0
    assert found.plateaus == (Plateau(low, high, True, True, (value, value)),)


@pytest.mark.parametrize(
    ("expression", "direction", "jump"),
    [
        ("piecewise((2, t < 5), (3, t >= 5))", "increasing", 1.0),
        ("piecewise((3, t < 5), (2, t >= 5))", "decreasing", 1.0),
        ("piecewise((2, t < 5), (2, t >= 5))", None, None),
    ],
)
def test_a_staircase_goes_the_way_of_its_jumps(
    expression: str, direction: str | None, jump: float | None
) -> None:
    found = monotonicity(one(expression), "t", (0.0, 10.0))
    assert (found.status, found.direction, found.strict) == ("proven", direction, False)
    if jump is None:
        # Two branches of one value, joined at 5.
        assert found.plateaus == (Plateau(0.0, 10.0, True, True, (2.0, 2.0)),)
        assert not found.jumps
    else:
        assert [
            (p.low, p.high, p.low_closed, p.high_closed) for p in found.plateaus
        ] == [
            (0.0, 5.0, True, False),
            (5.0, 10.0, True, True),
        ]
        assert dict(found.jumps) == {5.0: jump}


def test_a_staircase_that_steps_back_is_refuted() -> None:
    found = monotonicity(
        one("piecewise((2, t < 5), (3, 5 <= t < 7), (1, t >= 7))"), "t", (0.0, 10.0)
    )
    assert (found.status, found.direction) == ("refuted", "increasing")
    assert set(found.steps) == {7.0}
    assert len(found.plateaus) == 3


def test_a_plateau_listed_for_each_cell_of_the_other_inputs() -> None:
    # Constant in t below 0, at a value that depends on p.
    f = one("piecewise((p, t < 0), (p + t, t >= 0))", inputs=f"{T}, {P}")
    found = monotonicity(f, "t", {"t": (-1.0, 1.0), "p": (900.0, 1000.0)})
    assert (found.status, found.direction, found.strict) == (
        "proven",
        "increasing",
        False,
    )
    (plateau,) = found.plateaus
    assert (plateau.low, plateau.high, plateau.low_closed, plateau.high_closed) == (
        -1.0,
        0.0,
        True,
        False,
    )
    assert dict(plateau.over) == {"p": (900.0, 1000.0)}
    assert plateau.value[0] == pytest.approx(900.0)
    assert plateau.value[1] == pytest.approx(1000.0)


def test_plateaus_listed_when_the_proof_fails() -> None:
    found = monotonicity(
        one("piecewise((0, t < 0), (1 / (t - 1), t >= 0))"), "t", (-1.0, 2.0)
    )
    assert found.status == "unproven"
    assert found.plateaus == (Plateau(-1.0, 0.0, True, False, (0.0, 0.0)),)


def test_jumps_listed_when_the_proof_fails() -> None:
    # Two branches proven increasing, then a pole: the jump at 0 in the
    # direction of the branches proven.
    found = monotonicity(
        one("piecewise((0, t < 0), (1 + t, 0 <= t < 1), (3 + 1 / (t - 2), t >= 1))"),
        "t",
        (-1.0, 3.0),
    )
    assert (found.status, found.direction) == ("unproven", None)
    assert dict(found.jumps) == {0.0: 1.0}


def test_a_branch_flat_once_simplified_has_one_value() -> None:
    # (t + 1)^2 - t^2 - 2 t is 1, the input written in it.
    found = monotonicity(
        one("piecewise(((t + 1) ** 2 - t ** 2 - 2 * t, t < 0), (1 + t, t >= 0))"),
        "t",
        (-10.0, 10.0),
    )
    assert (found.status, found.direction) == ("proven", "increasing")
    assert [(p.low, p.high, p.value) for p in found.plateaus] == [
        (-10.0, 0.0, (1.0, 1.0))
    ]


def test_plateaus_whose_values_differ_by_a_rounding_are_joined() -> None:
    f = one(
        "piecewise((a + b, t < 0), (c, 0 <= t < 1), (c + d * (t - 1), t >= 1))",
        extra="coefficients = { a = 0.1, b = 0.2, c = 0.3, d = 1.0 }",
    )
    found = monotonicity(f, "t", (-1.0, 2.0))
    assert (found.status, found.direction) == ("proven", "increasing")
    ((low, high),) = [(p.low, p.high) for p in found.plateaus]
    assert (low, high) == (-1.0, 1.0)


def test_constant_branches_alike_over_the_other_inputs_stay_apart() -> None:
    # p / 1000 and 1 - p / 1000 take the same values over p in [0, 1000],
    # never at the same p: two plateaus, and a step back.
    f = one("piecewise((p / 1000, t < 0), (1 - p / 1000, t >= 0))", inputs=f"{T}, {P}")
    found = monotonicity(f, "t", {"t": (-1.0, 1.0), "p": (0.0, 1000.0)})
    assert found.status == "refuted"
    assert [(p.low, p.high) for p in found.plateaus] == [(-1.0, 0.0), (0.0, 1.0)]


def test_a_branch_that_holds_at_one_point_is_examined() -> None:
    found = monotonicity(
        one("piecewise((t, t < 1), (5, 1 <= t <= 1), (t, t > 1))"), "t", (0.0, 2.0)
    )
    assert found.status == "refuted"
    assert set(found.steps) == {1.0}
    assert dict(found.jumps) == {1.0: 4.0}
    forward = monotonicity(
        one("piecewise((t, t < 1), (1.5, 1 <= t <= 1), (t + 1, t > 1))"),
        "t",
        (0.0, 2.0),
    )
    assert (forward.status, forward.direction) == ("proven", "increasing")


def test_a_constant_branch_without_a_real_value() -> None:
    f = one(
        "piecewise((sqrt(c), t < 0), (t, t >= 0))", extra="coefficients = { c = -1.0 }"
    )
    found = monotonicity(f, "t", (-1.0, 1.0))
    assert found.status == "unproven"
    assert "not a finite real number" in found.method


@pytest.mark.parametrize(
    ("expression", "direction", "high"),
    [
        ("c * t + 2", None, 2.0),
        ("piecewise((c * t + 2, t < 0), (t + 2, t >= 0))", "increasing", 0.0),
    ],
)
def test_a_branch_made_constant_by_a_coefficient(
    expression: str, direction: str | None, high: float
) -> None:
    found = monotonicity(
        one(expression, extra="coefficients = { c = 0.0 }"), "t", (-2.0, 2.0)
    )
    assert (found.status, found.direction) == ("proven", direction)
    assert [(p.low, p.high, p.value) for p in found.plateaus] == [
        (-2.0, high, (2.0, 2.0))
    ]


def test_a_staircase_within_the_junction_tolerance_is_constant() -> None:
    f = one(
        "piecewise((a, t < 1), (a + b, t >= 1))",
        extra="coefficients = { a = 1e15, b = 100.0 }",
    )
    found = monotonicity(f, "t", (0.0, 3.0))
    assert (found.status, found.direction) == ("proven", None)
    assert "within JUNCTION_TOLERANCE" in found.method
    assert len(found.plateaus) == 1


def test_a_continuous_piecewise_definition_is_proven() -> None:
    f = one(
        "piecewise((C * exp(A_i * t / (B_i + t)), t < 0), (C * exp(A * t / (B + t)), t >= 0))",
        extra="coefficients = { C = 6.112, A = 17.62, B = 243.12, A_i = 22.46, B_i = 272.62 }",
    )
    found = monotonicity(f, "t", (-40.0, 40.0))
    assert (found.status, found.direction) == ("proven", "increasing")


def test_a_step_forward_at_a_junction_is_monotonic() -> None:
    found = monotonicity(one("piecewise((t, t < 1), (t + 5, t >= 1))"), "t", (0.0, 2.0))
    assert (found.status, found.direction) == ("proven", "increasing")


def test_a_step_back_at_a_junction_is_measured() -> None:
    found = monotonicity(
        one("piecewise((-t + 100, t < 1), (-t + 100 + 2e-3, t >= 1))"), "t", (0.0, 2.0)
    )
    assert found.status == "refuted"
    assert found.direction == "decreasing"
    assert "steps back at 1 junction" in found.method
    assert dict(found.at) == {"t": 1.0}
    assert found.steps[1.0] == pytest.approx(2e-3 / 99.0, rel=1e-9)
    # Both slopes are -1: the step is reached twice over 2e-3 of t.
    assert found.widths[1.0] == pytest.approx(2e-3, rel=1e-9)


def test_a_gentle_slope_widens_a_small_step() -> None:
    # A step back of 1e-6 of the value, where the second branch rises by
    # 1e-3 per unit of t: reached twice over 0.1 of t.
    found = monotonicity(
        one("piecewise((t + 100, t < 1), (1e-3 * t + 101 - 1e-3 - 1e-4, t >= 1))"),
        "t",
        (0.0, 2.0),
    )
    assert (found.status, found.direction) == ("refuted", "increasing")
    assert found.steps[1.0] == pytest.approx(1e-4 / 101.0, rel=1e-6)
    assert found.widths[1.0] == pytest.approx(0.1, rel=1e-6)


def test_a_step_back_within_the_rounding_is_none() -> None:
    step = 99.0 * JUNCTION_TOLERANCE / 10
    found = monotonicity(
        one(f"piecewise((-t + 100, t < 1), (-t + 100 + {step!r}, t >= 1))"),
        "t",
        (0.0, 2.0),
    )
    assert (found.status, found.direction) == ("proven", "decreasing")


def test_a_step_back_of_exactly_the_tolerance_is_none() -> None:
    for expression in (
        "piecewise((t, t < 1), (t - 1e-12, t >= 1))",
        "piecewise((2 * t, t < 1), (2 * t - 2e-12, t >= 1))",
    ):
        found = monotonicity(one(expression), "t", (0.0, 2.0))
        assert (found.status, found.direction) == ("proven", "increasing")


@pytest.mark.parametrize(
    "key",
    [
        "large_yeager2004_profile_function_momentum",
        "large_yeager2004_profile_function_heat",
        "coare36_profile_function_momentum",
        "ecmwf_ifs_profile_function_momentum",
    ],
)
def test_a_junction_where_the_value_is_0(key: str) -> None:
    # psi(0) = 0 on both sides: no relative step to measure, and none.
    found = monotonicity(catalog().formulations[key], "zeta", (-1.0, 1.0))
    assert (found.status, found.direction) == ("proven", "decreasing")
    found = monotonicity(
        one("piecewise((t, t < 0), (2 * t, t >= 0))"), "t", (-1.0, 1.0)
    )
    assert found.status == "proven"


def test_an_end_of_the_box_held_by_another_branch() -> None:
    # The end t = 1 belongs to the second branch: a junction too.
    found = monotonicity(
        one("piecewise((t + 100, t < 1), (t, t >= 1))"), "t", (0.0, 1.0)
    )
    assert (found.status, found.direction) == ("refuted", "increasing")
    assert found.steps[1.0] == pytest.approx(100.0 / 101.0, rel=1e-9)
    assert found.widths[1.0] == pytest.approx(100.0, rel=1e-9)
    # Held by the branch of the box: nothing to measure.
    found = monotonicity(one("piecewise((t, t <= 1), (t + 5, t > 1))"), "t", (0.0, 1.0))
    assert found.status == "proven"
    # Held by no branch: no value there.
    found = monotonicity(one("piecewise((t, t < 1))"), "t", (0.0, 1.0))
    assert found.status == "proven"


def test_a_face_of_the_box_held_by_another_branch() -> None:
    # At p = 1, the end of the box, the function decreases in t.
    f = one("piecewise((t, p < 1), (-t, p >= 1))", f"{T}, {P}")
    found = monotonicity(f, "t", {"t": (0.0, 1.0), "p": (0.0, 1.0)})
    assert (found.status, found.direction) == ("refuted", None)
    found = monotonicity(f, "t", {"t": (0.0, 1.0), "p": (0.0, 0.5)})
    assert found.status == "proven"
    # Held by the branch inside the box: the face adds nothing.
    f = one("piecewise((t, p <= 1), (-t, p > 1))", f"{T}, {P}")
    found = monotonicity(f, "t", {"t": (0.0, 1.0), "p": (0.0, 1.0)})
    assert (found.status, found.direction) == ("proven", "increasing")


def test_concurrent_calls_change_no_global_state() -> None:
    import mpmath
    from mpmath import iv

    from nomogram.monotonicity import _interval_namespace

    # atan bounded with a precision of its own; no warning filter.
    f = one("atan(t)")
    precision, filters = mpmath.mp.prec, list(warnings.filters)
    interval = sys.getswitchinterval()

    atan = _interval_namespace()["atan"]

    def work() -> None:
        for _ in range(50):
            monotonicity(f, "t", (0.5, 5.0))
        for _ in range(1000):
            atan(iv.mpf([0.1, 0.2]))

    sys.setswitchinterval(1e-5)
    try:
        threads = [threading.Thread(target=work) for _ in range(4)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
    finally:
        sys.setswitchinterval(interval)
    assert mpmath.mp.prec == precision
    assert warnings.filters == filters


def test_branches_in_opposite_directions_refute() -> None:
    found = monotonicity(one("piecewise((t, t < 1), (-t, t >= 1))"), "t", (0.0, 2.0))
    assert (found.status, found.direction) == ("refuted", None)
    assert "between branches" in found.method


def test_no_branch_in_part_of_the_box() -> None:
    found = monotonicity(one("piecewise((t, t < 1))"), "t", (0.0, 2.0))
    assert found.status == "unproven"
    assert "no branch holds" in found.method


def test_several_inputs() -> None:
    f = one("t * p", f"{T}, {P}")
    found = monotonicity(f, "t", {"t": (0.0, 10.0), "p": (1.0, 2.0)})
    assert (found.status, found.direction) == ("proven", "increasing")
    # Increasing for a positive p, decreasing for a negative one.
    found = monotonicity(f, "t", {"t": (0.0, 10.0), "p": (-1.0, 2.0)})
    assert found.status == "refuted"
    assert set(found.at) == {"t", "p"}


def test_a_junction_with_several_inputs() -> None:
    forward = one("piecewise((t * p, t < 1), (t * p + p, t >= 1))", f"{T}, {P}")
    box = {"t": (0.0, 2.0), "p": (1.0, 2.0)}
    assert monotonicity(forward, "t", box).status == "proven"
    back = one("piecewise((t * p, t < 1), (t * p - p, t >= 1))", f"{T}, {P}")
    found = monotonicity(back, "t", box)
    assert (found.status, found.direction) == ("refuted", "increasing")
    assert found.at["t"] == 1.0
    assert found.steps[1.0] == pytest.approx(1.0, rel=1e-9)
    assert found.widths[1.0] == pytest.approx(1.0, rel=1e-9)


def test_the_largest_step_back_over_the_other_inputs() -> None:
    # Forward for p < 0.5, back beyond: the largest step, 0.75 of the
    # value, is at p = 1, whatever the point a search meets first.
    f = one("piecewise((t + 2, t < 0), (t + 1.5 - p, t >= 0))", f"{T}, {P}")
    found = monotonicity(f, "t", {"t": (-1.0, 1.0), "p": (-1.0, 1.0)})
    assert (found.status, found.direction) == ("refuted", "increasing")
    assert found.steps[0.0] == pytest.approx(0.75, rel=1e-3)
    assert found.at["p"] == pytest.approx(1.0, abs=2e-3)


def test_an_implicit_equation_is_proven_over_the_unknown_too() -> None:
    # KEYPS: Phi_M increases with zeta on the unstable side, where its
    # source applies it.
    f = catalog().formulations["businger1971_keyps"]
    box = {"zeta": (-1000.0, 0.0), "Phi_M": (1e-3, 1e3)}
    found = monotonicity(f, "zeta", box)
    assert (found.status, found.direction) == ("proven", "increasing")
    assert "-h_x / h_y" in found.method
    assert set(found.over) == {"zeta", "Phi_M"}
    # Over a box wider than the solutions, a change of sign does not refute.
    found = monotonicity(f, "zeta", {"zeta": (-10.0, 10.0), "Phi_M": (1e-3, 1e3)})
    assert found.status == "unproven"


@pytest.mark.parametrize(
    ("expression", "unknown", "input", "why"),
    [
        # The derivative of each root is 1, but one leaves the interval at
        # its top while another enters at 0: from t + pi / 3 to t - pi / 3,
        # from t + 5 pi / 6 to t + pi / 6.
        ("cos(y - t) == 0.5", (0.0, 2.0), (0.0, 1.5), "h_y takes both signs"),
        ("sin(y - t) == 0.5", (0.0, 2.0), (-1.5, 1.0), "h_y takes both signs"),
        # A pole of a part of h, and a jump whose slope SymPy simplifies to 1.
        ("atan(1 / (y - t)) == 0.5", (0.0, 3.0), (0.0, 3.0), "the sign of h_y"),
        ("atan(sin(y) / cos(y)) == t", (0.0, 3.0), (-1.0, 1.0), "the sign of h_y"),
    ],
)
def test_a_root_passing_to_another_branch_is_not_proven(
    expression: str,
    unknown: tuple[float, float],
    input: tuple[float, float],
    why: str,
) -> None:
    f = one(expression)
    found = monotonicity(f, "t", {"t": input, "y": unknown})
    assert (found.status, found.direction) == ("unproven", None)
    assert why in found.method


@pytest.mark.parametrize(
    ("expression", "unknown", "input", "direction"),
    [
        ("y ** 3 + y == t", (-5.0, 5.0), (0.0, 4.0), "increasing"),
        ("y ** 2 + t ** 2 == 1", (0.1, 1.0), (0.1, 0.9), "decreasing"),
        # h_y nil at an end of the interval of the unknown.
        ("y ** 2 == t", (0.0, 3.0), (0.0, 4.0), "increasing"),
        ("exp(-y) == t", (0.0, 5.0), (0.1, 0.9), "decreasing"),
    ],
)
def test_a_root_on_one_branch_stays_proven(
    expression: str,
    unknown: tuple[float, float],
    input: tuple[float, float],
    direction: str,
) -> None:
    found = monotonicity(one(expression), "t", {"t": input, "y": unknown})
    assert (found.status, found.direction) == ("proven", direction)


def test_a_piecewise_implicit_equation_is_not_tried() -> None:
    f = one("y ** 3 + y == piecewise((t, t < 1), (2 * t, t >= 1))")
    found = monotonicity(f, "t", {"t": (0.0, 2.0), "y": (-10.0, 10.0)})
    assert (found.status, found.direction) == ("unproven", None)
    assert "a piecewise implicit equation is not tried" in found.method


def test_an_implicit_equation_needs_a_finite_interval_of_its_unknown() -> None:
    f = catalog().formulations["businger1971_keyps"]
    if math.isfinite(f._search_interval(None)[1]):
        pytest.skip("the unknown has a finite interval")
    with pytest.raises(ValueError, match="interval of the unknown"):
        monotonicity(f, "zeta", {"zeta": (-1.0, 0.0)})


@pytest.mark.parametrize(
    ("input", "over", "message"),
    [
        ("x", (0.0, 1.0), "has no input 'x'"),
        ("t", {"t": (0.0, 1.0), "q": (0.0, 1.0)}, "has no variable q"),
        ("t", {}, "give an interval for t"),
        ("t", (0.0, math.inf), "finite and not empty"),
        ("t", (1.0, 1.0), "finite and not empty"),
    ],
)
def test_invalid_requests(input: str, over: object, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        monotonicity(one("t"), input, over)  # type: ignore[arg-type]


def test_a_pair_needs_a_single_input_and_a_positive_budget() -> None:
    with pytest.raises(ValueError, match="several inputs"):
        monotonicity(one("t * p", f"{T}, {P}"), "t", (0.0, 1.0))
    with pytest.raises(ValueError, match="budget must be positive"):
        monotonicity(one("t"), "t", (0.0, 1.0), budget=0)


def fail(*_: object) -> NoReturn:
    """A function of intervals that cannot be evaluated."""
    raise ValueError("no value")


def test_a_junction_that_cannot_be_bounded(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(engine, "_junction", lambda *_: None)
    found = monotonicity(one("piecewise((t, t < 1), (t + 5, t >= 1))"), "t", (0.0, 2.0))
    assert (found.status, found.direction) == ("unproven", None)
    assert "the junction t = 1.0 cannot be bounded" in found.method


def test_the_bounds_of_a_junction_that_fail(monkeypatch: pytest.MonkeyPatch) -> None:
    t, p = sympy.symbols("t p", real=True)
    cell = ((0.0, 1.0), (1.0, 2.0))
    # Over the other inputs: a search out of budget, then a largest step
    # with no finite bound.
    assert engine._junction(t * p, t * p - p, cell, 0, 1.0, 1, (t, p), 0) is None
    monkeypatch.setattr(engine, "_largest", lambda *_: None)
    assert engine._junction(t * p, t * p - p, cell, 0, 1.0, 1, (t, p), 100) is None
    # One input: the step at the point itself, with no finite bound.
    monkeypatch.setattr(engine, "_enclosure", lambda *_: (-math.inf, math.inf))
    assert engine._junction(t, t - 1, ((0.0, 1.0),), 0, 1.0, 1, (t,), 100) is None


def test_the_jumps_that_cannot_be_bounded(monkeypatch: pytest.MonkeyPatch) -> None:
    t, p = sympy.symbols("t p", real=True)
    one_input = ((0.0, 1.0),)
    # One input: a step that is not a real number, or not finite.
    assert engine._jump(t, sympy.sqrt(t - 2), one_input, 0, 1.0, 1, (t,), 100) is None
    huge = sympy.Float(1e308) * 10 * t
    assert engine._jump(t, huge, one_input, 0, 1.0, 1, (t,), 100) is None
    # Several: the largest step over the other inputs not bounded.
    monkeypatch.setattr(engine, "_largest", lambda *_: None)
    cell = ((0.0, 1.0), (1.0, 2.0))
    assert engine._jump(t * p, t * p - p, cell, 0, 1.0, 1, (t, p), 100) is None


def test_constant_branches_whose_junctions_cannot_be_bounded(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(engine, "_jump", lambda *_: None)
    found = monotonicity(one("piecewise((2, t < 5), (3, t >= 5))"), "t", (0.0, 10.0))
    assert (found.status, found.direction) == ("unproven", None)
    assert "the junctions cannot be bounded" in found.method
    assert len(found.plateaus) == 2


def test_what_cannot_be_differentiated_or_bounded(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    t = sympy.Symbol("t", real=True)
    g = sympy.Function("g")
    # A function of its own has no derivative to bound: no slope, no sign.
    assert engine._slope((g(t), t), (t,), 0, (1.0,)) == 0.0
    sign, at, reason = engine._sign_of(g(t), (t,), t, None, ((0.0, 1.0),), 10)
    assert (sign, at, reason) == (None, None, "a function it cannot differentiate")
    # Its value as a factor stays in the derivative.
    assert engine._derivative(t * g(1), t, None) is None
    monkeypatch.setattr(engine, "_interval_function", fail)
    sign, at, reason = engine._sign_of(t**2, (t,), t, None, ((1.0, 2.0),), 10)
    assert (sign, at, reason) == (None, None, "a function it cannot bound")
    monkeypatch.setattr(sympy, "diff", fail)
    assert engine._derivative.__wrapped__(t**3, t, None) is None


def test_the_interval_search_at_its_limits() -> None:
    t = sympy.Symbol("t", real=True)
    square = engine._interval_function((t,), (t, t**2))
    assert engine._enclosure(fail, ((0.0, 1.0),)) == (-math.inf, math.inf)
    # Over a point, nothing to halve: the value there.
    assert engine._largest(square, ((2.0, 2.0),), 10) == (4.0, (2.0,))
    # Out of budget at once: the upper bound, or nothing where none is finite.
    assert engine._largest(square, ((0.0, 2.0),), 0) == (4.0, (1.0,))
    assert engine._largest(fail, ((0.0, 2.0),), 0) is None
    # Decades of negative values are halved geometrically.
    low, high = engine._halves(((-1000.0, -1.0),), 0)
    assert low == ((-1000.0, -math.sqrt(1000.0)),)
    assert high == ((-math.sqrt(1000.0), -1.0),)


KOHLER = (
    SOURCE
    + """
[formulations.kohler]
label = "Koehler curve, the wet diameter written once"
expression = "S == (1 - kappa * D_d**3 / (D**3 - (1 - kappa) * D_d**3)) * exp(A / D)"
fixed_units = true
output = {{ identifier = "D", kind = "{kind}", unit = "{unit}", description = "D" }}
inputs = [{{ identifier = "S", kind = "DimensionlessRatio", unit = "UNITLESS", description = "S" }}]
coefficients = {{ D_d = {dry!r}, kappa = 0.6, A = {kelvin!r} }}

[[formulations.kohler.citations]]
reference = "src"
"""
)


@pytest.mark.parametrize(
    ("kind", "unit", "scale"),
    [
        ("Length", "M", 1.0),
        # The diameter in micrometres, as a ratio to 1 um.
        ("DimensionlessRatio", "UNITLESS", 1e-6),
        ("Length", "KiloM", 1e3),
    ],
)
def test_the_proof_does_not_depend_on_the_unit(
    kind: str, unit: str, scale: float
) -> None:
    # The Koehler curve of a dry particle of 100 nm (kappa = 0.6, A = 2.1 nm)
    # up to 0.9 um, just below its critical diameter (0.93 um), where the
    # slope nears 0: the same proof in metres, micrometres and kilometres,
    # the boxes being halved down to a width relative to the box examined.
    dry, kelvin = 100e-9 / scale, 2.1e-9 / scale
    document = KOHLER.format(kind=kind, unit=unit, dry=dry, kelvin=kelvin)
    formulation = load_catalog([document]).formulations["kohler"]
    box = {"S": (0.9, 1.0015), "D": (dry * (1 + 1e-6), 0.9e-6 / scale)}
    verdict = monotonicity(formulation, "S", box)
    assert (verdict.status, verdict.direction) == ("proven", "increasing")


@pytest.mark.parametrize("scale", [1.0, 1e-3, 1e3])
@pytest.mark.parametrize(
    ("low", "high", "sign"),
    [(1.0, 1e6, 1.0), (0.0, 1e6, 1.0), (-1.0, 1e6, 1.0), (-1e6, -1.0, -1.0)],
)
def test_a_box_over_decades_is_proven(
    scale: float, low: float, high: float, sign: float
) -> None:
    # Non-regression: a slope (x - 1)^2 + 1e-4 that nears 0 near the bottom
    # of six decades, from 1, from 0 or across it, or mirrored below 0, is
    # proven in any unit, each width measured against the magnitude of its
    # box.
    x = f"({sign!r} * t / {scale!r})"
    expression = f"{x} ** 3 / 3 - {x} ** 2 + 1.0001 * {x}"
    verdict = monotonicity(one(expression), "t", (low * scale, high * scale))
    direction = "increasing" if sign > 0 else "decreasing"
    assert (verdict.status, verdict.direction) == ("proven", direction)


@pytest.mark.parametrize(
    ("low", "high", "shift"), [(1e-200, 1e-150, 461.0), (1e150, 1e200, -345.0)]
)
def test_a_box_of_extreme_values_is_proven(
    low: float, high: float, shift: float
) -> None:
    # Halved geometrically where the product of its ends would underflow or
    # overflow: a polynomial in u = ln t + shift whose slope, (u - 1)^2 +
    # 0.01 over t, nears 0 inside the box.
    u = f"(ln(t) + {shift!r})"
    expression = f"{u} ** 3 / 3 - {u} ** 2 + 1.01 * {u}"
    verdict = monotonicity(one(expression), "t", (low, high))
    assert (verdict.status, verdict.direction) == ("proven", "increasing")


def test_a_box_whose_ends_add_up_beyond_a_float_gets_a_verdict() -> None:
    # Halved linearly, whose middle would overflow as the sum of its ends:
    # a slope of (u - 1.35)^2 + 0.0775 over the box.
    ((low, middle),), ((same, high),) = engine._halves(((1e308, 1.7e308),), 0)
    assert low < middle == same < high
    assert middle == pytest.approx(1.35e308)
    u = "(t / 1e308)"
    expression = f"{u} ** 3 / 3 - 1.35 * {u} ** 2 + 1.9 * {u}"
    verdict = monotonicity(one(expression), "t", (1e308, 1.7e308))
    assert (verdict.status, verdict.direction) == ("proven", "increasing")
    # A slope of (u - 1.35)^2 - 0.0225, negative from 1.2e308 to 1.5e308:
    # refuted at a point of the box.
    expression = f"{u} ** 3 / 3 - 1.35 * {u} ** 2 + 1.8 * {u}"
    verdict = monotonicity(one(expression), "t", (1e308, 1.7e308))
    assert verdict.status == "refuted"
    assert 1e308 <= verdict.at["t"] <= 1.7e308
    # A junction in the box: each cell finds the branch that holds it.
    expression = "piecewise((t / 1e300, t <= 1.2e308), (t / 1e300 + 1.0, t > 1.2e308))"
    verdict = monotonicity(one(expression), "t", (1e308, 1.7e308))
    assert (verdict.status, verdict.direction) == ("proven", "increasing")
    expression = (
        "piecewise((t / 1e300, t <= -1.2e308), (t / 1e300 + 1.0, t > -1.2e308))"
    )
    verdict = monotonicity(one(expression), "t", (-1.7e308, -1e308))
    assert (verdict.status, verdict.direction) == ("proven", "increasing")


def test_another_input_from_0_does_not_exhaust_the_budget() -> None:
    # The salinity from 0 is no longer halved over decades near 0, each
    # sub-box halved again in temperature: proven within the budget.
    weiss = catalog().formulations["weiss_price1980_vapour_pressure"]
    verdict = monotonicity(weiss, "T", {"T": (273.0, 313.0), "S": (0.0, 40.0)})
    assert (verdict.status, verdict.direction) == ("proven", "increasing")


def test_a_step_back_from_zero_has_no_relative_size() -> None:
    # ln(t) is 0 at the junction, ln(p) either side of 0 beyond it.
    f = one("ln(piecewise((t, t < 1), (p, t >= 1)))", f"{T}, {P}")
    verdict = monotonicity(f, "t", {"t": (0.5, 3.0), "p": (0.5, 2.0)})
    assert verdict.status == "unproven"
