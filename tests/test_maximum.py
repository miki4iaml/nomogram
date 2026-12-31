# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for max(a, b, ...): syntax, units, rendering, values, monotonicity."""

import numpy as np
import pytest
import sympy
from matplotlib.mathtext import MathTextParser

from nomogram.catalog import CatalogError, load_catalog
from nomogram.differentiation import derivative
from nomogram.dimensions import DimensionError
from nomogram.expression import (
    LATEX_COMMANDS,
    ExpressionError,
    compile_numeric,
    latex_commands,
    parse_expression,
    to_latex,
)
from nomogram.inversion import InversionError, invert
from nomogram.model import Formulation, Variable
from nomogram.monotonicity import monotonicity
from nomogram.similarity import DerivationError, gradient_function, profile_function
from nomogram.systems import Equation, System
from nomogram.units import Q_

NAMES = ["a", "b", "c"]

SOURCE = """
[references.src]
authors = "A."
title = "T"
status = "verified"

[kinds.StabilityParameter]
label = "StabilityParameter"
specialization_of = "DimensionlessRatio"

[kinds.GradientFunctionForMomentum]
label = "GradientFunctionForMomentum"
specialization_of = "DimensionlessRatio"

[kinds.ProfileFunctionForMomentum]
label = "ProfileFunctionForMomentum"
specialization_of = "DimensionlessRatio"
"""

PA = 'kind = "Pressure", unit = "PA"'
HPA = 'kind = "Pressure", unit = "HectoPA"'
KELVIN = 'kind = "ThermodynamicTemperature", unit = "K"'
ONE = 'kind = "DimensionlessRatio", unit = "UNITLESS"'


def entry(
    key: str,
    expression: str,
    inputs: dict[str, str],
    output: str = PA,
    *,
    unknown: str = "y",
    fixed_units: bool = False,
    extra: str = "",
) -> str:
    declared = ", ".join(
        f'{{ identifier = "{k}", {v}, description = "{k}" }}' for k, v in inputs.items()
    )
    return f"""
[formulations.{key}]
label = "{key}"
expression = "{expression}"
fixed_units = {str(fixed_units).lower()}
output = {{ identifier = "{unknown}", {output}, description = "y" }}
inputs = [{declared}]
{extra}
[[formulations.{key}.citations]]
reference = "src"
"""


def one(*args: object, **kwargs: object) -> Formulation:
    text = SOURCE + entry("f", *args, **kwargs)  # type: ignore[arg-type]
    return load_catalog([text]).formulations["f"]


# --- Syntax ----------------------------------------------------------------


@pytest.mark.parametrize(
    ("source", "message"),
    [
        ("max(a)", "two positional arguments or more"),
        ("max()", "two positional arguments or more"),
        ("max(a, b, key=c)", "two positional arguments or more"),
        ("max(*a, b)", "unsupported syntax: Starred"),
        ("max(sqrt(-1), a)", "compares real values"),
        ("min(a, b)", "only calls to .*max.* are allowed"),
        ("max", "undeclared name"),
    ],
)
def test_other_forms_are_refused(source: str, message: str) -> None:
    with pytest.raises(ExpressionError, match=message):
        parse_expression(source, NAMES)


def test_max_is_a_reserved_name() -> None:
    with pytest.raises(ExpressionError, match="reserved name"):
        parse_expression("max", ["max"])


# --- Values and rendering --------------------------------------------------


def test_the_largest_value_broadcast() -> None:
    function = compile_numeric(
        parse_expression("2 * max(a, b + 1, c)", NAMES), tuple(NAMES)
    )
    found = function(np.array([[1.0], [5.0]]), np.array([0.0, 2.0, 9.0]), 2.0)
    assert found.tolist() == [[4.0, 6.0, 20.0], [10.0, 10.0, 20.0]]


def test_an_unknown_value_leaves_the_largest_unknown() -> None:
    function = compile_numeric(parse_expression("max(a, b)", NAMES), ("a", "b"))
    assert np.isnan(function(np.array([np.nan, 1.0]), np.array([1.0, np.nan]))).all()


@pytest.mark.parametrize("source", ["max(b, a)", "c * max(a, b, 0) ** 2"])
def test_the_rendering_stays_in_the_common_subset(source: str) -> None:
    tex = to_latex(parse_expression(source, NAMES))
    assert r"\max\left(" in tex
    assert latex_commands(tex) <= LATEX_COMMANDS
    MathTextParser("path").parse(f"${tex}$")


# --- Units -----------------------------------------------------------------


def test_the_values_share_a_dimension() -> None:
    with pytest.raises((CatalogError, DimensionError)):
        _ = one("max(p, T)", {"p": PA, "T": KELVIN}).output_factor


@pytest.mark.parametrize(
    "expression", ["max(p, q)", "p * ln(max(p, q) / q)", "p * q / max(p, q)"]
)
def test_the_values_share_a_unit(expression: str) -> None:
    with pytest.raises((CatalogError, DimensionError), match="in one unit"):
        _ = one(expression, {"p": PA, "q": HPA}).output_factor


def test_zero_has_every_unit() -> None:
    f = one("max(p - q, 0)", {"p": HPA, "q": HPA})
    assert f.evaluate(p=Q_(3, "hPa"), q=Q_(1, "hPa")).to("Pa").magnitude == 200
    assert f.evaluate(p=Q_(1, "hPa"), q=Q_(3, "hPa")).magnitude == 0


def test_the_unit_of_a_coefficient_is_inferred_through_max() -> None:
    f = one(
        "max(A * T, p, 0)",
        {"p": PA, "T": KELVIN},
        fixed_units=True,
        extra="coefficients = { A = 2.0 }",
    )
    inferred = f.coefficient_units["A"].unit
    assert Q_(1.0, inferred).to("Pa/K").magnitude == pytest.approx(1.0)


def test_a_branch_zero_has_every_unit_in_max() -> None:
    f = one(
        "max(piecewise((0, p < q), (p - q, p >= q)), q)",
        {"p": HPA, "q": HPA},
        HPA,
    )
    assert f.evaluate(p=Q_(5, "hPa"), q=Q_(1, "hPa")).magnitude == 4
    assert f.evaluate(p=Q_(1, "hPa"), q=Q_(3, "hPa")).magnitude == 3


def test_the_unit_of_a_coefficient_is_inferred_from_max_in_a_condition() -> None:
    f = one(
        "piecewise((p, p < max(A, B)), (2 * p, p >= max(A, B)))",
        {"p": PA},
        fixed_units=True,
        extra="coefficients = { A = 1.0, B = 2.0 }",
    )
    for name in ("A", "B"):
        assert Q_(1.0, f.coefficient_units[name].unit).to("Pa").magnitude == 1


# --- Monotonicity ----------------------------------------------------------


def over(expression: str, box: dict[str, tuple[float, float]], name: str = "a") -> str:
    f = one(expression, dict.fromkeys(box, ONE), ONE, fixed_units=True)
    found = monotonicity(f, name, box)
    assert not (found.status == "proven" and found.strict)
    return f"{found.status} {found.direction}"


def test_the_direction_of_the_largest_value() -> None:
    box = {"a": (0.0, 4.0), "b": (1.0, 3.0)}
    assert over("max(a, b)", box) == "proven increasing"
    assert over("exp(-max(a, b))", box) == "proven decreasing"
    assert over("max(a, 2 * b, 3)", box) == "proven increasing"


def test_a_kink_is_not_taken_for_a_direction() -> None:
    """max(2 - a, a) decreases, then increases."""
    assert over("max(2 - a, a)", {"a": (0.0, 4.0)}).startswith("refuted")
    assert not over(
        "max(1 - a, a - 1, b)", {"a": (0.0, 4.0), "b": (0.0, 0.5)}
    ).startswith("proven")


def test_a_plateau_of_the_largest_value_is_not_strict() -> None:
    def strict(expression: str) -> bool:
        f = one(expression, {"a": ONE}, ONE, fixed_units=True)
        found = monotonicity(f, "a", (0.0, 4.0))
        assert found.status == "proven"
        return found.strict

    # Constant over a part of the interval.
    assert not strict("max(a, 1)")
    assert not strict("sqrt(max(a - 1, 0))")
    assert not strict("max(a, 1) - a")
    assert not strict("piecewise((max(a, 1), a < 2), (a, a >= 2))")
    # The constant is never the largest.
    assert strict("max(a, -1)")


def test_the_interval_of_a_step_holds_both_its_values() -> None:
    from mpmath import iv

    from nomogram.monotonicity import _interval_namespace

    space = _interval_namespace()
    ends = [
        (float(v.a), float(v.b))
        for v in (
            space["_step"](iv.mpf([-1, 1])),
            space["_step"](iv.mpf([0, 0])),
            space["_step"](iv.mpf([1, 2])),
            space["_step"](iv.mpf([-2, -1])),
            space["max"](iv.mpf([0, 5]), iv.mpf([2, 3])),
        )
    ]
    assert ends == [(0, 1), (0, 1), (1, 1), (0, 0), (2, 5)]


# --- What it is refused in -------------------------------------------------


def test_it_is_neither_inverted_nor_differentiated() -> None:
    f = one("max(a, 1)", {"a": ONE}, ONE, fixed_units=True)
    with pytest.raises(InversionError, match="max"):
        invert(
            f,
            "a",
            output=Variable("a", "DimensionlessRatio", "UNITLESS", "a"),
            input=Variable("y", "DimensionlessRatio", "UNITLESS", "y"),
        )
    with pytest.raises(DerivationError, match="max"):
        derivative(f, "a", output=Variable("d", "DimensionlessRatio", "UNITLESS", "d"))


def test_a_profile_function_is_not_derived_through_it() -> None:
    zeta = 'kind = "StabilityParameter", unit = "UNITLESS"'
    for derive, kind in (
        (profile_function, "GradientFunctionForMomentum"),
        (gradient_function, "ProfileFunctionForMomentum"),
    ):
        output = f'kind = "{kind}", unit = "UNITLESS"'
        f = one("max(1 + 5 * a, 1)", {"a": zeta}, output, fixed_units=True)
        with pytest.raises(DerivationError, match="max"):
            derive(f)


def test_an_implicit_equation_holds_none() -> None:
    with pytest.raises(CatalogError, match="implicit equation holds no max"):
        one("y + exp(y) == max(a, 1)", {"a": ONE}, ONE, fixed_units=True)


# --- Systems ---------------------------------------------------------------


@pytest.mark.parametrize(("c", "x"), [(6.0, 4.0), (0.0, 1.0)])
def test_a_system_solved_on_each_side_of_the_kink(c: float, x: float) -> None:
    """x = max(c - y, 1), y = x / 2."""
    text = SOURCE + "".join(
        entry(key, expression, dict.fromkeys(inputs, ONE), ONE, unknown=out)
        for key, expression, inputs, out in (
            ("fx", "max(c - y, 1)", "cy", "x"),
            ("fy", "x / 2", "x", "y"),
        )
    )
    f = load_catalog([text]).formulations
    system = System("s", "s", (Equation(f["fx"]), Equation(f["fy"])), start={"y": "c"})
    solution = system.evaluate(c=Q_(c, ""))
    assert solution["x"].magnitude == pytest.approx(x)


def test_sympy_does_not_count_it_among_its_functions() -> None:
    """Why the walks over an expression name it."""
    assert not isinstance(parse_expression("max(a, b)", NAMES), sympy.Function)
