# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Cases that once gave a wrong number without a message."""

from pathlib import Path
from typing import Any

import numpy as np
import pint
import pytest

from nomogram.catalog import CatalogError, catalog, load_catalog
from nomogram.comparison import compose
from nomogram.inversion import NumericalInverse, invert
from nomogram.model import Formulation, Variable
from nomogram.monotonicity import monotonicity
from nomogram.units import Q_

CATALOG = catalog()

_UNITS = {
    "p": ("Pressure", "HectoPA"),
    "q": ("Pressure", "PA"),
    "s": ("Pressure", "HectoPA"),
    "r": ("RelativeHumidity", "PERCENT"),
}


def entry(
    expression: str, names: str, *, fixed: object = "false", more: str = ""
) -> str:
    """A catalog of one formulation, of inputs named by one letter."""
    inputs = ", ".join(
        f'{{ identifier = "{n}", kind = "{kind}", unit = "{unit}", description = "in" }}'
        for n in names.split()
        for kind, unit in [_UNITS.get(n, ("DimensionlessRatio", "UNITLESS"))]
    )
    return (
        '[formulations.f]\nlabel = "F"\n'
        f'expression = "{expression}"\nfixed_units = {fixed}\n'
        'output = { identifier = "y", kind = "DimensionlessRatio", '
        f'unit = "UNITLESS", description = "out" }}\ninputs = [{inputs}]\n{more}'
    )


def formulation(expression: str, names: str = "x", more: str = "") -> Formulation:
    text = entry(expression, names, more=more)
    return load_catalog([text]).formulations["f"]


@pytest.mark.parametrize(
    ("expression", "names"),
    [
        ("x ** r", "x r"),
        ("x ** (p / q)", "x p q"),
        ("piecewise((1, p - q < 0), (2, p - q >= 0))", "p q"),
        ("piecewise((1, ln(p / q) < x), (2, ln(p / q) >= x))", "p q x"),
    ],
)
def test_units_that_leave_a_factor_are_refused(expression: str, names: str) -> None:
    with pytest.raises(CatalogError, match="write the"):
        load_catalog([entry(expression, names)])


def test_a_condition_in_one_unit_is_accepted() -> None:
    f = formulation("piecewise((1, p - s < 0), (2, p - s >= 0))", "p s")
    assert f.evaluate(p=Q_(10, "hPa"), s=Q_(500, "Pa")).magnitude == 2


@pytest.mark.parametrize("value", ['"false"', "0", "[]"])
def test_fixed_units_is_a_boolean(value: str) -> None:
    with pytest.raises(CatalogError, match="expected true or false"):
        load_catalog([entry("x", "x", fixed=value)])


@pytest.mark.parametrize(
    ("argument", "message"), [("p + q", "adds"), ("p * (x ** r)", "takes r")]
)
def test_an_argument_mixing_units_is_refused(argument: str, message: str) -> None:
    called = (
        '[formulations.g]\nlabel = "G"\nexpression = "a * u"\nfixed_units = true\n'
        'output = { identifier = "z", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }\n'
        'inputs = [{ identifier = "u", kind = "Pressure", unit = "HectoPA", description = "in" }]\n'
        "coefficients = { a = 1.0 }\n"
    )
    names = " ".join(n for n in ("p", "q", "x", "r") if n in argument)
    text = entry(f"g(u={argument})", names, fixed="true", more='calls = { g = "g" }\n')
    with pytest.raises(CatalogError, match=message):
        load_catalog([called + text])


def test_a_difference_is_not_given_in_degrees_celsius() -> None:
    f = CATALOG.formulations["entrainment_velocity"]
    flux = Q_(0.02, "K*m/s")
    expected = f.evaluate(F=flux, Delta_theta=Q_(2, "K")).magnitude
    for unit in ("delta_degC", "K"):
        given = f.evaluate(F=flux, Delta_theta=Q_(2, unit)).magnitude
        assert given == pytest.approx(expected)
    with pytest.raises(ValueError, match="Delta_theta is a difference.*delta_degC"):
        f.evaluate(F=flux, Delta_theta=Q_(2, "degC"))


def test_an_edited_personal_catalog_is_read_again(tmp_path: Path) -> None:
    path = tmp_path / "mylab.toml"
    header = '[catalog]\nname = "mylab"\nformat = 2\n'

    def result(factor: int, encoding: str = "utf-8") -> Any:
        text = header + entry(f"{factor} * x", "x").replace(".f]", '."mylab:f"]')
        path.write_text(text, encoding=encoding)
        found = catalog("core", extra=[path]).formulations["mylab:f"]
        return found.evaluate(x=Q_(1, "")).magnitude

    assert result(2) == 2
    assert result(3) == 3
    # The byte order mark of some editors of Windows.
    assert result(4, "utf-8-sig") == 4


def test_a_catalog_in_another_encoding_is_named(tmp_path: Path) -> None:
    path = tmp_path / "mylab.toml"
    path.write_bytes("# é".encode("latin-1"))
    with pytest.raises(CatalogError, match="mylab.toml: not encoded in UTF-8"):
        load_catalog([path])


def test_an_undeclared_coefficient_of_a_quantity_equation_is_a_pure_number() -> None:
    f = CATALOG.formulations["psychrometric_constant"]
    unit = f.coefficient_units["epsilon"].unit
    assert unit is not None
    assert pint.Unit(str(unit)) == pint.Unit("dimensionless")


def test_too_many_branches_are_refused_at_once() -> None:
    piece = "piecewise((1, x < 0), (x, x >= 0))"
    with pytest.raises(CatalogError, match="more than 256 cases"):
        load_catalog(
            [
                entry(
                    " + ".join(
                        [piece] * 1
                        + [
                            piece.replace("x < 0", f"x < {k}").replace(
                                "x >= 0", f"x >= {k}"
                            )
                            for k in range(1, 14)
                        ]
                    ),
                    "x",
                )
            ]
        )


def test_one_name_does_not_hold_two_quantities() -> None:
    # phi, the latitude of one and the elevation of the radar of the other.
    f = CATALOG.formulations
    with pytest.raises(ValueError, match="phi is .* one name cannot hold both"):
        compose(
            f["wmo_geopotential_height_wgs84"],
            {"z": f["rinehart2010_radar_beam_height"]},
        )


@pytest.mark.parametrize("end", [35.0, 1.0])
def test_the_inverse_of_a_cube_goes_below_zero(end: float) -> None:
    cube = formulation("x ** 3")
    x = Variable("x", "DimensionlessRatio", "UNITLESS", "x")
    y = Variable("y", "DimensionlessRatio", "UNITLESS", "y")
    inverse = invert(cube, "x", output=x, input=y, search=(-1.0, end))
    found = inverse.evaluate(y=Q_([-0.5, 0.5], "")).magnitude
    assert found == pytest.approx(np.array([-1, 1]) * 0.5 ** (1 / 3))


def test_a_sum_of_sines_is_inverted_numerically() -> None:
    f = formulation("sin(4 * x) - 0.5 * cos(2 * x) - 0.2 * sin(2 * x)")
    x = Variable("x", "DimensionlessRatio", "UNITLESS", "x")
    y = Variable("y", "DimensionlessRatio", "UNITLESS", "y")
    inverse = invert(f, "x", output=x, input=y, search=(0.0, 0.3))
    assert isinstance(inverse, NumericalInverse)
    found = inverse.evaluate(y=f.evaluate(x=Q_(0.2, ""))).magnitude
    assert found == pytest.approx(0.2)


def test_a_jump_is_not_proven_monotonic() -> None:
    f = formulation("atan(sin(x) / cos(x))")
    values = f.evaluate(x=Q_([1.5, 1.6], "")).magnitude
    assert values[1] < values[0]
    assert monotonicity(f, "x", (0.0, 3.0)).status != "proven"
    assert monotonicity(f, "x", (0.0, 1.5)).status == "proven"
