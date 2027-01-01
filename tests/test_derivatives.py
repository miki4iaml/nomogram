# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The derivatives :func:`nomogram.sensitivity.sensitivity` gives: exact,
through compositions, inverses and systems."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from nomogram._coefficients import changed, held
from nomogram.catalog import catalog
from nomogram.comparison import compose, partial
from nomogram.inversion import invert
from nomogram.model import Variable
from nomogram.sensitivity import Change, RemarkKind, sensitivity
from nomogram.systems import System
from nomogram.units import Q_

F = catalog().formulations
SYSTEMS = catalog().systems
HA = compose(
    F["mass_concentration_ideal_gas"],
    {"e_s": F["sonntag1990_magnus"]},
    bind={"t": "T"},
)
ROOM: dict[str, Any] = {"T": Q_(20, "degC"), "RH": Q_(50, "percent")}


def dew_point() -> Any:
    magnus = F["sonntag1990_magnus"]
    (t,), e = magnus.inputs, magnus.output
    return invert(
        magnus,
        t.identifier,
        output=Variable("t", t.kind, t.unit, "dew point"),
        input=Variable("e", e.kind, e.unit, "vapour pressure"),
        method="numerical",
        search=(-40.0, 50.0),
    )


#: One of each sort: in fixed units, with degrees Celsius, calls, branches, a
#: maximum, an implicit equation, a conventional scale, a chain, an inverse,
#: a system solved in turn and two with unknowns.
CASES: dict[str, tuple[Any, dict[str, Any]]] = {
    "fixed units": (F["sonntag1990"], {"T": Q_(290, "K")}),
    "celsius": (F["sonntag1990_magnus"], {"t": Q_(12, "degC")}),
    "branches": (F["metpy171_saturation_vapour_pressure_auto"], {"T": Q_(260, "K")}),
    "calls": (
        F["relative_humidity_ice_from_frost_point"],
        {"p": Q_(900, "hPa"), "t": Q_(-5, "degC"), "t_f": Q_(-9, "degC")},
    ),
    "maximum": (
        F["ecmwf_cy50r1_surface_runoff"],
        {
            "P": Q_(0.02, "m"),
            "W": Q_(0.2, "m"),
            "W_s": Q_(0.4, "m"),
            "b": Q_(0.3, ""),
        },
    ),
    "implicit": (
        F["bolton1980_wet_bulb_potential_temperature"],
        {"theta_E": Q_(330, "K")},
    ),
    "chain": (HA, ROOM),
    "partial": (partial(HA, RH=ROOM["RH"]), {"T": ROOM["T"]}),
    "inverse": (dew_point(), {"e": Q_(12, "hPa")}),
    "inverse in a chain": (
        compose(F["goff1957"], {"T": dew_point()}),
        {"e": Q_(12, "hPa")},
    ),
    "system": (
        SYSTEMS["schumann1996_threshold_temperature"],
        {"G": Q_(1.6, "Pa/K"), "U": Q_(40, "percent")},
    ),
    "loop": (
        SYSTEMS["coare36_surface_layer"],
        {
            "T": Q_(293.15, "K"),
            "T_surf": Q_(295.15, "K"),
            "q": Q_(10, "g/kg"),
            "q_surf": Q_(16, "g/kg"),
            "U": Q_(8, "m/s"),
            "g": Q_(9.81, "m/s^2"),
            "nu": Q_(1.5e-5, "m^2/s"),
            "z_i": Q_(600, "m"),
            **{z: Q_(10, "m") for z in ("z_u", "z_t", "z_q")},
        },
    ),
}


def results(target: Any, at: dict[str, Any]) -> dict[str, float]:
    found = target.evaluate(**at)
    if isinstance(target, System):
        return {name: float(found[name].magnitude) for name in target.outputs}
    return {target.output.identifier: float(found.magnitude)}


@pytest.mark.parametrize("case", CASES)
def test_a_derivative_is_the_limit_of_the_differences(case: str) -> None:
    target, at = CASES[case]
    found = sensitivity(target, at, wrt="all")
    names = [*at, *(n for n, one in held(target).items() if not one.refused)]
    base = results(target, at)
    for name in names:
        if name in at:
            value = at[name].magnitude
        else:
            value = held(target)[name].item.value
        step = 1e-4 * (abs(value) or 1.0)
        sides = []
        for x in (value + step, value - step, value + step / 2, value - step / 2):
            if name in at:
                sides.append(results(target, {**at, name: Q_(x, at[name].units)}))
            else:
                sides.append(results(changed(target, {name: x}), at))
        for output, one in found.outputs.items():
            slope = one.derivatives[name].value.magnitude
            # Two steps, the error in their square taken out.
            wide = (sides[0][output] - sides[1][output]) / (2 * step)
            near = (sides[2][output] - sides[3][output]) / step
            expected = (4 * near - wide) / 3
            rounding = 1e-12 * abs(base[output]) / step
            assert slope == pytest.approx(expected, rel=1e-5, abs=rounding), (
                name,
                output,
            )
            assert one.derivatives[name].exact


def test_the_derivative_in_its_unit_and_relative() -> None:
    found = sensitivity(HA, ROOM)
    t, rh = found.derivatives["T"], found.derivatives["RH"]
    assert t.value.to("g/m^3/K").magnitude == pytest.approx(0.504, abs=5e-4)
    assert rh.value.to("g/m^3/percent").magnitude == pytest.approx(0.1724, abs=5e-5)
    assert rh.relative == pytest.approx(1, rel=1e-12)  # proportional
    assert t.relative is None  # of 20 degC, no proportion
    assert found.outputs["rho_v"].effects == {}
    assert "Held fixed" not in str(found)
    # A point of temperature, per unit of a pressure.
    (slope,) = sensitivity(dew_point(), {"e": Q_(12, "hPa")}).derivatives.values()
    assert slope.value.check("[temperature] / [pressure]")
    assert slope.relative is None


def test_the_effect_of_a_small_change_is_linear() -> None:
    by = {"T": Q_(0.01, "K"), "RH": Q_(-0.01, "percent")}
    found = sensitivity(HA, ROOM, by, together={"both": ("T", "RH")})
    for effect in found.outputs["rho_v"].effects.values():
        for side in ("minus", "plus"):
            line = getattr(effect, f"linear_{side}").magnitude
            assert getattr(effect, side).magnitude == pytest.approx(line, rel=1e-3)
        assert effect.remarks == ()
    large = sensitivity(HA, ROOM, {"T": Q_(10, "K")})["T"]
    assert {r.kind for r in large.remarks} == {RemarkKind.NOT_LINEAR}
    none = sensitivity(HA, ROOM, by, wrt=())
    assert none.derivatives == {}
    assert none["T"].linear_plus is None


def test_a_maximum_that_is_not_reached_leaves_a_derivative() -> None:
    # With much rain the maximum is 0: R = P - (W_s - W).
    at = {**CASES["maximum"][1], "P": Q_(1, "m")}
    slopes = sensitivity(F["ecmwf_cy50r1_surface_runoff"], at).derivatives
    found = {n: one.value.to_base_units().magnitude for n, one in slopes.items()}
    assert found == pytest.approx({"P": 1, "W": 1, "W_s": -1, "b": 0})


def test_at_a_junction_there_are_two_derivatives() -> None:
    snow = F["sturm1997_snow_thermal_conductivity"]
    at = {"rho": Q_([100.0, 156.0, 300.0], "kg/m^3")}
    found = sensitivity(snow, at, {"rho": Q_(60, "kg/m^3")}, wrt="all")
    slope = found.derivatives["rho"]
    (remark,) = slope.remarks
    assert remark.kind is RemarkKind.TWO_SLOPES
    assert list(remark.where) == [False, True, False]
    assert list(np.isnan(slope.value.magnitude)) == [False, True, False]
    assert slope.value.magnitude[0] == pytest.approx(0.000234)
    # The coefficients of the piece in use have theirs there.
    b_0 = found.derivatives["sturm1997_snow_thermal_conductivity.b_0"]
    assert list(b_0.value.magnitude) == [0, 1, 1]
    # 100 to 160, and 156 to 96, change of piece.
    where = {
        r.side: list(r.where)
        for r in found["rho"].remarks
        if r.kind is RemarkKind.OTHER_PIECE
    }
    assert where == {"plus": [True, False, False], "minus": [False, True, False]}


def test_a_double_root_has_no_derivative() -> None:
    # At saturation the two threshold temperatures meet.
    threshold = SYSTEMS["schumann1996_threshold_temperature"]
    at = {"G": Q_(1.6, "Pa/K"), "U": Q_([40, 100], "percent")}
    slope = sensitivity(threshold, at, output="T_LC").derivatives["U"]
    (remark,) = slope.remarks
    assert remark.kind is RemarkKind.NO_DERIVATIVE
    assert list(remark.where) == [False, True]


class Python:
    """A chain written in Python: nothing says how it computes."""

    key = "python"
    inputs = HA.inputs
    output = HA.output

    def evaluate(self, **given: Any) -> Any:
        return HA.evaluate(**given)


def test_an_object_of_someone_else_by_finite_differences() -> None:
    found = sensitivity(Python(), ROOM, {"T": Q_(0.5, "K")})
    expected = sensitivity(HA, ROOM).derivatives["T"].value.magnitude
    slope = found.derivatives["T"]
    assert not slope.exact
    assert slope.value.magnitude == pytest.approx(expected, rel=1e-7)


def test_names_refused_and_values_missing() -> None:
    with pytest.raises(ValueError, match="R_v_iapws95 is held fixed"):
        sensitivity(HA, ROOM, wrt="R_v_iapws95")
    with pytest.raises(ValueError, match="t is not an input"):
        sensitivity(HA, ROOM, wrt=["t"])
    cold = sensitivity(HA, {**ROOM, "RH": Q_([50, np.nan], "percent")}, wrt="T")
    assert list(np.isnan(cold.derivatives["T"].value.magnitude)) == [False, True]
    assert cold.derivatives["T"].remarks == ()
    relative = sensitivity(HA, ROOM, {"sonntag1990_magnus.C": Change.relative(0.01)})
    assert relative.derivatives["sonntag1990_magnus.C"].relative == pytest.approx(1)
