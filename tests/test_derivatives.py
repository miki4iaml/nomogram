# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The derivatives :func:`nomogram.sensitivity.sensitivity` gives: exact,
through compositions, inverses and systems."""

from __future__ import annotations

import sys
import threading
import warnings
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


def test_the_top_of_a_hump_inverted_has_no_derivative() -> None:
    # Its numerical root is known to the square root of a rounding error only.
    length = F["ecmwf_ifs_roughness_length_momentum_sea_ice"]
    (c,), z = length.inputs, length.output
    top = 0.4954774  # where the slope of the formula is 0
    low, high = top - 1e-3, top + 1e-3
    for _ in range(60):
        middle = (low + high) / 2
        at = {"c_i": Q_(middle, "")}
        slope = sensitivity(length, at).derivatives["c_i"].value.magnitude
        low, high = (middle, high) if slope > 0 else (low, middle)
    found = invert(
        length,
        "c_i",
        output=Variable("c", c.kind, c.unit, "ice"),
        input=Variable("z", z.kind, z.unit, "roughness"),
        method="numerical",
        search=(0.1, low),
    )
    highest = length.evaluate(c_i=Q_(low, ""))
    (remark,) = sensitivity(found, {"z": highest}).derivatives["z"].remarks
    assert remark.kind is RemarkKind.NO_DERIVATIVE
    (slope,) = sensitivity(found, {"z": 0.99 * highest}).derivatives.values()
    assert slope.value.magnitude > 0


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


def test_arrays_of_two_dimensions_keep_their_shape() -> None:
    snow = F["sturm1997_snow_thermal_conductivity"]
    by = {"rho": Q_(60, "kg/m^3")}
    values: Any = [[100.0, 150.0, 300.0], [100.0, 200.0, 155.0]]
    found = sensitivity(snow, {"rho": Q_(values, "kg/m^3")}, by)["rho"]
    crossed = {
        r.side: r.where for r in found.remarks if r.kind is RemarkKind.OTHER_PIECE
    }
    assert crossed["plus"].tolist() == [[True, True, False], [True, False, True]]
    pair: Any = [[100.0], [300.0]]
    column = {"rho": Q_(pair, "kg/m^3")}
    for remark in sensitivity(snow, column, by)["rho"].remarks:
        assert np.shape(remark.where) == (2, 1)
    for remark in sensitivity(snow, {"rho": Q_(100.0, "kg/m^3")}, by)["rho"].remarks:
        assert remark.where is True
    # A change wider than the values.
    pair = [[60.0], [1.0]]
    wide = {"rho": Q_(pair, "kg/m^3")}
    found = sensitivity(snow, {"rho": Q_([100.0, 300.0], "kg/m^3")}, wide)["rho"]
    assert found.plus.magnitude.shape == (2, 2)


@pytest.mark.parametrize(
    ("key", "name", "unit", "expected"),
    [
        ("fmh11_convective_z_r", "R", "mm/h", 0.0),
        ("cheng_brutsaert2005_profile_function_momentum_stable", "zeta", "", -6.1),
        ("ecmwf_ifs_sea_direct_albedo", "mu_0", "", 0.0),
    ],
)
def test_a_power_has_a_derivative_at_zero(
    key: str, name: str, unit: str, expected: float
) -> None:
    (slope,) = sensitivity(F[key], {name: Q_(0.0, unit)}).derivatives.values()
    assert slope.value.magnitude == pytest.approx(expected, rel=1e-12)
    assert slope.remarks == ()


def test_a_smooth_junction_has_one_derivative() -> None:
    at = {"T": Q_(250.16, "K")}
    slope = sensitivity(F["ecmwf_ifs_mixed_phase_fraction"], at).derivatives["T"]
    assert slope.value.magnitude == pytest.approx(0, abs=1e-12)
    assert slope.remarks == ()


def test_the_edge_of_a_definition_has_one_derivative() -> None:
    # The profile starts at the sea level: nothing below.
    at = {"H": Q_(0, "km")}
    slope = sensitivity(F["itu_r_p835_temperature"], at).derivatives["H"]
    assert slope.value.to("K/km").magnitude == pytest.approx(-6.5)
    assert slope.remarks == ()


def test_a_double_root_leaves_the_other_outputs_their_derivatives() -> None:
    threshold = SYSTEMS["schumann1996_threshold_temperature"]
    at = {"G": Q_(1.6, "Pa/K"), "U": Q_(100, "percent")}
    found = sensitivity(threshold, at)
    other = sensitivity(threshold, {**at, "U": Q_(50, "percent")})
    for name in at:
        slope, same = (x.outputs["T_LM"].derivatives[name] for x in (found, other))
        assert slope.value.magnitude == pytest.approx(same.value.magnitude)
        assert slope.remarks == ()
    assert found.outputs["T_LC"].derivatives["U"].remarks != ()


def test_a_ratio_read_in_decibels() -> None:
    f = F["coppens1979_convergence_zone_transmission_loss"]
    at = {"r_CZ": Q_(50, "km"), "a": Q_(0.05, "dB/km")}
    for gain in (10.0, 1e-9):
        slope = sensitivity(f, {**at, "G": Q_(gain, "")}).derivatives["G"]
        expected = -10 / np.log(10) / gain
        assert slope.value.magnitude == pytest.approx(expected, rel=1e-7)


def test_an_object_of_someone_else_near_an_edge_and_an_arbitrary_zero() -> None:
    class Magnus:
        key = "magnus"
        source = F["sonntag1990_magnus"]
        inputs, output = source.inputs, source.output

        def evaluate(self, **given: Any) -> Any:
            return self.source.evaluate(**given)

    for t in (1e-11, 60.0):  # 60 degC ends its domain
        at = {"t": Q_(t, "degC")}
        exact = sensitivity(Magnus.source, at).derivatives["t"].value.magnitude
        slope = sensitivity(Magnus(), at, outside="raise").derivatives["t"]
        assert slope.value.magnitude == pytest.approx(exact, rel=1e-8)


def test_no_warning_filter_is_changed() -> None:
    # A filter set and reset by one thread while another runs would stay.
    filters = list(warnings.filters)
    interval = sys.getswitchinterval()

    def work() -> None:
        for _ in range(10):
            sensitivity(F["sonntag1990_magnus"], {"t": Q_(20, "degC")})

    sys.setswitchinterval(1e-5)
    try:
        threads = [threading.Thread(target=work) for _ in range(4)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
    finally:
        sys.setswitchinterval(interval)
    assert list(warnings.filters) == filters


def test_blocks_of_a_long_array_give_the_same(monkeypatch: pytest.MonkeyPatch) -> None:
    target, at = CASES["loop"]
    speeds: Any = [[2.0, 5.0, 8.0], [9.0, 12.0, 15.0]]
    winds = {**at, "U": Q_(speeds, "m/s")}

    def slopes() -> dict[str, Any]:
        found = sensitivity(target, winds, wrt="all", output="u_s")
        return {n: one.value.magnitude for n, one in found.derivatives.items()}

    whole = slopes()
    monkeypatch.setattr("nomogram._flows._BLOCK", 4)
    for name, values in slopes().items():
        assert np.shape(values) == (2, 3)
        np.testing.assert_allclose(values, whole[name], rtol=1e-12)
