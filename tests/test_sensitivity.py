# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The effects of changed inputs: differences of two evaluations."""

from __future__ import annotations

import re
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

from nomogram._coefficients import CONVENTIONS, changed, formulations, held
from nomogram.catalog import catalog
from nomogram.comparison import compose, partial
from nomogram.inversion import InversionError, NumericalInverse, invert
from nomogram.model import (
    Basis,
    OutOfDomainError,
    Outside,
    ScaleConversion,
    ScaleConversionError,
    ValidityWarning,
    Variable,
)
from nomogram.sensitivity import Change, RemarkKind, Sensitivity, sensitivity
from nomogram.systems import NOT_CONVERGED, ConvergenceWarning, System
from nomogram.units import Q_

F = catalog().formulations
THRESHOLD = catalog().systems["schumann1996_threshold_temperature"]
HA = compose(
    F["mass_concentration_ideal_gas"],
    {"e_s": F["sonntag1990_magnus"]},
    bind={"t": "T"},
)
EVERYTHING: list[Any] = [*F.values(), *catalog().systems.values()]
ROOM: dict[str, Any] = {"T": Q_(20, "degC"), "RH": Q_(50, "percent")}


def grams(quantity: Any) -> Any:
    return quantity.to("g/m^3").magnitude


def kinds(found: Any) -> set[tuple[RemarkKind, str]]:
    return {(remark.kind, remark.side) for remark in found.remarks}


def test_absolute_humidity_by_a_thermometer_and_a_hygrometer() -> None:
    found = sensitivity(
        HA,
        at=ROOM,
        by={"T": Q_(0.5, "K"), "RH": Q_(5, "percent")},
        together={"both": ("T", "RH")},
    )
    assert grams(found.value) == pytest.approx(8.62, abs=0.005)
    for name, minus, plus in (
        ("T", -0.249, 0.255),
        ("RH", -0.862, 0.862),
        ("both", -1.086, 1.143),
    ):
        assert grams(found[name].minus) == pytest.approx(minus, abs=5e-4)
        assert grams(found[name].plus) == pytest.approx(plus, abs=5e-4)
    # The result is proportional to RH: 5 points of 50 are 10 %.
    assert found["RH"].relative_plus == pytest.approx(0.1, rel=1e-12)
    low, high = found["T"].applied["T"]
    assert (low.magnitude, high.magnitude) == (19.5, 20.5)
    assert found.fixed == ()
    assert "sonntag1990_magnus.A" in found.coefficients
    assert found.constants == ("R_v_iapws95",)
    assert found.notes == ()


def test_an_effect_is_the_difference_of_two_evaluations() -> None:
    found = sensitivity(HA, at=ROOM, by={"T": Q_(2, "K")})
    assert found.fixed == ("RH",)
    for side, t in (("minus", 18), ("plus", 22)):
        again = HA.evaluate(T=Q_(t, "degC"), RH=ROOM["RH"]) - HA.evaluate(**ROOM)
        assert getattr(found["T"], side).magnitude == again.magnitude


def test_a_system_gives_the_effects_on_each_output() -> None:
    at = {"G": Q_(1.6, "Pa/K"), "U": Q_(40, "percent")}
    by = {"G": Q_(0.1, "Pa/K"), "U": Q_(5, "percent")}
    found = sensitivity(THRESHOLD, at, by)
    assert tuple(found.outputs) == ("T_LM", "T_LC")
    critical, highest = found.outputs["T_LC"], found.outputs["T_LM"]
    assert critical.value.to("degC").magnitude == pytest.approx(-50.06, abs=0.005)
    assert critical["G"].minus.to("K").magnitude == pytest.approx(-0.620, abs=5e-4)
    assert critical["G"].plus.to("K").magnitude == pytest.approx(0.586, abs=5e-4)
    assert critical["U"].minus.to("K").magnitude == pytest.approx(-0.237, abs=5e-4)
    assert critical["U"].plus.to("K").magnitude == pytest.approx(0.252, abs=5e-4)
    assert highest["U"].minus.magnitude == highest["U"].plus.magnitude == 0
    with pytest.raises(ValueError, match="several outputs"):
        _ = found["G"]
    alone = sensitivity(THRESHOLD, at, by, output="T_LC")
    assert alone["G"].plus.magnitude == critical["G"].plus.magnitude
    with pytest.raises(ValueError, match="does not give T; it gives T_LM, T_LC"):
        sensitivity(THRESHOLD, at, by, output="T")


def test_a_side_without_a_solution_leaves_the_other() -> None:
    at = {"G": Q_(1.6, "Pa/K"), "U": Q_(99, "percent")}
    with pytest.warns(ConvergenceWarning, match="not solved"):
        found = sensitivity(THRESHOLD, at, {"U": Q_(5, "percent")})
    effect = found.outputs["T_LC"]["U"]
    assert effect.minus.to("K").magnitude == pytest.approx(-1.72, abs=0.005)
    assert np.isnan(effect.plus.magnitude)
    assert kinds(effect) == {(RemarkKind.NO_VALUE, "plus")}
    assert found.outputs["T_LM"]["U"].remarks == ()
    assert "no value (+)" in str(found)


@pytest.mark.parametrize(
    ("change", "low", "high"),
    [
        (Q_(10, "percent"), 0.23, 0.43),
        (Change.added(Q_(0.1, "")), 0.23, 0.43),
        (Change.relative(0.10), 0.297, 0.363),
        (Change.relative(Q_(10, "percent")), 0.297, 0.363),
        (Change.factor(3), 0.11, 0.99),
        (Q_(-0.1, ""), 0.43, 0.23),
    ],
)
def test_the_three_ways_to_write_a_change(change: Any, low: float, high: float) -> None:
    found = sensitivity(HA, at={**ROOM, "RH": Q_(0.33, "")}, by={"RH": change})
    applied = [end.magnitude for end in found["RH"].applied["RH"]]
    assert applied == pytest.approx([low, high], rel=1e-12)


@pytest.mark.parametrize(
    "step", [Q_(0.5, "K"), Q_(0.5, "delta_degC"), Q_(0.9, "delta_degF")]
)
@pytest.mark.parametrize("unit", ["degC", "K", "degF"])
def test_a_temperature_changes_by_a_difference(step: Any, unit: str) -> None:
    at = {**ROOM, "T": Q_(20, "degC").to(unit)}
    found = sensitivity(HA, at=at, by={"T": step})
    assert grams(found["T"].plus) == pytest.approx(0.2552, abs=5e-5)


@pytest.mark.parametrize(
    ("name", "change", "message"),
    [
        ("T", Q_(0.5, "degC"), "give the change in K or delta_degC"),
        ("T", Change.relative(0.1), "zero is arbitrary"),
        ("T", Change.factor(2), "zero is arbitrary"),
        ("T", Q_(5, "percent"), "see Change.relative"),
        ("RH", Q_(1, "K"), "cannot change by"),
        ("RH", Q_(1, "dB"), "see Change.factor"),
        ("e_s", Q_(1, "Pa"), "is not an input"),
        ("A", Q_(1, ""), "A is no input; write sonntag1990_magnus.A"),
    ],
)
def test_changes_refused(name: str, change: Any, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        sensitivity(HA, at=ROOM, by={name: change})


def test_arguments_refused() -> None:
    by = {"T": Q_(0.5, "K"), "RH": Q_(5, "percent")}
    with pytest.raises(ValueError, match="say by how much"):
        sensitivity(HA, at=ROOM, by={})
    with pytest.raises(TypeError, match="missing inputs: T; unexpected: t"):
        sensitivity(HA, at={"t": ROOM["T"], "RH": ROOM["RH"]}, by=by)
    with pytest.raises(TypeError, match="RH is a quantity"):
        sensitivity(HA, at={**ROOM, "RH": 0.5}, by=by)
    with pytest.raises(TypeError, match="added as a quantity"):
        sensitivity(HA, at=ROOM, by={"RH": 0.05})
    for groups, message in (
        ({"both": ("T", "t")}, "no change given in by for t"),
        ({"one": ("T",)}, "two different names"),
        ({"one": "T"}, "two different names"),
        ({"T": ("T", "RH")}, "has the name of an input"),
    ):
        with pytest.raises(ValueError, match=message):
            sensitivity(HA, at=ROOM, by=by, together=groups)
    with pytest.raises(ValueError, match="finite"):
        Change.added(Q_(np.nan, "K"))
    with pytest.raises(ValueError, match="no output asked"):
        sensitivity(HA, ROOM, by, output=[])
    with pytest.raises(ValueError, match="coefficient changes: c_pd_bechtold2015$"):
        sensitivity(F["bechtold2015_dry_adiabatic_lapse_rate"], {}, {})
    with pytest.raises(ValueError, match="added, relative or factor"):
        Change("nimp", 5)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="positive"):
        Change.factor(0)
    with pytest.raises(ValueError, match="no unit"):
        Change.relative(Q_(1, "K"))


def test_decibels_change_by_decibels() -> None:
    formula = F["coppens1979_convergence_zone_transmission_loss"]
    at = {"r_CZ": Q_(50, "km"), "a": Q_(0.1, "dB/km"), "G": Q_(10, "dB")}
    at = {v.identifier: at[v.identifier] for v in formula.inputs}
    found = sensitivity(formula, at, {"G": Q_(1, "dB"), "a": Q_(0.01, "dB/km")})
    # The gain lessens the loss, the absorption adds to it.
    assert found["G"].plus.magnitude == pytest.approx(-1, rel=1e-12)
    assert found["a"].plus.magnitude == pytest.approx(0.5, rel=1e-12)
    assert str(found["G"].plus.units) == "decibel"
    # 0 dB is an arbitrary zero.
    assert found["G"].relative_plus is None
    with pytest.raises(ValueError, match="give the change in decibel"):
        sensitivity(formula, at, {"G": Q_(1, "")})
    with pytest.raises(ValueError, match="cannot change by"):
        sensitivity(formula, at, {"a": Q_(1e-5, "dB/m")})
    nepers = {**at, "G": at["G"].to("Np")}
    with pytest.raises(ValueError, match="give it in dB"):
        sensitivity(formula, nepers, {"G": Q_(1, "dB")})


def test_angles_change_by_angles() -> None:
    formula = F["azimuth_of_celestial_body"]
    units = {"h": 10, "phi": 45, "delta": 10}
    at: dict[str, Any] = {
        v.identifier: Q_(units.get(v.identifier, 20), "degree") for v in formula.inputs
    }
    (low, high) = sensitivity(formula, at, {"h": Q_(5, "degree")})["h"].applied["h"]
    assert (low.magnitude, high.magnitude) == (5, 15)
    with pytest.raises(ValueError, match="give both as angles"):
        sensitivity(formula, at, {"h": Q_(5, "percent")})
    with pytest.raises(ValueError, match="give both as angles"):
        sensitivity(HA, ROOM, {"RH": Q_(5, "degree")})
    with pytest.raises(ValueError, match="no unit"):
        Change.relative(Q_(10, "degree"))


def test_a_change_is_written_as_the_scale_of_its_input() -> None:
    formula = F["coare36_salinity_factor"]
    at = {"S": Q_(35, "")}
    found = sensitivity(formula, at, {"S": Q_(1, "")}, scale="ignore")
    assert found["S"].applied["S"][1].magnitude == 36
    with pytest.raises(ScaleConversionError, match="give it without a unit"):
        sensitivity(formula, at, {"S": Q_(1, "g/kg")}, scale="ignore")


def test_an_effect_on_a_celsius_temperature_has_no_proportion() -> None:
    formula = next(
        f
        for f in F.values()
        if f.output.unit == "DEG_C"
        and len(f.inputs) == 1
        and f.inputs[0].unit == "HectoPA"
    )
    name = formula.inputs[0].identifier
    found = sensitivity(formula, {name: Q_(12, "hPa")}, {name: Change.relative(0.01)})
    assert str(found[name].plus.units) == "delta_degree_Celsius"
    assert 0.1 < found[name].plus.magnitude < 0.2
    assert found[name].relative_plus is None


def test_arrays_are_broadcast_and_remarks_say_where() -> None:
    at = {"T": Q_(np.array([20.0, -45.0, -60.0]), "degC"), "RH": Q_(50, "percent")}
    found = sensitivity(HA, at, {"T": Q_(0.5, "K")})
    effect = found["T"]
    assert effect.minus.magnitude.shape == (3,)
    assert np.isnan(effect.minus.magnitude).tolist() == [False, True, True]
    assert np.isnan(effect.plus.magnitude).tolist() == [False, False, True]
    (outside,) = (r for r in effect.remarks if r.side == "minus")
    assert outside.kind is RemarkKind.OUTSIDE_DOMAIN
    assert outside.where.tolist() == [False, True, True]
    (at_point,) = found.outputs["rho_v"].remarks
    assert at_point.where.tolist() == [False, False, True]
    text = str(found)
    assert "medians of 3 values" in text
    assert "division by zero (-), 2 of 3" in text
    # Changes may be arrays too.
    steps = sensitivity(HA, ROOM, {"T": Q_(np.array([0.1, 0.5]), "K")})
    assert grams(steps["T"].plus)[1] == pytest.approx(0.2552, abs=5e-5)
    assert "added, an array" in str(steps)


def test_outside_a_domain_as_the_option_says() -> None:
    at = {"T": Q_(-45, "degC"), "RH": Q_(50, "percent")}
    by = {"T": Q_(0.5, "K")}
    ignored = sensitivity(HA, at, by, outside="ignore")
    assert ignored["T"].minus.magnitude < 0
    assert kinds(ignored["T"]) == {(RemarkKind.OUTSIDE_DOMAIN, "minus")}
    with pytest.warns(ValidityWarning):
        warned = sensitivity(HA, at, by, outside="warn")
    assert warned["T"].minus.magnitude == ignored["T"].minus.magnitude
    with pytest.raises(OutOfDomainError):
        sensitivity(HA, at, by, outside="raise")


class Given:
    """Any object that evaluates: here a function of RH, as a density."""

    key = "given"
    output = F["mass_concentration_ideal_gas"].output
    inputs = tuple(
        v for v in F["mass_concentration_ideal_gas"].inputs if v.identifier == "RH"
    )

    def __init__(self, function: Callable[[Any], Any]) -> None:
        self.function = function
        self.options: set[tuple[str, str]] = set()

    def evaluate(
        self,
        *,
        outside: Outside = "nan",  # noqa: ARG002
        basis: Basis = "all",
        scale: ScaleConversion = "convert",
        **inputs: Any,
    ) -> Any:
        self.options.add((basis, scale))
        return Q_(self.function(inputs["RH"].to("").magnitude), "kg/m^3")


HALF = {"RH": Q_(0.5, "")}


def test_the_two_sides_of_a_hump_are_remarked() -> None:
    by = {"RH": Q_(5, "percent")}
    found = sensitivity(Given(lambda x: 1 - (x - 0.5) ** 2), HALF, by)
    assert kinds(found["RH"]) == {
        (RemarkKind.SAME_SIDE, "both"),
        (RemarkKind.NOT_LINEAR, "minus"),
        (RemarkKind.NOT_LINEAR, "plus"),
    }
    assert found.coefficients == found.constants == ()
    # A rounding error has a sign too.
    flat = sensitivity(Given(lambda x: 1 + 1e-15 * (x != 0.5)), HALF, by)
    assert flat["RH"].minus.magnitude > 0
    assert flat["RH"].remarks == ()


def test_a_proportion_keeps_the_sign_of_the_result() -> None:
    found = sensitivity(Given(lambda x: -2 * x), HALF, {"RH": Q_(0.05, "")})
    assert found["RH"].plus.magnitude == pytest.approx(-0.1, rel=1e-12)
    assert found["RH"].relative_plus == pytest.approx(0.1, rel=1e-12)


def test_the_options_reach_every_evaluation() -> None:
    target = Given(lambda x: x)
    sensitivity(target, HALF, {"RH": Q_(0.1, "")}, basis="physical", scale="ignore")
    assert target.options == {("physical", "ignore")}


def test_masked_values_are_not_read() -> None:
    hidden = np.ma.array([0.5, 0.9], mask=[False, True])
    found = sensitivity(Given(lambda x: x), {"RH": Q_(hidden, "")}, {"RH": Q_(0.1, "")})
    assert np.isnan(found["RH"].plus.magnitude).tolist() == [False, True]
    for change in (Change.relative, Change.factor):
        with pytest.raises(ValueError, match="without masked values"):
            change(hidden)
    with pytest.raises(ValueError, match="without masked values"):
        Change.added(Q_(hidden, ""))


def test_arrays_given_are_copied_and_cannot_be_modified() -> None:
    values, steps = np.array([0.5, 0.6]), np.array([0.1, 0.2])
    at, by = {"RH": Q_(values, "")}, {"RH": Q_(steps, "")}
    found = sensitivity(Given(lambda x: x), at, by)
    values[0] = steps[0] = 99
    assert found.at["RH"].magnitude[0] == 0.5
    assert found["RH"].changes["RH"].amount.magnitude[0] == 0.1
    for array in (found.at["RH"], found.value, found["RH"].plus):
        with pytest.raises(ValueError, match="read-only"):
            array.magnitude[0] = 0


def test_an_infinite_result_is_remarked() -> None:
    formula = F["obukhov_length_in_sea"]
    at = {"u_sw": Q_(0.01, "m/s"), "B_0": Q_(0.0, "W/kg")}
    found = sensitivity(
        formula, at, {"u_sw": Q_(0.001, "m/s"), "B_0": Q_(1e-8, "W/kg")}
    )
    assert np.isinf(found.value.magnitude)
    for effect in found.outputs["L"].effects.values():
        assert (RemarkKind.INFINITE, "value") in kinds(effect)
        assert (RemarkKind.SAME_SIDE, "both") not in kinds(effect)
    assert "infinite result" in str(found).splitlines()[1]


def test_a_solver_that_stops_is_remarked(monkeypatch: pytest.MonkeyPatch) -> None:
    solve = System.evaluate

    def stopped(self: System, **options: Any) -> Any:
        found = solve(self, **options)
        nan = {name: value * np.nan for name, value in found.values.items()}
        return replace(found, values=nan, status=np.asarray(NOT_CONVERGED))

    monkeypatch.setattr(System, "evaluate", stopped)
    at = {"G": Q_(1.6, "Pa/K"), "U": Q_(40, "percent")}
    found = sensitivity(THRESHOLD, at, {"G": Q_(0.1, "Pa/K")}, output="T_LC")
    assert {kind for kind, _ in kinds(found["G"])} == {RemarkKind.NOT_CONVERGED}


def paulus_inverse() -> NumericalInverse:
    paulus = F["paulus1989_profile_coefficient"]
    ri_b, gamma = paulus.inputs[0], paulus.output
    inverse = invert(
        paulus,
        "Ri_b",
        output=Variable("Ri_b", ri_b.kind, ri_b.unit, "Ri_b"),
        input=Variable("Gamma_e", gamma.kind, gamma.unit, "Gamma_e"),
        method="numerical",
        search=(-3.0, 1.0),
        step_back=0.2,
    )
    assert isinstance(inverse, NumericalInverse)
    return inverse


def test_an_inverse_says_where_it_has_two_solutions() -> None:
    inverse = paulus_inverse()
    found = sensitivity(inverse, {"Gamma_e": Q_(0.157, "")}, {"Gamma_e": Q_(0.001, "")})
    assert found.value.magnitude == pytest.approx(0.1308, abs=5e-5)
    # The result goes from one solution to the other.
    assert found["Gamma_e"].plus.magnitude == pytest.approx(0.0121, abs=5e-5)
    assert (RemarkKind.SEVERAL_SOLUTIONS, "plus") in kinds(found["Gamma_e"])
    away = sensitivity(inverse, {"Gamma_e": Q_(0.11, "")}, {"Gamma_e": Q_(0.001, "")})
    assert away["Gamma_e"].remarks == ()
    several = {"Gamma_e": Q_(np.array([0.11, 0.159]), "")}
    (remark,) = (
        sensitivity(inverse, several, {"Gamma_e": Q_(1e-4, "")}).outputs["Ri_b"].remarks
    )
    assert remark.where.tolist() == [False, True]


@pytest.mark.parametrize("failing", [False, True])
def test_every_set_of_several_solutions_is_remarked(
    failing: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
    inverse = paulus_inverse()

    def solutions(self: NumericalInverse, **inputs: Any) -> Any:
        given = np.asarray(inputs["Gamma_e"].magnitude)
        if failing and (given.ndim or given > 0.115):
            msg = "more than two"
            raise InversionError(msg)
        return SimpleNamespace(state=np.where(given > 0.115, "interval", "point"))

    monkeypatch.setattr(NumericalInverse, "solutions", solutions)
    at = {"Gamma_e": Q_(np.array([0.11, 0.12]), "")}
    found = sensitivity(inverse, at, {"Gamma_e": Q_(0.001, "")})
    (remark,) = found.outputs["Ri_b"].remarks
    assert remark.kind is RemarkKind.SEVERAL_SOLUTIONS
    assert remark.where.tolist() == [False, True]


def test_two_temperatures_of_a_composition_are_noted() -> None:
    # The dew point gives the vapour pressure, the air temperature the density.
    humid = compose(F["mass_concentration_ideal_gas"], {"e_s": F["sonntag1990_magnus"]})
    at = {"T": Q_(20, "degC"), "t": Q_(10, "degC"), "RH": Q_(100, "percent")}
    by = {"T": Q_(0.5, "K"), "t": Q_(0.5, "K")}
    apart = sensitivity(humid, at, by)
    assert grams(apart.value) == pytest.approx(9.06, abs=0.01)
    assert grams(apart["T"].plus) == pytest.approx(-0.015, abs=1e-3)
    assert grams(apart["t"].plus) == pytest.approx(0.307, abs=1e-3)
    assert len(apart.notes) == 1
    assert "T and t are two temperatures" in apart.notes[0]
    joined = sensitivity(humid, at, by, together={"both": ("T", "t")})
    assert joined.notes == ()
    # Through partial too; not once one of them is fixed.
    saturated = partial(humid, RH=at["RH"])
    points = {"T": at["T"], "t": at["t"]}
    assert sensitivity(saturated, points, by).notes == apart.notes
    fixed = partial(humid, t=at["t"])
    rest = {"T": at["T"], "RH": at["RH"]}
    assert sensitivity(fixed, rest, {"T": by["T"]}).notes == ()


def test_inputs_fixed_by_partial_are_listed() -> None:
    at_half = partial(HA, RH=Q_(50, "percent"))
    found = sensitivity(at_half, {"T": ROOM["T"]}, {"T": Q_(0.5, "K")})
    assert found.fixed == ("RH",)
    assert grams(found["T"].plus) == pytest.approx(0.2552, abs=5e-5)
    assert "Held fixed: inputs RH; 3 coefficients; 1 constant." in str(found)
    # In a composition, with the formulation that takes them.
    given = partial(F["sonntag1990_magnus"], t=Q_(10, "degC"))
    inside = compose(F["mass_concentration_ideal_gas"], {"e_s": given})
    found = sensitivity(inside, ROOM, {"T": Q_(0.5, "K")})
    assert found.fixed == ("RH", "sonntag1990_magnus.t")


def everywhere(target: Any) -> list[Any]:
    """Every formulation a target uses, at any depth."""
    found = list(formulations(target))
    for formulation in found:
        for items in (formulation.parts, formulation.branches, formulation.calls):
            found.extend(item.formulation for item in items)
    return found


def test_a_coefficient_changes_as_if_written_so_in_the_catalog() -> None:
    name = "sonntag1990_magnus.A"
    found = sensitivity(HA, ROOM, {name: Change.relative(0.01), "T": Q_(1, "K")})
    magnus = F["sonntag1990_magnus"]
    # e = C exp(A t / (B + t)): A raises it by exp(dA t / (B + t)).
    a, b = (
        next(c.value for c in magnus.coefficients if c.identifier == i) for i in "AB"
    )
    expected = np.expm1(0.01 * a * 20 / (b + 20))
    assert found[name].relative_plus == pytest.approx(expected, rel=1e-12)
    assert found[name].applied[name][1].magnitude == pytest.approx(1.01 * a)
    assert name not in found.coefficients
    assert "sonntag1990_magnus.B" in found.coefficients
    assert next(c.value for c in magnus.coefficients if c.identifier == "A") == a


def test_a_coefficient_changes_in_every_part_branch_and_call() -> None:
    for target in EVERYTHING:
        names = held(target)
        # One in each: every one takes minutes.
        for name in list(names)[:1]:
            value = names[name].item.value + 1.0
            for formulation in everywhere(changed(target, {name: value})):
                again = held(formulation).get(name)
                assert again is None or again.item.value == value, target.key


def test_the_name_of_a_coefficient_is_its_formulation_and_itself() -> None:
    for target in EVERYTHING:
        for name, one in held(target).items():
            if "." in name:
                key, _, identifier = name.partition(".")
                own = {c.identifier: c.value for c in F[key].coefficients}
                assert own[identifier] == one.item.value, (target.key, name)


def test_a_constant_of_two_branches_changes_in_both() -> None:
    target = F["metpy171_saturation_vapour_pressure_auto"]
    found = sensitivity(
        target,
        {"T": Q_([253.15, 293.15], "K")},
        {"e_s0_metpy": Change.relative(0.01)},
    )
    effect = found["e_s0_metpy"]
    assert effect.relative_plus == pytest.approx([0.01, 0.01], rel=1e-9)
    assert effect.remarks == ()


def test_constants_of_matter_change_when_named_and_conventions_never() -> None:
    lapse = F["bechtold2015_dry_adiabatic_lapse_rate"]
    found = sensitivity(lapse, {}, {"c_pd_bechtold2015": Change.relative(0.01)})
    effect = found["c_pd_bechtold2015"]
    assert effect.relative_plus == pytest.approx(1 / 1.01 - 1, rel=1e-9)
    assert found.constants == ("g_bechtold2015",)
    with pytest.raises(ValueError, match="g_bechtold2015 is held fixed: it is a univ"):
        sensitivity(lapse, {}, {"g_bechtold2015": Change.relative(0.01)})
    with pytest.raises(ValueError, match="write c_pd_bechtold2015"):
        sensitivity(lapse, {}, {"c_pd": Change.relative(0.01)})


def test_every_constant_is_a_convention_or_a_property_of_matter() -> None:
    """A constant added to the catalog is sorted here, or in CONVENTIONS."""
    matter = {
        "E_0s_romps2017",
        "E_0v_romps2017",
        "L_f_metpy",
        "L_s0_ecmwf_ifs",
        "L_v0_ecmwf_ifs",
        "L_v0_metpy",
        "N_0_squared_ecmwf_ifs",
        "c_i_metpy",
        "c_l_ecmwf_ifs",
        "c_l_metpy",
        "c_pd_bechtold2015",
        "c_pd_ecmwf_ifs",
        "c_pa_romps2017",
        "c_pd_metpy",
        "c_pv_ecmwf_ifs",
        "c_pv_metpy",
        "c_pv_romps2017",
        "c_s_ecmwf_ifs",
        "c_va_romps2017",
        "c_vd_ecmwf_ifs",
        "c_vl_romps2017",
        "c_vs_romps2017",
        "c_vv_ecmwf_ifs",
        "c_vv_romps2017",
        "e_s0_metpy",
        "gamma_d_metpy",
        "gamma_v_metpy",
        "h_ld0_ecmwf_ifs",
        "h_vd0_marquet2015",
        "kappa_ecmwf_ifs",
        "kappa_iso2533",
        "kappa_metpy",
        "nu_ecmwf_ifs",
        "p_trip_romps2017",
    }
    assert not matter & CONVENTIONS
    assert matter | CONVENTIONS == set(catalog().constants)


def test_one_coefficient_of_several_equations_of_a_system() -> None:
    surface = catalog().systems["coare36_surface_layer"]
    at: dict[str, Any] = {
        "T": Q_(293.15, "K"),
        "T_surf": Q_(295.15, "K"),
        "q": Q_(10, "g/kg"),
        "q_surf": Q_(16, "g/kg"),
        "U": Q_(8, "m/s"),
        "g": Q_(9.81, "m/s^2"),
        "nu": Q_(1.5e-5, "m^2/s"),
        "z_i": Q_(600, "m"),
        **{z: Q_(10, "m") for z in ("z_u", "z_t", "z_q")},
    }
    karman = [name for name in held(surface) if name.endswith(".k")]
    assert len(karman) == 5  # one by formulation: none says they are the same
    found = sensitivity(
        surface,
        at,
        dict.fromkeys(karman, Change.relative(0.01)),
        together={"k": karman},
        output="u_s",
    )
    effects = found.outputs["u_s"].effects
    alone = effects["coare36_friction_velocity.k"].relative_plus
    assert 0.01 < alone < 0.02  # a drag that grows feeds its roughness
    by_hand = changed(surface, dict.fromkeys(karman, 0.4 * 1.01))
    after = by_hand.evaluate(**at)["u_s"] - surface.evaluate(**at)["u_s"]
    assert effects["k"].plus.magnitude == pytest.approx(after.magnitude, rel=1e-9)
    # The system of the catalog is as it was.
    assert surface.equations == catalog().systems["coare36_surface_layer"].equations


def inverted(key: str) -> Any:
    source = F[key]
    (x,), y = source.inputs, source.output
    return invert(
        source,
        x.identifier,
        output=Variable(x.identifier, x.kind, x.unit, x.description),
        input=Variable(y.identifier, y.kind, y.unit, y.description),
        method="symbolic",
    )


def test_an_inverse_and_its_source_share_their_coefficients() -> None:
    dew_point = inverted("sonntag1990_magnus")
    assert set(held(dew_point)) == set(held(F["sonntag1990_magnus"]))
    (given,) = dew_point.inputs
    found = sensitivity(
        compose(F["sonntag1990_magnus"], {"t": dew_point}),
        {given.identifier: Q_(12, "hPa")},
        {"sonntag1990_magnus.A": Change.relative(0.1)},
    )
    # Changed in both, it cancels out.
    assert found.value.to("hPa").magnitude == pytest.approx(12)
    assert found["sonntag1990_magnus.A"].relative_plus == pytest.approx(0, abs=1e-12)


def test_an_inverse_by_pieces_holds_its_coefficients() -> None:
    inverse = inverted("fao56_hourly_soil_heat_flux")
    name = next(iter(held(inverse)))
    at = {inverse.inputs[0].identifier: Q_(5, "W/m^2")}
    with pytest.raises(ValueError, match="change it in the formulation inverted"):
        sensitivity(inverse, at, {name: Change.relative(0.1)})


def test_a_numerical_inverse_follows_a_coefficient_of_its_source() -> None:
    inverse = paulus_inverse()
    name = "paulus1989_profile_coefficient.c_3"
    found = sensitivity(
        inverse, {inverse.input.identifier: Q_(0.17, "")}, {name: Q_(0.001, "")}
    )
    # Above 0.14, c_3 + d_3 Ri: 0.001 more is reached 0.001 / d_3 lower.
    effect = found[name]
    assert effect.plus.magnitude == pytest.approx(-0.001 / 0.021, rel=1e-9)
    assert effect.minus.magnitude == pytest.approx(0.001 / 0.021, rel=1e-9)


def test_changes_of_a_coefficient_refused() -> None:
    name = "sonntag1990_magnus.A"
    with pytest.raises(ValueError, match="one number, not an array"):
        sensitivity(HA, ROOM, {name: Change.relative([0.1, 0.2])})
    with pytest.raises(ValueError, match="not an input, a coefficient nor a constant"):
        sensitivity(HA, ROOM, {"murray1967.A": Change.relative(0.1)})
    with pytest.raises(ValueError, match="cannot change by 1 K"):
        sensitivity(HA, ROOM, {name: Q_(1, "K")})


def test_the_result_cannot_be_modified() -> None:
    found = sensitivity(HA, at=ROOM, by={"T": Q_(0.5, "K")})
    assert isinstance(found, Sensitivity)
    with pytest.raises(AttributeError):
        found.key = "other"  # type: ignore[misc]
    with pytest.raises(TypeError):
        found.at["T"] = ROOM["RH"]  # type: ignore[index]


def test_the_guide_gives_the_values_it_states(
    capsys: pytest.CaptureFixture[str],
) -> None:
    guide = Path(__file__).parents[1] / "docs" / "sensitivity.md"
    text = guide.read_text(encoding="utf-8")
    first, slopes, wide, shares, third, second = re.findall(
        r"```python\n(.*?)```", text, flags=re.DOTALL
    )
    names: dict[str, Any] = {}
    exec(compile(first, str(guide), "exec"), names)  # noqa: S102
    assert capsys.readouterr().out.startswith("mass_concentration_ideal_gas[")
    found = names["found"]
    assert f"{grams(found.value):.2f} g/m³" in text
    for name, effect in found.outputs["rho_v"].effects.items():
        row = [
            f"{grams(e):+.3f}".replace("-", "−") for e in (effect.minus, effect.plus)
        ]
        assert re.search(rf"\| {name} \|.*\| {re.escape(' | '.join(row))} \|", text)
    exec(compile(slopes, str(guide), "exec"), names)  # noqa: S102
    exec(compile(wide, str(guide), "exec"), names)  # noqa: S102
    output = names["wide"].outputs["rho_v"]
    for name, one in {**output.spans, "all, at the ends": output.corners}.items():
        cells = [f"{grams(v):.2f}" for v in (one.minimum, one.maximum, one.span)]
        assert re.search(rf"\| {name} \|.*\| {re.escape(' | '.join(cells))} \|", text)
    exec(compile(shares, str(guide), "exec"), names)  # noqa: S102
    for name in ("T", "RH"):
        alone, whole = (
            getattr(names["shares"], order)[name]
            for order in ("first_order", "total_order")
        )
        assert f"| {name} | {100 * alone:.0f} % | {100 * whole:.0f} % |" in text
    by_t, by_rh = (names["slopes"].derivatives[n].value for n in ("T", "RH"))
    assert f"Here {by_t.to('g/m^3/K').magnitude:.3f} g/m³ per kelvin" in text
    assert f"{by_rh.to('g/m^3/percent').magnitude:.3f} g/m³ per point" in text
    with pytest.warns(ConvergenceWarning, match="not solved"):
        exec(compile(second, str(guide), "exec"), names)  # noqa: S102
    lower = -names["effect"].minus.to("K").magnitude
    assert f"the threshold is {lower:.2f} K lower" in text
    exec(compile(third, str(guide), "exec"), names)  # noqa: S102
    effects = names["found"].outputs["rho_v"].effects
    for name in ("A", "B", "C"):
        effect = effects[f"sonntag1990_magnus.{name}"]
        row = [
            f"{100 * e:+.1f}".replace("-", "−")
            for e in (effect.relative_minus, effect.relative_plus)
        ]
        assert f"| {name} | {' | '.join(row)} |" in text
    for kind in RemarkKind:
        assert f"| `{kind.name}` |" in text
