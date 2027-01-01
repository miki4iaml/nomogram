# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The effects of changed inputs: differences of two evaluations."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import compose, partial
from nomogram.inversion import invert
from nomogram.model import (
    Basis,
    OutOfDomainError,
    Outside,
    ScaleConversion,
    ValidityWarning,
    Variable,
)
from nomogram.sensitivity import Change, RemarkKind, Sensitivity, sensitivity
from nomogram.systems import ConvergenceWarning
from nomogram.units import Q_

F = catalog().formulations
THRESHOLD = catalog().systems["schumann1996_threshold_temperature"]
HA = compose(
    F["mass_concentration_ideal_gas"],
    {"e_s": F["sonntag1990_magnus"]},
    bind={"t": "T"},
)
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
    assert found.constants == ("mass_concentration_ideal_gas.R_v",)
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
        ("A", Q_(1, ""), "Coefficients and physical constants are held fixed"),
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
        ({"one": ("T",)}, "two different inputs"),
        ({"one": "T"}, "two different inputs"),
        ({"T": ("T", "RH")}, "has the name of an input"),
    ):
        with pytest.raises(ValueError, match=message):
            sensitivity(HA, at=ROOM, by=by, together=groups)
    with pytest.raises(ValueError, match="finite"):
        Change.added(Q_(np.nan, "K"))
    with pytest.raises(ValueError, match="positive"):
        Change.factor(0)
    with pytest.raises(ValueError, match="no unit"):
        Change.relative(Q_(1, "K"))


def test_decibels_change_by_decibels() -> None:
    formula = F["coppens1979_convergence_zone_transmission_loss"]
    at = {"r_CZ": Q_(50, "km"), "a": Q_(0.1, "dB/km"), "G": Q_(10, "dB")}
    at = {v.identifier: at[v.identifier] for v in formula.inputs}
    found = sensitivity(formula, at, {"G": Q_(1, "dB"), "a": Q_(0.01, "dB/km")})
    assert abs(found["G"].plus.magnitude) == pytest.approx(1, rel=1e-12)
    assert abs(found["a"].plus.magnitude) == pytest.approx(0.5, rel=1e-12)
    assert str(found["G"].plus.units) == "decibel"
    # 0 dB is an arbitrary zero.
    assert found["G"].relative_plus is None
    with pytest.raises(ValueError, match="give the change in decibel"):
        sensitivity(formula, at, {"G": Q_(1, "")})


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
    assert "outside a validity domain (−), 2 of 3" in text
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


def test_the_two_sides_of_a_hump_are_remarked() -> None:
    class Hump:
        """Any object that evaluates does: here a parabola."""

        key = "hump"
        output = F["mass_concentration_ideal_gas"].output
        inputs = tuple(
            v for v in F["mass_concentration_ideal_gas"].inputs if v.identifier == "RH"
        )

        def evaluate(
            self,
            *,
            outside: Outside = "nan",  # noqa: ARG002
            basis: Basis = "all",  # noqa: ARG002
            scale: ScaleConversion = "convert",  # noqa: ARG002
            **inputs: Any,
        ) -> Any:
            x = inputs["RH"].to("").magnitude
            return Q_(1 - (x - 0.5) ** 2, "kg/m^3")

    found = sensitivity(Hump(), {"RH": Q_(50, "percent")}, {"RH": Q_(5, "percent")})
    assert kinds(found["RH"]) == {(RemarkKind.SAME_SIDE, "both")}
    assert found.coefficients == found.constants == ()


def test_an_inverse_says_where_it_has_two_solutions() -> None:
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
    found = sensitivity(inverse, {"Gamma_e": Q_(0.157, "")}, {"Gamma_e": Q_(0.001, "")})
    assert found.value.magnitude == pytest.approx(0.1308, abs=5e-5)
    # The result goes from one solution to the other.
    assert found["Gamma_e"].plus.magnitude == pytest.approx(0.0121, abs=5e-5)
    assert (RemarkKind.SEVERAL_SOLUTIONS, "plus") in kinds(found["Gamma_e"])
    away = sensitivity(inverse, {"Gamma_e": Q_(0.11, "")}, {"Gamma_e": Q_(0.001, "")})
    assert away["Gamma_e"].remarks == ()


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


def test_inputs_fixed_by_partial_are_listed() -> None:
    at_half = partial(HA, RH=Q_(50, "percent"))
    found = sensitivity(at_half, {"T": ROOM["T"]}, {"T": Q_(0.5, "K")})
    assert found.fixed == ("RH",)
    assert grams(found["T"].plus) == pytest.approx(0.2552, abs=5e-5)
    assert "Held fixed: inputs RH; 3 coefficients; 1 constant." in str(found)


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
    first, second = re.findall(r"```python\n(.*?)```", text, flags=re.DOTALL)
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
    with pytest.warns(ConvergenceWarning, match="not solved"):
        exec(compile(second, str(guide), "exec"), names)  # noqa: S102
    lower = -names["effect"].minus.to("K").magnitude
    assert f"the threshold is {lower:.2f} K lower" in text
    for kind in RemarkKind:
        assert f"| `{kind.name}` |" in text
