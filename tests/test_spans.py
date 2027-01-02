# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The ranges :func:`nomogram.sensitivity.sensitivity` crosses."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import compose
from nomogram.model import OutOfDomainError, ScaleConversionError
from nomogram.sensitivity import Remark, RemarkKind, sensitivity
from nomogram.units import Q_

F = catalog().formulations
HA = compose(
    F["mass_concentration_ideal_gas"],
    {"e_s": F["sonntag1990_magnus"]},
    bind={"t": "T"},
)
ROOM: dict[str, Any] = {"T": Q_(20, "degC"), "RH": Q_(50, "percent")}
OVER = {
    "T": (Q_(0, "degC"), Q_(40, "degC")),
    "RH": (Q_(10, "percent"), Q_(100, "percent")),
}


def test_a_span_is_that_of_the_results_over_the_range() -> None:
    found = sensitivity(HA, ROOM, over=OVER)
    span = found.spans["T"]
    for end, at in ((span.minimum, 0), (span.maximum, 40)):
        there = HA.evaluate(**{**ROOM, "T": Q_(at, "degC")})
        assert end.magnitude == pytest.approx(there.magnitude, rel=1e-14)
    assert span.at_minimum["T"] == Q_(0, "degC")
    assert span.at_maximum["T"] == Q_(40, "degC")
    assert span.span == span.maximum - span.minimum
    corners = found.outputs["rho_v"].corners
    assert corners is not None
    assert corners.points == 4
    highest = HA.evaluate(T=Q_(40, "degC"), RH=Q_(100, "percent"))
    assert corners.maximum.magnitude == pytest.approx(highest.magnitude, rel=1e-14)
    assert corners.at_maximum["RH"] == Q_(100, "percent")
    # What ranges is not held fixed; its derivative comes too.
    assert found.fixed == ()
    assert list(found.derivatives) == ["T", "RH"]
    alone = sensitivity(HA, ROOM, over={"T": OVER["T"]})
    assert alone.fixed == ("RH",)
    assert alone.outputs["rho_v"].corners is None
    assert "minimum" in str(alone)


def test_a_range_beside_arrays_and_a_coefficient() -> None:
    temperatures = [10.0, 20.0, 30.0]
    at = {**ROOM, "T": Q_(temperatures, "degC")}
    name = "sonntag1990_magnus.B"
    ends = (Q_(17.0, ""), Q_(18.0, ""))
    found = sensitivity(HA, at, over={**OVER, name: ends}, points=5)
    for k, one in enumerate(temperatures):
        alone = sensitivity(
            HA,
            {**ROOM, "T": Q_(one, "degC")},
            over={**OVER, name: ends},
            points=5,
        )
        for label in ("RH", name):
            for side in ("minimum", "maximum", "span"):
                assert getattr(found.spans[label], side).magnitude[k] == pytest.approx(
                    getattr(alone.spans[label], side).magnitude, rel=1e-12
                )
    # Ends that are arrays, beside one that is not.
    low = Q_([0.0, 10.0], "degC")
    both = sensitivity(HA, ROOM, over={**OVER, "T": (low, Q_(40, "degC"))})
    assert list(both.spans["T"].at_minimum["T"].magnitude) == [0, 10]
    corners = both.outputs["rho_v"].corners
    assert corners is not None
    assert corners.minimum.magnitude.shape == (2,)


def test_the_values_may_be_given() -> None:
    values = Q_([300.0, 273.15, 290.0], "K")
    span = sensitivity(HA, ROOM, over={"T": values}).spans["T"]
    assert span.points == 3
    assert span.at_minimum["T"].to("K").magnitude == pytest.approx(273.15)
    assert span.at_maximum["T"].to("K").magnitude == pytest.approx(300)


def test_a_part_of_the_range_without_a_result() -> None:
    threshold = catalog().systems["schumann1996_threshold_temperature"]
    at = {"G": Q_(1.6, "Pa/K"), "U": Q_(40, "percent")}
    over = {"U": (Q_(0, "percent"), Q_(120, "percent"))}
    with pytest.warns(Warning, match="not solved"):
        found = sensitivity(threshold, at, over=over, output="T_LC")
    (remark,) = found.spans["U"].remarks
    assert remark == Remark(RemarkKind.NO_VALUE, "range", True)
    assert "in a part of the range" in str(found)
    # No value at all: nowhere to be.
    over = {"U": (Q_(110, "percent"), Q_(120, "percent"))}
    with pytest.warns(Warning, match="not solved"):
        found = sensitivity(threshold, at, over=over, output="T_LC")
    span = found.spans["U"]
    assert np.isnan(span.minimum.magnitude)
    assert np.isnan(span.at_maximum["U"].magnitude)


def test_outside_a_domain_over_a_range() -> None:
    magnus = F["sonntag1990_magnus"]
    at, over = {"t": Q_(20, "degC")}, {"t": (Q_(0, "degC"), Q_(100, "degC"))}
    (remark,) = sensitivity(magnus, at, over=over).spans["t"].remarks
    assert remark.kind is RemarkKind.OUTSIDE_DOMAIN
    with pytest.raises(OutOfDomainError):
        sensitivity(magnus, at, over=over, outside="raise")


@pytest.mark.parametrize(
    ("over", "error", "message"),
    [
        ({"t": OVER["T"]}, ValueError, "t is not an input"),
        ({"T": Q_(5, "K")}, ValueError, "a list of two or more"),
        ({"T": (0, 40)}, TypeError, "two quantities, its ends"),
        ({"T": (Q_(0, "degC"),)}, TypeError, "two quantities, its ends"),
        ({"T": 5}, TypeError, "two quantities, its ends"),
        ({"T": (Q_(1, "Pa"), Q_(2, "Pa"))}, ValueError, "its range is not"),
        ({}, ValueError, "the range of at least one"),
        ({"T": OVER["T"][::-1]}, ValueError, "from its lowest end to its highest"),
        (
            {"sonntag1990_magnus.B": (Q_([1.0, 2.0], ""), Q_(3, ""))},
            ValueError,
            "ranges between two numbers",
        ),
    ],
)
def test_ranges_refused(over: Any, error: type[Exception], message: str) -> None:
    with pytest.raises(error, match=message):
        sensitivity(HA, ROOM, over=over)


def test_points_and_scales_refused() -> None:
    with pytest.raises(ValueError, match="2 points or more"):
        sensitivity(HA, ROOM, over=OVER, points=1)
    salinity = next(
        f
        for f in F.values()
        if any(v.scale and v.scale.unit == "UNITLESS" for v in f.inputs)
    )
    name = next(v.identifier for v in salinity.inputs if v.scale and v.scale.unit)
    at = {v.identifier: Q_(10, "") for v in salinity.inputs}
    with pytest.raises(ScaleConversionError, match="taken as given"):
        sensitivity(
            salinity,
            at,
            over={name: (Q_(10, "g/kg"), Q_(20, "g/kg"))},
            scale="ignore",
        )


def test_an_infinite_result_beside_a_missing_one() -> None:
    length = F["paulus1989_obukhov_length"]
    values = Q_([np.nan, 0.0, 0.0], "")
    span = sensitivity(length, {"Ri_b": Q_(0.1, "")}, over={"Ri_b": values}).spans[
        "Ri_b"
    ]
    assert span.minimum.magnitude == np.inf
    assert span.at_minimum["Ri_b"].magnitude == 0
    corners = (
        sensitivity(HA, ROOM, over={**OVER, "T": Q_([np.nan, 0.0, 40.0], "degC")})
        .outputs["rho_v"]
        .corners
    )
    assert corners is not None
    assert corners.at_maximum["T"] == Q_(40, "degC")
