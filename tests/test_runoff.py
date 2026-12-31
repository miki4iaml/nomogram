# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the runoff.

Expected values are printed by the sources or by other documents, named
in each test.
"""

import math
from typing import Any

import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.systems import CONVERGED
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

FAMILY = CATALOG.families["runoff"]


def value(name: str, unit: str, /, **inputs: tuple[float, str]) -> float:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    result = F[name].evaluate(**quantities)
    return float(result.to(unit).magnitude)


def solve(name: str, /, **inputs: tuple[float, str]) -> Any:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    solution = CATALOG.systems[name].evaluate(**quantities)
    assert solution.status == CONVERGED
    return solution


# --- Curve number method ----------------------------------------------


@pytest.mark.parametrize(
    ("rain", "curve_number", "runoff"),
    [
        (2, 40, 0.00),
        (2, 50, 0.00),
        (3, 60, 0.33),
        (3, 80, 1.25),
        (3, 98, 2.77),
        (5, 60, 1.30),
        (5, 70, 2.04),
        (5, 90, 3.88),
        (10, 60, 4.90),
        (10, 80, 7.52),
        (15, 60, 9.19),
        (15, 98, 14.76),
    ],
)
def test_the_runoff_depths_of_technical_release_55(
    rain: float, curve_number: float, runoff: float
) -> None:
    """Table 2-1, page 2-3, of TR-55 (1986), in inches."""
    s = value("nrcs2004_retention_from_curve_number", "inch", CN=(curve_number, ""))
    direct = value(
        "nrcs2004_direct_runoff_from_retention",
        "inch",
        P=(rain, "inch"),
        S=(s, "inch"),
    )
    assert direct == pytest.approx(runoff, abs=0.0051)
    initial = value("nrcs2004_initial_abstraction", "inch", S=(s, "inch"))
    in_two_steps = value(
        "nrcs2004_direct_runoff",
        "inch",
        P=(rain, "inch"),
        I_a=(initial, "inch"),
        S=(s, "inch"),
    )
    assert in_two_steps == pytest.approx(direct, abs=1e-12)


@pytest.mark.parametrize(
    ("rain", "runoff"),
    [(2, 0.015), (3.2, 0.249), (4, 0.527), (6, 1.514), (8, 2.778), (10, 4.22)],
)
def test_the_runoff_depths_of_an_epa_report(rain: float, runoff: float) -> None:
    """EPA/600/R-97/128b (1998), annex B1, for a retention of 8.2 in."""
    direct = value(
        "santikari_murdoch2018_direct_runoff",
        "inch",
        P=(rain, "inch"),
        S=(8.2, "inch"),
        lam=(0.2, ""),
    )
    assert direct == pytest.approx(runoff, abs=0.001)


def test_the_first_example_of_the_handbook() -> None:
    """NEH 630, chapter 10, example 10-1, page 10-9."""
    s = value("nrcs2004_retention_from_curve_number", "inch", CN=(74, ""))
    assert s == pytest.approx(3.51, abs=0.005)
    direct = value(
        "nrcs2004_direct_runoff_from_retention",
        "inch",
        P=(4.3, "inch"),
        S=(s, "inch"),
    )
    assert direct == pytest.approx(1.82, abs=0.005)


# --- Time of concentration --------------------------------------------


def test_the_time_of_concentration_of_mawney_brook() -> None:
    """NEH 630, chapter 15, page 15-12: 3865 ft, CN 63, 4.79 %."""
    path = {
        "l": (3865.0, "foot"),
        "S": (
            value("nrcs2004_retention_from_curve_number", "inch", CN=(63, "")),
            "inch",
        ),
        "Y": (4.79, "percent"),
    }
    hours = value("nrcs2010_time_of_concentration", "hour", **path)
    assert hours == pytest.approx(1.14, abs=0.005)
    lag = value("nrcs2010_catchment_lag", "hour", **path)
    ratio = value("nrcs2010_lag_from_time_of_concentration", "hour", T_c=(1, "hour"))
    assert lag / hours == pytest.approx(ratio, rel=1e-12)


@pytest.mark.parametrize(
    ("n", "length", "rain", "slope", "minutes", "tolerance"),
    [
        (0.24, 100, 3.6, 0.01, 0.30 * 60, 0.3),  # TR-55, example 3-1, page 3-5
        (0.41, 223, 4.35, 0.010, 47.1, 0.05),  # HEC-22, example 4.2, page 30
    ],
)
def test_two_printed_sheet_flows(
    n: float, length: float, rain: float, slope: float, minutes: float, tolerance: float
) -> None:
    time = value(
        "nrcs2010_sheet_flow_travel_time",
        "minute",
        n=(n, ""),
        l=(length, "foot"),
        P_2=(rain, "inch"),
        S=(slope, ""),
    )
    assert time == pytest.approx(minutes, abs=tolerance)


def test_the_sheet_flow_of_highway_hydrology() -> None:
    """HDS-2, third edition, example 3.1, pages 39 and 40: 50 m of short grass."""
    for inches_per_hour, minutes in ((3.8, 18), (3.2, 19.6), (3.0, 20.1)):
        time = value(
            "kilgore2024_sheet_flow_travel_time",
            "minute",
            n=(0.15, ""),
            L=(164, "foot"),
            i=(inches_per_hour, "inch/hour"),
            S=(0.005, ""),
        )
        assert time == pytest.approx(minutes, abs=0.5)


@pytest.mark.parametrize(
    ("length", "slope", "hours"),
    [
        (7.37, 0.0421, 2.4995),
        (7.57, 0.0092, 3.4017),
        (14.94, 0.0254, 4.7054),
        (3.5, 0.0037, 2.2508),
        (16.62, 0.0231, 5.1963),
    ],
)
def test_the_spanish_times_of_concentration(
    length: float, slope: float, hours: float
) -> None:
    """Table 12 of a flood study of Alzira (Spain), with slopes to four decimals."""
    time = value(
        "norma_5_2_ic_time_of_concentration",
        "hour",
        L_c=(length, "km"),
        J_c=(slope, ""),
    )
    assert time == pytest.approx(hours, rel=2e-3)


def test_the_type_of_kirpich_is_a_tenth_above_the_american_handbook() -> None:
    """0.007 l^0.77 S^-0.385 in feet, NEH 630, equation 15A-1."""
    time = value(
        "astee2017_time_of_concentration", "minute", L=(1500, "m"), I=(0.05, "")
    )
    american = 0.007 * (1500 / 0.3048) ** 0.77 * 0.05**-0.385
    assert time / american == pytest.approx(1.114, abs=0.002)


def test_the_spanish_formula_stops_at_a_quarter_of_an_hour() -> None:
    time = F["norma_5_2_ic_time_of_concentration"].evaluate(
        L_c=Q_(0.3, "km"), J_c=Q_(0.1, "")
    )
    assert math.isnan(time.magnitude)


# --- Peak discharge ---------------------------------------------------


def test_the_printed_rational_discharges() -> None:
    """HEC-22, example 4.3, page 31, and ASTEE 2017, page 60.

    HEC-22 rounds the factor of its units, 1.0083, to 1.
    """
    for c, i, discharge in ((0.235, 1.9, 19.3), (0.315, 2.3, 31.4)):
        q = value(
            "rational_method_peak_discharge",
            "foot**3/second",
            C=(c, ""),
            I=(i, "inch/hour"),
            A=(43.3 * 4046.856, "m**2"),
        )
        assert q == pytest.approx(discharge, rel=0.011)
    q = value(
        "rational_method_peak_discharge",
        "liter/second",
        C=(0.4, ""),
        I=(95, "mm/hour"),
        A=(5, "hectare"),
    )
    assert q == pytest.approx(528, abs=0.5)


@pytest.mark.parametrize(
    ("area", "path", "slope", "threshold", "rain", "intensity", "discharge"),
    [
        (16.14, 14.94, 0.0254, 57.33, 211.50, 33.09, 60.20),
        (16.14, 14.94, 0.0254, 57.33, 253.07, 39.60, 86.27),
        (16.14, 14.94, 0.0254, 57.33, 299.01, 46.79, 118.08),
        (16.14, 14.94, 0.0254, 57.33, 346.69, 54.25, 153.77),
        (16.14, 14.94, 0.0254, 57.33, 415.76, 65.05, 209.17),
        (42.99, 14.94, 0.0254, 47.41, 228.78, 34.69, 212.26),
        (42.99, 14.94, 0.0254, 47.41, 450.69, 68.34, 673.84),
        (47.75, 16.62, 0.0231, 49.05, 229.60, 32.30, 217.32),
        (47.75, 16.62, 0.0231, 49.05, 451.62, 63.53, 696.91),
    ],
)
def test_the_floods_of_alzira(
    area: float,
    path: float,
    slope: float,
    threshold: float,
    rain: float,
    intensity: float,
    discharge: float,
) -> None:
    """Annex 4 of a flood study of Alzira (Spain), whose index I1/Id is 11.5."""
    solution = solve(
        "norma_5_2_ic_peak_discharge_chain",
        A=(area, "km**2"),
        L_c=(path, "km"),
        J_c=(slope, ""),
        r=(11.5, ""),
        P_d=(rain, "mm"),
        P_0=(threshold, "mm"),
    )
    assert solution["I"].to("mm/hour").magnitude == pytest.approx(intensity, rel=2e-3)
    assert solution["Q"].to("m**3/s").magnitude == pytest.approx(discharge, rel=2e-3)


def test_the_rain_and_the_time_of_concentration_solved_together() -> None:
    """HDS-2, second edition (2002), example 2.3: i = 47/(0.285 + D), 17 min, 83 mm/h.

    The source rounds the times to the minute; the third edition prints
    the same example in feet, with i = 1.85/(0.285 + D) in in/h.
    """
    solution = solve(
        "rational_method_with_sheet_flow",
        n=(0.013, ""),
        L=(25, "m"),
        S=(0.07, ""),
        t_r=(16, "minute"),
        K=(4.7, ""),
        T=(1, "year"),
        a=(0, ""),
        b=(0.285, "hour"),
        d=(1, ""),
        C=(0.5, ""),
        A=(10, "hectare"),
    )
    assert solution["t_c"].to("minute").magnitude == pytest.approx(17, abs=0.5)
    assert solution["i"].to("mm/hour").magnitude == pytest.approx(83, abs=1.5)


@pytest.mark.parametrize(
    ("a", "b", "coefficient"),
    [
        (5.9, 0.59, 1.430),
        (5.0, 0.61, 1.192),
        (3.7, 0.62, 0.834),
        (3.1, 0.64, 0.682),
        (6.7, 0.55, 1.601),
        (5.5, 0.57, 1.290),
        (4.6, 0.62, 1.087),
        (3.5, 0.62, 0.780),
        (6.1, 0.44, 1.296),
        (5.9, 0.51, 1.327),
        (5.0, 0.54, 1.121),
        (3.8, 0.53, 0.804),
    ],
)
def test_the_coefficients_of_the_formula_of_caquot(
    a: float, b: float, coefficient: float
) -> None:
    """The twelve K of Q = K I^u C^v A^w (Kerloc'h and Maelstaf, page 59).

    The exponents are those of its page 52, for the values of the page 53;
    the elongation makes 0.28 M^0.84 equal to the 0.50 of the table.
    """
    slope, runoff, area = 0.01, 0.4, 10.0
    solution = solve(
        "caquot_peak_discharge_system",
        M=((0.50 / 0.28) ** (1 / 0.84), ""),
        I=(slope, ""),
        A=(area, "hectare"),
        C=(runoff, ""),
        a=(a, ""),
        b=(b, ""),
    )
    w = 1 - 0.287 * b
    powers = (
        slope ** (0.41 * b / w) * runoff ** (1 / w) * area ** ((0.95 - 0.507 * b) / w)
    )
    discharge = solution["Q"].to("m**3/s").magnitude
    assert discharge / powers == pytest.approx(coefficient, abs=0.0011)


def test_the_unit_hydrograph_of_the_handbook() -> None:
    """NEH 630, chapter 16, example 16-1, page 16-7: 4.6 mi2, T_c = 2.3 h."""
    t_c = (2.3, "hour")
    duration = value("nrcs2007_unit_rainfall_duration", "hour", T_c=t_c)
    assert duration == pytest.approx(0.306, abs=0.001)
    lag = value("nrcs2010_lag_from_time_of_concentration", "hour", T_c=t_c)
    peak = value("nrcs2007_time_to_peak", "hour", D=(0.3, "hour"), L=(lag, "hour"))
    assert peak == pytest.approx(1.53, abs=1e-9)
    discharge = value(
        "nrcs2007_triangular_peak_discharge",
        "foot**3/second",
        A=(4.6, "mile**2"),
        Q=(1, "inch"),
        T_p=(peak, "hour"),
    )
    assert discharge == pytest.approx(1455, abs=0.5)


def test_the_peak_from_the_curve_number_goes_through_the_six_steps() -> None:
    solution = solve(
        "nrcs_peak_discharge",
        CN=(63, ""),
        l=(3865, "foot"),
        Y=(4.79, "percent"),
        A=(0.5, "mile**2"),
        Q=(1, "inch"),
    )
    t_c = solution["T_c"].to("hour").magnitude
    assert t_c == pytest.approx(1.14, abs=0.005)
    expected = 484 * 0.5 / (0.133 * t_c / 2 + 0.6 * t_c)
    discharge = solution["q_p"].to("foot**3/second").magnitude
    assert discharge == pytest.approx(expected, rel=1e-4)


# --- What may feed what -----------------------------------------------


def test_look_alike_times_and_slopes_do_not_feed_each_other() -> None:
    assert not feeds("TimeOfConcentration", "RainfallDuration")
    assert not feeds("CatchmentLagTime", "TimeOfConcentration")
    assert not feeds("FlowPathSlope", "CatchmentLandSlope")
    assert feeds("MaximumRainfallDepth", "RainfallDepth")


def test_the_family_is_found_under_hydrology() -> None:
    assert "runoff" in CATALOG.families["hydrology"].requires
    assert CATALOG.families["hydrology"].is_aggregate
    assert len(FAMILY.formulations) == 25
    found = {f.key for f in CATALOG.formulations_of("PeakDischarge")}
    assert {
        "rational_method_peak_discharge",
        "norma_5_2_ic_peak_discharge",
        "caquot_peak_discharge",
        "nrcs2007_triangular_peak_discharge",
    } <= found
