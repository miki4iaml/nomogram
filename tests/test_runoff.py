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


# --- Response times of larger catchments ------------------------------


@pytest.mark.parametrize(
    ("area", "length", "elevation", "hours"),
    [
        (123.3, 29.6, 226, 7.4),
        (143.7, 32.1, 369, 6.3),
        (111.5, 34.0, 466, 5.4),
        (114.8, 21.6, 819, 3.3),
        (125.5, 32.7, 538, 5.1),
        (129.7, 14.9, 583, 3.5),
        (328.7, 38.2, 517, 7.1),
        (48.3, 12.1, 489, 2.6),
        (139.4, 34.7, 310, 7.0),
        (182.6, 30.5, 454, 5.9),
        (36.9, 10.6, 752, 1.8),
        (639.2, 41.4, 700, 7.7),
        (82.8, 25.8, 241, 6.0),
        (235.7, 47.4, 455, 7.8),
        (98.3, 20.6, 271, 5.4),
        (293.5, 31.5, 551, 6.2),
        (200.6, 24.4, 513, 5.1),
        (130.1, 20.1, 751, 3.5),
        (182.7, 27.5, 751, 4.3),
        (1853.6, 59.4, 381, 16.7),
        (564.1, 46.7, 332, 11.3),
        (528.5, 38.9, 748, 6.9),
        (122.2, 17.5, 1078, 2.7),
        (67.5, 12.9, 436, 3.1),
        (77.8, 23.6, 466, 4.1),
        (1813.0, 93.5, 569, 16.3),
        (1403.5, 78.6, 671, 12.9),
        (1372.9, 77.7, 638, 13.1),
        (13.9, 9.0, 382, 1.8),
        (1140.5, 120.3, 302, 22.7),
    ],
)
def test_the_times_of_giandotti_of_mediterranean_basins(
    area: float, length: float, elevation: float, hours: float
) -> None:
    """Michailidi et al. (2018), table 3; the drop is from the mean elevation."""
    time = value(
        "giandotti_time_of_concentration",
        "hour",
        A=(area, "km**2"),
        L=(length, "km"),
        H=(elevation, "m"),
    )
    assert time == pytest.approx(hours, abs=0.06)


# Gericke and Smithers (2014), table 4: twelve catchments of South Africa,
# with the area (km2), the perimeter (km), the shape RC1, the length of the
# channel (km) and its slope.
SOUTH_AFRICA = [
    (922, 161, 1.5, 86, 0.00229),
    (10260, 529, 1.5, 202, 0.00133),
    (937, 148, 1.4, 54, 0.00273),
    (6331, 410, 1.5, 187, 0.00131),
    (116, 46, 1.2, 16, 0.00895),
    (1650, 191, 1.3, 71, 0.00232),
    (2366, 230, 1.3, 87, 0.00269),
    (6009, 355, 1.3, 167, 0.00139),
    (33277, 985, 1.5, 431, 0.00078),
    (17360, 800, 1.7, 375, 0.00079),
    (38, 41, 1.9, 8, 0.01687),
    (688, 146, 1.6, 68, 0.00261),
]


def test_the_compactness_of_catchments_of_south_africa() -> None:
    for area, perimeter, shape, _length, _slope in SOUTH_AFRICA:
        compactness = value(
            "gravelius_compactness_coefficient",
            "",
            P=(perimeter, "km"),
            A=(area, "km**2"),
        )
        assert compactness == pytest.approx(shape, abs=0.06)


def test_the_mean_time_of_bransby_williams_in_south_africa() -> None:
    """Gericke and Smithers (2014), table 7: 54.9 h, far above 130 km2."""
    times = [
        F["bransby_williams_time_of_concentration"]
        .evaluate(
            L=Q_(length, "km"), A=Q_(area, "km**2"), S=Q_(slope, ""), outside="ignore"
        )
        .to("hour")
        .magnitude
        for area, _perimeter, _shape, length, slope in SOUTH_AFRICA
    ]
    assert sum(times) / len(times) == pytest.approx(54.9, abs=0.1)


def test_the_relation_of_kerby_in_its_two_forms() -> None:
    """HDS-2 prints 0.828 for feet; Gericke and Smithers round otherwise."""
    minutes = value(
        "kilgore2024_kerby_overland_flow_time",
        "minute",
        L=(80, "m"),
        N=(0.4, ""),
        S=(0.008, ""),
    )
    feet = 0.828 * (80 / 0.3048 * 0.4) ** 0.467 * 0.008**-0.235
    assert minutes == pytest.approx(feet, rel=2e-3)
    other = 1.4394 * (0.4 * 80 / math.sqrt(0.008)) ** 0.467
    assert minutes == pytest.approx(other, rel=0.01)


def test_the_travel_time_of_the_faa() -> None:
    """The dashed example of figure 7 reads about 15 minutes."""
    name = "faa1970_surface_flow_time"
    example = value(name, "minute", C=(0.7, ""), D=(400, "ft"), S=(1, "percent"))
    assert example == pytest.approx(15, abs=1)
    # CERTU (2003), equation 8, prints 3.26 for meters.
    meters = value(name, "minute", C=(0.5, ""), D=(300, "m"), S=(2, "percent"))
    assert meters == pytest.approx(3.26 * 0.6 * 300**0.5 / 2 ** (1 / 3), rel=1e-3)


def test_the_relation_of_passini() -> None:
    """The cube root of 8 km2 times 8 km is 4 km."""
    hours = value(
        "passini_time_of_concentration",
        "hour",
        A=(8, "km**2"),
        L=(8, "km"),
        I=(0.01, ""),
    )
    assert hours == pytest.approx(0.108 * 4 / 0.1, rel=1e-12)


def test_the_wave_and_the_water_of_a_sheet_flow() -> None:
    """The plane of figure A2 of Beven (2020): 100 m, C = 10, sin(beta) = 0.05.

    At equilibrium the depth at the foot carries the rain of the plane, and
    the wave that starts at the top rises at the rate of the rain.
    """
    rate = 10 / 1000 / 3600
    depth = (rate * 100 / (10 * math.sqrt(0.05))) ** (2 / 3)
    plane = {
        "C": (10.0, ""),
        "S": (math.tan(math.asin(0.05)), ""),
        "i": (10.0, "mm/hour"),
        "L": (100.0, "m"),
    }
    wave = value("beven2020_time_to_equilibrium", "second", **plane)
    assert wave == pytest.approx(depth / rate, rel=1e-9)
    # The water moves at C (sin(beta) h)^0.5, h growing as x^(2/3).
    steps = 200_000
    speed_at_foot = 10 * math.sqrt(0.05 * depth)
    travel = sum(
        100 / steps / (speed_at_foot * ((k + 0.5) / steps) ** (1 / 3))
        for k in range(steps)
    )
    water = value("beven2020_time_of_concentration", "second", **plane)
    assert water == pytest.approx(travel, rel=1e-3)


# --- Reservoirs -------------------------------------------------------


def test_a_linear_reservoir_loses_what_it_lets_out() -> None:
    constant = {"K": (20.0, "day")}
    start = {"Q_0": (3.0, "m**3/s"), **constant}
    held = value("linear_reservoir_storage", "m**3", Q=(3.0, "m**3/s"), **constant)
    assert held == pytest.approx(3 * 20 * 86400)
    later = value("linear_reservoir_recession", "m**3/s", t=(20, "day"), **start)
    assert later == pytest.approx(3 / math.e, rel=1e-12)
    half = value(
        "linear_reservoir_recession", "m**3/s", t=(20 * math.log(2), "day"), **start
    )
    assert half == pytest.approx(1.5, rel=1e-12)
    dry = value(
        "linear_reservoir_uniform_recharge",
        "m**3/s",
        R=(0, "m**3/s"),
        t=(20, "day"),
        **start,
    )
    assert dry == pytest.approx(later, rel=1e-12)
    fed = value(
        "linear_reservoir_uniform_recharge",
        "m**3/s",
        R=(3, "m**3/s"),
        t=(20, "day"),
        **start,
    )
    assert fed == pytest.approx(3, rel=1e-12)


def test_the_time_constant_of_the_scheme_of_maillet() -> None:
    """The discharge k s H / l empties the volume A H."""
    seconds = value(
        "maillet_time_constant",
        "second",
        A=(1e6, "m**2"),
        l=(50, "m"),
        k=(1e-3, "m/s"),
        s=(200, "m**2"),
    )
    volume, discharge = 1e6 * 2.0, 1e-3 * 200 * 2.0 / 50
    assert seconds == pytest.approx(volume / discharge, rel=1e-12)


def test_the_cascade_of_nash_and_back() -> None:
    """Moments and mode of the gamma distribution of shape 3 and scale 5 h."""
    cascade = {"n": (3.0, ""), "k": (5.0, "hour")}
    lag = value("nash1957_lag", "hour", **cascade)
    peak = value("nash_cascade_time_to_peak", "hour", **cascade)
    assert (lag, peak) == pytest.approx((15, 10))
    density = [(t / 5) ** 2 * math.exp(-t / 5) / 10 for t in (9.9, 10, 10.1)]
    assert max(density) == density[1]
    solution = solve(
        "nash_cascade_from_lag_and_time_to_peak",
        t_L=(lag, "hour"),
        t_m=(peak, "hour"),
    )
    assert solution["k"].to("hour").magnitude == pytest.approx(5)
    assert solution["n"].to("").magnitude == pytest.approx(3)


# HDS-2 (2024), example 9.2, table 9.6, in ft3/s, every half hour.
INFLOW = [
    *(0, 247, 459, 812, 1130, 1730, 2401, 2684, 2966, 2754, 2507, 2119, 1836),
    *(1624, 1412, 1271, 1130, 989, 847, 706, 565, 459, 388, 247, 212, 106, 0, 0, 0),
]
OUTFLOW = [
    *(0, 48, 230, 461, 772, 1142, 1690, 2250, 2614, 2825, 2730, 2500, 2178, 1897),
    *(1664, 1460, 1300, 1154, 1011, 868, 727, 592, 485, 389, 282, 212, 117, 34, 10),
]


def test_a_flood_routed_by_the_method_of_muskingum() -> None:
    out = 0.0
    reach = {"K": (0.57, "hour"), "X": (0.2, ""), "dt": (0.5, "hour")}
    unit = "foot**3/second"
    for before, after, expected in zip(INFLOW, INFLOW[1:], OUTFLOW[1:], strict=False):
        out = value(
            "muskingum_routing_step",
            unit,
            I_1=(before, unit),
            I_2=(after, unit),
            O_1=(out, unit),
            **reach,
        )
        assert out == pytest.approx(expected, abs=4)


def test_a_step_of_muskingum_keeps_the_water() -> None:
    """What the reach gains is what comes less what leaves (equation 9.3)."""
    reach = {"K": (2.0, "hour"), "X": (0.25, "")}
    out = value(
        "muskingum_routing_step",
        "m**3/s",
        I_1=(10, "m**3/s"),
        I_2=(16, "m**3/s"),
        O_1=(9, "m**3/s"),
        dt=(1, "hour"),
        **reach,
    )
    held = [
        value("muskingum_storage", "m**3", I=(i, "m**3/s"), O=(o, "m**3/s"), **reach)
        for i, o in ((10, 9), (16, out))
    ]
    assert held[1] - held[0] == pytest.approx(3600 * (13 - (9 + out) / 2), rel=1e-9)


# --- Relief: TOPMODEL -------------------------------------------------


def test_the_deficits_of_the_example_of_tarboton() -> None:
    """Page 6:8: a mean deficit of 0.092 m."""
    mean = value(
        "topmodel_mean_deficit",
        "m",
        m=(0.04, "m"),
        T_0=(2 / 3600, "m**2/s"),
        r=(0.0002 / 3600, "m/s"),
        lam_m=(6.9, ""),
    )
    assert mean == pytest.approx(0.092, abs=0.0005)
    index = value("topographic_index", "", a=(1000, "m"), S=(0.1, ""))
    assert index == pytest.approx(math.log(10_000), rel=1e-12)
    # The threshold of saturation: ln(a/S) = ln(T_0/r).
    assert index == pytest.approx(math.log(2 / 0.0002), rel=1e-12)
    local = value(
        "topmodel_local_deficit",
        "m",
        D_m=(mean, "m"),
        m=(0.04, "m"),
        lam=(index, ""),
        lam_m=(6.9, ""),
    )
    assert local == pytest.approx(0, abs=1e-12)


# --- Storage of the rain of a town ------------------------------------


def test_the_volume_of_the_method_of_the_rains_is_the_largest() -> None:
    """Equation 12 of the source, tried on every duration."""
    a, b, runoff, area, leak = 12.0, 0.75, 0.5, 2.0, 6.0

    def volume(minutes: float) -> float:
        depth = value(
            "astee2017_montana_depth",
            "mm",
            d=(minutes, "minute"),
            a=(a, ""),
            b=(b, ""),
        )
        return 10 * runoff * area * depth - 0.06 * leak * minutes

    duration = value(
        "astee2017_critical_duration",
        "minute",
        Q_f=(leak, "liter/second"),
        C_a=(runoff, ""),
        A=(area, "hectare"),
        a=(a, ""),
        b=(b, ""),
    )
    stored = value(
        "astee2017_storage_volume",
        "m**3",
        b=(b, ""),
        T_m=(duration, "minute"),
        Q_f=(leak, "liter/second"),
    )
    assert stored == pytest.approx(volume(duration), rel=1e-9)
    solution = solve(
        "astee2017_retention_basin",
        Q_f=(leak, "liter/second"),
        C_a=(runoff, ""),
        A=(area, "hectare"),
        a=(a, ""),
        b=(b, ""),
    )
    assert solution["V_m"].to("m**3").magnitude == pytest.approx(stored, rel=1e-9)
    assert stored > max(volume(duration * f) for f in (0.5, 0.9, 0.99, 1.01, 1.1, 2))


# --- What may feed what -----------------------------------------------


def test_look_alike_times_and_slopes_do_not_feed_each_other() -> None:
    assert not feeds("TimeOfConcentration", "RainfallDuration")
    assert not feeds("CatchmentLagTime", "TimeOfConcentration")
    assert not feeds("FlowPathSlope", "CatchmentLandSlope")
    assert not feeds("TimeToEquilibrium", "TimeOfConcentration")
    assert not feeds("CentroidLagTime", "CatchmentLagTime")
    assert not feeds("VolumetricRunoffCoefficient", "RunoffCoefficient")
    assert feeds("MaximumRainfallDepth", "RainfallDepth")
    assert feeds("PeakDischarge", "Discharge")
    assert not feeds("RainfallDuration", "CriticalRainfallDuration")
    assert not feeds("Discharge", "PeakDischarge")


def test_the_family_is_found_under_hydrology() -> None:
    assert "runoff" in CATALOG.families["hydrology"].requires
    assert CATALOG.families["hydrology"].is_aggregate
    assert len(FAMILY.formulations) == 48
    found = {f.key for f in CATALOG.formulations_of("PeakDischarge")}
    assert {
        "rational_method_peak_discharge",
        "norma_5_2_ic_peak_discharge",
        "caquot_peak_discharge",
        "nrcs2007_triangular_peak_discharge",
    } <= found
