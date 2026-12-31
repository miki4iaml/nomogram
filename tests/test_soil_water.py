# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the water in the soil.

Expected values are printed by the sources or by other documents, or
computed by independent programs, named in each test.
"""

import math
import warnings
from typing import Any

import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.model import RootWarning
from nomogram.systems import CONVERGED
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

Input = tuple[float, str]


def value(name: str, unit: str, /, **inputs: Input) -> float:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    return float(F[name].evaluate(**quantities).to(unit).magnitude)


# --- Retention, conductivity, diffusivity -----------------------------

# Tables 8.7 and 8.8 of the source: alpha, n, contents at saturation,
# field capacity (-0.10 bar), wilting point (-15 bar), residual.
IFS_SOILS = {
    "coarse": (3.83, 1.38, 0.403, 0.244, 0.059, 0.025),
    "medium": (3.14, 1.18, 0.439, 0.347, 0.151, 0.010),
    "medium-fine": (0.83, 1.25, 0.430, 0.383, 0.133, 0.010),
    "fine": (3.67, 1.10, 0.520, 0.448, 0.279, 0.010),
    "very fine": (2.65, 1.10, 0.614, 0.541, 0.335, 0.010),
    "tropical organic": (1.30, 1.20, 0.766, 0.663, 0.267, 0.010),
}


@pytest.mark.parametrize("soil", list(IFS_SOILS))
def test_the_water_contents_of_the_soils_of_the_ifs(soil: str) -> None:
    # The parameters are printed to two decimals: 2 %.
    alpha, n, saturated, capacity, wilting, residual = IFS_SOILS[soil]
    for head, printed in ((1.0, capacity), (153, wilting)):
        assert value(
            "van_genuchten1980_retention",
            "1",
            h=(head, "m"),
            theta_s=(saturated, "1"),
            theta_r=(residual, "1"),
            alpha=(alpha, "1/m"),
            n=(n, "1"),
        ) == pytest.approx(printed, rel=0.022)


@pytest.mark.parametrize(("content", "head"), [(0.323, 3.37), (0.171, 153)])
def test_the_loam_of_the_ifs_in_the_form_of_clapp_and_hornberger(
    content: float, head: float
) -> None:
    # Table 8.8 and p. 185; the exponent of 6 amplifies the rounding.
    assert value(
        "clapp_hornberger1978_suction",
        "m",
        theta=(content, "1"),
        theta_s=(0.472, "1"),
        h_s=(0.338, "m"),
        b=(6.04, "1"),
    ) == pytest.approx(head, rel=0.02)


@pytest.mark.parametrize(
    ("head", "content", "conductivity"),
    [
        (0.1, 0.42156891, 1.0850183e-7),
        (1, 0.30430264, 1.9366571e-9),
        (10, 0.16457350, 4.5423933e-12),
        (150, 0.07878109, 2.6903798e-15),
    ],
)
def test_van_genuchten_against_pedon(
    head: float, content: float, conductivity: float
) -> None:
    # Computed by pedon 0.1.1 (soilmodel.py).
    shape: dict[str, Input] = {"alpha": (3, "1/m"), "n": (1.3, "1")}
    assert value(
        "van_genuchten1980_retention",
        "1",
        h=(head, "m"),
        theta_s=(0.44, "1"),
        theta_r=(0.01, "1"),
        **shape,
    ) == pytest.approx(content, rel=1e-6)
    assert value(
        "van_genuchten1980_conductivity",
        "m/s",
        h=(head, "m"),
        K_s=(1e-6, "m/s"),
        l=(0.5, "1"),
        **shape,
    ) == pytest.approx(conductivity, rel=1e-6)


@pytest.mark.parametrize(
    ("head", "saturation", "conductivity"),
    [
        (0.5, 0.63245553, 4.0477154e-8),
        (1, 0.44721360, 3.5777088e-9),
        (10, 0.14142136, 1.1313708e-12),
    ],
)
def test_brooks_and_corey_against_pedon(
    head: float, saturation: float, conductivity: float
) -> None:
    # Computed by pedon 0.1.1 with a saturated conductivity of 1e-6 m/s.
    found = value(
        "brooks_corey1964_retention",
        "1",
        h=(head, "m"),
        h_b=(0.2, "m"),
        lam=(0.5, "1"),
    )
    assert found == pytest.approx(saturation, rel=1e-7)
    assert value(
        "brooks_corey1964_relative_permeability_to_water",
        "1",
        S_e=(found, "1"),
        lam=(0.5, "1"),
    ) == pytest.approx(conductivity / 1e-6, rel=1e-7)


def test_brooks_and_corey_give_nothing_below_the_bubbling_pressure() -> None:
    assert math.isnan(
        value(
            "brooks_corey1964_retention",
            "1",
            h=(0.1, "m"),
            h_b=(0.2, "m"),
            lam=(0.5, "1"),
        )
    )


def test_the_effective_saturation_goes_from_zero_to_one() -> None:
    name = "brooks_corey1964_effective_saturation"
    found = [value(name, "1", S=(s, "1"), S_r=(0.2, "1")) for s in (0.2, 0.6, 1)]
    assert found == pytest.approx([0, 0.5, 1])
    assert math.isnan(value(name, "1", S=(0.1, "1"), S_r=(0.2, "1")))


@pytest.mark.parametrize("saturation", [0.1, 0.5, 0.9])
def test_the_power_of_corey_is_that_of_an_index_of_two(saturation: float) -> None:
    assert value(
        "corey_relative_permeability_to_water", "1", S_e=(saturation, "1")
    ) == pytest.approx(
        value(
            "brooks_corey1964_relative_permeability_to_water",
            "1",
            S_e=(saturation, "1"),
            lam=(2, "1"),
        )
    )


def test_the_permeability_to_air_follows_the_integrals_of_burdine() -> None:
    # Equation 7 of the source, integrated numerically with equation 12:
    # 1/P_c^2 goes as S_e^(2/lambda).
    index, saturation, steps = 1.7, 0.4, 20_000

    def integral(low: float, high: float) -> float:
        width = (high - low) / steps
        total = math.fsum(
            (low + (i + 0.5) * width) ** (2 / index) for i in range(steps)
        )
        return width * total

    expected = (1 - saturation) ** 2 * integral(saturation, 1) / integral(0, 1)
    assert value(
        "brooks_corey1964_relative_permeability_to_air",
        "1",
        S_e=(saturation, "1"),
        lam=(index, "1"),
    ) == pytest.approx(expected, rel=1e-6)


@pytest.mark.parametrize(
    ("content", "suction", "conductivity", "diffusivity"),
    [
        (0.2, 11.5330078, 2.6401419e-11, 7.612194e-9),
        (0.3, 1.51875, 5.1382311e-9, 1.3006147e-7),
    ],
)
def test_clapp_and_hornberger_against_pedon(
    content: float, suction: float, conductivity: float, diffusivity: float
) -> None:
    # Suction and conductivity computed by pedon 0.1.1 (Campbell); the
    # diffusivity is the numerical derivative of the one times the other.
    soil: dict[str, Input] = {
        "theta": (content, "1"),
        "theta_s": (0.45, "1"),
        "b": (5, "1"),
    }
    entry: dict[str, Input] = {"h_s": (0.2, "m")}
    saturated: dict[str, Input] = {"K_s": (1e-6, "m/s")}
    assert value("clapp_hornberger1978_suction", "m", **soil, **entry) == pytest.approx(
        suction, rel=1e-6
    )
    assert value(
        "clapp_hornberger1978_conductivity", "m/s", **soil, **saturated
    ) == pytest.approx(conductivity, rel=1e-6)
    assert value(
        "clapp_hornberger1978_diffusivity", "m**2/s", **soil, **entry, **saturated
    ) == pytest.approx(diffusivity, rel=1e-6)


def test_the_water_flows_down_with_gravity_and_toward_the_drier_soil() -> None:
    def flux(gradient: float) -> float:
        return value(
            "ecmwf_cy50r1_soil_water_flux",
            "kg/m**2/s",
            rho_w=(1000, "kg/m**3"),
            K=(1e-8, "m/s"),
            D=(1e-7, "m**2/s"),
            dtheta_dz=(gradient, "1/m"),
        )

    assert flux(0) == pytest.approx(1e-5)  # free drainage, equation 8.96
    assert flux(-0.1) == pytest.approx(2e-5)  # drier below: more downward
    assert flux(0.3) == pytest.approx(-2e-5)  # wetter below: upward


# --- Infiltration -----------------------------------------------------

HORTON: dict[str, Input] = {
    "f_0": (5, "cm/h"),
    "f_c": (1, "cm/h"),
    "k": (2, "1/h"),
}


@pytest.mark.parametrize(
    ("time", "rate", "depth"),
    [(0.5, 2.47, 1.76), (1, 1.54, 2.72), (1.5, 1.199, 3.40), (2, 1.07, 3.96)],
)
def test_horton_against_a_published_exercise(
    time: float, rate: float, depth: float
) -> None:
    # Answers to an exercise of Chow, Maidment and Mays (table 4.2.3),
    # University of Texas; the depths are truncated.
    t = (time, "h")
    assert value("horton_infiltration_capacity", "cm/h", t=t, **HORTON) == (
        pytest.approx(rate, abs=0.005)
    )
    assert value("horton_cumulative_infiltration", "cm", t=t, **HORTON) == (
        pytest.approx(depth, abs=0.01)
    )


@pytest.mark.parametrize(
    ("depth", "rate"),
    [(0.3, 5.504), (0.7, 4.859), (1.2, 4.083), (1.8, 3.214), (2.5, 2.327)],
)
def test_the_rate_of_horton_from_the_depth_infiltrated(
    depth: float, rate: float
) -> None:
    # Tarboton (2003), example 2: the time is eliminated between the two.
    soil: dict[str, Input] = {
        "f_0": (6, "cm/h"),
        "f_c": (1, "cm/h"),
        "k": (2, "1/h"),
    }
    low, high = 0.0, 5.0
    for _ in range(60):
        middle = (low + high) / 2
        t = (middle, "h")
        if value("horton_cumulative_infiltration", "cm", t=t, **soil) < depth:
            low = middle
        else:
            high = middle
    found = value("horton_infiltration_capacity", "cm/h", t=(low, "h"), **soil)
    assert found == pytest.approx(rate, abs=0.001)


GREEN_AMPT: dict[str, Input] = {
    "K_s": (1.09, "cm/h"),
    "h_f": (27.2, "cm"),
    "dtheta": (0.1, "1"),
}


@pytest.mark.parametrize(
    ("time", "depth", "rate"),
    [(0.5, 2.10, 2.51), (1, 3.21, 2.01), (2, 5.03, 1.68), (3, 6.63, 1.54)],
)
def test_green_and_ampt_against_a_published_exercise(
    time: float, depth: float, rate: float
) -> None:
    # Answers to an exercise of Chow, Maidment and Mays (table 4.3.2),
    # University of Texas.
    found = value(
        "green_ampt_cumulative_infiltration", "cm", t=(time, "h"), **GREEN_AMPT
    )
    assert found == pytest.approx(depth, abs=0.006)
    assert value(
        "green_ampt_infiltration_capacity", "cm/h", F=(found, "cm"), **GREEN_AMPT
    ) == pytest.approx(rate, abs=0.011)


@pytest.mark.parametrize(
    ("rain", "conductivity", "suction", "deficit", "depth", "time"),
    [
        # EPA/600/R-97/128b, appendix B5.
        (3.5, 2.59, 61.064, 0.1, 17.380, 4.966),
        # University of Iowa, example 14.
        (2, 0.65, 16.68, 0.340, 2.732, 1.366),
        # Tarboton (2003), example 1.
        (2.4, 1.09, 21.4, 0.1, 1.781, 0.742),
    ],
)
def test_the_ponding_of_published_examples(
    rain: float,
    conductivity: float,
    suction: float,
    deficit: float,
    depth: float,
    time: float,
) -> None:
    w = (rain, "cm/h")
    found = value(
        "green_ampt_infiltration_at_ponding",
        "cm",
        w=w,
        K_s=(conductivity, "cm/h"),
        h_f=(suction, "cm"),
        dtheta=(deficit, "1"),
    )
    assert found == pytest.approx(depth, rel=1e-3)
    assert value("time_to_ponding", "h", F_p=(found, "cm"), w=w) == (
        pytest.approx(time, rel=1e-3)
    )


@pytest.mark.parametrize("rain", [0.5, 0.65])
def test_a_rain_weaker_than_the_conductivity_never_ponds(rain: float) -> None:
    assert math.isnan(
        value(
            "green_ampt_infiltration_at_ponding",
            "cm",
            w=(rain, "cm/h"),
            K_s=(0.65, "cm/h"),
            h_f=(16.68, "cm"),
            dtheta=(0.340, "1"),
        )
    )


TARBOTON: dict[str, Input] = {
    "K_s": (1.09, "cm/h"),
    "h_f": (21.4, "cm"),
    "dtheta": (0.1, "1"),
}


@pytest.mark.parametrize(("time", "depth"), [(0.0079, 1.79995), (0.2579, 2.354)])
def test_the_infiltration_after_ponding_of_tarboton(time: float, depth: float) -> None:
    # Example 1, pages 5:25 and 5:26: ponding 0.992 h after the start.
    found = value(
        "green_ampt_infiltration_under_ponding",
        "cm",
        t=(time, "h"),
        F_s=(1.781, "cm"),
        **TARBOTON,
    )
    assert found == pytest.approx(depth, abs=2e-4)


def test_nothing_more_has_infiltrated_when_ponding_begins() -> None:
    assert value(
        "green_ampt_infiltration_under_ponding",
        "cm",
        t=(0, "h"),
        F_s=(1.781, "cm"),
        **TARBOTON,
    ) == pytest.approx(1.781)


def test_the_two_depths_of_green_and_ampt_agree() -> None:
    # Split at any depth, the infiltration is that counted from the start.
    first = value(
        "green_ampt_cumulative_infiltration", "cm", t=(0.7, "h"), **GREEN_AMPT
    )
    assert value(
        "green_ampt_infiltration_under_ponding",
        "cm",
        t=(1.3, "h"),
        F_s=(first, "cm"),
        **GREEN_AMPT,
    ) == pytest.approx(
        value("green_ampt_cumulative_infiltration", "cm", t=(2, "h"), **GREEN_AMPT)
    )


def test_the_first_instant_of_green_and_ampt_has_no_value() -> None:
    # The root is double at t = 0.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RootWarning)
        found = value(
            "green_ampt_cumulative_infiltration", "cm", t=(0, "h"), **GREEN_AMPT
        )
    assert math.isnan(found)


def test_the_system_of_a_constant_rain() -> None:
    quantities: dict[str, Any] = {
        name: Q_(x, unit)
        for name, (x, unit) in {**TARBOTON, "w": (2.4, "cm/h")}.items()
    }
    system = CATALOG.systems["green_ampt_constant_rain"]
    solution = system.evaluate(t=Q_(0.25, "h"), **quantities)
    assert solution.status == CONVERGED
    depth = solution.values["F"].to("cm").magnitude
    ponding = solution.values["F_p"].to("cm").magnitude
    rate = solution.values["f"].to("cm/h").magnitude
    assert solution.values["t_p"].to("h").magnitude == pytest.approx(0.742, abs=1e-3)
    # Less than the rain, more than the final rate would give.
    assert 2.4 * 0.25 > depth - ponding > rate * 0.25
    assert 2.4 > rate > 1.09


PHILIP: dict[str, Input] = {"S": (1, "1"), "K_p": (7.623, "cm/h")}


@pytest.mark.parametrize(
    ("time", "rate"), [(1, 8.123), (2, 7.977), (5, 7.847), (10, 7.781), (24, 7.725)]
)
def test_the_rate_of_philip_against_the_epa(time: float, rate: float) -> None:
    # EPA/600/R-97/128b, appendix B2.
    assert value(
        "philip_infiltration_capacity", "cm/h", t=(time, "h"), **PHILIP
    ) == pytest.approx(rate, abs=6e-4)


@pytest.mark.parametrize(
    ("time", "depth"), [(1, 8.623), (2, 16.66), (3, 24.601), (5, 40.351)]
)
def test_the_depth_of_philip_against_the_epa(time: float, depth: float) -> None:
    assert value(
        "philip_cumulative_infiltration", "cm", t=(time, "h"), **PHILIP
    ) == pytest.approx(depth, abs=6e-4)


@pytest.mark.parametrize(("depth", "rate"), [(0.3, 17.29), (2.5, 2.765)])
def test_the_rate_of_philip_from_the_depth_infiltrated(
    depth: float, rate: float
) -> None:
    # Tarboton (2003), example 3: the sorptivity, 3.14 cm/h^0.5 once
    # rounded, by equation 61 for a sandy loam; K_p = 0.545 cm/h.
    sorptivity, conductivity = math.sqrt(2 * 1.09 * 11.01 * 0.412), 0.545
    root = (math.sqrt(sorptivity**2 + 4 * conductivity * depth) - sorptivity) / (
        2 * conductivity
    )
    assert value(
        "philip_infiltration_capacity",
        "cm/h",
        t=(root**2, "h"),
        S=(sorptivity, "1"),
        K_p=(conductivity, "cm/h"),
    ) == pytest.approx(rate, rel=1e-3)


# --- Schemes of the IFS -----------------------------------------------


@pytest.mark.parametrize(
    ("deviation", "shape"),
    [(0, 0.01), (100, 0.01), (500, 4 / 15), (1200, 0.5), (3000, 0.5)],
)
def test_the_shape_parameter_stays_within_its_limits(
    deviation: float, shape: float
) -> None:
    assert value(
        "ecmwf_cy50r1_infiltration_shape_parameter", "1", sigma_or=(deviation, "m")
    ) == pytest.approx(shape)


def by_integration(water: float, full: float, shape: float, rain: float) -> float:
    """Runoff of a grid box whose points take in from 0 to i_m of water.

    The part of the box whose capacity is at most i is
    1 - (1 - i/i_m)^b; the rain fills the points one after the other.
    """
    largest = full * (1 + shape)
    level = largest * (1 - (1 - water / full) ** (1 / (1 + shape)))
    steps = 20_000
    width = rain / steps
    total = math.fsum(
        1 - max(0.0, 1 - (level + (i + 0.5) * width) / largest) ** shape
        for i in range(steps)
    )
    return width * total


@pytest.mark.parametrize(
    ("water", "shape", "rain", "runoff"),
    [
        (100, 0.2, 10, 1.79329496),
        (100, 0.2, 60, 15.85083073),
        (50, 0.05, 30, 0.80115353),
        (150, 0.2, 10, 10),
    ],
)
def test_the_runoff_is_the_integral_of_the_saturated_fraction(
    water: float, shape: float, rain: float, runoff: float
) -> None:
    found = value(
        "ecmwf_cy50r1_surface_runoff",
        "mm",
        P=(rain, "mm"),
        W=(water, "mm"),
        W_s=(150, "mm"),
        b=(shape, "1"),
    )
    assert found == pytest.approx(runoff, rel=1e-7)
    assert found == pytest.approx(by_integration(water, 150, shape, rain), rel=1e-4)


def test_the_first_drops_run_off_from_the_saturated_fraction() -> None:
    soil: dict[str, Input] = {
        "W": (100, "mm"),
        "W_s": (150, "mm"),
        "b": (0.2, "1"),
    }
    fraction = value("ecmwf_cy50r1_saturated_fraction", "1", **soil)
    assert fraction == pytest.approx(0.16731682, rel=1e-7)
    drop = value("ecmwf_cy50r1_surface_runoff", "mm", P=(1e-3, "mm"), **soil)
    assert drop / 1e-3 == pytest.approx(fraction, rel=1e-4)


def test_the_largest_infiltration_is_the_flux_below_a_saturated_surface() -> None:
    loam: dict[str, Input] = {
        "theta_s": (0.472, "1"),
        "K_s": (0.57e-6, "m/s"),
        "h_s": (0.338, "m"),
        "b": (6.04, "1"),
    }
    water: dict[str, Input] = {"rho_w": (1000, "kg/m**3")}
    diffusivity = value(
        "clapp_hornberger1978_diffusivity", "m**2/s", theta=(0.472, "1"), **loam
    )
    assert value(
        "ecmwf_cy50r1_maximum_infiltration",
        "kg/m**2/s",
        theta_1=(0.323, "1"),
        z_1=(0.07, "m"),
        **water,
        **loam,
    ) == pytest.approx(
        value(
            "ecmwf_cy50r1_soil_water_flux",
            "kg/m**2/s",
            K=loam["K_s"],
            D=(diffusivity, "m**2/s"),
            dtheta_dz=((0.323 - 0.472) / 0.035, "1/m"),
            **water,
        )
    )


# --- Kinds and family -------------------------------------------------


def test_the_kinds_of_the_soil_keep_look_alikes_apart() -> None:
    assert feeds("SaturatedHydraulicConductivity", "HydraulicConductivity")
    assert not feeds("HydraulicConductivity", "SaturatedHydraulicConductivity")
    assert not feeds("InfiltrationCapacityShapeParameter", "ClappHornbergerExponent")
    assert not feeds("SurfaceRunoffDepth", "DirectRunoffDepth")
    assert not feeds("AirEntrySuctionHead", "SoilSuctionHead")


def test_the_family_belongs_to_hydrology() -> None:
    assert "soil-water" in CATALOG.families["hydrology"].requires
