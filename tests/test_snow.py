# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the snow.

Expected values are printed by the sources or computed by independent
programs, named in each test.
"""

import math
from typing import Any

import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

Input = tuple[float, str]


def value(name: str, unit: str, /, **inputs: Input) -> float:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    return float(F[name].evaluate(**quantities).to(unit).magnitude)


# --- Rain or snow -----------------------------------------------------


@pytest.mark.parametrize(
    ("temperature", "snowfall"),
    [(-3, 10), (0, 10), (0.5, 7.5), (1.5, 2.5), (2, 0), (3, 0)],
)
def test_monthly_snowfall(temperature: float, snowfall: float) -> None:
    # Computed by xclim 1.0.2 (method "brown"), 10 mm between 0 and 2 degC.
    assert value(
        "usgs_monthly_snowfall",
        "mm",
        P=(10, "mm"),
        T=(temperature, "degC"),
        T_rain=(2, "degC"),
        T_snow=(0, "degC"),
    ) == pytest.approx(snowfall, abs=1e-9)


def test_monthly_snowfall_needs_its_thresholds_in_order() -> None:
    assert math.isnan(
        value(
            "usgs_monthly_snowfall",
            "mm",
            P=(10, "mm"),
            T=(1, "degC"),
            T_rain=(0, "degC"),
            T_snow=(2, "degC"),
        )
    )


@pytest.mark.parametrize(
    ("temperature", "humidity", "pressure", "alone", "with_pressure"),
    [
        (0, 90, 85, 0.874352, 0.895669),
        (1, 80, 100, 0.806901, 0.766741),
        (2, 60, 70, 0.860566, 0.922728),
    ],
)
def test_snow_probability(
    temperature: float,
    humidity: float,
    pressure: float,
    alone: float,
    with_pressure: float,
) -> None:
    # Computed by an independent program.
    air = {"T_a": (temperature, "degC"), "RH": (humidity, "percent")}
    assert value("jennings2019_snow_probability", "1", **air) == pytest.approx(
        alone, abs=1e-6
    )
    assert value(
        "jennings2019_snow_probability_with_pressure",
        "1",
        P_s=(pressure, "kPa"),
        **air,
    ) == pytest.approx(with_pressure, abs=1e-6)


# --- Density and water ------------------------------------------------


@pytest.mark.parametrize(
    ("temperature", "wind", "density"), [(-5, 4, 131), (0, 9, 187), (-15, 1, 50)]
)
def test_fresh_snow_density(temperature: float, wind: float, density: float) -> None:
    # Computed by hand; the last one, 45 kg/m3, is raised to the least density.
    assert value(
        "crocus_fresh_snow_density",
        "kg/m^3",
        T_a=(temperature, "degC"),
        U=(wind, "m/s"),
    ) == pytest.approx(density, rel=1e-9)


def test_snow_water_equivalent() -> None:
    # EM 1110-2-1406, p. 10-2: 45.7 cm of snow at 20 % hold 9.1 cm of water.
    assert value(
        "snow_water_equivalent", "cm", h=(45.7, "cm"), rho_s=(200, "kg/m^3")
    ) == pytest.approx(9.1, abs=0.05)


def test_snow_water_equivalent_from_the_depth() -> None:
    # The formula written again, for 1 m of snow.
    assert value(
        "hill2019_snow_water_equivalent_from_depth", "mm", h=(1, "m")
    ) == pytest.approx(0.146 * 1000**1.102, rel=1e-9)


def climate_equivalent(day: float) -> float:
    return value(
        "hill2019_snow_water_equivalent_from_climate",
        "mm",
        h=(1, "m"),
        P_w=(400, "mm"),
        TD=(20, "K"),
        D=(day, "1"),
    )


def test_snow_water_equivalent_from_the_climate() -> None:
    # Day 180 weighs both terms alike; the same depth gains water as time goes.
    h, p, t, d = 1000, 400, 20, 180
    accumulation = 0.0533 * h**0.9480 * p**0.1701 * t**-0.1314 * d**0.2922
    ablation = 0.0481 * h**1.0395 * p**0.1699 * t**-0.0461 * d**0.1804
    assert climate_equivalent(180) == pytest.approx(
        (accumulation + ablation) / 2, rel=1e-9
    )
    assert climate_equivalent(90) < climate_equivalent(180) < climate_equivalent(240)


# --- Melt -------------------------------------------------------------


@pytest.mark.parametrize(("temperature", "melt"), [(35, 0.18), (48, 0.96), (30, 0)])
def test_degree_day_snowmelt(temperature: float, melt: float) -> None:
    # National Engineering Handbook, part 630, chapter 11, example 11-1:
    # 0.06 in per degree Fahrenheit and day above 32 degF. Nothing melts below.
    assert value(
        "degree_day_snowmelt",
        "inch/day",
        C_m=(0.06, "inch/(delta_degF*day)"),
        T_a=(temperature, "degF"),
        T_b=(32, "degF"),
    ) == pytest.approx(melt, abs=1e-9)


@pytest.mark.parametrize(
    ("rain", "wind", "melt"), [(3, 15, 3.24), (0.5, 15, 2.92), (0.5, 3, 1.11)]
)
def test_rain_on_snow_melt(rain: float, wind: float, melt: float) -> None:
    # EM 1110-2-1406, table 5-4 (p. 5-14), at 50 degF: the table adds the
    # components, with 0.07 in a day for the sun and the ground, where the
    # equation has 0.09.
    assert value(
        "usace1998_rain_on_snow_melt_open",
        "inch/day",
        T_a=(50, "degF"),
        v=(wind, "mile/hour"),
        k=(1, "1"),
        P_r=(rain, "inch/day"),
    ) == pytest.approx(melt, rel=0.02)


def test_rain_on_snow_melt_of_the_example() -> None:
    # EM 1110-2-1406, p. 10-2: 8.1 cm in a day, at 12 degC rounded to
    # 54 degF.
    rain = (89, "mm/day")
    air = (12, "degC")
    in_the_open = value(
        "usace1998_rain_on_snow_melt_open",
        "cm/day",
        T_a=air,
        v=(24, "km/h"),
        k=(0.7, "1"),
        P_r=rain,
    )
    assert in_the_open == pytest.approx(8.1, rel=0.02)
    # Computed by hand: (3.38 + 0.0126 * 89) * 12 + 1.3.
    assert value(
        "usace1998_rain_on_snow_melt_forest", "mm/day", T_a=air, P_r=rain
    ) == pytest.approx(55.3168, rel=1e-6)


# --- Search -----------------------------------------------------------


def test_the_water_of_the_snow_is_found_by_its_kind_and_its_name() -> None:
    expected = {
        "snow_water_equivalent",
        "hill2019_snow_water_equivalent_from_depth",
        "hill2019_snow_water_equivalent_from_climate",
    }
    found = CATALOG.search(kind="SnowWaterEquivalent").formulations
    assert {f.key for f in found} == expected
    assert expected <= {f.key for f in CATALOG.search("SWE").formulations}


# --- Thermal conductivity ---------------------------------------------


def conductivity(name: str, density: float, **inputs: Input) -> float:
    key = f"{name}_snow_thermal_conductivity"
    return value(key, "W/(m*K)", rho=(density, "kg/m^3"), **inputs)


def test_the_conductivity_of_the_snow() -> None:
    # Zhaka et al. (2022), p. 689: 300 kg/m3 gives 0.23 W/(m K).
    assert conductivity("yen1981", 300) == pytest.approx(0.23, abs=0.001)
    # By hand from the equations of the sources.
    assert conductivity("sturm1997", 300) == pytest.approx(
        0.138 - 1.01 * 0.3 + 3.233 * 0.09
    )
    assert conductivity("sturm1997", 100) == pytest.approx(0.0464)
    assert conductivity("jordan1991", 300) == pytest.approx(0.3012, abs=1e-4)


def test_the_two_branches_of_sturm_nearly_meet() -> None:
    below, above = (conductivity("sturm1997", x) for x in (155.999, 156.001))
    assert above == pytest.approx(below, abs=0.001)


def test_the_air_and_the_ice_bound_the_conductivity_of_jordan() -> None:
    assert conductivity("jordan1991", 0) == pytest.approx(0.023)
    assert conductivity("jordan1991", 917) == pytest.approx(2.29, rel=0.01)


def test_the_vapour_carries_more_heat_in_warm_snow_and_thin_air() -> None:
    def snow(temperature: float, pressure: float) -> float:
        return conductivity("ecmwf_ifs", 300, T=(temperature, "K"), P=(pressure, "hPa"))

    solid = 2.5e-6 * 300**2 - 1.23e-4 * 300 + 0.024
    assert snow(263, 1000) == pytest.approx(0.2461, abs=1e-4)
    assert snow(273, 1000) > snow(263, 1000)
    assert snow(263, 700) - solid == pytest.approx((snow(263, 1000) - solid) / 0.7)
    assert snow(230, 1000) == pytest.approx(solid)
