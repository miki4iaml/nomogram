# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the evapotranspiration.

Expected values are printed by the sources or computed by independent
programs, named in each test.
"""

import math
from typing import Any

import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

Input = tuple[float, str]
RADIATION = "MJ/(m^2*day)"


def value(name: str, unit: str, /, **inputs: Input) -> float:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    return float(F[name].evaluate(**quantities).to(unit).magnitude)


# --- Air --------------------------------------------------------------


@pytest.mark.parametrize(
    ("elevation", "pressure"), [(100, 100.123508), (1800, 81.755796)]
)
def test_air_pressure(elevation: float, pressure: float) -> None:
    # Computed by pyet 1.5.0; FAO-56 Rev. 1, example 3.1, prints 81.8 kPa at
    # 1800 m.
    assert value("fao56_air_pressure", "kPa", z=(elevation, "m")) == pytest.approx(
        pressure, rel=1e-6
    )


@pytest.mark.parametrize(
    ("temperature", "vapour_pressure", "slope"),
    [(15, 1.705346, 0.109787), (25, 3.167778, 0.188682), (30.2, 4.291983, 0.245800)],
)
def test_saturation_vapour_pressure_and_its_slope(
    temperature: float, vapour_pressure: float, slope: float
) -> None:
    # Computed by an independent program.
    t = (temperature, "degC")
    assert value("fao56_saturation_vapour_pressure", "kPa", T=t) == pytest.approx(
        vapour_pressure, rel=1e-6
    )
    assert value(
        "fao56_saturation_vapour_pressure_slope", "kPa/K", T=t
    ) == pytest.approx(slope, rel=5e-6)


def test_mean_saturation_vapour_pressure() -> None:
    # FAO-56 Rev. 1, example 3.2: 2.39 kPa, and 2.30 at the mean temperature.
    mean = value(
        "fao56_mean_saturation_vapour_pressure",
        "kPa",
        T_max=(24.5, "degC"),
        T_min=(15, "degC"),
    )
    assert mean == pytest.approx(2.389998, rel=1e-6)
    at_mean = value("fao56_saturation_vapour_pressure", "kPa", T=(19.75, "degC"))
    assert at_mean == pytest.approx(2.30, abs=0.005)


def test_latent_heat_of_vaporization() -> None:
    # The source rounds the value near 20 degC to 2.45 MJ/kg.
    assert value(
        "fao56_latent_heat_of_vaporization", "MJ/kg", T=(20, "degC")
    ) == pytest.approx(2.45, abs=0.005)


def test_wind_speed_at_2m() -> None:
    # FAO-56 Rev. 1, example 3.13: 3.2 m/s at 10 m is 2.4 m/s at 2 m.
    assert value(
        "fao56_wind_speed_at_2m", "m/s", u_z=(3.2, "m/s"), z=(10, "m")
    ) == pytest.approx(2.393443, rel=1e-6)
    assert value(
        "fao56_wind_speed_at_2m", "m/s", u_z=(3.2, "m/s"), z=(2, "m")
    ) == pytest.approx(3.2, rel=1e-3)
    assert math.isnan(
        value("fao56_wind_speed_at_2m", "m/s", u_z=(3.2, "m/s"), z=(0.05, "m"))
    )


# --- One day, every formula -------------------------------------------

# 20 degC, wind 2 m/s, net radiation 13 and global radiation 20 MJ/(m2 d),
# relative humidity 60 %, 100 kPa.
E_S = 0.6108 * math.exp(17.27 * 20 / 257.3)
SLOPE = 4098 * E_S / 257.3**2
DAY: dict[str, Input] = {
    "R_n": (13, RADIATION),
    "G": (0, RADIATION),
    "R_s": (20, RADIATION),
    "T": (20, "degC"),
    "u_2": (2, "m/s"),
    "e_s": (E_S, "kPa"),
    "e_a": (0.6 * E_S, "kPa"),
    "Delta": (SLOPE, "kPa/K"),
    "P": (100, "kPa"),
    "RH": (60, "percent"),
}


def of_the_day(name: str, **changes: Input) -> float:
    names = {v.identifier for v in F[name].inputs}
    inputs = {k: v for k, v in (DAY | changes).items() if k in names}
    return value(name, "mm/day", **inputs)


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("fao56_reference_evapotranspiration", 4.483376),
        ("asce2005_tall_reference_evapotranspiration", 5.527541),
        ("penman1956_open_water_evaporation", 4.835572),
        ("penman1948_open_water_evaporation", 5.222176),
        ("priestley_taylor1972_potential_evapotranspiration", 4.581001),
        ("makkink_potential_evapotranspiration", 3.411979 - 0.12),
        ("turc1961_reference_evapotranspiration", 3.919314),
    ],
)
def test_the_same_day_by_every_formula(name: str, expected: float) -> None:
    # Computed by independent programs; the psychrometric constants of the
    # sources, 0.665e-3 P and 0.00163 P / 2.45, differ by 5e-4.
    assert of_the_day(name) == pytest.approx(expected, rel=3e-4)


def test_priestley_taylor_takes_the_ground_heat_from_the_radiation() -> None:
    # Priestley and Taylor (1972), equation 14: the factor multiplies R - G.
    name = "priestley_taylor1972_potential_evapotranspiration"
    with_ground = of_the_day(name, G=(2, RADIATION))
    assert with_ground == pytest.approx(of_the_day(name) * 11 / 13, rel=1e-12)


def test_the_dry_air_of_turc() -> None:
    assert of_the_day(
        "turc1961_reference_evapotranspiration", RH=(40, "percent")
    ) == pytest.approx(4.479216, rel=1e-6)
    just_below = of_the_day(
        "turc1961_reference_evapotranspiration", RH=(50 - 1e-9, "percent")
    )
    at_50 = of_the_day("turc1961_reference_evapotranspiration", RH=(50, "percent"))
    assert just_below == pytest.approx(at_50, rel=1e-9)


def test_turc_at_alice_springs() -> None:
    # McMahon et al. (2013), supplement, worked example 12 (p. S84), with the
    # humidity of its text, 48 %; its line S19.100 prints 36.5, which does not
    # give the result printed.
    assert value(
        "turc1961_reference_evapotranspiration",
        "mm/day",
        R_s=(17.1940, RADIATION),
        T=(11.5, "degC"),
        RH=(48, "percent"),
    ) == pytest.approx(2.6727, abs=5e-5)


def test_the_alternatives_are_found_together() -> None:
    found = {
        f.key for f in CATALOG.search(kind="PotentialEvapotranspiration").formulations
    }
    assert {
        "fao56_reference_evapotranspiration",
        "asce2005_tall_reference_evapotranspiration",
        "penman1956_open_water_evaporation",
        "priestley_taylor1972_potential_evapotranspiration",
    } <= found
    assert feeds("ReferenceEvapotranspiration", "PotentialEvapotranspiration")
    assert not feeds("TallReferenceEvapotranspiration", "ReferenceEvapotranspiration")


# --- Worked examples of the sources -----------------------------------


def test_reference_evapotranspiration_of_bangkok_in_april() -> None:
    # FAO-56 Rev. 1, example 4.1: 5.72 mm/d; 5.715 without the
    # rounding of the steps.
    solution = CATALOG.systems["fao56_daily_reference_evapotranspiration"].evaluate(
        T_max=Q_(34.8, "degC"),
        T_min=Q_(25.6, "degC"),
        T=Q_(30.2, "degC"),
        z=Q_(2, "m"),
        e_a=Q_(2.85, "kPa"),
        u_2=Q_(2, "m/s"),
        R_n=Q_(14.33, RADIATION),
        G=Q_(0.14, RADIATION),
    )
    result = float(solution.values["ET_o"].to("mm/day").magnitude)
    assert result == pytest.approx(5.72, abs=0.005)


# McMahon et al. (2013), supplement, worked examples: Alice Springs, 20 July
# 1980. The slope, the psychrometric constant and the vapour pressures are
# printed with three or four digits.
ALICE: dict[str, Input] = {
    "G": (0, RADIATION),
    "T": (11.5, "degC"),
    "u_2": (0.5903, "m/s"),
    "e_s": (1.5963, "kPa"),
    "e_a": (0.5614, "kPa"),
    "Delta": (0.0898, "kPa/K"),
    "P": (95.01027, "kPa"),
    "R_s": (17.1940, RADIATION),
}


@pytest.mark.parametrize(
    ("name", "net_radiation", "expected"),
    [
        ("penman1956_open_water_evaporation", 8.6401, 2.9797),
        ("fao56_reference_evapotranspiration", 6.0610, 2.0775),
        ("makkink_potential_evapotranspiration", 0, 2.3928),
        ("priestley_taylor1972_potential_evapotranspiration", 8.6401, 2.6083),
    ],
)
def test_alice_springs_in_july(
    name: str, net_radiation: float, expected: float
) -> None:
    assert of_the_day(
        name, **(ALICE | {"R_n": (net_radiation, RADIATION)})
    ) == pytest.approx(expected, rel=4e-4)


def test_hargreaves_samani() -> None:
    # Computed by pyet 1.5.0, whose latent heat depends on the temperature;
    # 0.13 % apart.
    assert value(
        "hargreaves_samani1985_reference_evapotranspiration",
        "mm/day",
        T_max=(26.6, "degC"),
        T_min=(14.8, "degC"),
        T_mean=(20.7, "degC"),
        R_a=(41.344994, RADIATION),
        k_Rs=(0.17, "1"),
    ) == pytest.approx(5.128726, rel=2e-3)


def test_hargreaves_samani_in_a_humid_climate() -> None:
    # FAO-56 Rev. 1, example 3.16 (p. 111): 4.44 mm/d with a coefficient of
    # 0.15.
    assert value(
        "hargreaves_samani1985_reference_evapotranspiration",
        "mm/day",
        T_max=(26.6, "degC"),
        T_min=(14.8, "degC"),
        T_mean=(20.7, "degC"),
        R_a=(40.6, RADIATION),
        k_Rs=(0.15, "1"),
    ) == pytest.approx(4.44, abs=0.005)


def test_hargreaves_samani_with_the_coefficient_of_samani() -> None:
    # McMahon et al. (2013), supplement, worked example 13.
    range_of_the_day: dict[str, Input] = {"T_max": (21, "degC"), "T_min": (2, "degC")}
    assert value(
        "samani2000_radiation_coefficient", "1", **range_of_the_day
    ) == pytest.approx(0.2475, abs=5e-5)
    assert value(
        "hargreaves_samani_reference_evapotranspiration_samani2000",
        "mm/day",
        T_mean=(11.5, "degC"),
        R_a=(23.6182, RADIATION),
        **range_of_the_day,
    ) == pytest.approx(4.1129, rel=3e-4)


@pytest.mark.parametrize(
    ("aridity", "expected"),
    [
        (0.1, 0.2073 - 0.0276 + 0.0448 - 0.054),
        (0.2, 0.2962 - 0.0588 + 0.0234 - 0.084),
        (0.5, 0.3396 - 0.0708 + 0.0250 - 0.120),
        (1.0, 0.3695 - 0.0792 + 0.0254 - 0.144),
    ],
)
def test_radiation_coefficient_by_aridity(aridity: float, expected: float) -> None:
    # Computed by hand from the printed numbers: 12 K, 2 m/s, 60 %.
    weather: dict[str, Input] = {
        "TD": (12, "delta_degC"),
        "u_2": (2, "m/s"),
        "RH": (60, "percent"),
    }
    assert value(
        "fao56_rev1_radiation_coefficient_by_aridity",
        "1",
        AI=(aridity, "1"),
        **weather,
    ) == pytest.approx(expected, rel=1e-9)
    # The general equation gives the same order.
    assert value("fao56_rev1_radiation_coefficient", "1", **weather) == pytest.approx(
        0.3023 - 0.0588 + 0.0302 - 0.102, rel=1e-9
    )


# --- Months -----------------------------------------------------------

ALICE_MONTHS = (
    *(29.11, 28.32, 25.18, 20.85, 15.70, 12.43),
    *(11.90, 14.56, 19.86, 23.22, 26.40, 28.07),
)
LLEIDA_MONTHS = (
    *(5.2, 7.1, 11.6, 14.3, 18.3, 22.1),
    *(24.95, 24.6, 21.5, 15.5, 9.45, 5.7),
)


def heat_index(months: tuple[float, ...]) -> float:
    inputs: dict[str, Input] = {
        f"T_{i}": (t, "degC") for i, t in enumerate(months, start=1)
    }
    return value("thornthwaite1948_heat_index", "1", **inputs)


def test_thornthwaite_at_alice_springs() -> None:
    # McMahon et al. (2013), supplement, worked example 16.
    index = heat_index(ALICE_MONTHS)
    assert index == pytest.approx(111.1827, rel=2e-4)
    assert value("thornthwaite1948_exponent", "1", I=(111.1827, "1")) == pytest.approx(
        2.4594, abs=5e-5
    )
    assert value(
        "thornthwaite1948_monthly_evapotranspiration",
        "mm",
        T=(11.90, "degC"),
        h=(10.68, "hour"),
        d=(31, "day"),
        I=(111.1827, "1"),
    ) == pytest.approx(17.391, rel=2e-4)


def test_thornthwaite_at_lleida() -> None:
    # FAO-56 Rev. 1, example 2.1: 68.89, 1.58 and 725.26 mm a year, without
    # the length of the days and of the months. The source rounds its
    # steps.
    index = heat_index(LLEIDA_MONTHS)
    assert index == pytest.approx(68.89, rel=3e-4)
    year = math.fsum(
        value(
            "thornthwaite1948_monthly_evapotranspiration",
            "mm",
            T=(t, "degC"),
            h=(12, "hour"),
            d=(30, "day"),
            I=(index, "1"),
        )
        for t in LLEIDA_MONTHS
    )
    assert year == pytest.approx(725.26, rel=3e-4)


def test_a_month_below_freezing_has_no_heat_index() -> None:
    assert math.isnan(heat_index((-1.0, *LLEIDA_MONTHS[1:])))


def test_hamon() -> None:
    # Computed by an independent program: 4.101702 mm a day.
    assert value(
        "hamon1961_monthly_evapotranspiration",
        "mm",
        T=(20.7, "degC"),
        h=(15.384229, "hour"),
        d=(31, "day"),
    ) == pytest.approx(127.1528, rel=1e-6)


# --- A catchment over many years --------------------------------------


@pytest.mark.parametrize(
    ("name", "parameter", "expected"),
    [
        ("schreiber1904", {}, (0.393469, 0.632121, 0.864665)),
        ("oldekop1911", {}, (0.482014, 0.761594, 0.924234)),
        ("budyko1974", {}, (0.435497, 0.693844, 0.893953)),
        ("turc_mezentsev", {"n": (2, "1")}, (0.447214, 0.707107, 0.894427)),
        ("tixeront_fu", {"m": (2.6, "1")}, (0.439523, 0.694488, 0.879047)),
        ("zhang2001", {"w": (2, "1")}, (0.5, 0.75, 0.909091)),
    ],
)
def test_mean_annual_evapotranspiration(
    name: str, parameter: dict[str, Input], expected: tuple[float, float, float]
) -> None:
    # Computed by independent programs, for 1000 mm of precipitation a year
    # and a potential evapotranspiration of half, once and twice as much.
    for potential, ratio in zip((500, 1000, 2000), expected, strict=True):
        assert value(
            f"{name}_mean_annual_evapotranspiration",
            "mm/year",
            P=(1000, "mm/year"),
            E_0=(potential, "mm/year"),
            **parameter,
        ) == pytest.approx(1000 * ratio, rel=2e-6)


@pytest.mark.parametrize("n", [1, 1.5, 2, 3])
@pytest.mark.parametrize("potential", [300, 700, 1000, 1500, 3000])
def test_turc_mezentsev_and_tixeront_fu_are_close(n: float, potential: float) -> None:
    # Andréassian and Sari (2019), p. 2341: at most 2.5 % of the
    # precipitation for m = n + 0.72.
    water: dict[str, Input] = {
        "P": (1000, "mm/year"),
        "E_0": (potential, "mm/year"),
    }
    turc = value(
        "turc_mezentsev_mean_annual_evapotranspiration", "mm/year", n=(n, "1"), **water
    )
    fu = value(
        "tixeront_fu_mean_annual_evapotranspiration",
        "mm/year",
        m=(n + 0.72, "1"),
        **water,
    )
    assert abs(turc - fu) <= 0.025 * 1000
    assert max(turc, fu) <= min(1000, potential)


@pytest.mark.parametrize(
    ("name", "parameter"),
    [
        ("schreiber1904", {}),
        ("oldekop1911", {}),
        ("budyko1974", {}),
        ("turc_mezentsev", {"n": (2, "1")}),
        ("tixeront_fu", {"m": (2.6, "1")}),
        ("zhang2001", {"w": (1, "1")}),
    ],
)
@pytest.mark.parametrize("potential", [50, 250, 1000, 4000, 100_000])
def test_mean_annual_evapotranspiration_stays_below_its_limits(
    name: str, parameter: dict[str, Input], potential: float
) -> None:
    evapotranspiration = value(
        f"{name}_mean_annual_evapotranspiration",
        "mm/year",
        P=(1000, "mm/year"),
        E_0=(potential, "mm/year"),
        **parameter,
    )
    assert 0 < evapotranspiration <= min(1000, potential) * (1 + 1e-9)


def test_zhang_exceeds_the_potential_evapotranspiration_in_a_wet_climate() -> None:
    # A property of the formula, told by its note: 1.5 / 5.5 of the rain.
    assert value(
        "zhang2001_mean_annual_evapotranspiration",
        "mm/year",
        P=(1000, "mm/year"),
        E_0=(250, "mm/year"),
        w=(2, "1"),
    ) == pytest.approx(1000 * 1.5 / 5.5, rel=1e-9)


def test_mean_annual_runoff() -> None:
    assert value(
        "mean_annual_runoff", "mm/year", P=(900, "mm/year"), E=(550, "mm/year")
    ) == pytest.approx(350)
    assert math.isnan(
        value("mean_annual_runoff", "mm/year", P=(500, "mm/year"), E=(550, "mm/year"))
    )


def test_aridity_index_of_lleida() -> None:
    # FAO-56 Rev. 1, example 2.1: 380 mm of rain over 725.26 mm.
    assert value(
        "unep_aridity_index", "1", P=(380, "mm/year"), E_0=(725.26, "mm/year")
    ) == pytest.approx(0.52, abs=0.005)
