# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the resistances of a land surface.

Expected values are those of the boxes and examples of FAO-56 Rev. 1
(Pereira et al. 2025) and of the texts cited, or computed here apart from
the catalogue, as said in each test.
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


def one(x: float) -> Input:
    return (x, "1")


def test_resistances_of_the_reference_grass() -> None:
    # Boxes 2.1 and 2.2: 208 / u_2 and 70 s/m, for a grass of 0.12 m.
    h, wind = 0.12, 2.5
    assert value(
        "fao56_aerodynamic_resistance",
        "s/m",
        z_m=(2, "m"),
        z_h=(2, "m"),
        d=(2 / 3 * h, "m"),
        z_0m=(0.123 * h, "m"),
        z_0h=(0.0123 * h, "m"),
        u_z=(wind, "m/s"),
    ) == pytest.approx(208 / wind, rel=0.003)
    for leaf, grass in ((100, 70), (70, 50)):
        assert value(
            "fao56_surface_resistance",
            "s/m",
            r_l=(leaf, "s/m"),
            LAI_active=one(0.5 * 24 * h),
        ) == pytest.approx(grass, abs=1.5)


def test_psychrometric_constant_at_an_elevation() -> None:
    # Example 3.1: 81.8 kPa at 1800 m, and 0.054 kPa/K.
    heat: dict[str, Input] = {"c_p": (1.013e-3, "MJ/kg/K"), "lam": (2.45, "MJ/kg")}
    high = value("psychrometric_constant", "kPa/K", P=(81.8, "kPa"), **heat)
    assert high == pytest.approx(0.054, abs=5e-4)
    assert high / 81.8 == pytest.approx(0.665e-3, rel=1e-3)


@pytest.mark.parametrize(
    ("net", "soil", "t", "wind", "e_s", "e_a", "slope", "expected"),
    [
        (1.749, 0.175, 38, 3.3, 6.625, 3.445, 0.358, 0.656),
        (-0.100, -0.050, 28, 1.9, 3.780, 3.402, 0.220, 0.004),
    ],
)
def test_hourly_evapotranspiration(
    net: float,
    soil: float,
    t: float,
    wind: float,
    e_s: float,
    e_a: float,
    slope: float,
    expected: float,
) -> None:
    # Example 4.3, N'Diaye in Senegal, an hour of the day and one of the night.
    assert value(
        "fao56_hourly_reference_evapotranspiration",
        "mm/h",
        R_n=(net, "MJ/m**2/h"),
        G=(soil, "MJ/m**2/h"),
        T=(t, "degC"),
        u_2=(wind, "m/s"),
        e_s=(e_s, "kPa"),
        e_a=(e_a, "kPa"),
        Delta=(slope, "kPa/K"),
        gamma=(0.0673, "kPa/K"),
    ) == pytest.approx(expected, abs=1e-3)


def test_hourly_evapotranspiration_of_a_windy_night() -> None:
    # By hand, with a surface resistance of 200 s/m; the coefficient of the
    # day, 0.24, would give twice as much.
    wind, slope, gamma = 6.0, 0.12, 0.067
    air = gamma * 37 / 288 * wind * 1.0
    expected = (0.408 * slope * -0.15 + air) / (slope + gamma * (1 + 0.96 * wind))
    assert value(
        "fao56_hourly_reference_evapotranspiration",
        "mm/h",
        R_n=(-0.2, "MJ/m**2/h"),
        G=(-0.05, "MJ/m**2/h"),
        T=(15, "degC"),
        u_2=(wind, "m/s"),
        e_s=(1.7, "kPa"),
        e_a=(0.7, "kPa"),
        Delta=(slope, "kPa/K"),
        gamma=(gamma, "kPa/K"),
    ) == pytest.approx(expected, rel=1e-4)


def test_aerodynamic_resistance_with_two_heights() -> None:
    # By hand: the wind at 10 m goes with the roughness for momentum.
    wind = math.log((10 - 0.4) / 0.07) * math.log((2 - 0.4) / 0.007)
    assert value(
        "fao56_aerodynamic_resistance",
        "s/m",
        z_m=(10, "m"),
        z_h=(2, "m"),
        d=(0.4, "m"),
        z_0m=(0.07, "m"),
        z_0h=(0.007, "m"),
        u_z=(4, "m/s"),
    ) == pytest.approx(wind / 0.41**2 / 4)


AIR: dict[str, Input] = {
    "R_n": (400, "W/m**2"),
    "G": (40, "W/m**2"),
    "rho_a": (1.18, "kg/m**3"),
    "c_p": (1013, "J/kg/K"),
    "e_s": (2.8, "kPa"),
    "e_a": (1.5, "kPa"),
    "Delta": (0.17, "kPa/K"),
    "gamma": (0.066, "kPa/K"),
}


def test_penman_monteith_closes_the_energy_balance() -> None:
    # Independent of the equation: a surface at T_s, its saturation vapour
    # pressure on the tangent of the curve, gives the two fluxes; their sum
    # is the energy available for the T_s found by bisection.
    r_a, r_s = 80.0, 70.0
    store = 1.18 * 1013

    def fluxes(excess: float) -> tuple[float, float]:
        vapour = store / 0.066 * (2.8 + 0.17 * excess - 1.5) / (r_a + r_s)
        return store * excess / r_a, vapour

    low, high = -30.0, 30.0
    for _ in range(80):
        middle = (low + high) / 2
        low, high = (middle, high) if sum(fluxes(middle)) < 360 else (low, middle)
    latent = value(
        "penman_monteith_latent_heat_flux",
        "W/m**2",
        r_a=(r_a, "s/m"),
        r_s=(r_s, "s/m"),
        **AIR,
    )
    assert latent == pytest.approx(fluxes(low)[1], rel=1e-9)


def test_penman_monteith_gives_the_reference_evapotranspiration() -> None:
    # Box 2.3: the daily equation is this one with the resistances of the
    # grass, the ideal gas law and 1.01 (T + 273) for the virtual temperature.
    wind, pressure, t = 2.0, 100.0, 20.0
    gamma = 0.665e-3 * pressure
    shared: dict[str, Input] = {
        "e_s": (2.4, "kPa"),
        "e_a": (1.4, "kPa"),
        "Delta": (0.145, "kPa/K"),
    }
    general = value(
        "penman_monteith_latent_heat_flux",
        "MJ/m**2/day",
        R_n=(13, "MJ/m**2/day"),
        G=(0, "MJ/m**2/day"),
        rho_a=(pressure / (1.01 * (t + 273) * 0.287), "kg/m**3"),
        c_p=(1013, "J/kg/K"),
        gamma=(gamma, "kPa/K"),
        r_a=(208 / wind, "s/m"),
        r_s=(70, "s/m"),
        **shared,
    )
    daily = value(
        "fao56_reference_evapotranspiration",
        "mm/day",
        R_n=(13, "MJ/m**2/day"),
        G=(0, "MJ/m**2/day"),
        T=(t, "degC"),
        u_2=(wind, "m/s"),
        P=(pressure, "kPa"),
        **shared,
    )
    assert general / 2.45 == pytest.approx(daily, rel=0.005)


def test_evaporation_of_a_wet_surface_is_the_bulk_flux() -> None:
    wind, coefficient = 6.0, 1.3e-3
    r_a = value(
        "aerodynamic_resistance_from_transfer_coefficient",
        "s/m",
        C_H=one(coefficient),
        U=(wind, "m/s"),
    )
    air: dict[str, Input] = {"rho_a": (1.2, "kg/m**3"), "q_a": (8, "g/kg")}
    bulk = value(
        "ecmwf_ifs_moisture_flux",
        "kg/m**2/s",
        rho=(1.2, "kg/m**3"),
        C_Q=one(coefficient),
        U_n=(wind, "m/s"),
        q_n=(8, "g/kg"),
        q_surf=(14, "g/kg"),
    )

    def flux(r_s: float) -> float:
        return value(
            "evaporation_through_resistances",
            "kg/m**2/s",
            r_a=(r_a, "s/m"),
            r_s=(r_s, "s/m"),
            q_sat=(14, "g/kg"),
            **air,
        )

    assert flux(0) == pytest.approx(bulk, rel=1e-12)
    assert flux(0) < 0
    # A surface as resistant as the air halves the evaporation.
    assert flux(r_a) == pytest.approx(bulk / 2, rel=1e-12)


def test_canopy_resistance_of_the_ifs() -> None:
    # Crops (table 8.1: 125 s/m), a leaf area index of 3, 400 W/m2, a soil
    # halfway between the wilting point and the field capacity: by hand,
    # 125 / 3 / (1.65 / 2.106) / 0.75.
    light = value("ecmwf_ifs_light_stress", "1", R_s=(400, "W/m**2"))
    soil = value(
        "ecmwf_ifs_soil_water_stress",
        "1",
        theta=one(0.25),
        theta_wp=one(0.15),
        theta_fc=one(0.35),
    )
    assert soil == pytest.approx(0.75)
    assert value(
        "ecmwf_ifs_canopy_resistance",
        "s/m",
        r_smin=(125, "s/m"),
        LAI=one(3),
        F_R=one(light),
        F_w=one(soil),
        F_D=one(1),
    ) == pytest.approx(70.91, abs=0.01)


def test_light_stress_is_continuous_and_reaches_one() -> None:
    def factor(r: float) -> float:
        return value("ecmwf_ifs_light_stress", "1", R_s=(r, "W/m**2"))

    assert factor(0) == pytest.approx(0.05 / 0.81)
    assert factor(999.999) == pytest.approx(1, abs=1e-6)
    assert factor(1200) == 1


@pytest.mark.parametrize("name", ["ecmwf_ifs_soil_water", "isba_soil_water"])
def test_soil_water_stress_at_its_limits(name: str) -> None:
    limit = "theta_fc" if name.startswith("ecmwf") else "theta_sat"
    top = 0.36 if limit == "theta_fc" else 0.48

    def factor(theta: float) -> float:
        soil = {"theta": one(theta), "theta_wp": one(0.16), limit: one(top)}
        return value(f"{name}_stress", "1", **soil)

    assert factor(0.10) == 0
    assert factor(0.16) == 0
    assert factor(0.36) == pytest.approx(1)
    assert factor(0.40) == 1
    assert factor(0.26) == pytest.approx(0.75 if limit == "theta_fc" else 0.5)


def test_isba_resistance_and_its_factors() -> None:
    # By hand, from equations 33 to 37 of Noilhan and Planton (1989).
    f = 0.55 * 600 / 100 * 2 / 2
    light = value(
        "isba_light_stress",
        "1",
        R_s=(600, "W/m**2"),
        R_GL=(100, "W/m**2"),
        LAI=one(2),
        r_smin=(40, "s/m"),
    )
    assert 1 / light == pytest.approx((1 + f) / (f + 40 / 5000))
    dry = value("isba_air_dryness_stress", "1", e_s=(30, "hPa"), e_a=(18, "hPa"))
    assert dry == pytest.approx(0.7)
    warm = value("isba_temperature_stress", "1", T_a=(288, "K"))
    assert warm == pytest.approx(0.84, abs=2e-4)
    assert value(
        "isba_surface_resistance",
        "s/m",
        r_smin=(40, "s/m"),
        LAI=one(2),
        F_R=one(light),
        F_w=one(0.5),
        F_D=one(dry),
        F_T=one(warm),
    ) == pytest.approx(20 / light / 0.5 / 0.7 / warm)


def test_trees_close_their_stomata_in_a_dry_air() -> None:
    factor = value("ecmwf_ifs_air_dryness_stress", "1", e_s=(3, "kPa"), e_a=(1, "kPa"))
    assert factor == pytest.approx(math.exp(-0.6))


def test_resistance_of_a_bare_soil() -> None:
    lowest = value(
        "ecmwf_ifs_end_of_soil_evaporation",
        "1",
        veg=one(0.25),
        theta_wp=one(0.15),
        theta_r=one(0.03),
    )
    assert lowest == pytest.approx(0.06)
    for water, expected in ((0.36, 50), (0.21, 100), (0.09, 500)):
        assert value(
            "ecmwf_ifs_bare_soil_resistance",
            "s/m",
            theta_1=one(water),
            theta_min=one(lowest),
            theta_fc=one(0.36),
        ) == pytest.approx(expected)
    for water, expected in ((0.0, 3663), (0.45, 52)):
        assert value(
            "sellers1992_soil_resistance",
            "s/m",
            theta_1=one(water),
            theta_sat=one(0.45),
        ) == pytest.approx(expected, abs=0.5)


def test_resistance_of_a_dry_layer() -> None:
    # By hand, equations 5 to 9 of Martí et al. (2026); the water content of
    # the air-dry soil from the retention curve, for a suction of 10 km.
    sat, entry, b = 0.45, 0.3, 5.0
    air = sat * (entry / 1e4) ** (1 / b)
    assert value(
        "clapp_hornberger1978_suction",
        "m",
        theta=one(air),
        theta_s=one(sat),
        h_s=(entry, "m"),
        b=one(b),
    ) == pytest.approx(1e4)

    def layer(water: float) -> float:
        return value(
            "marti2026_dry_layer_thickness",
            "mm",
            theta_1=one(water),
            theta_sat=one(sat),
            theta_air=one(air),
        )

    assert layer(air) == pytest.approx(15)
    assert layer(0.36) == pytest.approx(0, abs=1e-9)
    assert layer(0.42) == 0
    halfway = (0.36 + air) / 2
    assert layer(halfway) == pytest.approx(7.5)
    diffusivity = value(
        "marti2026_water_vapour_diffusivity",
        "m**2/s",
        p=(900, "hPa"),
        T=(303.15, "K"),
    )
    assert diffusivity == pytest.approx(2.17e-5 / 0.9 * (303.15 / 273.15) ** 1.88)
    tortuosity = value(
        "marti2026_vapour_tortuosity",
        "1",
        theta_sat=one(sat),
        theta_air=one(air),
        b=one(b),
    )
    filled = sat - air
    assert tortuosity == pytest.approx(filled**2 * (filled / sat) ** 0.6)
    assert value(
        "dry_soil_layer_resistance",
        "s/m",
        d_dry=(7.5, "mm"),
        D_v=(diffusivity, "m**2/s"),
        tau_v=one(tortuosity),
    ) == pytest.approx(0.0075 / diffusivity / tortuosity)


def test_water_held_by_the_leaves() -> None:
    both = value(
        "ecmwf_ifs_interception_capacity",
        "mm",
        c_H=one(0.3),
        c_L=one(0.5),
        LAI_H=one(5),
        LAI_L=one(2),
    )
    assert both == pytest.approx(0.2 * (0.2 + 1.5 + 1.0))
    leaves = value("isba_interception_capacity", "mm", veg=one(0.5), LAI=one(3))
    assert leaves == pytest.approx(0.3)


def test_the_bowen_ratio_is_that_of_the_two_fluxes() -> None:
    def ratio(surface: float, vapour: float) -> float:
        return value(
            "bowen_ratio_of_wet_surface",
            "",
            gamma=(0.067, "kPa/K"),
            T_s=(surface, "degC"),
            T_a=(20.0, "degC"),
            e_s=(3.168, "kPa"),
            e_a=(vapour, "kPa"),
        )

    # By hand: 0.067 x 5 / 1.768.
    assert ratio(25.0, 1.4) == pytest.approx(0.1895, abs=1e-4)
    assert ratio(20.0, 1.4) == 0
    # A surface colder than the air takes heat from it while it evaporates.
    assert ratio(15.0, 1.4) < 0
