# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""State of sea water: density, freezing, sound, depth, stratification."""

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations


def given(key: str, unit: str, **inputs: Any) -> Any:
    """The value of the formula as the source writes it: S_P and t68."""
    return F[key].evaluate(scale="ignore", **inputs).to(unit).magnitude


def dbar(value: float) -> Any:
    return Q_(value, "dbar")


def density(s: float, t: float, p: float) -> float:
    return float(
        given("eos80_sea_water_density", "kg/m**3", S=Q_(s), t=Q_(t, "degC"), p=dbar(p))
    )


def moved(s: float, t: float, p: float, p_r: float) -> float:
    return float(
        given(
            "bryden1973_sea_water_potential_temperature",
            "degC",
            S=Q_(s),
            t=Q_(t, "degC"),
            p=dbar(p),
            p_r=dbar(p_r),
        )
    )


@pytest.mark.parametrize(
    ("s", "t", "p", "expected"),
    [
        (0.0, 5.0, 0.0, 999.96675),
        (0.0, 5.0, 10000.0, 1044.12802),
        (0.0, 25.0, 0.0, 997.04796),
        (0.0, 25.0, 10000.0, 1037.90204),
        (35.0, 5.0, 0.0, 1027.67547),
        (35.0, 5.0, 10000.0, 1069.48914),
        (35.0, 25.0, 0.0, 1023.34306),
        (35.0, 25.0, 10000.0, 1062.53817),
    ],
)
def test_the_density_against_the_check_values(
    s: float, t: float, p: float, expected: float
) -> None:
    # Table of page 19 of the source, to its last decimal.
    assert density(s, t, p) == pytest.approx(expected, abs=6e-6)


def test_the_density_from_the_scales_of_today() -> None:
    # S_R = 35.16504 g/kg is S_P = 35, and t68 = 1.00024 t90.
    found = F["eos80_sea_water_density"].evaluate(
        S=Q_(35.16504, "g/kg"), t=Q_(25.0 / 1.00024, "degC"), p=dbar(0.0)
    )
    assert found.to("kg/m**3").magnitude == pytest.approx(1023.34306, abs=6e-6)


def test_the_freezing_temperature_against_the_check_value() -> None:
    found = given(
        "millero_leung1976_freezing_temperature", "degC", S=Q_(40.0), p=dbar(500.0)
    )
    assert found == pytest.approx(-2.588567, abs=6e-7)


def test_sea_water_freezes_below_minus_two_degrees() -> None:
    # Out of the range of the conversion of Saunders (1990), from -2 degC.
    found = F["millero_leung1976_freezing_temperature"].evaluate(
        S=Q_(np.array([35.0, 37.0]) * 35.16504 / 35, "g/kg"), p=dbar(500.0)
    )
    assert found.to("degC").magnitude == pytest.approx([-2.299, -2.414], abs=2e-3)


def test_the_speed_of_sound_against_the_check_value() -> None:
    found = given(
        "chen_millero1977_speed_of_sound",
        "m/s",
        S=Q_(40.0),
        t=Q_(40.0, "degC"),
        p=dbar(10000.0),
    )
    assert found == pytest.approx(1731.995, abs=6e-4)


def test_the_depth_against_the_check_value() -> None:
    found = given(
        "unesco1983_depth_from_pressure", "m", p=dbar(10000.0), phi=Q_(30.0, "deg")
    )
    assert found == pytest.approx(9712.653, abs=6e-4)


def test_the_adiabatic_lapse_rate_against_the_check_value() -> None:
    rate = moved(40.0, 40.0, 10000.0, 10001.0) - 40.0
    assert rate == pytest.approx(3.255976e-4, abs=6e-11)


def test_the_potential_temperature_against_the_check_value() -> None:
    # The Runge-Kutta step of the source (pp. 42 and 43), each increment
    # being that of the formula; the steps of 100 dbar come close to it.
    s, t, p, p_r = 40.0, 40.0, 10000.0, 0.0
    middle, root = (p + p_r) / 2, 2**0.5

    def rise(at: float, pressure: float) -> float:
        return moved(s, at, pressure, pressure + p_r - p) - at

    k = rise(t, p)
    theta, q = t + k / 2, k
    k = rise(theta, middle)
    theta, q = (
        theta + (1 - 1 / root) * (k - q),
        (2 - root) * k + (-2 + 3 / root) * q,
    )
    k = rise(theta, middle)
    theta, q = (
        theta + (1 + 1 / root) * (k - q),
        (2 + root) * k + (-2 - 3 / root) * q,
    )
    theta += (rise(theta, p_r) - 2 * q) / 6
    assert theta == pytest.approx(36.89073, abs=6e-6)

    stepped = t
    for start in np.arange(p, p_r, -100.0):
        stepped = moved(s, stepped, float(start), float(start) - 100.0)
    assert stepped == pytest.approx(theta, abs=0.02)


def stratification(
    compared: Callable[[float, float], tuple[float, float]],
) -> float:
    lower, upper = compared(2.0, 2000.0)
    found = F["teos10_square_of_buoyancy_frequency"].evaluate(
        g=Q_(9.81, "m/s**2"),
        rho_l=Q_(lower, "kg/m**3"),
        rho_u=Q_(upper, "kg/m**3"),
        dP=dbar(100.0),
    )
    return float(found.to("1/s**2").magnitude)


def test_a_homogeneous_sea_is_neutral() -> None:
    def potential(t: float, p: float) -> tuple[float, float]:
        below, mean = p + 100.0, p + 50.0
        deep = moved(35.0, t, p, below)
        return density(35.0, moved(35.0, deep, below, mean), mean), density(
            35.0, moved(35.0, t, p, mean), mean
        )

    def of_the_place(t: float, p: float) -> tuple[float, float]:
        deep = moved(35.0, t, p, p + 100.0)
        return density(35.0, deep, p + 100.0), density(35.0, t, p)

    assert abs(stratification(potential)) < 1e-8
    assert stratification(of_the_place) == pytest.approx(4.3e-5, rel=0.03)
    # Dense water over light water: unstable, a negative square.
    unstable = F["teos10_square_of_buoyancy_frequency"].evaluate(
        g=Q_(9.81, "m/s**2"),
        rho_l=Q_(1036.0, "kg/m**3"),
        rho_u=Q_(1036.1, "kg/m**3"),
        dP=dbar(100.0),
    )
    assert unstable.to("1/s**2").magnitude == pytest.approx(-(9.81**2) * 1e-7)


def test_the_kinds_are_kept_apart() -> None:
    assert feeds("SeaWaterPotentialTemperature", "Temperature")
    for given_kind, asked in (
        ("SeaPressure", "Pressure"),
        ("Pressure", "SeaPressure"),
        ("SeaPressureDifference", "SeaPressure"),
        ("SeaWaterDensity", "SeaWaterDensityAtAtmosphericPressure"),
        ("SeaWaterDensity", "SeaWaterPotentialDensity"),
        ("SeaWaterPotentialTemperature", "PotentialTemperature"),
        ("Temperature", "SeaWaterPotentialTemperature"),
    ):
        assert not feeds(given_kind, asked), (given_kind, asked)


@pytest.mark.parametrize(
    "word", ["EOS-80", "speed of sound", "freezing point", "buoyancy frequency", "CTD"]
)
def test_the_state_of_sea_water_is_found(word: str) -> None:
    found = CATALOG.search(word).formulations
    assert any(F[f.key].family == "sea-water-state" for f in found)


# --- Thermal expansion, viscosity, conduction -------------------------


def test_the_thermal_expansion() -> None:
    coare = F["coare36_thermal_expansion_of_sea_water"]
    salty = coare.evaluate(t=Q_(15.0, "degC"), S=Q_(35.16504, "g/kg"))
    # Line 340 of the code of COARE 3.6: 2.1e-5 x 18.2^0.79.
    assert salty.to("1/K").magnitude == pytest.approx(2.1e-5 * 18.2**0.79)
    cold = coare.evaluate(t=Q_(0.5, "degC"), S=Q_(35.16504, "g/kg"))
    assert np.isnan(cold.magnitude)
    model = F["ecmwf_ifs_thermal_expansion_of_sea_water"]
    assert model.evaluate(T=Q_(288.0, "K")).to("1/K").magnitude == pytest.approx(1.5e-4)
    assert model.evaluate(T=Q_(272.0, "K")).to("1/K").magnitude == pytest.approx(1e-5)


def test_the_expansion_of_coare_is_close_to_that_of_eos80() -> None:
    def density(t: float) -> float:
        rho = F["eos80_density_at_atmospheric_pressure"].evaluate(
            S=Q_(35.16504, "g/kg"), t=Q_(t, "degC")
        )
        return float(rho.to("kg/m^3").magnitude)

    for t in (5.0, 15.0, 25.0):
        slope = -(density(t + 0.1) - density(t - 0.1)) / 0.2 / density(t)
        coare = F["coare36_thermal_expansion_of_sea_water"].evaluate(
            t=Q_(t, "degC"), S=Q_(35.16504, "g/kg")
        )
        assert coare.to("1/K").magnitude == pytest.approx(slope, rel=0.06)


def test_the_viscosity_and_the_conductivity() -> None:
    mu = F["sharqawy2010_dynamic_viscosity_of_sea_water"].evaluate(
        t=Q_(15.0, "degC"), S=Q_(0.035165, "kg/kg")
    )
    # ITTC (2011): 1.1892e-6 m2/s at 15 degC and 35.16 g/kg, for 1026 kg/m3.
    kinematic = mu.to("Pa*s").magnitude / 1026.02
    assert kinematic == pytest.approx(1.189e-6, rel=0.002)
    model = F["ecmwf_ifs_kinematic_viscosity_of_sea_water"]
    found = model.evaluate(T=Q_(288.15, "K")).to("m^2/s").magnitude
    assert found == pytest.approx(1.137e-6, abs=1e-9)
    k = F["castelli1974_thermal_conductivity_of_sea_water"].evaluate(
        t=Q_(15.0, "degC"), p=Q_(0.1, "MPa")
    )
    assert k.to("W/(m*K)").magnitude == pytest.approx(0.5793, abs=1e-4)
