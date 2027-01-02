# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause
"""Convection in the atmosphere, against the examples of the sources.

The sounding is that of Norman (Oklahoma), 4 May 1999, 00 UTC: four of its
levels, and the indices the University of Wyoming prints for it.
"""

import math
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations


def value(key: str, unit: str, **inputs: tuple[float, str]) -> float:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    found = F[key].evaluate(**quantities)
    return float(found.to(unit).magnitude)


def saturation_pressure(t: float) -> float:
    """Bolton (1980), equation 10, in hPa."""
    return 6.112 * math.exp(17.67 * t / (t + 243.5))


def mixing_ratio(t: float, p: float) -> float:
    """Mixing ratio in g/kg of air whose dew point is t, in degC."""
    e = saturation_pressure(t)
    return 622 * e / (p - e)


# Bolton (1980), table 2: the temperature of equation 18, then the printed
# deviations of equations 15, 21 and 22.
@pytest.mark.parametrize(
    ("t", "u", "exact", "deviations"),
    [
        (20, 75, 14.383, (0.000, -0.006, 0.008)),
        (-20, 75, -23.903, (-0.001, -0.027, 0.004)),
        (20, 25, -4.797, (-0.015, -0.016, -0.004)),
        (-20, 25, -37.522, (0.008, 0.020, 0.047)),
    ],
)
def test_the_condensation_level_of_bolton(
    t: float, u: float, exact: float, deviations: tuple[float, float, float]
) -> None:
    e = saturation_pressure(t) * u / 100
    x = math.log(e / 6.112)
    dew = 243.5 * x / (17.67 - x)
    start = (t + 273.15, "K")
    found = (
        value(
            "bolton1980_lcl_temperature_dew_point",
            "degC",
            T=start,
            T_d=(dew + 273.15, "K"),
        ),
        value(
            "bolton1980_lcl_temperature_vapour_pressure", "degC", T=start, e=(e, "hPa")
        ),
        value(
            "bolton1980_lcl_temperature_relative_humidity",
            "degC",
            T=start,
            U=(u, "percent"),
        ),
    )
    # The printed thousandths, and the change of temperature scale.
    for result, deviation in zip(found, deviations, strict=True):
        assert result == pytest.approx(exact + deviation, abs=0.009)


# Bolton (1980), table 3: saturated air, the numerical integration, then the
# printed deviations of equations 38 and 39.
TABLE_3 = [
    (1000, 30, 386.28, 0.01, -0.018),
    (1000, 20, 335.61, -0.02, -0.005),
    (1000, 0, 283.60, 0.04, -0.003),
    (1000, -30, 244.01, 0.01, -0.001),
    (700, 20, 394.71, -0.04, 0.015),
    (700, 0, 319.13, 0.03, -0.002),
    (700, -30, 270.57, 0.02, -0.001),
    (200, -30, 391.82, 0.03, -0.006),
    (200, -50, 354.11, 0.01, -0.002),
]


@pytest.mark.parametrize(("p", "t", "exact", "eq38", "eq39"), TABLE_3)
def test_the_equivalent_potential_temperature_of_bolton(
    p: float, t: float, exact: float, eq38: float, eq39: float
) -> None:
    level = (t + 273.15, "K")
    air = {
        "T": level,
        "p": (p, "hPa"),
        "r": (mixing_ratio(t, p), "g/kg"),
        "T_L": level,
    }
    found = value("bolton1980_equivalent_potential_temperature", "K", **air)
    assert found == pytest.approx(exact + eq38, abs=0.011)
    dry = value("bolton1980_equivalent_potential_temperature_dry", "K", **air)
    assert dry == pytest.approx(exact + eq39, abs=0.006)
    saturated = value(
        "bolton1980_saturated_equivalent_potential_temperature",
        "K",
        T=level,
        p=(p, "hPa"),
    )
    assert saturated == pytest.approx(found, rel=1e-12)
    # The wet-bulb potential temperature inverts it at 1000 hPa.
    back = value(
        "bolton1980_wet_bulb_potential_temperature", "degC", theta_E=(saturated, "K")
    )
    at_1000 = value(
        "bolton1980_saturated_equivalent_potential_temperature",
        "K",
        T=(back + 273.15, "K"),
        p=(1000, "hPa"),
    )
    assert at_1000 == pytest.approx(saturated, abs=1e-6)
    if p == 1000:
        assert back == pytest.approx(t, abs=1e-6)


def test_the_wet_bulb_potential_temperature_far_from_the_usual() -> None:
    for theta in (200.0, 500.0, 1000.0):
        found = value(
            "bolton1980_wet_bulb_potential_temperature", "K", theta_E=(theta, "K")
        )
        assert 150 < found <= theta


def entropy(t_k: float, p: float) -> float:
    """What equation 25 of Bolton differentiates, without its middle term."""
    t = t_k - 273.15
    e = saturation_pressure(t)
    r = 0.622 * e / (p - e)
    dry = 1005.7 * math.log(t_k * (1000 / (p - e)) ** 0.2854)
    return dry + r * (2.501 - 0.00237 * t) * 1e6 / t_k


def rise(t_k: float, p: float, end: float, steps: int = 200) -> float:
    """Integrate equation 25 of Bolton in ln p (Runge-Kutta, order 4)."""

    def slope(y: float, x: float) -> float:
        q, d = math.exp(x), 1e-3
        by_t = (entropy(y + d, q) - entropy(y - d, q)) / (2 * d)
        by_x = (entropy(y, math.exp(x + 1e-5)) - entropy(y, math.exp(x - 1e-5))) / 2e-5
        r = mixing_ratio(y - 273.15, q) / 1000
        return -by_x / (by_t + 4190 * r / y)

    x, h = math.log(p), math.log(end / p) / steps
    for _ in range(steps):
        a = slope(t_k, x)
        b = slope(t_k + h * a / 2, x + h / 2)
        c = slope(t_k + h * b / 2, x + h / 2)
        d = slope(t_k + h * c, x + h)
        t_k += h * (a + 2 * b + 2 * c + d) / 6
        x += h
    return t_k


@pytest.mark.parametrize(
    ("t", "p"), [(-30, 1000), (0, 1000), (20, 1000), (30, 1000), (10, 850), (20, 700)]
)
def test_the_rising_parcel_against_a_numerical_integration(t: float, p: float) -> None:
    for end in (500.0, 300.0, 200.0):
        found = value(
            "temperature_of_rising_saturated_parcel",
            "K",
            T_L=(t + 273.15, "K"),
            p_L=(p, "hPa"),
            p=(end, "hPa"),
        )
        assert found == pytest.approx(rise(t + 273.15, p, end), abs=0.04)


def test_the_parcel_does_not_go_down() -> None:
    air: dict[str, Any] = {"T_L": Q_(290, "K"), "p_L": Q_(900, "hPa")}
    parcel = F["temperature_of_rising_saturated_parcel"]
    same = parcel.evaluate(p=Q_(900, "hPa"), **air)
    assert same.to("K").magnitude == pytest.approx(290, abs=1e-6)
    assert math.isnan(parcel.evaluate(p=Q_(950, "hPa"), **air).magnitude)


def test_the_parcel_high_in_the_stratosphere() -> None:
    # There, the equation has a second root, above the boiling temperature.
    found = value(
        "temperature_of_rising_saturated_parcel",
        "K",
        T_L=(303.15, "K"),
        p_L=(1000, "hPa"),
        p=(10, "hPa"),
    )
    assert found == pytest.approx(103.78, abs=0.01)


@pytest.mark.parametrize("t", [-40.0, 0.0, 20.0, 38.0])
def test_the_pseudoadiabat_goes_both_ways(t: float) -> None:
    theta = value(
        "bolton1980_saturated_equivalent_potential_temperature",
        "K",
        T=(t, "degC"),
        p=(900, "hPa"),
    )
    line = F["temperature_on_pseudoadiabat"]
    p = Q_([1100.0, 900.0, 500.0, 200.0, 50.0], "hPa")
    found = line.evaluate(theta_E=Q_(theta, "K"), p=p).to("K").magnitude
    assert found[1] == pytest.approx(t + 273.15, abs=1e-8)
    above = F["temperature_of_rising_saturated_parcel"].evaluate(
        T_L=Q_(t + 273.15, "K"), p_L=Q_(900, "hPa"), p=p[2:]
    )
    assert found[2:] == pytest.approx(above.to("K").magnitude, abs=1e-8)
    below = F["temperature_of_rising_saturated_parcel"].evaluate(
        T_L=Q_(found[0], "K"), p_L=p[0], p=p[1]
    )
    assert below.to("degC").magnitude == pytest.approx(t, abs=1e-8)


def test_an_unsaturated_parcel_keeps_its_potential_temperature() -> None:
    parcel = F["temperature_of_rising_unsaturated_parcel"]
    p = Q_([1000.0, 850.0, 500.0], "hPa")
    risen = parcel.evaluate(T_0=Q_(293.15, "K"), p_0=Q_(950, "hPa"), p=p)
    theta = F["bechtold2015_potential_temperature"]
    start = theta.evaluate(T=Q_(293.15, "K"), p=Q_(950, "hPa")).magnitude
    assert theta.evaluate(T=risen, p=p).magnitude == pytest.approx(start, rel=1e-12)
    # It is at the temperature of the condensation level at its pressure.
    level = F["bolton1980_lcl_temperature_dew_point"].evaluate(
        T=Q_(293.15, "K"), T_d=Q_(283.15, "K")
    )
    p_lcl = F["ecmwf_ifs_lcl_pressure"].evaluate(
        T_LCL=level, theta=Q_(293.15, "K"), p_0=Q_(950, "hPa")
    )
    there = parcel.evaluate(T_0=Q_(293.15, "K"), p_0=Q_(950, "hPa"), p=p_lcl)
    assert there.magnitude == pytest.approx(level.magnitude, abs=2e-4)


# --- The wind ---------------------------------------------------------------


def test_the_shear_of_the_hodograph_of_stull() -> None:
    # Stull (2017), p. 515: heights 0 to 6 km, direction and speed.
    alpha = Q_([0.0, 130.0, 150.0, 170.0, 190.0, 220.0, 240.0], "degree")
    speed = Q_([0.0, 5.0, 10.0, 13.0, 15.0, 20.0, 30.0], "m/s")
    u = F["eastward_wind_from_direction"].evaluate(M=speed, alpha=alpha)
    v = F["northward_wind_from_direction"].evaluate(M=speed, alpha=alpha)
    printed = [0.0, -3.8, -5.0, -2.3, 2.6, 12.9, 26.0]
    assert u.to("m/s").magnitude == pytest.approx(printed, abs=0.051)
    printed = [0.0, 3.2, 8.7, 12.8, 14.8, 15.3, 15.0]
    assert v.to("m/s").magnitude == pytest.approx(printed, abs=0.051)
    layers = F["wind_vector_difference"].evaluate(
        u_1=u[:-1], v_1=v[:-1], u_2=u[1:], v_2=v[1:]
    )
    layers = layers.to("m/s").magnitude
    assert layers == pytest.approx([5.0, 5.6, 5.0, 5.2, 10.3, 13.1], abs=0.1)
    assert layers.sum() == pytest.approx(44.2, abs=0.1)


def test_the_bulk_richardson_number_of_a_thunderstorm() -> None:
    # Stull (2017), p. 521: 3000 J/kg and 18 m/s.
    shear = value("bulk_richardson_number_shear", "m^2/s^2", dM=(18, "m/s"))
    assert shear == pytest.approx(162)
    energy = (3000, "J/kg")
    found = value("thunderstorm_bulk_richardson_number", "", E=energy, dM=(18, "m/s"))
    assert found == pytest.approx(18.5, abs=0.05)
    assert found == pytest.approx(3000 / shear)
    calm = F["thunderstorm_bulk_richardson_number"]
    assert math.isnan(calm.evaluate(E=Q_(*energy), dM=Q_(0, "m/s")).magnitude)


# --- A sounding ------------------------------------------------------------

T = {850: 17.0, 700: 7.0, 500: -14.9}
DEW = {850: 12.5, 700: -10.0, 500: -18.9}


def test_the_simple_indices_of_a_sounding() -> None:
    at = {f"T_{p}": (t, "degC") for p, t in T.items()}
    dew = {f"T_d{p}": (t, "degC") for p, t in DEW.items()}
    k = value("k_index", "K", **at, T_d850=dew["T_d850"], T_d700=dew["T_d700"])
    assert k == pytest.approx(27.4, abs=1e-9)
    low, high, moist = at["T_850"], at["T_500"], dew["T_d850"]
    vertical = value("vertical_totals_index", "K", T_850=low, T_500=high)
    cross = value("cross_totals_index", "K", T_d850=moist, T_500=high)
    total = value("total_totals_index", "K", T_850=low, T_d850=moist, T_500=high)
    assert vertical == pytest.approx(31.9, abs=1e-9)
    assert cross == pytest.approx(27.4, abs=1e-9)
    assert total == pytest.approx(59.3, abs=1e-9)
    assert total == pytest.approx(vertical + cross, abs=1e-9)


def test_the_showalter_index_of_a_sounding_from_its_levels() -> None:
    start, dew = (T[850] + 273.15, "K"), (DEW[850] + 273.15, "K")
    level = value("bolton1980_lcl_temperature_dew_point", "K", T=start, T_d=dew)
    assert level - 273.15 == pytest.approx(11.474, abs=0.005)
    r = mixing_ratio(DEW[850], 850)
    theta = value(
        "bolton1980_potential_temperature_moist_air",
        "K",
        T=start,
        p=(850, "hPa"),
        r=(r, "g/kg"),
    )
    # The pressure at which the same air, risen dry, is at the level.
    p = 1000 * (level / theta) ** (1 / (0.2854 * (1 - 0.28e-3 * r)))
    parcel = value(
        "temperature_of_rising_saturated_parcel",
        "degC",
        T_L=(level, "K"),
        p_L=(p, "hPa"),
        p=(500, "hPa"),
    )
    assert parcel == pytest.approx(-8.409, abs=0.01)
    index = value("showalter_index", "K", T_500=(T[500], "degC"), T_p=(parcel, "degC"))
    assert index == pytest.approx(-6.5, abs=0.05)  # printed


def test_the_sign_of_the_indices_of_a_parcel() -> None:
    # AWS (1990), p. 5-35: -22 and -25 degC give +3, a stable sounding.
    for key in ("showalter_index", "lifted_index"):
        found = value(key, "K", T_500=(-22, "degC"), T_p=(-25, "degC"))
        assert found == pytest.approx(3, abs=1e-9)


# --- Saturated air and buoyancy ---------------------------------------------


@pytest.mark.parametrize(
    ("t", "p", "approximate", "pseudo"),
    [(10, 700, 4.610, 4.575), (0, 800, 6.027, 6.006), (30, 1000, 3.583, 3.520)],
)
def test_the_lapse_rates_of_saturated_air(
    t: float, p: float, approximate: float, pseudo: float
) -> None:
    # Computed apart with the constants of Bolton, 0.1 % from those used.
    air = {
        "T": (t + 273.15, "K"),
        "r_s": (mixing_ratio(t, p), "g/kg"),
        "L_v": ((2.501 - 0.00237 * t) * 1e6, "J/kg"),
    }
    found = value("saturated_adiabatic_lapse_rate", "K/km", **air)
    assert found == pytest.approx(approximate, rel=2e-3)
    found = value("pseudoadiabatic_lapse_rate", "K/km", **air)
    assert found == pytest.approx(pseudo, rel=2e-3)


def test_the_pseudoadiabatic_lapse_rate_is_the_slope_of_the_parcel() -> None:
    t, p = 283.15, 700.0
    above = value(
        "temperature_of_rising_saturated_parcel",
        "K",
        T_L=(t, "K"),
        p_L=(p, "hPa"),
        p=(p - 2, "hPa"),
    )
    r = mixing_ratio(10, p) / 1000
    virtual = t * (1 + r / 0.622) / (1 + r)
    height = 287.04 * virtual / 9.80665 * math.log(p / (p - 2))
    rate = value(
        "pseudoadiabatic_lapse_rate",
        "K/m",
        T=(t, "K"),
        r_s=(r, ""),
        L_v=(2.4773e6, "J/kg"),
    )
    assert (t - above) / height == pytest.approx(rate, rel=5e-3)


def test_dry_air_keeps_the_dry_adiabatic_lapse_rate() -> None:
    dry = value("bechtold2015_dry_adiabatic_lapse_rate", "K/km")
    for key in ("saturated_adiabatic_lapse_rate", "pseudoadiabatic_lapse_rate"):
        found = value(key, "K/km", T=(230, "K"), r_s=(0, ""), L_v=(2.5e6, "J/kg"))
        assert found == pytest.approx(dry, rel=1e-3)


def test_the_examples_of_stull() -> None:
    height = value("stull2017_lcl_height", "km", T=(25, "degC"), T_d=(8, "degC"))
    assert height == pytest.approx(2.13, abs=0.006)  # p. 93
    lift = value("parcel_buoyancy", "m/s^2", T_vp=(287, "K"), T_ve=(283, "K"))
    assert lift == pytest.approx(0.14, abs=0.005)  # p. 135
    speed = value("maximum_updraught_speed", "m/s", E=(1976, "J/kg"))
    assert speed == pytest.approx(63, abs=0.5)  # p. 508
    flux = (0.67, "K*m/s")
    scale = value("deardorff_velocity", "m/s", z_i=(1, "km"), T_v=(298, "K"), F=flux)
    assert scale == pytest.approx(2.8, abs=0.05)  # p. 69
    entrained = value("entrained_heat_flux", "K*m/s", F=(0.2125, "K*m/s"))
    assert entrained == pytest.approx(-0.0425, abs=1e-9)  # p. 698
    growth = value(
        "entrainment_velocity", "m/s", F=(0.2, "K*m/s"), Delta_theta=(2, "K")
    )
    assert growth == pytest.approx(0.02, abs=1e-9)  # p. 698


def test_the_growth_of_a_mixed_layer_in_closed_form() -> None:
    # From a height of 0 under a constant gradient G, the jump is
    # A G h / (1 + 2 A) and the layer grows at (1 + 2 A) F / (G h).
    flux, gradient, h = 0.2, 0.005, 1000.0
    jump = 0.2 * gradient * h / 1.4
    found = value(
        "entrainment_velocity",
        "m/s",
        F=(flux, "K*m/s"),
        Delta_theta=(jump, "K"),
    )
    assert found == pytest.approx(1.4 * flux / (gradient * h), rel=1e-12)


def test_the_deardorff_velocity_agrees_with_the_ifs_at_1000_m() -> None:
    ifs = value(
        "ecmwf_ifs_free_convection_velocity_scale",
        "m/s",
        T_n=(298, "K"),
        Q_0v=(0.1, "K*m/s"),
    )
    found = value(
        "deardorff_velocity",
        "m/s",
        z_i=(1000, "m"),
        T_v=(298, "K"),
        F=(0.1, "K*m/s"),
    )
    assert found == pytest.approx(ifs, rel=1e-12)


# --- Layers -----------------------------------------------------------------


def test_the_layers_add_up_to_the_column() -> None:
    def energy(bottom: float, top: float) -> float:
        return value(
            "parcel_buoyancy_energy_of_layer",
            "J/kg",
            T_vp=(262, "K"),
            T_ve=(258, "K"),
            p_b=(bottom, "hPa"),
            p_t=(top, "hPa"),
        )

    def water(bottom: float, top: float) -> float:
        return value(
            "precipitable_water_of_layer",
            "kg/m^2",
            q=(5, "g/kg"),
            p_b=(bottom, "hPa"),
            p_t=(top, "hPa"),
        )

    for layer in (energy, water):
        whole = layer(600, 400)
        assert whole > 0
        assert layer(600, 500) + layer(500, 400) == pytest.approx(whole, rel=1e-12)
    # 1000 kg of air over 1 m2 hold 5 kg of vapour: 9806.65 Pa.
    assert water(900, 801.9335) == pytest.approx(5, rel=1e-9)


def test_the_energy_of_a_layer_is_the_buoyancy_times_its_thickness() -> None:
    parcel, around = (262, "K"), (258, "K")
    lift = value("parcel_buoyancy", "m/s^2", T_vp=parcel, T_ve=around)
    thickness = 287.06 * 258 / 9.80665 * math.log(600 / 500)
    energy = value(
        "parcel_buoyancy_energy_of_layer",
        "J/kg",
        T_vp=parcel,
        T_ve=around,
        p_b=(600, "hPa"),
        p_t=(500, "hPa"),
    )
    assert energy == pytest.approx(lift * thickness, rel=1e-12)


def test_look_alikes_do_not_feed_one_another() -> None:
    for one, other in (
        ("ParcelBuoyancyEnergyOfLayer", "ConvectiveAvailablePotentialEnergy"),
        ("PrecipitableWaterOfLayer", "PrecipitableWater"),
        ("PseudoEquivalentPotentialTemperature", "EquivalentPotentialTemperature"),
        ("ShowalterIndex", "LiftedIndex"),
        ("EntrainmentVelocity", "ConvectiveVelocityScale"),
        ("ThunderstormBulkRichardsonNumber", "BulkRichardsonNumber"),
        ("ConvectiveInhibition", "ConvectiveAvailablePotentialEnergy"),
    ):
        assert not feeds(one, other)
        assert not feeds(other, one)


@pytest.mark.parametrize(
    ("query", "key"),
    [
        ("CAPE", "formulations.parcel_buoyancy_energy_of_layer"),
        ("updraft", "formulations.maximum_updraught_speed"),
        ("theta-e", "formulations.bolton1980_equivalent_potential_temperature"),
        ("lifted index", "formulations.lifted_index"),
        ("total totals", "formulations.total_totals_index"),
        ("integrated water vapour", "formulations.precipitable_water_of_layer"),
        ("pseudo-adiabat", "formulations.temperature_of_rising_saturated_parcel"),
        ("entrainment", "formulations.entrainment_velocity"),
        ("LFC", "formulations.parcel_buoyancy_energy_of_layer"),
        ("theta-w", "formulations.bolton1980_wet_bulb_potential_temperature"),
        ("IWV", "formulations.precipitable_water_of_layer"),
        ("severe weather", "formulations.k_index"),
        ("bulk shear", "formulations.wind_vector_difference"),
        ("hodograph", "formulations.eastward_wind_from_direction"),
        ("BRN", "formulations.thunderstorm_bulk_richardson_number"),
        ("skew-T", "formulations.temperature_on_pseudoadiabat"),
        ("convective inhibition", "kinds.ConvectiveInhibition"),
    ],
)
def test_the_words_of_the_trade_find_the_entries(query: str, key: str) -> None:
    assert key in CATALOG.search(query).refs


#: Printed by the test of the author's program, lcl.py 1.1: the temperature, the
#: relative humidity over water or over ice, and the height at 1000 hPa.
ROMPS = (
    ("lcl", 300.0, 0.5, "water", 1433.844139279),
    ("lcl", 300.0, 0.5, "ice", 923.2222457185),
    ("lcl", 200.0, 0.5, "water", 542.8017712435),
    ("lcl", 200.0, 0.5, "ice", 1061.585301941),
    ("ldl", 300.0, 0.5, "water", 1639.249726127),
    ("ldl", 300.0, 0.5, "ice", 1217.336637217),
    ("ldl", 200.0, 0.5, "ice", 508.6366558898),
)


@pytest.mark.parametrize(("level", "t", "humidity", "over", "expected"), ROMPS)
def test_the_lifting_levels_of_the_program_of_romps(
    level: str, t: float, humidity: float, over: str, expected: float
) -> None:
    # The program goes beyond the temperatures the article states.
    def get(key: str, **inputs: Any) -> Any:
        return F[f"romps2017_{key}"].evaluate(**inputs, outside="ignore")

    temperature, p = Q_(t, "K"), Q_(1000.0, "hPa")
    water = get("saturation_vapour_pressure_liquid", T=temperature)
    ice = get("saturation_vapour_pressure_ice", T=temperature)
    e = humidity * (water if over == "water" else ice)
    q = get("specific_humidity_from_vapour_pressure", e=e, p=p)
    name, ratio = ("RH", e / water) if level == "lcl" else ("RH_i", e / ice)
    reached = get(f"{level}_temperature", T=temperature, q=q, **{name: ratio.to("")})
    height = get(
        f"{level}_height", T=temperature, q=q, **{f"T_{level.upper()}": reached}
    )
    assert height.to("m").magnitude == pytest.approx(expected, rel=1e-10)


def test_the_lifting_levels_from_the_relative_humidity() -> None:
    system = CATALOG.systems["romps2017_lifting_levels"]
    p = Q_(1000.0, "hPa")
    # Romps (2017), page 3896: at 260 K and 50 % over ice, 885 m and 1180 m.
    t = Q_(260.0, "K")
    humidity = 0.5 * (
        F["romps2017_saturation_vapour_pressure_ice"].evaluate(T=t)
        / F["romps2017_saturation_vapour_pressure_liquid"].evaluate(T=t)
    )
    found = system.evaluate(T=t, p=p, RH=humidity)
    assert found["z_LDL"].to("m").magnitude == pytest.approx(885, abs=1)
    assert found["z_LCL"].to("m").magnitude == pytest.approx(1180, abs=5)
    assert found["p_LCL"] < found["p_LDL"] < p
    # Saturated air is at its condensation level.
    found = system.evaluate(T=Q_(290.0, "K"), p=p, RH=Q_(1.0, ""))
    assert found["z_LCL"].to("m").magnitude == pytest.approx(0.0, abs=1e-6)


def test_the_saturation_of_romps_against_murphy_and_koop() -> None:
    for phase, other, low, high, within in (
        ("liquid", "water", 233.0, 330.0, 6e-3),
        ("ice", "ice", 180.0, 273.0, 1e-2),
    ):
        t = Q_(np.linspace(low, high, 50), "K")
        here = F[f"romps2017_saturation_vapour_pressure_{phase}"].evaluate(T=t)
        there = F[f"murphy_koop2005_{other}"].evaluate(T=t)
        assert np.all(np.abs((here / there).to("").magnitude - 1) < within)
