# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the rain and of the weather radar.

Expected values are printed by the sources, or computed with numpy from
the formulas. The size distributions are integrated over the diameters:
their moments have to give back what the source states.
"""

import math

import numpy as np
import pint
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import compare, feeds
from nomogram.inversion import invert
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

MM_H = "mm/hour"
MM6_M3 = "mm^6/m^3"

#: Diameters and width of the classes, in mm: up to 12 mm, beyond the
#: largest drops, so that the integral is that of the distribution.
WIDTH = 0.005
DIAMETERS = np.arange(WIDTH / 2, 12, WIDTH)


def value(name: str, unit: str = "", /, **inputs: object) -> float:
    quantities = {
        k: x if hasattr(x, "magnitude") else Q_(x, "") for k, x in inputs.items()
    }
    return float(F[name].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


def drops(name: str, rate: float, **inputs: object) -> np.ndarray:
    """Drops per m3 in each class of diameters."""
    found = F[name].evaluate(
        R=Q_(rate, MM_H),
        D=Q_(DIAMETERS, "mm"),
        dD=Q_(WIDTH, "mm"),
        outside="ignore",
        **inputs,  # type: ignore[arg-type]
    )
    return np.asarray(found.to("1/m^3").magnitude)


def rain_rate(numbers: np.ndarray, speeds: np.ndarray) -> float:
    """Rate in mm/h of drops of these numbers (m-3) and fall speeds (m/s)."""
    return float(np.sum(math.pi / 6 * DIAMETERS**3 * numbers * speeds) * 3.6e-3)


# --- Raindrops --------------------------------------------------------


def test_the_moments_of_the_marshall_palmer_distribution() -> None:
    # Table 1 of the source: Z = 296 R^1.47 and M = 89 R^0.84 mg/m3.
    for rate in (1.0, 10.0, 100.0):
        numbers = drops("marshall_palmer1948_number_in_class", rate)
        rain = Q_(rate, MM_H)
        z = value("marshall_palmer1948_reflectivity_factor", MM6_M3, R=rain)
        water = value("marshall_palmer1948_rain_water_content", "mg/m^3", R=rain)
        assert z == pytest.approx(296 * rate**1.47, rel=2e-3)
        assert water == pytest.approx(89 * rate**0.84, rel=2e-3)
        assert np.sum(numbers * DIAMETERS**6) == pytest.approx(z, rel=2e-3)
        volume = np.sum(numbers * DIAMETERS**3) * math.pi / 6
        assert volume == pytest.approx(water, rel=1e-4)


@pytest.mark.parametrize(
    ("name", "gaps"),
    [
        ("marshall_palmer1948", (18, 16, 5)),
        ("joss1968_drizzle", (-12, -7, -11)),
        ("joss1968_widespread", (3, 2, -8)),
        ("joss1968_thunderstorm", (-8, -15, -28)),
        ("moumouni2021_gamma", (8, 9, 6)),
    ],
)
def test_the_rate_a_distribution_gives_back(
    name: str, gaps: tuple[int, int, int]
) -> None:
    # With the fall speeds of Atlas et al. (1973), the distribution does not
    # give back the rate it was written for; the gaps, in %, were computed
    # apart from this package.
    speeds = np.nan_to_num(
        F["atlas1973_raindrop_fall_speed"]
        .evaluate(D=Q_(DIAMETERS, "mm"))
        .to("m/s")
        .magnitude
    )
    for rate, gap in zip((1.0, 10.0, 100.0), gaps, strict=True):
        numbers = drops(f"{name}_number_in_class", rate)
        found = rain_rate(numbers, speeds)
        assert 100 * (found / rate - 1) == pytest.approx(gap, abs=0.6)


@pytest.mark.parametrize("shape", ["gamma", "lognormal"])
def test_the_distributions_of_benin_give_back_their_rate(shape: str) -> None:
    # By construction, with the fall speed 3.78 D^0.67 (equation 16 of the
    # source), up to its exponent: 0.374 + 4.67 x 0.136 = 1.009.
    speeds = 3.78 * DIAMETERS**0.67
    for rate in (1.0, 10.0, 50.0):
        numbers = drops(f"moumouni2021_{shape}_number_in_class", rate)
        assert rain_rate(numbers, speeds) == pytest.approx(rate**1.00912, rel=5e-3)


@pytest.mark.parametrize(
    ("rate", "n", "a", "water"),
    # Table 2 of the source, for the mean rate of each class.
    [(0.4, 1.93, 0.91, 31), (5.1, 4.0, 1.46, 296), (34, 3.43, 1.88, 1573)],
)
def test_the_general_rains_of_kelkar(
    rate: float, n: float, a: float, water: float
) -> None:
    scale = value("kelkar1961_diameter_scale", "mm", R=Q_(rate, MM_H))
    assert scale == pytest.approx(a, rel=0.06)
    numbers = drops("kelkar1961_number_in_class", rate, n=Q_(n, ""))
    volume = np.sum(numbers * DIAMETERS**3) * math.pi / 6
    assert volume == pytest.approx(71 * rate**0.88, rel=1e-3)
    assert volume == pytest.approx(water, rel=0.05)
    within = DIAMETERS < scale
    part = np.sum((numbers * DIAMETERS**3)[within]) * math.pi / 6 / volume
    assert part == pytest.approx(1 - math.exp(-1), abs=5e-3)


def test_the_median_diameter_of_kelkar() -> None:
    # Page 559, against the median of the form of Best, with n of table 2.
    for rate, n in ((5.1, 4.0), (12, 3.67), (34, 3.43)):
        median = value("kelkar1961_median_volume_diameter", "mm", R=Q_(rate, MM_H))
        assert median == pytest.approx(0.8 * rate**0.27)
        scale = value("kelkar1961_diameter_scale", "mm", R=Q_(rate, MM_H))
        assert median == pytest.approx(math.log(2) ** (1 / n) * scale, rel=0.2)


def test_the_distribution_of_waldvogel() -> None:
    # Spectrum c of table 2: W = 381 mm3/m3, Z = 8306 mm6/m3.
    water, z = Q_(0.381, "g/m^3"), Q_(8306, MM6_M3)
    slope = value("waldvogel1974_slope", "1/mm", M=water, Z=z)
    assert slope == pytest.approx(2.2, abs=0.05)
    assert slope == pytest.approx(6.12 * (381 / 8306) ** (1 / 3), rel=1e-3)
    name = "waldvogel1974_number_in_class"
    start = value(name, "1/m^3", M=water, Z=z, D=Q_(0, "mm"), dD=Q_(1, "mm"))
    assert start == pytest.approx(2790, rel=5e-3)
    # The distribution gives back its water and its reflectivity factor.
    diameters = np.arange(WIDTH / 2, 30, WIDTH)
    found = F[name].evaluate(
        M=water, Z=z, D=Q_(diameters, "mm"), dD=Q_(WIDTH, "mm"), outside="ignore"
    )
    numbers = np.asarray(found.to("1/m^3").magnitude)
    volume = np.sum(numbers * diameters**3) * math.pi / 6
    assert volume == pytest.approx(381, rel=1e-4)
    assert np.sum(numbers * diameters**6) == pytest.approx(8306, rel=1e-4)


@pytest.mark.parametrize("mu", [0.0, 3.0])
def test_the_mean_and_the_median_diameters(mu: float) -> None:
    slope = 2.5
    numbers = DIAMETERS**mu * np.exp(-slope * DIAMETERS)
    mass = numbers * DIAMETERS**3
    inputs = {"Lambda": Q_(slope, "1/mm"), "mu": mu}
    mean = value("steiner2004_mass_weighted_mean_diameter", "mm", **inputs)
    assert mean == pytest.approx(np.sum(mass * DIAMETERS) / np.sum(mass), rel=1e-4)
    median = value("steiner2004_median_volume_diameter", "mm", **inputs)
    half = np.interp(0.5, np.cumsum(mass) / np.sum(mass), DIAMETERS + WIDTH / 2)
    assert median == pytest.approx(half, rel=2e-3)


def test_the_fall_speed_of_raindrops() -> None:
    def speed(diameter: float) -> float:
        return value("atlas1973_raindrop_fall_speed", "m/s", D=Q_(diameter, "mm"))

    assert speed(2) == pytest.approx(9.65 - 10.3 * math.exp(-1.2))
    assert speed(5) == pytest.approx(9.137, abs=1e-3)
    assert math.isnan(speed(0.1))


def test_the_shapes_of_raindrops() -> None:
    def ratio(name: str, diameter: float) -> float:
        return value(f"{name}_raindrop_axis_ratio", D=Q_(diameter, "mm"))

    # At 4 mm, a drop at equilibrium is flatter than one that oscillates.
    assert ratio("beard_chuang1987", 4) == pytest.approx(0.77931, abs=1e-5)
    assert ratio("andsager1999", 4) == pytest.approx(0.78972, abs=1e-5)
    assert ratio("brandes2002", 4) == pytest.approx(0.77058, abs=2e-5)
    # Bringi et al. (2003) join the first two at 4.4 mm.
    joined = ratio("beard_chuang1987", 4.4)
    assert ratio("andsager1999", 4.4) == pytest.approx(joined, abs=0.01)
    assert math.isnan(ratio("andsager1999", 0.5))
    # Thurai et al. (2007): spheres, then two fits that meet at 1.5 mm.
    assert ratio("thurai2007", 0.5) == 1
    assert ratio("thurai2007", 1) == pytest.approx(0.9861)
    assert ratio("thurai2007", 1.499) == pytest.approx(
        ratio("thurai2007", 1.5), abs=0.004
    )
    assert ratio("thurai2007", 4) == pytest.approx(0.7897, abs=1e-4)
    assert math.isnan(ratio("thurai2007", 11))


# --- Weather radar ----------------------------------------------------


def test_the_ambiguities_of_a_pulsed_radar() -> None:
    # FMH-11, p. 2-7: 150 km for 1 ms, with c = 3e8 m/s.
    time, wavelength = Q_(1, "ms"), Q_(10, "cm")
    reach = F["fmh11_maximum_unambiguous_range"].evaluate(T_s=time)
    speed = F["fmh11_maximum_unambiguous_velocity"].evaluate(lamda=wavelength, T_s=time)
    assert reach.to("km").magnitude == pytest.approx(150, rel=1e-3)
    # The Doppler dilemma, p. 2-9: their product is c lambda/8.
    product = (reach * speed).to("m^2/s").magnitude
    assert product == pytest.approx(299792458 * 0.1 / 8)
    # A repetition frequency of 326.09 Hz (a course citing Rinehart).
    found = value(
        "fmh11_maximum_unambiguous_velocity",
        "m/s",
        lamda=wavelength,
        T_s=Q_(1 / 326.09, "s"),
    )
    assert found == pytest.approx(8.152, abs=1e-3)


def test_the_height_of_a_radar_beam() -> None:
    # The two worked examples of a course that cites Rinehart (2010).
    inputs = {"r": Q_(166.68, "km"), "phi": Q_(0.5, "degree")}
    for antenna, height in ((0.0, 3.0885), (0.0307, 3.1192)):
        found = value(
            "rinehart2010_radar_beam_height", "km", H_0=Q_(antenna, "km"), **inputs
        )
        assert found == pytest.approx(height, abs=2e-4)


def test_the_radar_equation() -> None:
    inputs = {
        "P_r": Q_(1e-12, "W"),
        "r": Q_(50, "km"),
        "P_t": Q_(700, "kW"),
        "tau": Q_(1.57, "us"),
        "G": 10**4.5,
        "theta": Q_(0.95, "degree"),
        "lamda": Q_(10.7, "cm"),
        "K_2": 0.93,
    }
    expected = 1024 * math.log(2) / (math.pi**3 * 299792458)
    expected *= 0.107**2 / (7e5 * 1.57e-6 * 10**9 * math.radians(0.95) ** 2)
    expected *= 5e4**2 * 1e-12 / 0.93 * 1e18
    assert value("fmh11_radar_equation", MM6_M3, **inputs) == pytest.approx(expected)
    # The echo of ice, all else equal, is that of a larger factor.
    ice = value("fmh11_radar_equation", MM6_M3, **(inputs | {"K_2": 0.2}))
    assert ice == pytest.approx(expected * 0.93 / 0.2)


@pytest.mark.parametrize(
    ("name", "a", "b"),
    [
        ("fmh11_marshall_palmer_z_r", 200, 1.6),
        ("joss1970_drizzle_z_r", 140, 1.5),
        ("joss1970_thunderstorm_z_r", 500, 1.5),
        ("fmh11_convective_z_r", 300, 1.4),
        ("rosenfeld1993_tropical_z_r", 250, 1.2),
        ("fmh11_winter_stratiform_east_z_r", 130, 2.0),
        ("fmh11_winter_stratiform_west_z_r", 75, 2.0),
        ("fmh11_snow_z_r", 2000, 2.0),
        ("thompson2015_tropical_ocean_z_r", 216, 1.39),
        ("thompson2015_tropical_ocean_convective_z_r", 126, 1.46),
        ("thompson2015_tropical_ocean_stratiform_z_r", 291, 1.55),
        ("srivastava_kapoor1961_steady_z_r", 277, 1.54),
        ("srivastava_kapoor1961_thunderstorm_z_r", 197, 1.7),
        ("douglas1963_wet_hail_z_r", 84000, 1.29),
        ("douglas1963_dry_hail_z_r", 22500, 1.17),
    ],
)
def test_the_z_r_relations(name: str, a: float, b: float) -> None:
    assert value(name, MM6_M3, R=Q_(20, MM_H)) == pytest.approx(a * 20**b)
    assert value(name, MM6_M3, R=Q_(0, MM_H)) == 0


@pytest.mark.parametrize(
    ("kind", "a", "b"),
    [("", 0.021, 0.72), ("convective_", 0.037, 0.68), ("stratiform_", 0.026, 0.64)],
)
def test_the_tropical_relations_serve_both_ways(kind: str, a: float, b: float) -> None:
    # Table 4 of Thompson et al. (2015) prints R = a z^b too, to two digits.
    z = value(f"thompson2015_tropical_ocean_{kind}z_r", MM6_M3, R=Q_(10, MM_H))
    assert a * z**b == pytest.approx(10, rel=0.05)


def test_the_monsoon_rain_of_new_delhi() -> None:
    # Srivastava and Kapoor (1961), equation 4; and p. 101, a thunderstorm
    # reflects less than a steady rain below about 13 mm/h, more above.
    name = "srivastava_kapoor1961"
    diameter = value(f"{name}_median_volume_diameter", "mm", R=Q_(10, MM_H))
    assert diameter == pytest.approx(1.22 * 10**0.16)
    for rate, more in ((5, False), (20, True)):
        steady, storm = (
            value(f"{name}_{kind}_z_r", MM6_M3, R=Q_(rate, MM_H))
            for kind in ("steady", "thunderstorm")
        )
        assert (storm > steady) is more


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("wet_spell", 4.9491),
        ("dry_spell", 4.7752),
        ("convective", 4.2101),
        ("stratiform", 4.6788),
    ],
)
def test_the_slope_of_a_gamma_distribution_in_the_western_ghats(
    name: str, expected: float
) -> None:
    key = f"murali_krishna2021_{name}_slope"
    assert value(key, "1/mm", mu=3) == pytest.approx(expected, abs=1e-4)


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("premonsoon", 5.4707),
        ("southwest_monsoon", 5.2379),
        ("northeast_monsoon", 4.5333),
    ],
)
def test_the_shape_of_a_gamma_distribution_at_gadanki(
    name: str, expected: float
) -> None:
    key = f"abhijeet2023_{name}_shape_parameter"
    assert value(key, Lambda=Q_(5, "1/mm")) == pytest.approx(expected, abs=1e-4)


def test_the_ground_distance_of_a_radar_target() -> None:
    # Equation 3 of Gao et al. (2005), with the height of the beam.
    radius = 4 / 3 * 6374
    angle = math.radians(0.5)
    height = value(
        "rinehart2010_radar_beam_height",
        "km",
        r=Q_(230, "km"),
        phi=Q_(angle, "rad"),
        H_0=Q_(0, "km"),
    )
    found = value(
        "gao2005_radar_ground_distance",
        "km",
        r=Q_(230, "km"),
        theta=Q_(angle, "rad"),
        a_e=Q_(radius, "km"),
    )
    expected = radius * math.asin(230 * math.cos(angle) / (radius + height))
    assert found == pytest.approx(expected, rel=1e-12)


def test_the_vertically_integrated_liquid() -> None:
    def content(level: float) -> float:
        return value("stumpf2004_rain_water_content", "g/m^3", Z=Q_(level, "dBZ"))

    # The distribution of Marshall and Palmer gives the same coefficient.
    water = value("marshall_palmer1948_rain_water_content", "g/m^3", R=Q_(20, MM_H))
    z = F["marshall_palmer1948_reflectivity_factor"].evaluate(R=Q_(20, MM_H))
    assert content(z.to("dBZ").magnitude) == pytest.approx(water, rel=2e-3)
    # Above 56 dBZ, ice: the content stays.
    assert content(56) == pytest.approx(5.452, abs=1e-3)
    assert content(65) == content(60) == pytest.approx(content(56))
    layer = value(
        "stumpf2004_vertically_integrated_liquid_of_layer",
        "kg/m^2",
        Z_1=Q_(0, MM6_M3),
        Z_2=Q_(2e4, MM6_M3),
        dh=Q_(500, "m"),
    )
    assert layer == pytest.approx(3.44e-6 * 1e4 ** (4 / 7) * 500)


def test_a_z_r_relation_gives_the_rate_back() -> None:
    # 40 dBZ is 11.5 mm/h for 200 R^1.6.
    relation = F["fmh11_marshall_palmer_z_r"]
    inverse = invert(relation, "R", output=relation.inputs[0], input=relation.output)
    rate = inverse.evaluate(Z=Q_(1e4, MM6_M3))
    assert rate.to(MM_H).magnitude == pytest.approx((1e4 / 200) ** (1 / 1.6))


def test_a_reflectivity_factor_reads_and_writes_in_dbz() -> None:
    relation = F["fmh11_marshall_palmer_z_r"]
    level = relation.evaluate(R=Q_(10, MM_H)).to("dBZ")
    assert level.magnitude == pytest.approx(10 * math.log10(200 * 10**1.6))
    name = "jpole_z_zdr_brandes_rainfall_rate"
    linear = value(name, MM_H, Z=Q_(1e4, MM6_M3), Z_dr=2)
    levels = {"Z": Q_(40, "dBZ"), "Z_dr": Q_(10 * math.log10(2), "dB")}
    assert value(name, MM_H, **levels) == pytest.approx(linear)
    # A number without unit is not a reflectivity factor.
    with pytest.raises(pint.DimensionalityError):
        value(name, MM_H, Z=40, Z_dr=2)
    kinds = CATALOG.kinds
    assert "DeciBZ" in kinds["RadarReflectivityFactor"].applicable_units
    assert "DeciBZ" not in kinds["Volume"].applicable_units


def test_the_rain_from_a_polarimetric_radar() -> None:
    phase = Q_(1, "degree/km")
    for name, rate in (("equilibrium", 44.0), ("brandes", 45.3)):
        found = value(f"jpole_kdp_{name}_rainfall_rate", MM_H, K_DP=phase)
        assert found == pytest.approx(rate)
        negative = value(f"jpole_kdp_{name}_rainfall_rate", MM_H, K_DP=-phase)
        assert math.isnan(negative)
    found = value(
        "jpole_z_zdr_brandes_rainfall_rate", MM_H, Z=Q_(1e4, MM6_M3), Z_dr=1.5
    )
    assert found == pytest.approx(0.0149 * 1e4**0.752 * 1.5**-1.24)
    found = value(
        "jpole_z_zdr_equilibrium_rainfall_rate", MM_H, Z=Q_(1e4, MM6_M3), Z_dr=1.5
    )
    assert found == pytest.approx(0.0142 * 1e4**0.77 * 1.5**-1.67)


# --- Attenuation, start and energy of the rain ------------------------


@pytest.mark.parametrize(
    ("frequency", "expected"),
    # Table 5 of ITU-R P.838-3: k_H, alpha_H, k_V, alpha_V.
    [(10, (0.01217, 1.2571, 0.01129, 1.2156))],
)
def test_the_attenuation_by_rain(
    frequency: float, expected: tuple[float, float, float, float]
) -> None:
    f = Q_(frequency, "GHz")
    k_h, a_h, k_v, a_v = (
        value(f"itu_r_p838_{name}", f=f)
        for name in (
            "coefficient_horizontal",
            "exponent_horizontal",
            "coefficient_vertical",
            "exponent_vertical",
        )
    )
    assert k_h == pytest.approx(expected[0], abs=6e-6)
    assert a_h == pytest.approx(expected[1], abs=6e-5)
    assert k_v == pytest.approx(expected[2], abs=6e-6)
    assert a_v == pytest.approx(expected[3], abs=6e-5)
    # ITU-Rpy 0.5.1 gives 0.6959 dB/km at 25 mm/h, horizontal.
    rain = Q_(25, MM_H)
    attenuation = "itu_r_p838_specific_attenuation"
    found = value(f"{attenuation}_horizontal", "dB/km", R=rain, f=f)
    assert found == pytest.approx(0.6959, abs=1e-4)
    assert value(attenuation, "dB/km", R=rain, k=k_h, alpha=a_h) == pytest.approx(found)
    found = value(f"{attenuation}_vertical", "dB/km", R=rain, f=f)
    assert found == pytest.approx(k_v * 25**a_v)
    k = {"k_H": k_h, "k_V": k_v}
    alpha = {"alpha_H": a_h, "alpha_V": a_v}
    for tilt, (one, other) in {0: (k_h, a_h), 90: (k_v, a_v)}.items():
        angles = {"theta": Q_(0, "degree"), "tau": Q_(tilt, "degree")}
        assert value("itu_r_p838_coefficient", **k, **angles) == pytest.approx(one)
        found = value("itu_r_p838_exponent", **k, **alpha, **angles)
        assert found == pytest.approx(other)
    angles = {"theta": Q_(30, "degree"), "tau": Q_(45, "degree")}
    circular = value("itu_r_p838_coefficient", **k, **angles)
    assert circular == pytest.approx((k_h + k_v) / 2)
    assert math.isnan(value("itu_r_p838_coefficient_vertical", f=Q_(0.5, "GHz")))


def test_the_start_of_the_rain_in_a_cloud() -> None:
    water, ocean, land = Q_(0.5, "g/kg"), Q_(50, "1/cm^3"), Q_(300, "1/cm^3")
    name = "khairoutdinov_kogan2000_autoconversion_rate"
    over_ocean = value(name, "1/s", q_l=water, N_c=ocean)
    assert over_ocean == pytest.approx(1350 * 5e-4**2.47 * 50**-1.79)
    # The more droplets, the smaller they are and the less it rains.
    ratio = over_ocean / value(name, "1/s", q_l=water, N_c=land)
    assert ratio == pytest.approx(6**1.79)
    collected = value(
        "khairoutdinov_kogan2000_accretion_rate", "1/s", q_l=water, q_r=water
    )
    assert collected == pytest.approx(67 * 5e-4**2.3)


def test_the_attenuations_of_two_polarizations_compare() -> None:
    names = ("horizontal", "vertical")
    one, other = (F[f"itu_r_p838_specific_attenuation_{p}"] for p in names)
    compared = compare(
        [other], one, {"RainfallRate": Q_([10.0], MM_H), "Frequency": Q_(10, "GHz")}
    )
    expected = 0.01129 * 10**1.2156 / (0.01217 * 10**1.2571) - 1
    assert compared.relative_deviations[other.key][0] == pytest.approx(
        expected, abs=1e-3
    )


def test_the_scheme_of_kessler() -> None:
    def converted(water: float) -> float:
        return value(
            "kessler1995_autoconversion_rate",
            "g/m^3/s",
            m=Q_(water, "g/m^3"),
            a=Q_(0.5, "g/m^3"),
            k_1=Q_(1e-3, "1/s"),
        )

    assert converted(0.4) == 0
    assert converted(1.5) == pytest.approx(1e-3)
    cloud, rain = Q_(1, "g/m^3"), Q_(2, "g/m^3")
    collected = value("kessler1995_accretion_rate", "g/m^3/s", m=cloud, M=rain, E=1)
    assert collected == pytest.approx(6.96e-4 * 8e6**0.125 * 2**0.875)
    # The fall speed of the drop of median volume, near that of Atlas et al.
    speed = value("kessler1995_rain_fall_speed", "m/s", M=rain)
    assert speed == pytest.approx(38.3 * (2 / 8e6) ** 0.125)
    slope = Q_((math.pi * 8e3 * 1e-3 / 2) ** 0.25, "1/mm")
    median = F["steiner2004_median_volume_diameter"].evaluate(
        Lambda=slope, mu=Q_(0, "")
    )
    atlas = value("atlas1973_raindrop_fall_speed", "m/s", D=median)
    assert speed == pytest.approx(atlas, rel=0.15)


def test_the_kinetic_energy_of_rain() -> None:
    def energy(rate: float) -> float:
        rain = Q_(rate, MM_H)
        return value("rusle2_unit_kinetic_energy_of_rain", "MJ/(hectare*mm)", R=rain)

    assert energy(0) == pytest.approx(0.29 * 0.28)
    assert energy(25) == pytest.approx(0.29 * (1 - 0.72 * math.exp(-2.05)))
    assert energy(500) == pytest.approx(0.29)


def test_look_alike_quantities_stay_apart() -> None:
    kinds = CATALOG.kinds
    # Rain feeds what takes any precipitation, snow does not feed rain.
    assert feeds("RainfallRate", "PrecipitationRate", kinds)
    assert not feeds("SnowfallRate", "RainfallRate", kinds)
    # The mean diameters of the rain are not the diameter of a drop.
    for name in ("RaindropMassWeightedMeanDiameter", "RaindropMedianVolumeDiameter"):
        assert not feeds(name, "RaindropDiameter", kinds)


def test_the_search_finds_the_rain() -> None:
    for words, name in {
        "Z-R relation": "rosenfeld1993_tropical_z_r",
        "Weibull distribution": "kelkar1961_number_in_class",
        "Marshall-Palmer": "marshall_palmer1948_slope",
        "Nyquist": "fmh11_maximum_unambiguous_velocity",
        "rain erosivity": "rusle2_unit_kinetic_energy_of_rain",
        "monsoon": "srivastava_kapoor1961_steady_z_r",
        "tropical rain": "thompson2015_tropical_ocean_z_r",
        "N0 jump": "waldvogel1974_slope",
        "VIL": "stumpf2004_vertically_integrated_liquid_of_layer",
    }.items():
        assert f"formulations.{name}" in CATALOG.search(words).refs
