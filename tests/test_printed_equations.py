# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Formulations against the equation their source prints.

Each case writes the equation again, with the numbers of the source, in plain
Python: a coefficient or an operator changed in the catalog shows here. For the
formulations no other test holds to within 1 % of each of their numbers; one
checked against printed values, or against another formulation, is tested where
its subject is.
"""

from math import atan, cos, exp, log, log10, pi, radians, sin, sqrt
from typing import Any

import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

F = catalog().formulations


def psi_m(zeta: float) -> float:
    """Large and Yeager (2004), equations 8c to 8e, for momentum."""
    if zeta >= 0:
        return -5 * zeta
    x = sqrt(sqrt(1 - 16 * zeta))
    return 2 * log((1 + x) / 2) + log((1 + x**2) / 2) - 2 * atan(x) + pi / 2


def psi_h(zeta: float) -> float:
    """The same, for heat and humidity."""
    return -5 * zeta if zeta >= 0 else 2 * log((1 + sqrt(1 - 16 * zeta)) / 2)


def threshold_fit(t_lm: float, u: float, g: float) -> float:
    """Schumann (2012), equations A16 to A19, with A1 for the liquid."""
    p_liq = 100 * exp(
        -6096.9385 / t_lm
        + 16.635794
        - 2.711193e-2 * t_lm
        + 1.673952e-5 * t_lm**2
        + 2.433502 * log(t_lm)
    )
    w = exp(0.384 * log(1 - u**2))
    f_1, f_2 = 5.686 + 0.6594 * log(g), (1 / 4 - (u - 1 / 2) ** 2) ** 4
    return t_lm - (1 - u) * p_liq / g - f_1 * u * (w - f_2 * (1 - w))


def at_2m(z_n: float, z_0ma: float, z_0: float, length: float) -> float:
    """The interpolation factor of the IFS at 2 m (CY49R1, 3.100 to 3.103),
    with its profile function for heat (3.22 and 3.24)."""

    def psi(z: float) -> float:
        zeta = z / length
        if zeta < 0:
            return 2 * log((1 + sqrt(1 - 16 * zeta)) / 2)
        decay = 2 / 3 * (zeta - 5 / 0.35) * exp(-0.35 * zeta)
        return -decay - exp(1.5 * log(1 + 2 / 3 * zeta)) - 2 / 3 * 5 / 0.35 + 1

    def profile(z: float) -> float:
        return log(z / z_0) - psi(z) + psi(z_0)

    f_2m = 2 / pi * atan(0.3 * (2 + z_0ma) / length)
    return profile(2 + z_0ma) / profile(z_n + z_0ma) * (1 - f_2m) + 0.75 * f_2m


def nn(value: float) -> tuple[float, str]:
    return value, ""


KG = "kg/kg"
#: Gamma R_d/g_n ln(p/p_s), and Gamma Phi_s/(g_n T_s), of the cases below ground.
Y_P = 0.0065 * 287.0597 / 9.80665 * log(1.275)
Y_0 = 0.0065 * 19000 / (9.80665 * 280)
C_DN, C_N, C_D = 1.2e-3, 1.1e-3, 1.4e-3

CASES: list[tuple[str, dict[str, tuple[float, str]], float]] = [
    # --- Large and Yeager (2004), pp. 9 and 10
    (
        "large_yeager2004_humidity_scale",
        {"C_E": nn(1.3e-3), "C_D": nn(1.5e-3), "q": (0.012, KG), "q_sat": (0.016, KG)},
        1.3e-3 / sqrt(1.5e-3) * (0.012 - 0.016),
    ),
    *(
        (
            "large_yeager2004_specific_humidity_at_wind_height",
            {
                "q": (0.012, KG),
                "q_s": (-1.5e-4, KG),
                "z_q": (2.0, "m"),
                "z_u": (10.0, "m"),
                "zeta_u": nn(5 * zeta),
                "zeta_q": nn(zeta),
            },
            0.012 + 1.5e-4 / 0.4 * (log(2 / 10) + psi_h(5 * zeta) - psi_h(zeta)),
        )
        for zeta in (-0.1, 0.1)
    ),
    (
        "large_yeager2004_potential_temperature_at_wind_height",
        {
            "theta": (290.0, "K"),
            "T_s": (0.1, "K"),
            "z_theta": (2.0, "m"),
            "z_u": (10.0, "m"),
            "zeta_u": nn(0.5),
            "zeta_theta": nn(0.1),
        },
        290 - 0.1 / 0.4 * (log(2 / 10) + psi_h(0.5) - psi_h(0.1)),
    ),
    *(
        (
            f"large_yeager2004_transfer_coefficient_{scalar}_at_height",
            {
                symbol: nn(C_N),
                "C_DN": nn(C_DN),
                "C_D": nn(C_D),
                "z_u": (20.0, "m"),
                "zeta_u": nn(zeta),
            },
            C_N
            * sqrt(C_D / C_DN)
            / (1 + C_N / (0.4 * sqrt(C_DN)) * (log(20 / 10) - psi_h(zeta))),
        )
        for scalar, symbol in (("humidity", "C_EN"), ("heat", "C_HN"))
        for zeta in (-0.5, 0.5)
    ),
    *(
        (
            "large_yeager2004_drag_coefficient_at_height",
            {"C_DN": nn(C_DN), "z_u": (20.0, "m"), "zeta_u": nn(zeta)},
            C_DN / (1 + sqrt(C_DN) / 0.4 * (log(20 / 10) - psi_m(zeta))) ** 2,
        )
        for zeta in (-0.5, 0.5)
    ),
    *(
        (
            "large_yeager2004_neutral_wind_10m",
            {
                "U": (8.0, "m/s"),
                "C_DN": nn(C_DN),
                "z_u": (20.0, "m"),
                "zeta_u": nn(zeta),
            },
            8 / (1 + sqrt(C_DN) / 0.4 * (log(20 / 10) - psi_m(zeta))),
        )
        for zeta in (-0.5, 0.5)
    ),
    (
        "large_yeager2004_stability_parameter",
        {
            "z": (10.0, "m"),
            "u_s": (0.3, "m/s"),
            "T_s": (-0.1, "K"),
            "theta_v": (295.0, "K"),
            "q_s": (-2e-4, KG),
            "q": (0.012, KG),
            "g": (9.8, "m/s**2"),
        },
        0.4 * 9.8 * 10 / 0.3**2 * (-0.1 / 295 - 2e-4 / (0.012 + 1 / 0.608)),
    ),
    *(
        (
            "large_yeager2004_neutral_transfer_coefficient_heat",  # 6c and 6d
            {"C_DN": nn(C_DN), "zeta": nn(zeta)},
            factor / 1000 * sqrt(C_DN),
        )
        for zeta, factor in ((1e-3, 18.0), (-1e-3, 32.7))
    ),
    # --- Pressure and geopotential: FULL-POS, Trenberth et al. (1993)
    (
        "ecmwf_geopotential_below_ground",
        {
            "p": (102000.0, "Pa"),
            "p_s": (80000.0, "Pa"),
            "Phi_s": (19000.0, "m**2/s**2"),
            "T_s": (280.0, "K"),
        },
        19000 - 287.0597 * 280 * log(1.275) * (1 + Y_P / 2 + Y_P**2 / 6),
    ),
    (
        "fullpos_mean_sea_level_pressure",
        {"p_s": (80000.0, "Pa"), "Phi_s": (19000.0, "m**2/s**2"), "T_s": (280.0, "K")},
        80000 * exp(19000 / (287.0597 * 280) * (1 - Y_0 / 2 + Y_0**2 / 3)),
    ),
    (
        "itu_r_p835_pressure",  # 3g
        {"H": (80.0, "km")},
        0.03956649 * (214.65 / (214.65 - 2 * (80 - 71))) ** (-34.1632 / 2),
    ),
    # --- Interpolation between levels
    (
        "log_pressure_interpolation_wind",
        {
            "p": (900.0, "hPa"),
            "p_1": (1000.0, "hPa"),
            "p_2": (850.0, "hPa"),
            "u_1": (5.0, "m/s"),
            "u_2": (12.0, "m/s"),
        },
        5 + (12 - 5) * (log(900) - log(1000)) / (log(850) - log(1000)),
    ),
    (
        "pressure_interpolation_mixing_ratio",
        {
            "p": (900.0, "hPa"),
            "p_1": (1000.0, "hPa"),
            "p_2": (850.0, "hPa"),
            "r_1": (0.012, KG),
            "r_2": (0.006, KG),
        },
        0.012 - 0.006 * 100 / 150,
    ),
    # --- Guide to Instruments and Methods of Observation (WMO-No. 8)
    (
        "wmo_saturation_vapour_pressure_ice_definition",  # 4.A.10
        {"r_i": (0.002, KG), "p": (800.0, "hPa")},
        0.002 * 800 / (0.62198 + 0.002),
    ),
    *(
        (
            "wmo_normal_gravity_smithsonian",  # 12.14
            {"phi": (phi, "deg")},
            9.80616
            * (
                1
                - 0.0026373 * cos(2 * radians(phi))
                + 0.0000059 * cos(2 * radians(phi)) ** 2
            ),
        )
        for phi in (0.0, 30.0, 90.0)
    ),
    (
        "wmo_effective_radius_mahoney",  # 12.15
        {"phi": (60.0, "deg")},
        6378.137 / (1.006803 - 0.006706 * sin(radians(60)) ** 2),
    ),
    (
        "wmo_sea_level_pressure",  # 3.2
        {
            "p_s": (900.0, "hPa"),
            "H_p": (1000.0, "m"),
            "T_s": (300.0, "K"),
            "e_s": (25.0, "hPa"),
        },
        900 * exp(9.80665 * 1000 / (287.05 * (300 + 0.0065 * 1000 / 2 + 25 * 0.12))),
    ),
    (
        "wmo_sea_level_pressure_log10",  # 3.1
        {
            "p_s": (900.0, "hPa"),
            "H_p": (1000.0, "m"),
            "T_s": (300.0, "K"),
            "e_s": (25.0, "hPa"),
        },
        900 * 10 ** (0.0148275 * 1000 / (300 + 0.0065 * 1000 / 2 + 25 * 0.12)),
    ),
    # --- Saturation and sea water
    (
        "marti_mauersberger1993",
        {"T": (200.0, "K")},
        10 ** (-2663.5 / 200 + 12.537),
    ),
    (
        "goff_gratch1946",
        {"T": (233.15, "K")},
        10
        ** (
            -7.90298 * (373.16 / 233.15 - 1)
            + 5.02808 * log10(373.16 / 233.15)
            - 1.3816e-7 * (10 ** (11.344 * (1 - 233.15 / 373.16)) - 1)
            + 8.1328e-3 * (10 ** (-3.49149 * (373.16 / 233.15 - 1)) - 1)
            + log10(1013.246)
        ),
    ),
    (
        "vaisala2013_dew_point",  # 7
        {"e": (20.0, "hPa")},
        240.7263 / (7.591386 / log10(20 / 6.116441) - 1),
    ),
    (
        "robinson1954_vapour_pressure_ratio",
        {"Cl": (19.0, "permille")},
        1 - 9.206e-4 * 19 - 2.36e-6 * 19**2,
    ),
    (
        "nayar2016_vapour_pressure_ratio",  # 5
        {"S": (100.0, "g/kg")},
        exp(-4.5818e-4 * 100 - 2.0443e-6 * 100**2),
    ),
    (
        "dickson2007_osmotic_coefficient",  # 4
        {"m": (4.0, "mol/kg")},
        0.90799 - 0.08992 * 2 + 0.18458 * 2**2 - 0.07395 * 2**3 - 0.00221 * 2**4,
    ),
    (
        "millero_leung1976_vapour_pressure",  # 108
        {"p_0": (17.535, "mmHg"), "t": (20.0, "degC"), "S": (35.0, "permille")},
        17.535
        + (-2.3311e-3 - 1.4799e-4 * 20 - 7.520e-6 * 20**2 - 5.5185e-8 * 20**3) * 35
        + (-1.1320e-5 - 8.7086e-6 * 20 + 7.4936e-7 * 20**2 - 2.6327e-8 * 20**3)
        * 35**1.5,
    ),
    # --- Contrails
    (
        "schumann1996_emission_index_water_vapour",  # 29
        {"m_H": (0.14, KG)},
        0.14 * 18.016 / (2 * 1.008),
    ),
    *(
        (
            "schumann2012_threshold_temperature_fit",  # A16 to A19
            {"T_LM": (228.0, "K"), "U": nn(u), "G": (g, "Pa/K")},
            threshold_fit(228.0, u, g),
        )
        for u, g in ((0.4, 1.5), (0.9, 4.0))
    ),
    (
        "schumann1996_maximum_threshold_temperature_ice_fit",  # 32
        {"G": (4.0, "Pa/K")},
        -43.36 + 9.08 * log(4 - 0.02) + 0.49 * log(4 - 0.02) ** 2,
    ),
    (
        "appleman1953_available_moisture",
        {"w_sw": (0.4, "g/kg"), "f_w": (60.0, "percent"), "dT": (10.0, "K")},
        0.0336 - 0.4 * (1 - 0.6) / 10,
    ),
    # --- Surface layer and evaporation duct
    *(
        (
            "carl1973_gradient_function_momentum_unstable",
            {"zeta": nn(zeta)},
            (1 - 16 * zeta) ** (-1 / 3),
        )
        for zeta in (-0.01, -1.0)
    ),
    *(
        # The smaller of the two laws, on both sides of where they cross.
        (key, {"R_r": nn(r_r)}, min(a, b * r_r**-p))
        for key, a, b, p, near in (
            ("coare36_roughness_length_heat", 1.6e-4, 5.8e-5, 0.72, 0.2443),
            ("fairall2003_roughness_length_heat", 1.1e-4, 5.5e-5, 0.6, 0.31498),
        )
        for r_r in (0.995 * near, 1.005 * near)
    ),
    (
        "coare36_specific_humidity_at_height",  # neutral
        {
            "q": (0.012, KG),
            "q_s": (-1.5e-4, KG),
            "z_q": (2.0, "m"),
            "z_t": (2.0, "m"),
            "z_r": (10.0, "m"),
            "L": (1e12, "m"),
        },
        0.012 - 1.5e-4 / 0.4 * log(10 / 2),
    ),
    (
        "fairall1978_bulk_stability_parameter",  # 21
        {
            "z": (10.0, "m"),
            "T": (290.0, "K"),
            "g": (9.8, "m/s**2"),
            "C_UN": nn(0.035),
            "C_TN": nn(1.3e-3),
            "theta": (289.0, "K"),
            "theta_0": (291.0, "K"),
            "r": (8.0, "g/kg"),
            "r_0": (11.0, "g/kg"),
            "U": (6.0, "m/s"),
        },
        0.35 * 9.8 * 10 / 290 * sqrt(1.3e-3) / 0.035 * (-2 + 0.18 * -3) / 6**2,
    ),
    (
        "frederickson1994_temperature_scale",  # 1
        {
            "T": (289.0, "K"),
            "T_0": (291.0, "K"),
            "z": (10.0, "m"),
            "z_0H": (1e-4, "m"),
            "Psi_H": nn(0.5),
        },
        -2 * 0.4 / (log(10 / 1e-4) - 0.5),
    ),
    *(
        ("paulus1989_profile_function", {"zeta": nn(zeta)}, expected)  # step 5
        for zeta, expected in (
            (-0.005, 4.5 * 0.005),
            (-0.02, 10 ** (1.02 * log10(0.02) + 0.69)),
            (-0.05, 10 ** (0.776 * log10(0.05) + 0.306)),
            (-0.3, 10 ** (0.63 * log10(0.3) + 0.16)),
            (-1.8, 10 ** (0.414 * log10(1.8) + 0.16)),
            (-3.0, 2.0),
        )
    ),
    (
        "ecmwf_ifs_bulk_richardson_number_dry_static_energy",  # 3.27
        {
            "z_n": (10.0, "m"),
            "U_n": (5.0, "m/s"),
            "s_n": (2.90e5, "J/kg"),
            "s_surf": (2.92e5, "J/kg"),
            "q_n": (0.008, KG),
            "q_surf": (0.012, KG),
        },
        9.80665
        * 10
        / 5**2
        * (
            2 * (2.90e5 - 2.92e5) / (2.90e5 + 2.92e5 - 9.80665 * 10)
            + (461.525 / 287.0597 - 1) * (0.008 - 0.012)
        ),
    ),
    *(
        (
            f"ecmwf_ifs_{quantity}_2m",  # 3.98 to 3.103
            {
                f"{s}_surf": (surface, unit),
                f"{s}_n": (level, unit),
                "z_n": (10.0, "m"),
                "z_0ma": (0.1, "m"),
                z_0: (1e-3, "m"),
                "L": (length, "m"),
            },
            surface + (level - surface) * at_2m(10.0, 0.1, 1e-3, length),
        )
        for quantity, s, z_0, surface, level, unit in (
            ("specific_humidity", "q", "z_0Q", 0.012, 0.008, KG),
            ("dry_static_energy", "s", "z_0H", 2.90e5, 2.93e5, "J/kg"),
        )
        for length in (-20.0, 5.0)
    ),
    (
        "ecmwf_ifs_roughness_length_humidity_sea_simplified",  # 3.34
        {"u_s": (0.3, "m/s"), "z_0M": (2e-4, "m")},
        sqrt(0.62 * 1.5e-5 / 0.3 * 2e-4),
    ),
]


@pytest.mark.parametrize(
    ("key", "inputs", "expected"),
    CASES,
    ids=[f"{key}-{n}" for n, (key, _, _) in enumerate(CASES)],
)
def test_a_formulation_is_the_equation_of_its_source(
    key: str, inputs: dict[str, tuple[float, str]], expected: float
) -> None:
    f = F[key]
    quantities: dict[str, Any] = {name: Q_(*given) for name, given in inputs.items()}
    # The scale is that of the source: the equation is compared, not a conversion.
    found = f.evaluate(outside="ignore", scale="ignore", **quantities)
    assert float(found.magnitude) == pytest.approx(expected, rel=1e-9)
