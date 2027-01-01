# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the general equations, and for the formulas linked to them.

Every link of the bundled catalog is checked here: the formula is put back
into the equation, under the conditions the link states, with the
derivatives SymPy computes. What must vanish is evaluated with 30 digits
at values drawn for each symbol, rather than simplified. For an
approximate link, this covers what the formula keeps; what it leaves out
is measured apart, against the exact solution.
"""

import dataclasses
import math
import random
from collections.abc import Callable
from typing import Any

import mpmath
import numpy as np
import pytest
import sympy
from sympy.core.function import AppliedUndef

from nomogram.catalog import CatalogError, catalog, load_catalog
from nomogram.general import GeneralEquation, SpecialCase
from nomogram.inversion import invert
from nomogram.model import AssumptionStatus, Formulation
from nomogram.units import Q_

CATALOG = catalog()
EQUATIONS = CATALOG.general_equations


def s(names: str) -> Any:
    """Symbols as the formulas have them: real."""
    return sympy.symbols(names, real=True)


def stable(zeta: Any) -> Any:
    """A profile function for the tests: that of phi = 1 + 5 zeta."""
    return -5 * zeta


def formula(key: str, **values: Any) -> Any:
    """The expression of a formulation, symbols replaced by expressions.

    The profile functions it calls are replaced by :func:`stable`.
    """
    expression = CATALOG.formulations[key].written_expression
    expression = expression.replace(
        lambda e: isinstance(e, AppliedUndef), lambda e: stable(e.args[0])
    )
    assert set(values) <= {x.name for x in expression.free_symbols}
    return expression.subs({s(k): v for k, v in values.items()}, simultaneous=True)


def size(expression: Any, seed: int = 0) -> float:
    """What is left of an expression that should vanish, relative to its terms."""
    draw = random.Random(seed)
    symbols = sorted(expression.free_symbols, key=str)
    terms = sympy.Add.make_args(expression)
    compute = sympy.lambdify(symbols, [expression, *terms], "mpmath")
    with mpmath.workdps(30):
        values = [mpmath.mpf(draw.randint(1100, 1900)) / 1000 for _ in symbols]
        left, *parts = (abs(v) for v in compute(*values))
        return float(left / max(*parts, mpmath.mpf(1e-30)))


# --- Hydrostatic equation -------------------------------------------------


def gradient(key: str, p_b: str, beta: str, t_b: str, gas: Any) -> list[Any]:
    """p(H) with T linear in H: dp/dH = -rho g, and p(H_b) = p_b."""
    p, (h, h_b) = formula(key), s("H H_b")
    temperature = s(t_b) + s(beta) * (h - h_b) if beta else s(t_b)
    return [
        p.diff(h) + p / (gas * temperature) * s("g_n"),
        p.subs(h, h_b) - s(p_b),
    ]


def below_ground() -> tuple[Any, Any]:
    """Temperature and geopotential at the pressure p, below the ground."""
    return (
        formula("ecmwf_temperature_below_ground_exact"),
        formula("ecmwf_geopotential_below_ground_exact"),
    )


def sea_level_exact() -> list[Any]:
    """The column between the ground and the sea, at the geopotential phi."""
    phi, phi_s, t_s, gamma, g, r = s("phi Phi_s T_s Gamma g_n R_d")
    p = formula("ecmwf_mean_sea_level_pressure_exact", Phi_s=phi_s - phi)
    temperature = t_s + gamma / g * (phi_s - phi)
    return [p.diff(phi) + p / (r * temperature), p.subs(phi, phi_s) - s("p_s")]


def temperature_exact() -> list[Any]:
    """dT/dPhi = -Gamma/g, with dPhi = -dp/rho."""
    temperature, _ = below_ground()
    p, p_s, gamma, g, r = s("p p_s Gamma g_n R_d")
    lapse = -gamma / g * -r * temperature / p
    return [temperature.diff(p) - lapse, temperature.subs(p, p_s) - s("T_s")]


def geopotential_exact() -> list[Any]:
    temperature, phi = below_ground()
    p, p_s, r = s("p p_s R_d")
    return [phi.diff(p) + r * temperature / p, phi.subs(p, p_s) - s("Phi_s")]


def logarithmic_height() -> list[Any]:
    """p dZ/dp = -R T/g is the same at every pressure, and Z passes by both levels."""
    z, (p, p_1, p_2) = (
        formula("log_pressure_interpolation_geopotential_height"),
        s("p p_1 p_2"),
    )
    return [
        (p * z.diff(p)).diff(p),
        z.subs(p, p_1) - s("Z_1"),
        z.subs(p, p_2) - s("Z_2"),
    ]


def hypsometric() -> list[Any]:
    p, dz = formula("wmo_hypsometric_pressure"), s("dZ")
    return [p.diff(dz) + s("g_n") * p / (s("R") * s("T_v")), p.subs(dz, 0) - s("p_1")]


def geopotential_of_layer() -> list[Any]:
    phi, p = formula("ecmwf_ifs_hypsometric_geopotential"), s("p_2")
    return [phi.diff(p) + s("R_d") * s("T_v") / p, phi.subs(p, s("p_1")) - s("Phi_1")]


def scale_height() -> list[Any]:
    p, g, r, t = s("p g R T")
    gradient = -p / (r * t) * g
    return [formula("iso2533_pressure_scale_height") + p / gradient]


def ice_load() -> list[Any]:
    """The water between the two levels weighs what the ice does."""
    added = formula("effective_sea_level_under_ice") - s("eta")
    return [s("rho") * s("g") * added - s("p_i")]


def water_of_layer() -> list[Any]:
    """dW = -rho q dz = q dp / g, from the top of the layer."""
    w, (p_b, p_t) = formula("precipitable_water_of_layer"), s("p_b p_t")
    return [w.diff(p_b) - s("q") / s("g_n"), w.subs(p_b, p_t)]


def aerosol_of_layer() -> list[Any]:
    tau, (p_1, p_2) = formula("aerosol_optical_depth_of_layer"), s("p_1 p_2")
    return [tau.diff(p_2) - s("q") * s("beta") / s("g"), tau.subs(p_2, p_1)]


def buoyancy_of_layer() -> list[Any]:
    """dE = g (T_vp - T_ve)/T_ve dz, with dz = -R_d T_ve/(g p) dp."""
    energy, (p_b, p_t) = formula("parcel_buoyancy_energy_of_layer"), s("p_b p_t")
    t_p, t_e, r, g = s("T_vp T_ve R_d g")
    dz = -r * t_e / (g * p_t)
    return [
        energy.diff(p_t) - g * (t_p - t_e) / t_e * dz,
        energy.subs(p_t, p_b),
    ]


# --- Clausius-Clapeyron equation ------------------------------------------


def vapour(key: str, e_0: str, latent: Any) -> list[Any]:
    """de/dT = L e / (R_v T^2), and e(T_0) = e_0."""
    e, t = formula(key), s("T")
    return [
        e.diff(t) - latent * e / (s("R_v") * t**2),
        e.subs(t, s("T_0")) - s(e_0),
    ]


def linear(latent: Any, change: Any) -> Any:
    return latent - change * (s("T") - s("T_0"))


# --- Surface layer --------------------------------------------------------


def profile(z: Any, z_0: Any, scale: Any, k: Any, length: Any = None) -> Any:
    """A profile whose gradient is scale phi / (k z), phi = 1 + 5 z/L.

    Zero at z_0 in neutral conditions (no length); otherwise, as the
    formulas write it, 5 z_0/L is left out there.
    """
    x = s("x")
    neutral = scale / k * sympy.integrate(1 / x, (x, z_0, z))
    return neutral if length is None else neutral + scale / k * 5 * z / length


def similarity(values: Any, z: Any, scale: Any, k: Any, length: Any) -> Any:
    """k z/scale d(values)/dz - phi: zero for a solution."""
    return k * z / scale * values.diff(z) - (1 + 5 * z / length)


def test_the_profile_of_these_tests_solves_the_equation() -> None:
    z, z_0, u, k, length = s("z z_0 u k L")
    assert size(similarity(profile(z, z_0, u, k, length), z, u, k, length)) < 1e-25
    assert size(profile(z_0, z_0, u, k)) < 1e-25
    # What the profile leaves out at the roughness length, in the speed: for
    # z_0 = 0.1 mm and L = 20 m, 6e-5 u_s.
    left = profile(z_0, z_0, u, k, length)
    values = {z_0: 1e-4, length: 20, k: 0.4, u: 1}
    assert float(left.subs(values)) == pytest.approx(6.25e-5)


def scale_from_profile(key: str, scale: str, value: str, base: str, z_0: str) -> Any:
    """A scale computed back from the profile it gives."""
    f = CATALOG.formulations[key].coefficients
    k = s("kappa" if "kappa" in {c.identifier for c in f} else "k")
    ratio = s("alpha") if "alpha" in {c.identifier for c in f} else 1
    z, length, x = s("z L x")
    bias = s(base) if base else 0
    psi = {"u_s": "Psi_M"}.get(scale, "Psi_H")
    there = bias + profile(z, s(z_0), x / ratio, k, length)
    return [formula(key, **{value: there, psi: stable(z / length)}) - x]


def wind_profile(key: str, base: str) -> list[Any]:
    z, length, u, z_0 = s("z L u_s z_0M")
    k = s("kappa") if key.startswith("fairall") else s("k")
    wind = formula(key, Psi_M=stable(z / length))
    bias = s(base) if base else 0
    return [
        similarity(wind, z, u, k, length),
        wind - bias - profile(z, z_0, u, k, length),
    ]


def temperature_profile(key: str, base: str, z_0: str) -> list[Any]:
    z, length, scale = s("z L T_s")
    k, alpha = (s("kappa"), s("alpha")) if base else (s("k"), 1)
    theta = formula(key, Psi_H=stable(z / length))
    bias = s(base) if base else 0
    return [
        similarity(theta, z, scale / alpha, k, length),
        theta - bias - profile(z, s(z_0), scale / alpha, k, length),
    ]


def drag(key: str, k: str, z: Any, z_0: str) -> list[Any]:
    """C = (u_s / U)^2, with the neutral wind."""
    return [formula(key) - (s("u") / profile(z, s(z_0), s("u"), s(k))) ** 2]


def coare_friction() -> list[Any]:
    u, k, z, z_0, length = s("x k z_u z_0M L")
    return [formula("coare36_friction_velocity", S=profile(z, z_0, u, k, length)) - u]


def coare_wind() -> list[Any]:
    z, z_u, u, k, length, wind, gusty = s("z_r z_u u_s k L U S")
    found = formula("coare36_wind_speed_at_height")
    return [
        similarity(found, z, u * wind / gusty, k, length),
        found.subs(z, z_u) - wind,
    ]


def coare_neutral_wind() -> list[Any]:
    f = formula("coare36_equivalent_neutral_wind_10m")
    u, k, wind, gusty, z_0 = s("u_s k U S z_0M")
    return [f - wind / gusty * profile(s("z_10"), z_0, u, k)]


def large_yeager() -> list[Any]:
    u, k, z, z_0, length = s("x kappa z_u z_0 L")
    neutral = profile(s("z_10"), z_0, u, k)
    values = {
        "U": profile(z, z_0, u, k, length),
        "C_DN": (u / neutral) ** 2,
        "zeta_u": z / length,
    }
    found = formula("large_yeager2004_neutral_wind_10m", **values)
    # z_10 > z_0, which the draw of the values does not know.
    return [(found - neutral).subs(z_0, s("z_10") / 100)]


def aerodynamic_resistance() -> list[Any]:
    """The difference over the kinematic flux, u_s theta_s."""
    u, scale, k, d, z_m, z_h = s("u theta_s kappa d z_m z_h")
    values = {"z_m": z_m + d, "z_h": z_h + d}
    wind = profile(z_m, s("z_0m"), u, k)
    difference = profile(z_h, s("z_0h"), scale, k)
    found = formula("fao56_aerodynamic_resistance", **values, u_z=wind)
    return [found - difference / (u * scale)]


def coare_heat_coefficient() -> list[Any]:
    u, scale, k = s("u theta_s k")
    wind = profile(sympy.Integer(10), s("z_0M"), u, k)
    difference = profile(sympy.Integer(10), s("z_0T"), scale, k)
    found = formula("coare36_neutral_transfer_coefficient_heat")
    return [found - u * scale / (wind * difference)]


def coare_temperature_scale() -> list[Any]:
    """With theta = T + g z/c_pa."""
    x, k, z, z_0, length, g, c, surface = s("x k z_t z_0T L g c_pa T_surf")
    air = surface + profile(z, z_0, x, k, length) - g * z / c
    return [formula("coare36_temperature_scale", T=air) - x]


def coare_temperature() -> list[Any]:
    z, z_t, k, scale, length, g, c = s("z_r z_t k T_s L g c_pa")
    found = formula("coare36_temperature_at_height")
    return [
        similarity(found + g * z / c, z, scale, k, length),
        found.subs(z, z_t) - s("T"),
    ]


# --- Attenuation and radiative transfer -----------------------------------


def decay(expression: Any, x: str, rate: Any, start: Any) -> list[Any]:
    """dF/dx = -rate F, from F(0) = start."""
    path = s(x)
    return [expression.diff(path) + rate * expression, expression.subs(path, 0) - start]


def allard() -> list[Any]:
    """E x^2, which the spreading of the light leaves alone."""
    e, x = formula("allard1876_illuminance"), s("x")
    return decay(e * x**2, "x", s("sigma"), s("I"))


def allard_range() -> list[Any]:
    left, right = CATALOG.formulations[
        "allard1876_visual_range_of_light"
    ].equation_members
    return [left - s("E_t"), *decay(right * s("x") ** 2, "x", s("sigma"), s("I"))]


def optical_range() -> list[Any]:
    found = formula("wmo2024_meteorological_optical_range")
    return [sympy.exp(-s("sigma") * found) - s("epsilon")]


def transmissometer() -> list[Any]:
    sigma, a = s("sigma a")
    key = "wmo2024_meteorological_optical_range_transmissometer"
    found = formula(key, T=sympy.exp(-sigma * a))
    return [sympy.exp(-sigma * found) - s("epsilon")]


def two_bands() -> list[Any]:
    light, r = formula("paulson_simpson1977_solar_fraction"), s("R")
    return [
        light.diff(r, 2),  # a mean of the two bands
        *decay(light.subs(r, 1), "z", 1 / s("xi_0"), 1),
        *decay(light.subs(r, 0), "z", 1 / s("xi_1"), 1),
    ]


def three_bands() -> list[Any]:
    """Each band apart: the other two without light."""
    light = formula("ecmwf_ifs_solar_fraction_in_sea")
    found = []
    for i in (1, 2, 3):
        others = {s(f"a_{j}"): 0 for j in (1, 2, 3) if j != i}
        found += decay(light.subs(others), "z", s(f"b_{i}"), s(f"a_{i}"))
    return found


def beam(entering: Any, source: Any, depth: Any) -> Any:
    """The solution of the transfer equation for a constant source, mu = 1."""
    return entering * sympy.exp(-depth) + source * (1 - sympy.exp(-depth))


def test_the_beam_of_these_tests_solves_the_equation() -> None:
    entering, source, t = s("I_0 J t")
    found = beam(entering, source, t)
    assert size(found.diff(t) + found - source) < 1e-25
    assert found.subs(t, 0) == entering


def contrast(key: str, background: Any) -> list[Any]:
    """The contrast of an object of radiance L_o against its background."""
    horizon, thing, x = s("L_h L_o x")
    depth = s("sigma") * x
    near = (thing - background) / background
    seen, behind = beam(thing, horizon, depth), beam(background, horizon, depth)
    return [formula(key, C_0=near) - (seen - behind) / behind]


def cloudy() -> list[Any]:
    """The clear radiance below the cloud, the cloud, the air above."""
    depth, below, cloud, above, t_ac = s("tau B B_c R_ac t_ac")
    values = {"e_c": 1 - sympy.exp(-depth), "R_clr": above + t_ac * below}
    found = formula("acha_cloudy_radiance", **values)
    return [found - above - t_ac * beam(below, cloud, depth)]


def emissivity(key: str, depth: Any) -> list[Any]:
    """What the cloud emits over the radiance of a black body."""
    return [formula(key) - beam(0, s("B"), depth) / s("B")]


def cloud_depth() -> list[Any]:
    tau, mu = s("tau mu")
    found = formula("acha_infrared_optical_depth", e_c=1 - sympy.exp(-tau / mu))
    return [found - tau]


def second_channel() -> list[Any]:
    tau, beta = s("tau beta")
    found = formula("acha_emissivity_second_channel", e_1=1 - sympy.exp(-tau))
    return [found - beam(0, 1, beta * tau)]


def at_sensor() -> list[Any]:
    """The radiance leaving the surface, through the air, which emits too."""
    depth, air, down, black, epsilon = s("t J L_down B epsilon")
    leaving = epsilon * black + (1 - epsilon) * down
    values = {"tau": sympy.exp(-depth), "L_up": beam(0, air, depth)}
    found = formula("cristobal2018_sensor_radiance", **values)
    return [found - beam(leaving, air, depth)]


def from_sensor() -> list[Any]:
    """The same radiance, for the Planck law of a band, K_1/(exp(K_2/T) - 1)."""
    t, k_1, k_2 = s("T K_1 K_2")
    seen = formula("cristobal2018_sensor_radiance", B=k_1 / (sympy.exp(k_2 / t) - 1))
    return [formula("sekertekin2020_lst_radiative_transfer", L=seen) - t]


R = s("R")
R_USSA = s("R_star") / s("M_0")
#: By equation, then by formula, what vanishes when the formula solves it.
CHECKS: dict[str, dict[str, Callable[[], list[Any]]]] = {
    "hydrostatic": {
        "iso2533_pressure_layer_gradient": lambda: gradient(
            "iso2533_pressure_layer_gradient", "p_b", "beta", "T_b", R
        ),
        "ussa1976_pressure_layer_gradient": lambda: gradient(
            "ussa1976_pressure_layer_gradient", "P_b", "L", "T_b", R_USSA
        ),
        "iso2533_pressure_layer_isothermal": lambda: gradient(
            "iso2533_pressure_layer_isothermal", "p_b", "", "T", R
        ),
        "ussa1976_pressure_layer_isothermal": lambda: gradient(
            "ussa1976_pressure_layer_isothermal", "P_b", "", "T_b", R_USSA
        ),
        "wmo_hypsometric_pressure": hypsometric,
        "ecmwf_ifs_hypsometric_geopotential": geopotential_of_layer,
        "ecmwf_mean_sea_level_pressure_exact": sea_level_exact,
        "ecmwf_temperature_below_ground_exact": temperature_exact,
        "ecmwf_geopotential_below_ground_exact": geopotential_exact,
        "log_pressure_interpolation_geopotential_height": logarithmic_height,
        "iso2533_pressure_scale_height": scale_height,
        "effective_sea_level_under_ice": ice_load,
        "precipitable_water_of_layer": water_of_layer,
        "aerosol_optical_depth_of_layer": aerosol_of_layer,
        "parcel_buoyancy_energy_of_layer": buoyancy_of_layer,
    },
    "clausius_clapeyron": {
        "bechtold2015_saturation_vapour_pressure_constant_latent_heat": lambda: vapour(
            "bechtold2015_saturation_vapour_pressure_constant_latent_heat",
            "p_vs0",
            s("L_v0"),
        ),
        "ambaum2020_constant_latent_heat": lambda: vapour(
            "ambaum2020_constant_latent_heat", "e_s0", s("L_0")
        ),
        "ambaum2020": lambda: vapour(
            "ambaum2020", "e_s0", linear(s("L_0"), s("Delta_c"))
        ),
        "ambaum2020_ice": lambda: vapour(
            "ambaum2020_ice", "e_i0", linear(s("L_s0"), s("Delta_c"))
        ),
        "metpy171_saturation_vapour_pressure": lambda: vapour(
            "metpy171_saturation_vapour_pressure",
            "e_s0",
            linear(s("L_v0"), s("c_l") - s("c_pv")),
        ),
        "metpy171_saturation_vapour_pressure_ice": lambda: vapour(
            "metpy171_saturation_vapour_pressure_ice",
            "e_s0",
            linear(s("L_v0") + s("L_f"), s("c_i") - s("c_pv")),
        ),
    },
    "surface_layer_wind_gradient": {
        "businger1985_wind_profile": lambda: wind_profile(
            "businger1985_wind_profile", ""
        ),
        "fairall1978_wind_profile": lambda: wind_profile(
            "fairall1978_wind_profile", "U_0"
        ),
        "fairall1978_friction_velocity": lambda: scale_from_profile(
            "fairall1978_friction_velocity", "u_s", "U", "U_0", "z_0M"
        ),
        "frederickson1994_friction_velocity": lambda: scale_from_profile(
            "frederickson1994_friction_velocity", "u_s", "U", "U_0", "z_0M"
        ),
        "beljaars1992_neutral_drag_coefficient": lambda: drag(
            "beljaars1992_neutral_drag_coefficient", "k", s("z_1"), "z_0M"
        ),
        "coare36_neutral_drag_coefficient": lambda: drag(
            "coare36_neutral_drag_coefficient", "k", sympy.Integer(10), "z_0M"
        ),
        "log_layer_bottom_drag_coefficient": lambda: drag(
            "log_layer_bottom_drag_coefficient", "k", s("z_b"), "z_0"
        ),
        "coare36_friction_velocity": coare_friction,
        "coare36_wind_speed_at_height": coare_wind,
        "coare36_equivalent_neutral_wind_10m": coare_neutral_wind,
        "large_yeager2004_neutral_wind_10m": large_yeager,
        "fao56_aerodynamic_resistance": aerodynamic_resistance,
        "coare36_neutral_transfer_coefficient_heat": coare_heat_coefficient,
    },
    "surface_layer_temperature_gradient": {
        "businger1985_potential_temperature_profile": lambda: temperature_profile(
            "businger1985_potential_temperature_profile", "", "z_0M"
        ),
        "fairall1978_potential_temperature_profile": lambda: temperature_profile(
            "fairall1978_potential_temperature_profile", "theta_0", "z_0H"
        ),
        "fairall1978_potential_temperature_scale": lambda: scale_from_profile(
            "fairall1978_potential_temperature_scale", "T_s", "theta", "theta_0", "z_0H"
        ),
        "frederickson1994_temperature_scale": lambda: scale_from_profile(
            "frederickson1994_temperature_scale", "T_s", "T", "T_0", "z_0H"
        ),
        "coare36_temperature_scale": coare_temperature_scale,
        "coare36_temperature_at_height": coare_temperature,
        "fao56_aerodynamic_resistance": aerodynamic_resistance,
        "coare36_neutral_transfer_coefficient_heat": coare_heat_coefficient,
    },
    "beam_attenuation": {
        "beer_lambert_transmittance": lambda: decay(
            formula("beer_lambert_transmittance"), "m", s("tau"), 1
        ),
        "krisciunas_schaefer1991_direct_illuminance": lambda: decay(
            formula("krisciunas_schaefer1991_direct_illuminance"),
            "X",
            formula("optical_depth_from_magnitudes"),
            s("I_0"),
        ),
        "direct_transmittance_of_layer": lambda: decay(
            formula("direct_transmittance_of_layer"), "tau", 1 / s("mu_0"), 1
        ),
        "allard1876_illuminance": allard,
        "allard1876_visual_range_of_light": allard_range,
        "wmo2024_meteorological_optical_range": optical_range,
        "wmo2024_meteorological_optical_range_transmissometer": transmissometer,
        "exponential_light_fraction_at_depth": lambda: decay(
            formula("exponential_light_fraction_at_depth"), "z", s("K_d"), 1
        ),
        "euphotic_depth_from_attenuation": lambda: [
            sympy.exp(-s("K_PAR") * formula("euphotic_depth_from_attenuation")) - s("f")
        ],
        "paulson_simpson1977_solar_fraction": two_bands,
        "ecmwf_ifs_solar_fraction_in_sea": three_bands,
    },
    "radiative_transfer": {
        "koschmieder1924_apparent_contrast": lambda: contrast(
            "koschmieder1924_apparent_contrast", s("L_h")
        ),
        "douglas1977_apparent_contrast_ground": lambda: contrast(
            "douglas1977_apparent_contrast_ground", s("L_b")
        ),
        "acha_cloudy_radiance": cloudy,
        "acha_infrared_optical_depth": cloud_depth,
        "acha_emissivity_second_channel": second_channel,
        "smith_shi1992_cloud_emissivity": lambda: emissivity(
            "smith_shi1992_cloud_emissivity", s("k_abs") * s("W")
        ),
        "stephens1978_cloud_emissivity_downward": lambda: emissivity(
            "stephens1978_cloud_emissivity_downward", s("a") * s("W")
        ),
        "stephens1978_cloud_emissivity_upward": lambda: emissivity(
            "stephens1978_cloud_emissivity_upward", s("a") * s("W")
        ),
        "cristobal2018_sensor_radiance": at_sensor,
        "sekertekin2020_lst_radiative_transfer": from_sensor,
    },
}


@pytest.mark.parametrize(
    ("equation", "key"), [(e, k) for e, keys in CHECKS.items() for k in keys]
)
def test_the_formula_solves_the_equation(equation: str, key: str) -> None:
    for residual in CHECKS[equation][key]():
        assert size(residual) < 1e-12
        assert size(residual, seed=1) < 1e-12


def test_the_formulas_call_the_profile_function_of_their_equation() -> None:
    """``formula`` replaces any function: here, which ones they are."""
    expected = {
        "surface_layer_wind_gradient": {"psi_u", "Psi_M"},
        "surface_layer_temperature_gradient": {"psi_t"},
    }
    for equation, keys in CHECKS.items():
        called = {
            call.func.__name__
            for key in keys
            if " == " not in CATALOG.formulations[key].expression
            for call in CATALOG.formulations[key].written_expression.atoms(AppliedUndef)
        }
        assert called == expected.get(equation, set())


def test_a_wrong_solution_is_seen() -> None:
    wrong = decay(formula("beer_lambert_transmittance"), "m", 1.01 * s("tau"), 1)
    assert size(wrong[0]) > 1e-3
    halved = vapour("ambaum2020", "e_s0", s("L_0"))  # not a constant latent heat
    assert size(halved[0]) > 1e-3


# --- Approximate links: against the exact solution -------------------------


@pytest.mark.parametrize(
    ("z_0", "length", "height", "error"),
    [(1e-4, 20.0, 10.0, 1.8e-6), (0.03, 10.0, 2.0, 2.9e-3)],
)
def test_what_the_profiles_leave_out_at_the_roughness_length(
    z_0: float, length: float, height: float, error: float
) -> None:
    """The gradient (1 + 5 z/L)/z integrated from z_0, over the sea and grass."""
    exact = math.log(height / z_0) + 5 * (height - z_0) / length
    for key, scale, psi, start in (
        ("businger1985_wind_profile", "u_s", "Psi_M", "z_0M"),
        ("businger1985_potential_temperature_profile", "T_s", "Psi_H", "z_0M"),
    ):
        values = {"z": height, start: z_0, scale: 1, "k": 1}
        found = float(formula(key, **values, **{psi: -5 * height / length}))
        assert found / exact - 1 == pytest.approx(error, rel=0.05), key


def test_what_one_beam_leaves_out_of_the_emissivity_of_a_cloud() -> None:
    """Over all directions, it is 1 - 2 E_3(tau), not an exponential."""
    with mpmath.workdps(20):
        depths = [0.01, 0.1, 0.3, 1.0, 3.0, 10.0]
        exact = [float(1 - 2 * mpmath.expint(3, t)) for t in depths]
    # One beam of the usual slant, 1.66 times the vertical.
    smith = formula("smith_shi1992_cloud_emissivity", k_abs=1.66)
    beams = [float(smith.subs(s("W"), t)) for t in depths]
    errors = [abs(a - b) for a, b in zip(beams, exact, strict=True)]
    assert 0.01 < max(errors) < 0.03


def order(approximate: Any, exact: Any, x: Any) -> int:
    """The first derivative at 0 in which they differ, from the values on."""
    difference = approximate - exact
    for n in range(7):
        if abs(difference.subs(x, 0).evalf(30)) > 1e-12:
            return n
        difference = difference.diff(x)
    return 7


def test_truncated_solutions() -> None:
    """With Gamma R_d/g = a and p = p_s exp(x), the orders in x they keep."""
    x = s("x")
    a = sympy.Rational(1, 5)
    below = {"Gamma": a, "g_n": 1, "R_d": 1, "T_s": 1, "p_s": 1, "p": sympy.exp(x)}
    for key, others in (
        ("ecmwf_temperature_below_ground", {}),
        ("ecmwf_geopotential_below_ground", {"Phi_s": 0}),
    ):
        short = formula(key, **below, **others)
        full = formula(f"{key}_exact", **below, **others)
        assert order(short, full, x) == 4, key
    sea = {"Gamma": a, "g_n": 1, "R_d": 1, "T_s": 1, "p_s": 1, "Phi_s": x}
    short = formula("fullpos_mean_sea_level_pressure", **sea)
    full = formula("ecmwf_mean_sea_level_pressure_exact", **sea)
    assert order(short, full, x) == 4
    # T_s = T_L (p_s/p_L)^a, to the first order in p_s/p_L - 1.
    near = {"Gamma": a, "R_d": 1, "g_n": 1, "T_L": 1, "p_L": 1, "p_s": 1 + x}
    first = formula("fullpos_surface_temperature", **near)
    assert order(first, (1 + x) ** a, x) == 2


#: The standard atmosphere: base of each layer, in m, and its gradient, in K/km.
LAYERS = ((0, -6.5), (11, 0), (20, 1), (32, 2.8), (47, 0), (51, -2.8), (71, -2))


def column(height: float, base: float = 288.15, p_0: float = 1013.25) -> float:
    """Pressure of a dry column, in hPa, layer by layer."""
    p, t = p_0, base
    tops = [1000.0 * b for b, _ in LAYERS[1:]] + [math.inf]
    for (bottom, rate), top in zip(LAYERS, tops, strict=True):
        thick = min(height, top) - 1000.0 * bottom
        if thick <= 0:
            break
        after = t + rate / 1000 * thick
        mean = t if rate == 0 else (after - t) / math.log(after / t)
        p *= math.exp(-9.80665 * thick / (287.05287 * mean))
        t = after
    return p


def value(key: str, unit: str, **inputs: Any) -> float:
    return float(CATALOG.formulations[key].evaluate(**inputs).to(unit).magnitude)


@pytest.mark.parametrize(
    "height",
    [0.0, 500.0, 3000.0, 9000.0, 15000.0, 25000.0, 40000.0, 49000.0, 60000.0, 80000.0],
)
def test_rounded_solutions(height: float) -> None:
    p = column(height)
    assert value(
        "itu_r_p835_pressure", "hPa", H=Q_(height / 1000, "km")
    ) == pytest.approx(p, rel=2e-4)
    if height > 47000:  # beyond the layers of ISO 2533
        return
    assert value("iso2533_pressure", "hPa", H_p=Q_(height, "m")) == pytest.approx(
        p, rel=1e-4
    )
    assert value("iso2533_pressure_altitude", "m", p=Q_(p, "hPa")) == pytest.approx(
        height, abs=2.0
    )
    if height < 11000:
        assert value("nws_pressure_altitude", "m", P=Q_(p, "hPa")) == pytest.approx(
            height, abs=20.0
        )
        assert value("fao56_air_pressure", "hPa", z=Q_(height, "m")) == pytest.approx(
            column(height, 293.0, 1013.0), rel=3e-3
        )


def test_mean_temperature_of_the_fictitious_column() -> None:
    """The temperature of its middle, against its mean over the logarithm."""
    exact = column(0, 288.15) / column(1000.0, 288.15)
    for key in ("wmo_sea_level_pressure", "wmo_sea_level_pressure_log10"):
        found = value(
            key,
            "hPa",
            p_s=Q_(900.0, "hPa"),
            H_p=Q_(1000.0, "m"),
            T_s=Q_(288.15 - 6.5, "K"),
            e_s=Q_(0.0, "hPa"),
        )
        assert found / 900.0 == pytest.approx(exact, rel=1e-4)


@pytest.mark.parametrize("e_s", [10.0, 30.0])
def test_humidity_of_the_fictitious_column(e_s: float) -> None:
    """Against the column integrated with a constant mixing ratio."""
    p_s, t_s, steps = 900.0, 281.65, 2000
    ratio = 0.622 * e_s / (p_s - e_s)
    virtual = (1 + ratio / 0.622) / (1 + ratio)
    z = (np.arange(steps) + 0.5) * 1000.0 / steps
    weight = np.sum(1000.0 / steps / ((t_s + 0.0065 * z) * virtual))
    exact = p_s * math.exp(9.80665 / 287.05 * weight)
    for key in ("wmo_sea_level_pressure", "wmo_sea_level_pressure_log10"):
        found = value(
            key,
            "hPa",
            p_s=Q_(p_s, "hPa"),
            H_p=Q_(1000.0, "m"),
            T_s=Q_(t_s, "K"),
            e_s=Q_(e_s, "hPa"),
        )
        assert found == pytest.approx(exact, rel=1e-4)


def test_depth_integrates_the_density_of_the_standard_ocean() -> None:
    """dz = dp/(rho g), g growing by 2.184e-6 s-2 per dbar (UNESCO 44, p. 25)."""
    pressure = np.linspace(0.0, 10000.0, 401)
    density = CATALOG.formulations["eos80_sea_water_density"].evaluate(
        p=Q_(pressure, "decibar"),
        S=Q_(35.0, ""),
        t=Q_(0.0, "degC"),
        outside="ignore",
        scale="ignore",
    )
    gravity = 9.780318 * (1 + 5.2788e-3 * 0.25 + 2.36e-5 * 0.25**2)
    column_mass = np.trapezoid(1e4 / density.to("kg/m^3").magnitude, pressure)
    exact = column_mass / (gravity + 2.184e-6 / 2 * 10000.0)
    found = value(
        "unesco1983_depth_from_pressure",
        "m",
        p=Q_(10000.0, "decibar"),
        phi=Q_(30.0, "degree"),
    )
    assert found == pytest.approx(exact, abs=0.2)


def test_every_link_of_the_catalog_is_checked() -> None:
    numerical = {
        "hydrostatic": {
            "ecmwf_temperature_below_ground",
            "ecmwf_geopotential_below_ground",
            "fullpos_mean_sea_level_pressure",
            "fullpos_surface_temperature",
            "iso2533_pressure",
            "iso2533_pressure_altitude",
            "itu_r_p835_pressure",
            "nws_pressure_altitude",
            "fao56_air_pressure",
            "wmo_sea_level_pressure",
            "wmo_sea_level_pressure_log10",
            "unesco1983_depth_from_pressure",
        }
    }
    linked: dict[str, set[str]] = {key: set() for key in EQUATIONS}
    for f in CATALOG.formulations.values():
        for case in f.special_case_of:
            linked[case.equation.key].add(f.key)
            if f.key in numerical.get(case.equation.key, ()):
                assert not case.exact, f.key
    assert linked == {
        key: set(CHECKS[key]) | numerical.get(key, set()) for key in EQUATIONS
    }
    # One equation is a case of another: no source, mu = 1, dt = sigma dx.
    (case,) = EQUATIONS["beam_attenuation"].special_case_of
    left, right = case.equation.members
    mu, t, i, j = s("mu t I J")
    flux, x, sigma = s("F x sigma")
    node = EQUATIONS["beam_attenuation"].members[0]
    (transfer,) = [a for a in left.args if a != mu]
    assert transfer.args == (i, t)
    reduced = (left - right).subs({transfer: node / sigma, mu: 1, i: flux, j: 0})
    expected = (node - EQUATIONS["beam_attenuation"].members[1]) / sigma
    assert sympy.expand(reduced - expected) == 0
    assert node.args == (flux, x)


# --- The equations themselves ---------------------------------------------


def test_the_bundled_equations() -> None:
    for key, equation in EQUATIONS.items():
        # A record serves at least three formulas, and cites who writes it.
        assert len(CATALOG.special_cases_of(key)) >= 3, key
        assert all(c.equation for c in equation.citations), key
        assert equation.family is not None


def test_latex_in_the_notation_of_the_source() -> None:
    options = {"mul_symbol": None}
    written = {
        k: g.latex(g.citations[0].notation, **options) for k, g in EQUATIONS.items()
    }
    assert written["hydrostatic"] == (r"\frac{\mathrm{d} P}{\mathrm{d} Z} = - g \rho")
    assert written["surface_layer_wind_gradient"] == (
        r"\frac{\kappa z \frac{\partial U}{\partial z}}{u_*} = \phi_M"
    )
    assert r"\frac{\mathrm{d} p}{\mathrm{d} z}" in EQUATIONS["hydrostatic"].latex()


def test_display() -> None:
    attenuation = EQUATIONS["beam_attenuation"]
    text = attenuation.markdown()
    assert text == attenuation._repr_markdown_()
    assert text.startswith("**Attenuation of a beam**")
    assert "- $x$: Distance along the beam\n" in text
    assert "Special case of:\n\n- Radiative transfer equation: no radiation" in text
    assert str(attenuation.note) in text
    assert attenuation._repr_latex_() == f"$${attenuation.latex()}$$"
    assert not hasattr(attenuation, "evaluate")
    f = CATALOG.formulations["fao56_air_pressure"]
    assert "- Hydrostatic equation: approximately, an ideal gas" in f.render().markdown
    stated = CATALOG.formulations[
        "bechtold2015_saturation_vapour_pressure_constant_latent_heat"
    ]
    assert "(stated by bechtold2015)" in stated.render().markdown
    assert stated.special_case_of[0].status is AssumptionStatus.STATED
    assert f.special_case_of[0].status is AssumptionStatus.DEDUCED


def test_from_an_equation_to_its_formulas() -> None:
    attenuation = {f.key for f in CATALOG.special_cases_of("beam_attenuation")}
    transfer = {f.key for f in CATALOG.special_cases_of("radiative_transfer")}
    assert attenuation < transfer  # through the equation that is a case of it
    supposing = {f.key for f in CATALOG.formulations_supposing("hydrostatic")}
    assert "iso2533_pressure_layer_gradient" in supposing
    # Supposed by a formula that does not come from it, and the reverse.
    cases = {f.key for f in CATALOG.special_cases_of("hydrostatic")}
    assert supposing - cases
    for method in (CATALOG.special_cases_of, CATALOG.formulations_supposing):
        with pytest.raises(KeyError, match="no general equation 'nothing'"):
            method("nothing")


def test_search() -> None:
    found = CATALOG.search(section="general_equations")
    assert [e.key for e in found] == list(EQUATIONS)
    assert found.formulations == ()
    assert "general_equations.hydrostatic" in CATALOG.search("barometric").refs
    assert "general_equations.hydrostatic" in CATALOG.search(source="ussa*").refs
    assert "general_equations.radiative_transfer" in (
        CATALOG.search(symbol=r"\mu", section="general_equations").refs
    )
    cases = CATALOG.search(general_equation="radiative transfer")
    assert "formulations.allard1876_illuminance" in cases.refs
    assert "general_equations.beam_attenuation" in cases.refs
    assert {f.key for f in cases.formulations} == {
        f.key for f in CATALOG.special_cases_of("radiative_transfer")
    }
    assert "general_equations.hydrostatic" in (
        CATALOG.uses("assumptions.hydrostatic").refs
    )
    used = CATALOG.used_by("general_equations.hydrostatic").refs
    assert {"assumptions.hydrostatic", "formulations.fao56_air_pressure"} <= set(used)


def test_an_inverse_keeps_the_equation() -> None:
    f = CATALOG.formulations["ambaum2020_constant_latent_heat"]
    inverse = invert(f, "T", output=f.inputs[0], input=f.output)
    assert isinstance(inverse, Formulation)
    assert inverse.special_case_of == f.special_case_of


# --- The loader -----------------------------------------------------------

VALID = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[general_equations.fourier]
label = "Conduction"
equation = "q == -k * derivative(T, x)"
variables = [
  { identifier = "q", kind = "PowerPerArea", description = "Flux" },
  { identifier = "k", kind = "ThermalConductivity", description = "Conductivity" },
  { identifier = "T", kind = "CelsiusTemperature", description = "Temperature" },
  { identifier = "x", kind = "Length", description = "Distance" },
]
citations = [{ reference = "src", equation = "1" }]

[general_equations.special]
label = "No flux"
equation = "derivative(T, x) == 0"
variables = [
  { identifier = "T", kind = "CelsiusTemperature", description = "Temperature" },
  { identifier = "x", kind = "Length", description = "Distance" },
]
special_case_of = [{ equation = "fourier", exact = true, conditions = "No flux." }]
citations = [{ reference = "src", equation = "2" }]

[formulations.f]
label = "Flux through a wall"
expression = "k * (T_1 - T_2) / d"
fixed_units = false
output = { identifier = "q", kind = "PowerPerArea", unit = "W-PER-M2", description = "Flux" }
inputs = [
  { identifier = "k", kind = "ThermalConductivity", unit = "W-PER-M-K", description = "k" },
  { identifier = "T_1", kind = "ThermodynamicTemperature", unit = "K", description = "T" },
  { identifier = "T_2", kind = "ThermodynamicTemperature", unit = "K", description = "T" },
  { identifier = "d", kind = "Length", unit = "M", description = "Thickness" },
]
special_case_of = [{ equation = "fourier", exact = true, conditions = "A wall.", reference = "src" }]
citations = [{ reference = "src", equation = "3" }]
"""


def test_a_document_with_equations() -> None:
    loaded = load_catalog([VALID])
    fourier = loaded.general_equations["fourier"]
    assert isinstance(fourier, GeneralEquation)
    assert loaded.formulations["f"].special_case_of == (
        SpecialCase(fourier, True, "A wall.", "src"),
    )
    assert loaded.general_equations["special"].generalizations == (fourier,)
    assert fourier.references == ("src",)
    assert str(fourier.members[1]) == "-k*derivative(T, x)"


def test_derivatives_of_derivatives_and_powers() -> None:
    second = VALID.replace(
        "q == -k * derivative(T, x)",
        "q * derivative(partial_derivative(T, x), x) == -k * derivative(T, x)**2 * 0 "
        "+ q * derivative(k * derivative(T, x) ** 2, x) / (k * derivative(T, x))",
    )
    equation = load_catalog([second]).general_equations["fourier"]
    tex = equation.latex(mul_symbol=None)
    assert (
        r"\frac{\mathrm{d}}{\mathrm{d} x} \left(\frac{\partial T}{\partial x}\right)"
        in tex
    )
    assert r"\left(\frac{\mathrm{d} T}{\mathrm{d} x}\right)^{2}" in tex


EQUATION = '"q == -k * derivative(T, x)"'


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        (EQUATION, '"q - k"', "expected an equation, left == right"),
        (EQUATION, '"q == "', "expected an equation, left == right"),
        (EQUATION, '"q == -k * T / x"', "is a formulation, not a general equation"),
        (EQUATION, '"q == -k * divergence(T, x)"', "only calls to"),
        (EQUATION, '"q == -k * derivative(T)"', "takes two arguments"),
        (EQUATION, '"q == -k * derivative(T, x=x)"', "takes two arguments"),
        (EQUATION, '"q == -k * derivative(T, 2 * x)"', "expected a variable"),
        (EQUATION, '"q == -k * derivative(T, y)"', "expected a variable"),
        (EQUATION, '"q == -k * derivative(y, x)"', "undeclared name: 'y'"),
        (EQUATION, '"q == -k * derivative(x**2, x)"', "has a value"),
        (EQUATION, '"q == -k / derivative(T, x)"', "not dimensionally homogeneous"),
        (EQUATION, '"q + k == -k * derivative(T, x)"', "not dimensionally"),
        (EQUATION, '"q == -k * derivative(T + x, x)"', "only alone, as the function"),
        (EQUATION, '"q*T == -k * T * derivative(T, x)"', "only alone, as the function"),
        (EQUATION, '"q == -k * derivative(*T, x)"', "takes two arguments"),
        (EQUATION, f'"q == {"-" * 1500}k * derivative(T, x)"', "general_equations.fourier"),
        ('"src", equation = "1" }', '"src", equation = 1.5 }', "equation: expected a text"),
        ('"src", equation = "1" }', '"src", note = 1 }', "note: expected a text"),
        ('"src", equation = "1" }', '"src", notation = 3 }', "expected a notation key"),
        (EQUATION, '"q*0 == derivative(T, x)"', "declared but not used: k"),
        (EQUATION, '"q == -k * derivative(T, x) == k"', "one =="),
        ('identifier = "k", kind = "ThermalConductivity", d', 'identifier = "derivative", kind = "ThermalConductivity", d', "reserved name"),
        ('identifier = "k", kind = "ThermalConductivity", d', 'identifier = "x", kind = "Length", d', "declared twice"),
        ('kind = "PowerPerArea", description', 'kind = "Nothing", description', "unknown kind"),
        ('citations = [{ reference = "src", equation = "1" }]', "citations = []", "at least one source"),
        ('"src", equation = "1" }', '"src", accuracy = "1" }', "unknown keys: accuracy"),
        ("exact = true, conditions = \"No flux.\"", 'conditions = "No flux."', "missing keys: exact"),
        ('exact = true, conditions = "No flux."', 'exact = 1, conditions = "No."', "expected true or false"),
        ('exact = true, conditions = "No flux."', 'exact = true, conditions = ""', "non-empty"),
        ('equation = "fourier", exact = true, conditions = "No flux."', 'equation = "special", exact = true, conditions = "No."', "form a cycle: special"),
        ('equation = "fourier", exact = true, conditions = "A wall."', 'equation = "none", exact = true, conditions = "A wall."', "unknown general equation 'none'"),
        ('conditions = "A wall.", reference = "src" }', 'conditions = "A wall.", reference = "no" }', "unknown reference 'no'"),
        ('"A wall.", reference = "src" }]', '"A." }, { equation = "fourier", exact = true, conditions = "B." }]', "fourier named twice"),
        ('"A wall.", reference = "src" }]', '"A." }, { equation = "special", exact = true, conditions = "B." }]', "special already comes from fourier"),
        ('special_case_of = [{ equation = "fourier", exact = true, conditions = "A wall.", reference = "src" }]', "special_case_of = []", "expected a list of"),
    ],
)  # fmt: skip
def test_invalid_equations_are_refused(old: str, new: str, message: str) -> None:
    assert VALID.count(old) == 1
    with pytest.raises(CatalogError, match=message):
        load_catalog([VALID.replace(old, new)])


def test_a_cycle_names_its_members_only() -> None:
    case = 'special_case_of = [{ equation = "%s", exact = true, conditions = "No." }]'
    cycle = VALID.replace(
        'citations = [{ reference = "src", equation = "1" }]',
        case % "special" + '\ncitations = [{ reference = "src", equation = "1" }]',
    )
    start = VALID.index("[general_equations.special]")
    third = VALID[start : VALID.index("[formulations.f]")]
    third = third.replace("equations.special", "equations.further")
    with pytest.raises(CatalogError, match="form a cycle: fourier, special$"):
        load_catalog([cycle + third])


def test_an_assumption_names_a_known_equation() -> None:
    named = """
[assumptions.a]
label = "Conduction alone"
category = "approximation"
definition = "No convection."
sources = [{ reference = "src" }]
equation = "fourier"
"""
    loaded = load_catalog([VALID + named])
    assert loaded.assumptions["a"].equation == "fourier"
    # An assumption that states a case of an equation supposes the equation.
    formula = VALID.replace(
        'citations = [{ reference = "src", equation = "3" }]',
        'citations = [{ reference = "src", equation = "3" }]\n'
        'assumptions = [{ names = ["a"], status = "deduced" }]',
    )
    loaded = load_catalog([formula + named.replace('"fourier"', '"special"')])
    for key in ("fourier", "special"):
        assert [f.key for f in loaded.formulations_supposing(key)] == ["f"]
    with pytest.raises(CatalogError, match=r"assumptions.a.equation: unknown general"):
        load_catalog([VALID + named.replace('"fourier"', '"none"')])


def test_equations_do_not_enter_evaluation() -> None:
    """A link changes neither the identity of a formula nor its value."""
    f = CATALOG.formulations["fao56_air_pressure"]
    bare = dataclasses.replace(f, special_case_of=())
    assert bare.evaluate(z=Q_(1.0, "km")) == f.evaluate(z=Q_(1.0, "km"))
