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


# --- Water: stocks, soils and wells ---------------------------------------


def uniform_recharge() -> list[Any]:
    """S = K Q: K dQ/dt = R - Q, from Q_0."""
    q, t = formula("linear_reservoir_uniform_recharge"), s("t")
    return [s("K") * q.diff(t) - s("R") + q, q.subs(t, 0) - s("Q_0")]


def maillet() -> list[Any]:
    """A dh/dt = -k s h/l, for h = exp(-t/K)."""
    t, area, k, section, length = s("t A k s l")
    level = sympy.exp(-t / formula("maillet_time_constant"))
    return [area * level.diff(t) + k * section * level / length]


#: Time and constant of the reservoirs in series, positive for the integrals.
TIME, LAG = sympy.symbols("time lag", positive=True)


def outflow(n: int) -> Any:
    """The discharge of the n-th reservoir, for a unit volume put in the first."""
    return (
        (TIME / LAG) ** (n - 1)
        * sympy.exp(-TIME / LAG)
        / (LAG * sympy.factorial(n - 1))
    )


def test_the_reservoirs_of_these_tests_solve_the_equation() -> None:
    """k dq_n/dt = q_(n-1) - q_n, each fed by the one above, S = k q."""
    assert sympy.integrate(LAG * outflow(1).diff(TIME) + outflow(1), TIME) == 0
    assert LAG * outflow(1).subs(TIME, 0) == 1  # all the water in the first
    for n in (2, 3, 4):
        balance = LAG * outflow(n).diff(TIME) - outflow(n - 1) + outflow(n)
        assert size(balance) < 1e-25
        assert outflow(n).subs(TIME, 0) == 0


def mean_time(n: int) -> Any:
    return sympy.integrate(TIME * outflow(n), (TIME, 0, sympy.oo))


def peak_time(n: int) -> Any:
    (found,) = sympy.solve(sympy.expand(outflow(n).diff(TIME) / outflow(n)), TIME)
    return found


def cascade(key: str) -> list[Any]:
    """Each formula against the mean time and the peak of 2 to 4 reservoirs."""
    expected: dict[str, Callable[[int], list[Any]]] = {
        "nash1957_lag": lambda n: [formula(key, n=n, k=LAG) - mean_time(n)],
        "nash_cascade_time_to_peak": lambda n: [
            formula(key, n=n, k=LAG) - peak_time(n)
        ],
        "nash_cascade_time_constant": lambda n: [
            formula(key, t_L=mean_time(n), t_m=peak_time(n)) - LAG
        ],
        "nash_cascade_number_of_reservoirs": lambda n: [
            formula(key, t_L=mean_time(n), k=LAG) - n
        ],
    }
    return [residual for n in (2, 3, 4) for residual in expected[key](n)]


def muskingum() -> list[Any]:
    """S_2 - S_1 = dt (mean inflow - mean outflow), the means being those of the ends."""
    k, x, dt, i_1, i_2, o_1 = s("K X dt I_1 I_2 O_1")
    o_2 = formula("muskingum_routing_step")
    gained = k * (x * i_2 + (1 - x) * o_2) - k * (x * i_1 + (1 - x) * o_1)
    return [gained - dt * (i_1 + i_2) / 2 + dt * (o_1 + o_2) / 2]


def retention_basin() -> tuple[Any, Any, Any, Any]:
    """The water held after a rain of duration T, in m3; T, b and the T of most water."""
    q, c, area, a, t, x = s("Q_f C_a A a T x")
    b = x / 2  # between 0 and 1
    rain = a * t ** (1 - b)  # mm, over hectares: 10 m3 each
    held = 10 * c * area * rain - 0.06 * q * t  # L/s over minutes
    longest = formula("astee2017_critical_duration", b=b)
    return held, t, b, longest


def critical_duration() -> list[Any]:
    held, t, _, longest = retention_basin()
    return [held.diff(t).subs(t, longest)]


def storage_volume() -> list[Any]:
    held, t, b, longest = retention_basin()
    found = formula("astee2017_storage_volume", b=b, T_m=longest)
    return [found - held.subs(t, longest)]


def infiltrated(key: str) -> list[Any]:
    """The depth, whose rate is the capacity of the same model."""
    depth, t = formula(f"{key}_cumulative_infiltration"), s("t")
    return [
        depth.diff(t) - formula(f"{key}_infiltration_capacity"),
        depth.subs(t, 0),
    ]


def green_ampt_depth(key: str, start: Any) -> list[Any]:
    """The same, where the depth F is given by an equation E(F, t) = 0."""
    left, right = CATALOG.formulations[key].equation_members
    depth, t, equation = s("F"), s("t"), left - right
    rate = -equation.diff(t) / equation.diff(depth)
    return [
        rate - formula("green_ampt_infiltration_capacity"),
        equation.subs({t: 0, depth: start}),
    ]


def ponding_time() -> list[Any]:
    """F = w t, up to the depth F_p."""
    t, w = s("t w")
    depth = w * t
    return [depth.diff(t) - w, depth.subs(t, formula("time_to_ponding")) - s("F_p")]


def wetted(depth: Any) -> Any:
    """The flux from the surface, at a zero head, to the front at F/dtheta."""
    z, front = s("z"), depth / s("dtheta")
    head = -(front + s("h_f")) * z / front
    return -s("K_s") * head.diff(z)


def soil_flux() -> list[Any]:
    """The head is -psi(theta) - z, z downward, for a power law of the suction."""
    z, k, a, b, rho = s("z K a b rho_w")
    theta, x = a + z**2, s("x")
    suction = x**-b
    values = {"D": -k * suction.diff(x).subs(x, theta), "dtheta_dz": theta.diff(z)}
    head = -suction.subs(x, theta) - z
    found = formula("ecmwf_cy50r1_soil_water_flux", **values)
    return [found + rho * k * head.diff(z)]


def clapp_diffusivity() -> list[Any]:
    """K(theta) times the slope of the head, minus the suction."""
    suction = formula("clapp_hornberger1978_suction")
    conductivity = formula("clapp_hornberger1978_conductivity")
    found = formula("clapp_hornberger1978_diffusivity")
    return [found + conductivity * suction.diff(s("theta"))]


def largest_infiltration() -> list[Any]:
    """The flux of the soil, its gradient a difference, saturated diffusivity."""
    dry, wet, z = s("theta_1 theta_s z_1")
    flux = formula(
        "ecmwf_cy50r1_soil_water_flux",
        K=s("K_s"),
        D=formula("clapp_hornberger1978_diffusivity", theta=wet),
        dtheta_dz=(dry - wet) / (z / 2),
    )
    return [formula("ecmwf_cy50r1_maximum_infiltration") - flux]


def darcy_discharge() -> list[Any]:
    x, slope, k, area = s("x i K A")
    head = s("h_0") - slope * x
    return [formula("darcy1856_groundwater_discharge") + area * k * head.diff(x)]


def unconfined_well() -> list[Any]:
    """Q through every cylinder 2 pi r h, from h_1 at r_1 to h_2 at r_2."""
    k = formula("thiem1906_unconfined_hydraulic_conductivity")
    r, r_1, r_2, h_1, h_2, q = s("r r_1 r_2 h_1 h_2 Q")
    squared = h_1**2 + q / (sympy.pi * k) * sympy.log(r / r_1)
    head = sympy.sqrt(squared)
    return [
        2 * sympy.pi * r * head * k * head.diff(r) - q,
        squared.subs(r, r_2) - h_2**2,
    ]


def corrected_drawdown() -> list[Any]:
    """The same K 2 pi r times b ds_c/dr, and times (b - s) ds/dr."""
    r, b = s("r b")
    drawdown = s("a") * sympy.log(s("r_0") / r)
    corrected = formula("jacob1963_corrected_drawdown", s=drawdown)
    return [
        b * corrected.diff(r) - (b - drawdown) * drawdown.diff(r),
        corrected.subs(r, s("r_0")),
    ]


def confined_well() -> list[Any]:
    """Steady, from s_1 at r_1 to s_2 at r_2, Q through every cylinder."""
    r, r_1, r_2, s_1, s_2, q = s("r r_1 r_2 s_1 s_2 Q")
    head = -s_1 + (s_1 - s_2) * sympy.log(r / r_1) / sympy.log(r_2 / r_1)
    t = formula("thiem1906_confined_transmissivity")
    return [
        head.diff(r) / r + head.diff(r, 2),
        2 * sympy.pi * r * t * head.diff(r) - q,
        head.subs(r, r_2) + s_2,
    ]


# --- Conduction of heat ---------------------------------------------------


def conducted(k: Any, start: Any, end: Any, thickness: Any) -> Any:
    """The flux through a layer whose temperature goes from start to end."""
    x = s("x")
    return -k * (start + (end - start) * x / thickness).diff(x)


def growing_ice(key: str, seconds: Any, above: Any) -> list[Any]:
    """rho L dh = q dt, with theta the sum of the degrees times the days.

    The flux is that through the ice, and through what is above it: the drop
    of temperature in the ice is the share of its own resistance.
    """
    h, theta, k = formula(key), s("theta"), s("k_i")
    share = h / k / (h / k + above)
    flux = conducted(k, share, 0, h)  # for a degree in all
    return [
        s("rho_i") * s("L_f") * h.diff(theta) - seconds * flux,
        h.subs(theta, 0),
    ]


def insulance() -> list[Any]:
    """The whole drop of temperature over the flux."""
    drop, k, h, air = s("a k_s h_s h_a")
    flux = conducted(k, drop, 0, h)
    return [formula("insulance_of_snow_and_air") - (drop + flux / air) / flux]


def skin() -> list[Any]:
    surface = formula("sea_surface_skin_temperature")
    return [conducted(s("k_w"), s("T_sub"), surface, s("delta")) - s("Q_c")]


# --- Adiabatic changes and stability --------------------------------------


def potential(key: str, gas: Any, heat: Any) -> list[Any]:
    """Along a constant theta(T, p): c_p dT/dp = R T/p, and T = theta at p_0."""
    theta, t, p = formula(key), s("T"), s("p")
    slope = -theta.diff(p) / theta.diff(t)
    return [heat * slope - gas * t / p, theta.subs(p, s("p_0")) - t]


def condensation_pressure() -> list[Any]:
    p, t = formula("ecmwf_ifs_lcl_pressure"), s("T_LCL")
    return [
        s("c_pd") / p.diff(t) - s("R_d") * t / p,
        p.subs(t, s("theta")) - s("p_0"),
    ]


def temperature_back() -> list[Any]:
    t, p = formula("metpy171_temperature_from_potential_temperature"), s("p")
    return [t.diff(p) - s("kappa") * t / p, t.subs(p, s("p_0")) - s("theta")]


def dry_gradient(sign: int, key: str) -> list[Any]:
    """dT/dz = dT/dp dp/dz, with dp/dz = -g/alpha."""
    alpha, g, c = s("alpha g c_pd")
    return [sign * formula(key) - alpha / c * (-g / alpha)]


def adiabat(gas: Any, heat: Any) -> Any:
    """T(p) of an ideal gas at constant entropy."""
    return s("T_0") * (s("p") / s("p_0")) ** (gas / heat)


def test_the_adiabat_of_these_tests_solves_the_equation() -> None:
    p, gas, heat = s("p R c_p")
    t = adiabat(gas, heat)
    assert size(heat * t.diff(p) - gas * t / p) < 1e-25


def speed_of_sound() -> list[Any]:
    """a^2 = dp/drho along the adiabat."""
    p, gas, kappa = s("p R kappa")
    t = adiabat(gas, kappa * gas / (kappa - 1))  # c_p / (c_p - R) = kappa
    density = p / (gas * t)
    return [formula("iso2533_speed_of_sound", T=t) ** 2 - 1 / density.diff(p)]


def stability() -> tuple[Any, Any, Any]:
    """A hydrostatic column of dry air: T(z), dT/dz and N^2 by the equation."""
    z, t_0, a, g, gas, c = s("z T_0 a g_n R_d c_pd")
    t = t_0 + a * z
    p = s("p_0") * (t / t_0) ** (-g / (gas * a))
    rho = p / (gas * t)
    assert size(p.diff(z) + rho * g) < 1e-25
    sound = c / (c - gas) * gas * t
    return t, a, -g / rho * (rho.diff(z) - p.diff(z) / sound)


def brunt_vaisala(key: str) -> list[Any]:
    t, a, squared = stability()
    if key == "ecmwf_ifs_square_of_brunt_vaisala_frequency":
        return [formula(key, T=t, dTdz=a) - squared]
    if key == "ecmwf_ifs_square_of_brunt_vaisala_frequency_lapse_rate":
        return [formula(key, T=t, Gamma=-a) - squared]
    # The lapse rate for which N^2 is N_0^2.
    critical = formula(key, T=t, N_0__2=squared)
    return [critical + a]


# --- Rays of sound --------------------------------------------------------


def bend(angle: Any, c: Any, z: Any) -> Any:
    """What is left of the equation along a ray of sound going down.

    With h = -z, phi = -angle and n = 1/c; along the ray, dphi = -ds/r and
    dh = sin(phi) ds, so that dphi/dh = cot(phi) (dn/dh)/n.
    """
    index = 1 / c
    return angle.diff(z) - sympy.cot(-angle) * -index.diff(z) / index


def snell() -> list[Any]:
    """Any profile of speed: here, of the second degree."""
    z, c_1, theta_1 = s("z c_1 theta_1")
    speed = c_1 + s("a") * z / 10 + z**2 / 20
    theta = formula("snell_sound_ray_angle", c_2=speed)
    return [bend(theta, speed, z), theta.subs(z, 0) - theta_1]


def ray_distance() -> list[Any]:
    """The angles of this formula are from the vertical."""
    z, c_1, x = s("z c_1 x")
    gradient, start = -s("a") / 10, x / 2  # of cosine and sine positive
    speed = c_1 + gradient * z
    along = formula("sound_ray_distance_in_layer", c_2=speed, g=gradient, theta_1=start)
    angle = sympy.acos(speed / c_1 * sympy.sin(start))
    return [
        bend(angle, speed, z),
        along.diff(z) - sympy.cot(angle),
        sympy.expand(along.subs(z, 0)),
        angle.subs(z, 0) - (sympy.pi / 2 - start),
    ]


def ray_radius() -> list[Any]:
    """1/r where the ray starts, then the same all along it, by Snell."""
    z, c_0, g, theta_0 = s("z c_0 g theta_0")
    speed = c_0 + g * z
    cosine = speed / c_0 * sympy.cos(theta_0)
    index = 1 / speed
    curvature = -cosine / index * -index.diff(z)
    return [1 / formula("sound_ray_radius_of_curvature") - curvature]


# --- Currents -------------------------------------------------------------


def surface_current(key: str, slope: str, left: int) -> list[Any]:
    """p = rho g (zeta - z), zeta rising along the axis.

    The velocity at the left of the axis is v for x eastward; for y
    northward, it is that to the west, -u.
    """
    x, z, rho, g, f = s("x z rho g f")
    p = s("p_a") + rho * g * (s(slope) * x - z)
    return [p.diff(x) - rho * f * left * formula(key)]


def relative_velocity() -> list[Any]:
    """dp/dx at a height is rho dPhi/dx on the surface of constant pressure."""
    x, length, a, b, f = s("x L dPhi_A dPhi_B f")
    rise, rho = s("m"), s("rho")
    # From the one to the other, not evenly; the lower surface is level.
    phi = a + (b - a) * x / length + rise * x * (length - x)
    z, p_0, g = s("z p_0 g")
    p = p_0 + rho * (phi - g * z)
    assert size(p.subs(z, phi / g) - p_0) < 1e-25
    velocity = p.diff(x) / (rho * f)
    mean = sympy.integrate(sympy.expand(velocity), (x, 0, length)) / length
    return [formula("stewart2008_relative_geostrophic_velocity") - mean]


def thermal_wind(key: str, names: str, left: int) -> list[Any]:
    """The velocity of a hydrostatic sea, differentiated along the vertical.

    On the surface of constant pressure P, at the height Z(x, P), the density
    is linear in x; 1/rho = -g dZ/dP, and rho f v = dp/dx = rho g dZ/dx.
    """
    x, pressure, g, f = s("x P g f")
    low, high, width = s(names)
    density = (low + (high - low) * x / width) * (1 + pressure / 10)
    # Z = -int dP / (rho g), from a level surface at P = 0.
    along = sympy.log(1 + pressure / 10) * 10 / (low + (high - low) * x / width)
    height = -along / g
    assert size(density * g * height.diff(pressure) + 1) < 1e-25
    velocity = g * height.diff(x) / f
    shear = velocity.diff(pressure) * -density * g
    lower, upper, span = names.split()
    values = {lower: density.subs(x, 0), upper: density.subs(x, width), span: width}
    found = formula(key, **values, rho=density)
    return [found.subs(x, width / 2) - left * shear.subs(x, width / 2)]


def ekman(hemisphere: int) -> tuple[Any, Any, Any, Any, Any]:
    """Height, the currents along the wind and to its right, f and A_z.

    The formula for the current across the wind is at the right of the wind
    in the northern hemisphere, and at its left in the southern.
    """
    z, size_of_f, viscosity = s("z F A_z")
    f = hemisphere * size_of_f
    values = {
        "V_0": formula("stewart2008_ekman_surface_speed", f=f),
        "D_E": formula("stewart2008_ekman_layer_depth", f=f),
        "z": -z,  # the depth
    }
    along = formula("stewart2008_ekman_current_along_wind", **values)
    across = formula("stewart2008_ekman_current_across_wind", **values)
    return z, along, hemisphere * across, f, viscosity


def ekman_spiral() -> list[Any]:
    """Both equations, the stress of the wind at the surface, rest far below."""
    found = []
    for hemisphere in (1, -1):
        z, v, u, f, a = ekman(hemisphere)
        # v lies at the left of u, and -u at the left of v.
        found += [
            f * v + a * u.diff(z, 2),
            -f * u + a * v.diff(z, 2),
            s("rho") * a * v.diff(z).subs(z, 0) - s("tau"),
            sympy.expand(u.diff(z).subs(z, 0)),
        ]
        for current in (u, v):
            deep = current.subs({s("F"): 1, a: 1, s("tau"): 1, s("rho"): 1, z: -100})
            assert abs(float(deep)) < 1e-25
    return found


def ekman_transport() -> list[Any]:
    """f times the integral of u is the stress over the density."""
    z, v, u, f, a = ekman(1)
    total = formula("stewart2008_ekman_transport")
    # -A_z dv/dz / f is a primitive of u, zero far below.
    primitive = a * v.diff(z) / f
    return [primitive.diff(z) - u, primitive.subs(z, 0) - total.subs(s("f"), f)]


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
    "water_storage_balance": {
        "linear_reservoir_recession": lambda: decay(
            formula("linear_reservoir_recession"), "t", 1 / s("K"), s("Q_0")
        ),
        "linear_reservoir_uniform_recharge": uniform_recharge,
        "maillet_time_constant": maillet,
        "nash1957_lag": lambda: cascade("nash1957_lag"),
        "nash_cascade_time_to_peak": lambda: cascade("nash_cascade_time_to_peak"),
        "nash_cascade_time_constant": lambda: cascade("nash_cascade_time_constant"),
        "nash_cascade_number_of_reservoirs": lambda: cascade(
            "nash_cascade_number_of_reservoirs"
        ),
        "muskingum_routing_step": muskingum,
        "astee2017_critical_duration": critical_duration,
        "astee2017_storage_volume": storage_volume,
    },
    "infiltration": {
        "horton_cumulative_infiltration": lambda: infiltrated("horton"),
        "philip_cumulative_infiltration": lambda: infiltrated("philip"),
        "green_ampt_cumulative_infiltration": lambda: green_ampt_depth(
            "green_ampt_cumulative_infiltration", 0
        ),
        "green_ampt_infiltration_under_ponding": lambda: green_ampt_depth(
            "green_ampt_infiltration_under_ponding", s("F_s")
        ),
        "time_to_ponding": ponding_time,
    },
    "darcy": {
        "green_ampt_infiltration_capacity": lambda: [
            formula("green_ampt_infiltration_capacity") - wetted(s("F"))
        ],
        "green_ampt_infiltration_at_ponding": lambda: [
            wetted(formula("green_ampt_infiltration_at_ponding")) - s("w")
        ],
        "ecmwf_cy50r1_soil_water_flux": soil_flux,
        "clapp_hornberger1978_diffusivity": clapp_diffusivity,
        "ecmwf_cy50r1_maximum_infiltration": largest_infiltration,
        "darcy1856_groundwater_discharge": darcy_discharge,
        "thiem1906_unconfined_hydraulic_conductivity": unconfined_well,
        "jacob1963_corrected_drawdown": corrected_drawdown,
    },
    "radial_groundwater_flow": {"thiem1906_confined_transmissivity": confined_well},
    "heat_conduction": {
        "stefan_ice_thickness": lambda: growing_ice("stefan_ice_thickness", 1, 0),
        "ice_thickness_under_snow": lambda: growing_ice(
            "ice_thickness_under_snow", s("d"), s("r_sa")
        ),
        "insulance_of_snow_and_air": insulance,
        "sea_surface_skin_temperature": skin,
    },
    "adiabatic_temperature_change": {
        "bechtold2015_potential_temperature": lambda: potential(
            "bechtold2015_potential_temperature", s("R_d"), s("c_pd")
        ),
        "metpy171_potential_temperature": lambda: potential(
            "metpy171_potential_temperature", s("kappa"), 1
        ),
        "metpy171_temperature_from_potential_temperature": temperature_back,
        "ecmwf_ifs_lcl_pressure": condensation_pressure,
        "bechtold2015_potential_temperature_moist_air": lambda: potential(
            "bechtold2015_potential_temperature_moist_air",
            s("R_d") + s("r") * s("R_v"),
            s("c_pd") + s("r") * s("c_pv"),
        ),
        "bechtold2015_dry_adiabatic_gradient": lambda: dry_gradient(
            1, "bechtold2015_dry_adiabatic_gradient"
        ),
        "bechtold2015_dry_adiabatic_lapse_rate": lambda: dry_gradient(
            -1, "bechtold2015_dry_adiabatic_lapse_rate"
        ),
        "iso2533_speed_of_sound": speed_of_sound,
    },
    "buoyancy_frequency": {
        "ecmwf_ifs_square_of_brunt_vaisala_frequency": lambda: brunt_vaisala(
            "ecmwf_ifs_square_of_brunt_vaisala_frequency"
        ),
        "ecmwf_ifs_square_of_brunt_vaisala_frequency_lapse_rate": lambda: brunt_vaisala(
            "ecmwf_ifs_square_of_brunt_vaisala_frequency_lapse_rate"
        ),
        "ecmwf_ifs_tropopause_critical_lapse_rate": lambda: brunt_vaisala(
            "ecmwf_ifs_tropopause_critical_lapse_rate"
        ),
    },
    "ray_curvature": {
        "snell_sound_ray_angle": snell,
        "sound_ray_distance_in_layer": ray_distance,
        "sound_ray_radius_of_curvature": ray_radius,
    },
    "geostrophic_balance": {
        "stewart2008_surface_geostrophic_northward_current": lambda: surface_current(
            "stewart2008_surface_geostrophic_northward_current", "s_x", 1
        ),
        "stewart2008_surface_geostrophic_eastward_current": lambda: surface_current(
            "stewart2008_surface_geostrophic_eastward_current", "s_y", -1
        ),
        "stewart2008_relative_geostrophic_velocity": relative_velocity,
        "teos10_thermal_wind_northward": lambda: thermal_wind(
            "teos10_thermal_wind_northward", "rho_w rho_e dx", 1
        ),
        "teos10_thermal_wind_eastward": lambda: thermal_wind(
            "teos10_thermal_wind_eastward", "rho_s rho_n dy", -1
        ),
    },
    "ekman_balance": {
        "stewart2008_ekman_surface_speed": ekman_spiral,
        "stewart2008_ekman_layer_depth": ekman_spiral,
        "stewart2008_ekman_current_along_wind": ekman_spiral,
        "stewart2008_ekman_current_across_wind": ekman_spiral,
        "stewart2008_ekman_transport": ekman_transport,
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


def test_rounded_peak_of_the_triangle() -> None:
    """Against the triangle of the same volume, whose fall lasts 1.67 rises."""
    peak = value(
        "nrcs2007_triangular_peak_discharge",
        "m^3/s",
        A=Q_(1.0, "km^2"),
        Q=Q_(1.0, "mm"),
        T_p=Q_(1.0, "hour"),
    )
    volume = peak * 3600 * (1 + 1.67) / 2
    assert volume / 1000 - 1 == pytest.approx(1.25e-3, rel=0.01)


def test_the_means_of_a_routing_step() -> None:
    """Against the reach fed by an inflow linear in time, solved exactly."""
    t, x, k = s("t"), sympy.Rational(1, 5), sympy.Integer(2)
    inflow = 1 + 3 * t
    exact = inflow - 3 * k + 6 * k * sympy.exp(-t / (k * (1 - x)))
    balance = k * (x * inflow + (1 - x) * exact).diff(t) - inflow + exact
    assert size(balance) < 1e-25
    start = exact.subs(t, 0)
    step = {"K": k, "X": x, "dt": t, "I_1": 1, "I_2": inflow, "O_1": start}
    assert order(formula("muskingum_routing_step", **step), exact, t) == 3


@pytest.mark.parametrize(("wetness", "excess"), [(0.95, 0.228), (0.8, 0.995)])
def test_largest_infiltration_against_the_steady_flow(
    wetness: float, excess: float
) -> None:
    """With the conductivity and the diffusivity of every depth (a loam)."""
    values = {"b": 5.39, "K_s": 7e-6, "h_s": 0.478, "theta_s": 0.451}
    theta, depth = s("theta"), 0.035
    dry = wetness * values["theta_s"]
    diffusivity = formula("clapp_hornberger1978_diffusivity", **values)
    conductivity = formula(
        "clapp_hornberger1978_conductivity",
        **{name: values[name] for name in ("b", "K_s", "theta_s")},
    )
    d = sympy.lambdify(theta, diffusivity, "math")
    k = sympy.lambdify(theta, conductivity, "math")

    def reached(flux: float) -> float:
        """q = K - D dtheta/dz: the depth where theta is that of the soil."""
        nodes = np.linspace(dry, values["theta_s"], 2001)
        return float(np.trapezoid([d(x) / (flux - k(x)) for x in nodes], nodes))

    low, high = 1.0001 * values["K_s"], 1e-2
    for _ in range(80):
        middle = math.sqrt(low * high)
        low, high = (middle, high) if reached(middle) > depth else (low, middle)
    found = formula(
        "ecmwf_cy50r1_maximum_infiltration",
        **values,
        rho_w=1,
        theta_1=dry,
        z_1=2 * depth,
    )
    assert float(found) / low - 1 == pytest.approx(excess, rel=0.01)


def drawdown(key: str, u: float) -> float:
    """s, for Q = 4 pi T and a distance and a time that give u."""
    return value(
        key,
        "m",
        Q=Q_(4 * math.pi * 0.01, "m^3/s"),
        T=Q_(0.01, "m^2/s"),
        S=Q_(1e-4, ""),
        r=Q_(20.0, "m"),
        t=Q_(20.0**2 * 1e-4 / (4 * 0.01 * u), "s"),
    )


def test_drawdown_around_a_well() -> None:
    """The exponential integral solves the equation; the formulas are near it."""
    r, t, storage, transmissivity, q = s("r t S T Q")
    u = r**2 * storage / (4 * transmissivity * t)
    exact = q / (4 * sympy.pi * transmissivity) * sympy.expint(1, u)
    head = -exact
    left = head.diff(r) / r + head.diff(r, 2)
    assert size(left - storage / transmissivity * head.diff(t)) < 1e-20
    # The discharge through a cylinder tends to Q near the well.
    through = 2 * sympy.pi * r * transmissivity * head.diff(r)
    assert size(through - q * sympy.exp(-u)) < 1e-20
    for x in np.geomspace(1e-8, 5.0, 60).tolist():
        well = float(mpmath.e1(x))
        kumbhakar = value("kumbhakar2024_well_function", "", u=Q_(x, ""))
        assert kumbhakar == pytest.approx(well, rel=5.5e-4)
        assert drawdown("theis1935_drawdown", x) == pytest.approx(well, rel=5.5e-4)
    for x, error in ((1e-4, -1.16e-5), (0.01, -2.47e-3), (0.1, -0.0535)):
        found = drawdown("cooper_jacob1946_drawdown", x)
        assert found / float(mpmath.e1(x)) - 1 == pytest.approx(error, rel=0.03)


def test_linear_exponent_of_the_moist_potential_temperature() -> None:
    """Against the mixture of two gases, from 1000 to 500 hPa."""
    for ratio, error in ((0.0, -2.2e-4), (20.0, -4.5e-4)):
        state = {"T": Q_(280.0, "K"), "p": Q_(500.0, "hPa"), "r": Q_(ratio, "g/kg")}
        exact = value("bechtold2015_potential_temperature_moist_air", "K", **state)
        found = value("bolton1980_potential_temperature_moist_air", "K", **state)
        assert found / exact - 1 == pytest.approx(error, rel=0.02)


def test_differences_between_two_parcels_of_sea_water() -> None:
    """N^2 = g^2 drho/dsigma dsigma/dp, for a density of p and of sigma."""
    p, sigma, dp = s("p sigma x")
    # Each parcel keeps its sigma, which depends on the depth alone.
    density = (1 + p / 10) * (1 + sigma / 20)
    here, g = sympy.Rational(3, 2), sympy.Integer(2)
    kept = sympy.exp(-p)
    # The equation, with dz = -dp/(rho g) and 1/c^2 = drho/dp at constant sigma.
    column = density.subs(sigma, kept)
    sound = density.diff(p).subs(sigma, kept)
    squared = -g / column * (column.diff(p) - sound) * -column * g
    expected = g**2 * density.diff(sigma).subs(sigma, kept) * kept.diff(p)
    assert size(squared - expected) < 1e-25

    def brought(pressure: Any) -> Any:
        return density.subs({p: here, sigma: kept.subs(p, pressure)})

    found = formula(
        "teos10_square_of_buoyancy_frequency",
        g=g,
        rho_l=brought(here + dp / 2),
        rho_u=brought(here - dp / 2),
        dP=dp,
    )
    # Differences at the middle: an error in dP^2; dP, for the value at 0.
    exact = squared.subs(p, here)
    assert order(sympy.expand(found * dp), exact * dp, dp) == 3


def test_parabolas_for_the_arcs_of_sound_rays() -> None:
    """On a circle of radius R, horizontal at its top: R (1 - cos), R sin."""
    angle, radius = 0.1, 80000.0
    height, along = radius * (1 - math.cos(angle)), radius * math.sin(angle)
    metres = {"H": Q_(height, "m"), "R": Q_(-radius, "m")}
    limiting = value("sound_duct_limiting_ray_angle", "rad", d_s=Q_(0, "m"), **metres)
    assert limiting / angle - 1 == pytest.approx(-(angle**2) / 24, rel=0.01)
    skip = value("surface_duct_skip_distance", "m", **metres)
    assert skip / (2 * along) - 1 == pytest.approx(angle**2 / 8, rel=0.01)
    grazing = Q_(1500.0, "m/s")
    bottom = value(
        "colossus1985_bottom_skip_distance",
        "m",
        D=Q_(height, "m"),
        c_m=grazing,
        g=Q_(-1500.0 / radius, "1/s"),
    )
    assert bottom == pytest.approx(skip, rel=1e-12)
    # Two arcs each way, of different radii, of the same angle at the elbow.
    below = 3 * radius
    zone = value(
        "coppens1979_convergence_zone_range",
        "m",
        Z=Q_((radius + below) * (1 - math.cos(angle)), "m"),
        c_0=grazing,
        c_e=grazing * math.cos(angle),
    )
    exact = 2 * (radius + below) * math.sin(angle)
    rounded = 2.8 / (2 * math.sqrt(2))
    assert zone / exact / rounded - 1 == pytest.approx(angle**2 / 8, rel=0.01)
    # The radius is that of the equation: 1/R = g/c where the ray is horizontal.
    horizontal = formula("sound_ray_radius_of_curvature", theta_0=0)
    assert horizontal == -s("c_0") / s("g")


#: The radius of the Earth of ITU-R P.453 and P.834, in m.
EARTH = 6.37e6


@pytest.mark.parametrize("gradient", [-300.0, -157.0, -40.0, 0.0, 80.0])
def test_modified_refractivity_and_the_curvature_of_a_ray(gradient: float) -> None:
    """1/a - 1/r along a horizontal ray, per million and per km."""

    def modified(height: float) -> float:
        refractivity = Q_(320.0 + gradient * height, "ppm")
        key = "itu_r_p453_modified_refractivity"
        return value(key, "ppm", N=refractivity, h=Q_(height, "km"))

    index = 1 + 320e-6
    curvature = -1 / index * gradient * 1e-9  # the equation, per m, phi = 0
    exact = (1 / EARTH - curvature) * 1e9
    assert modified(1.0) - modified(0.0) == pytest.approx(exact, abs=0.15)


@pytest.mark.parametrize("length", [-20.0, 200.0])
def test_duct_height_where_the_ray_follows_the_earth(length: float) -> None:
    """The gradient of the index there, put into the equation."""
    scales = {"q_s": Q_(-0.15, "g/kg"), "T_s": Q_(-0.1, "K"), "L": Q_(length, "m")}
    for key, phi, turbulent in (
        ("fairall1978_evaporation_duct_height", "fairall1978", 1.35 * 0.35),
        ("frederickson1994_evaporation_duct_height", "frederickson1994", 0.4),
    ):
        height = value(key, "m", **scales)
        kind = "heat" if phi == "fairall1978" else "scalar"
        zeta = Q_(height / length, "")
        slope = value(f"{phi}_gradient_function_{kind}", "", zeta=zeta)
        # dN/dz of the surface layer, and that of a hydrostatic air.
        gradient = (7.2 * -0.15 - 1.3 * -0.1) * slope / (turbulent * height) - 0.032
        radius = 1 / (-gradient * 1e-6)
        assert radius == pytest.approx(EARTH, rel=1e-3), key


def test_the_radar_beam_over_an_earth_of_four_thirds() -> None:
    """The ray of the equation over a round Earth, followed step by step."""
    earth, start, slant = 6374.0, 0.03, 200.0
    for elevation, height_error, ground_error in ((0.5, 3e-4, 0.02), (3.0, 1e-3, 0.06)):
        angle = math.radians(elevation)
        state, steps = np.array([start, 0.0, angle]), 2000

        def change(at: Any, earth: float = earth) -> Any:
            """Height, angle at the centre of the Earth, angle of the ray."""
            turn = math.cos(at[2]) / (earth + at[0])
            curvature = math.cos(at[2]) / (4 * earth)
            return np.array([math.sin(at[2]), turn, turn - curvature])

        ds = slant / steps
        for _ in range(steps):
            state = state + ds * change(state + ds / 2 * change(state))
        height = value(
            "rinehart2010_radar_beam_height",
            "km",
            r=Q_(slant, "km"),
            phi=Q_(angle, "rad"),
            H_0=Q_(start, "km"),
        )
        ground = value(
            "gao2005_radar_ground_distance",
            "km",
            r=Q_(slant, "km"),
            theta=Q_(angle, "rad"),
            a_e=Q_(4 / 3 * earth, "km"),
        )
        assert height == pytest.approx(float(state[0]), abs=height_error)
        assert ground == pytest.approx(float(earth * state[1]), abs=ground_error)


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
        },
        "water_storage_balance": {"nrcs2007_triangular_peak_discharge"},
        "radial_groundwater_flow": {
            "theis1935_drawdown",
            "kumbhakar2024_well_function",
            "cooper_jacob1946_drawdown",
        },
        "adiabatic_temperature_change": {"bolton1980_potential_temperature_moist_air"},
        "buoyancy_frequency": {"teos10_square_of_buoyancy_frequency"},
        "ray_curvature": {
            "sound_duct_limiting_ray_angle",
            "surface_duct_skip_distance",
            "colossus1985_bottom_skip_distance",
            "coppens1979_convergence_zone_range",
            "itu_r_p453_modified_refractivity",
            "fairall1978_evaporation_duct_height",
            "frederickson1994_evaporation_duct_height",
            "rinehart2010_radar_beam_height",
            "gao2005_radar_ground_distance",
        },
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
