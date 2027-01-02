# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the optics of the atmosphere.

Expected values are printed by the sources, or computed with the standard
library from the formulas as the sources print them.
"""

import math

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations


def value(name: str, unit: str = "", /, **inputs: object) -> float:
    quantities = {
        k: x if hasattr(x, "magnitude") else Q_(x, "") for k, x in inputs.items()
    }
    return float(F[name].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


def test_the_two_forms_of_the_transmittance_agree() -> None:
    layer = value("direct_transmittance_of_layer", tau=0.3, mu_0=0.5)
    assert layer == pytest.approx(math.exp(-0.6))
    assert value("beer_lambert_transmittance", m=2, tau=0.3) == pytest.approx(layer)


def test_a_mixture_of_two_aerosols() -> None:
    layer = {
        "p_1": Q_(80000, "Pa"),
        "p_2": Q_(90000, "Pa"),
        "g": Q_(9.80665, "m/s^2"),
    }
    taus = [
        value("aerosol_optical_depth_of_layer", q=q, beta=Q_(beta, "m^2/kg"), **layer)
        for q, beta in ((1e-8, 3000), (5e-9, 8000))
    ]
    assert taus == pytest.approx([0.3 / 9.80665, 0.4 / 9.80665])
    mixture = {"tau_1": taus[0], "omega_1": 0.95, "tau_2": taus[1], "omega_2": 0.3}
    omega = value("single_scattering_albedo_of_mixture", **mixture)
    assert omega == pytest.approx((3 * 0.95 + 4 * 0.3) / 7)
    asymmetry = value("asymmetry_factor_of_mixture", g_1=0.7, g_2=0.35, **mixture)
    assert asymmetry == pytest.approx((2.85 * 0.7 + 1.2 * 0.35) / 4.05)
    # The absorption of the mixture is the sum of those of its parts.
    absorbed = value("absorption_optical_depth", tau=sum(taus), omega=omega)
    parts = [
        value("absorption_optical_depth", tau=tau, omega=part)
        for tau, part in zip(taus, (0.95, 0.3), strict=True)
    ]
    assert absorbed == pytest.approx(sum(parts))


def test_the_delta_scaling_keeps_the_absorption() -> None:
    tau = value("delta_scaled_optical_depth", tau=1, omega=0.9, g=0.85)
    omega = value("delta_scaled_single_scattering_albedo", omega=0.9, g=0.85)
    asymmetry = value("delta_scaled_asymmetry_factor", g=0.85)
    assert tau == pytest.approx(0.34975)
    assert omega == pytest.approx(0.9 * 0.2775 / 0.34975)
    assert asymmetry == pytest.approx(0.85 / 1.85)
    assert (1 - omega) * tau == pytest.approx((1 - 0.9) * 1)


def test_the_moments_of_the_henyey_greenstein_phase_function() -> None:
    """Equations 2 and 3: the integral is the albedo, the mean cosine g."""
    albedo, g = 0.8, 0.6
    step = math.pi / 2000
    theta = (np.arange(2000) + 0.5) * step
    phase = F["henyey_greenstein1941"].evaluate(
        Theta=Q_(theta, "rad"), omega=Q_(albedo, ""), g=Q_(g, "")
    )
    part = phase.to("1/sr").magnitude * 2 * math.pi * np.sin(theta) * step
    assert part.sum() == pytest.approx(albedo, rel=1e-5)
    assert (part * np.cos(theta)).sum() == pytest.approx(g * albedo, rel=1e-5)


def test_the_henyey_greenstein_phase_function_forward_and_aside() -> None:
    forward, aside = (
        value(
            "henyey_greenstein1941", "1/sr", Theta=Q_(angle, "degree"), omega=1, g=0.85
        )
        for angle in (0, 90)
    )
    assert forward == pytest.approx(1.85 / (4 * math.pi * 0.15**2))
    assert aside == pytest.approx(0.2775 / (4 * math.pi * 1.7225**1.5))


def test_the_angstrom_law_and_its_exponent() -> None:
    blue, red = Q_(440, "nm"), Q_(870, "nm")
    alpha = value("angstrom_exponent", tau_1=0.2, tau_2=0.1, lamda_1=blue, lamda_2=red)
    assert alpha == pytest.approx(math.log(2) / math.log(870 / 440))
    back = value(
        "angstrom_optical_depth", tau_0=0.2, lamda=red, lamda_0=blue, alpha=alpha
    )
    assert back == pytest.approx(0.1)


@pytest.mark.parametrize(
    ("wavelength", "hansen_travis", "bodhaine"),
    [(306.3, 1.1051, 1.1122), (320.1, 0.9163, 0.9208)],
)
def test_the_rayleigh_optical_depths_of_kiedron_and_stierle(
    wavelength: float, hansen_travis: float, bodhaine: float
) -> None:
    """Table 1 of Kiedron and Stierle (2009)."""
    lamda = Q_(wavelength, "nm")
    assert value(
        "hansen_travis1974_rayleigh_optical_depth", lamda=lamda
    ) == pytest.approx(hansen_travis, abs=6e-5)
    assert value("bodhaine1999_rayleigh_optical_depth", lamda=lamda) == pytest.approx(
        bodhaine, abs=6e-5
    )


def test_the_fit_of_bodhaine_stays_within_its_wavelengths() -> None:
    fit = F["bodhaine1999_rayleigh_optical_depth"]
    result = fit.evaluate(lamda=Q_([0.2, 0.25, 1.0, 10.0], "um")).magnitude
    assert np.isnan(result).tolist() == [True, False, False, True]


def test_the_optical_depth_of_a_water_cloud() -> None:
    water = Q_(100, "g/m^2")
    droplets = {"rho_w": Q_(1000, "kg/m^3"), "r_e": Q_(10, "um")}
    name = "cloud_optical_depth_from_effective_radius"
    assert value(name, W=water, **droplets) == pytest.approx(15)
    fits = ("visible", "near_infrared")
    names = [f"stephens1978_cloud_optical_depth_{band}" for band in fits]
    visible, infrared = (value(name, W=water) for name in names)
    assert visible == pytest.approx(10 ** (0.2633 + 1.7095 * math.log(2)))
    assert infrared == pytest.approx(10 ** (0.3492 + 1.6518 * math.log(2)))
    # The droplets the fit implies have the size of those of real clouds.
    assert 4 < 1.5 * 100 / visible < 10


def test_a_thick_water_cloud_is_a_black_body() -> None:
    for flux, coefficient in (("downward", 0.158), ("upward", 0.130)):
        name = f"stephens1978_cloud_emissivity_{flux}"
        thin = value(name, W=Q_(0.005, "kg/m^2"))
        assert thin == pytest.approx(1 - math.exp(-5 * coefficient))
        assert value(name, W=Q_(30, "g/m^2")) > 0.97
