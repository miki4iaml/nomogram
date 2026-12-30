# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the black-body radiation family.

Expected values are computed with the standard library from the laws as
the sources print them, or are printed by the sources.
"""

import math

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
H, C, K = 6.62607015e-34, 299792458.0, 1.380649e-23


def value(key: str, unit: str, **inputs: object) -> float:
    return float(F[key].evaluate(**inputs).to(unit).magnitude)  # type: ignore[arg-type]


@pytest.mark.parametrize(("wavelength", "t"), [(11e-6, 300.0), (0.5e-6, 5772.0)])
def test_planck_law_and_its_exitance(wavelength: float, t: float) -> None:
    x = H * C / (wavelength * K * t)
    radiance = 2 * H * C**2 / wavelength**5 / math.expm1(x)
    inputs = {"lamda": Q_(wavelength, "m"), "T": Q_(t, "K")}
    assert value("planck_spectral_radiance", "W/(m^2*m*sr)", **inputs) == pytest.approx(
        radiance, rel=1e-12
    )
    assert value("planck_spectral_exitance", "W/(m^2*m)", **inputs) == pytest.approx(
        math.pi * radiance, rel=1e-12
    )


def test_planck_law_integrates_to_the_stefan_boltzmann_law() -> None:
    t = 288.15
    log_wavelength = np.linspace(math.log(1e-6), math.log(5e-2), 20001)
    wavelength = np.exp(log_wavelength)
    spectrum = (
        F["planck_spectral_radiance"]
        .evaluate(lamda=Q_(wavelength, "m"), T=Q_(t, "K"))
        .to("W/(m^2*m*sr)")
        .magnitude
    )
    total = np.trapezoid(spectrum * wavelength, log_wavelength)
    radiance = value("stefan_boltzmann_radiance", "W/(m^2*sr)", T=Q_(t, "K"))
    assert total == pytest.approx(radiance, rel=1e-6)
    assert value("stefan_boltzmann_exitance", "W/m^2", T=Q_(t, "K")) == pytest.approx(
        math.pi * radiance, rel=1e-12
    )
    # 5.67032e-8 T^4 in the source, with the constants of 1973.
    assert math.pi * radiance == pytest.approx(5.67032e-8 * t**4, rel=2e-5)


def test_approximations_hold_to_the_accuracy_the_source_states() -> None:
    # Richmond and Nicodemus (1985), p. 11: the products lambda T, in m K.
    def departure(key: str, product: float) -> float:
        inputs = {"lamda": Q_(product / 300.0, "m"), "T": Q_(300.0, "K")}
        planck = value("planck_spectral_radiance", "W/(m^2*m*sr)", **inputs)
        return value(key, "W/(m^2*m*sr)", **inputs) / planck - 1

    assert departure("wien_spectral_radiance", 3.1e-3) == pytest.approx(
        -0.00965, abs=1e-5
    )
    assert departure("wien_spectral_radiance", 6.0e-3) == pytest.approx(
        -0.0909, abs=1e-4
    )
    assert departure("rayleigh_jeans_spectral_radiance", 0.77) == pytest.approx(
        0.0094, abs=1e-5
    )
    # Printed as 10 %.
    assert departure("rayleigh_jeans_spectral_radiance", 0.070) == pytest.approx(
        0.1102, abs=1e-4
    )


def test_the_peak_depends_on_the_spectral_variable() -> None:
    t = Q_(288.15, "K")
    by_wavelength = value("wien_peak_wavelength", "um", T=t)
    frequency = value("wien_peak_frequency", "Hz", T=t)
    wavenumber = value("wien_peak_wavenumber", "1/cm", T=t)
    assert by_wavelength == pytest.approx(2897.7719552 / 288.15, rel=2e-11)
    assert frequency == pytest.approx(5.878925757e10 * 288.15, rel=1e-9)
    assert wavenumber == pytest.approx(frequency / C / 100, rel=1e-9)
    assert 1e4 / wavenumber == pytest.approx(17.70, abs=0.005)
    near = [
        value("planck_spectral_radiance", "W/(m^2*um*sr)", lamda=Q_(w, "um"), T=t)
        for w in (0.99 * by_wavelength, by_wavelength, 1.01 * by_wavelength)
    ]
    assert near[1] == max(near)


def test_brightness_temperature_inverts_the_planck_law() -> None:
    # The example of Stull (2017), p. 224: about 239 K.
    assert value(
        "planck_brightness_temperature",
        "K",
        L_lamda=Q_(1.1, "W/(m^2*um*sr)"),
        lamda=Q_(6.7, "um"),
    ) == pytest.approx(239, abs=0.5)
    radiance = F["planck_spectral_radiance"].evaluate(
        lamda=Q_(11.0, "um"), T=Q_(250.0, "K")
    )
    assert value(
        "planck_brightness_temperature", "K", L_lamda=radiance, lamda=Q_(11.0, "um")
    ) == pytest.approx(250.0, rel=1e-12)


@pytest.mark.parametrize(("nu", "expected"), [(89.0, 247.8704), (183.31, 245.6271)])
def test_rayleigh_jeans_brightness_temperature(nu: float, expected: float) -> None:
    inputs = {"nu": Q_(nu, "GHz"), "T": Q_(250.0, "K")}
    standard = value(
        "rayleigh_jeans_brightness_temperature_of_black_body", "K", **inputs
    )
    assert standard == pytest.approx(expected, abs=1e-4)
    modified = value(
        "modified_rayleigh_jeans_brightness_temperature_of_black_body", "K", **inputs
    )
    assert modified - standard == pytest.approx(H * nu * 1e9 / (2 * K), rel=1e-9)
    assert modified == pytest.approx(250.0, abs=0.03)


def test_the_modified_form_departs_from_a_low_temperature() -> None:
    inputs = {"nu": Q_(205.0, "GHz"), "T": Q_(2.73, "K")}
    assert value(
        "modified_rayleigh_jeans_brightness_temperature_of_black_body", "K", **inputs
    ) == pytest.approx(5.19, abs=0.01)


def test_a_brightness_temperature_is_no_temperature_of_the_surface() -> None:
    brightness = F["planck_brightness_temperature"].output
    rayleigh_jeans = F["rayleigh_jeans_brightness_temperature_of_black_body"].output
    surface = F["stefan_boltzmann_exitance"].inputs[0]
    assert not feeds(brightness.kind, surface.kind)
    assert not feeds(rayleigh_jeans.kind, surface.kind)
    assert brightness.kind != rayleigh_jeans.kind


def test_no_negative_wavelength_nor_frequency() -> None:
    t = Q_(300.0, "K")
    radiance = F["planck_spectral_radiance"].evaluate(lamda=Q_([-10, 10], "um"), T=t)
    np.testing.assert_array_equal(np.isnan(radiance.magnitude), [True, False])
    brightness = F["rayleigh_jeans_brightness_temperature_of_black_body"].evaluate(
        nu=Q_([-89, 89], "GHz"), T=t
    )
    np.testing.assert_array_equal(np.isnan(brightness.magnitude), [True, False])
