# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Wind sea: spectra, growth with the fetch, energy flux, breaking."""

from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
G = Q_(9.81, "m/s**2")
FREQUENCIES = np.linspace(0.02, 4.0, 80001)


def value(key: str, unit: str, **inputs: Any) -> Any:
    return F[key].evaluate(**inputs).to(unit).magnitude


def moment(density: Any, order: int) -> float:
    return float(np.trapezoid(density * FREQUENCIES**order, FREQUENCIES))


def pierson_moskowitz(wind: float) -> Any:
    return value(
        "pierson_moskowitz1964_spectrum",
        "m**2/Hz",
        f=Q_(FREQUENCIES, "Hz"),
        U=Q_(wind, "m/s"),
        g=G,
    )


def jonswap(peak: float, alpha: float, gamma: float) -> Any:
    return value(
        "jonswap_spectrum",
        "m**2/Hz",
        f=Q_(FREQUENCIES, "Hz"),
        f_p=Q_(peak, "Hz"),
        alpha=Q_(alpha),
        gamma=Q_(gamma),
        g=G,
    )


def test_the_height_of_the_fully_developed_sea_is_the_integral() -> None:
    # 1.075 brings the wind from 19.5 m to 10 m (WMO-No. 702, p. 21).
    spectrum = pierson_moskowitz(10 * 1.075)
    height = value("wmo2018_fully_developed_wave_height", "m", U_10=Q_(10.0, "m/s"))
    assert height == pytest.approx(2.46)
    assert 4 * moment(spectrum, 0) ** 0.5 == pytest.approx(height, rel=5e-3)


def test_the_peak_of_the_fully_developed_sea() -> None:
    found = value("pierson_moskowitz1964_peak_frequency", "Hz", U=Q_(10.75, "m/s"), g=G)
    peak = FREQUENCIES[np.argmax(pierson_moskowitz(10.75))]
    assert found == pytest.approx(peak, rel=1e-3)


def test_jonswap_without_its_peak_is_pierson_moskowitz() -> None:
    wind = 10.75
    peak = (4 * 0.74 / 5) ** 0.25 * 9.81 / (2 * np.pi * wind)
    assert jonswap(peak, 0.0081, 1.0) == pytest.approx(
        pierson_moskowitz(wind), rel=1e-9
    )


def test_the_peak_of_jonswap_is_raised_by_gamma() -> None:
    at_the_peak = np.searchsorted(FREQUENCIES, 0.2)
    ratio = jonswap(0.2, 0.01, 3.3)[at_the_peak] / jonswap(0.2, 0.01, 1.0)[at_the_peak]
    assert ratio == pytest.approx(3.3, rel=1e-3)


@pytest.mark.parametrize(
    ("reduced_fetch", "ratio"), [(100.0, 0.98), (1000.0, 1.23), (10000.0, 1.55)]
)
def test_the_growth_laws_of_jonswap_drift_apart(
    reduced_fetch: float, ratio: float
) -> None:
    # The source finds its three exponents to agree within 0.1 (2.4.9): the
    # variance of its spectrum grows by that much faster than its straight line.
    at: dict[str, Any] = {
        "U_10": Q_(10.0, "m/s"),
        "X": Q_(reduced_fetch * 100 / 9.81, "m"),
        "g": G,
    }
    peak = value("hasselmann1973_peak_frequency", "Hz", **at)
    alpha = value("hasselmann1973_phillips_parameter", "", **at)
    variance = value("hasselmann1973_wave_variance", "m**2", **at)
    assert peak == pytest.approx(3.5 * 0.981 * reduced_fetch**-0.33)
    found = moment(jonswap(peak, alpha, 3.3), 0) / variance
    assert found == pytest.approx(ratio, abs=0.02)


def test_two_laws_of_growth() -> None:
    # Hwang (2006), table A1, rows 2 and 11, at a dimensionless fetch of 1000.
    wind, fetch = 10.0, 1000 * 100 / 9.81
    at: dict[str, Any] = {"X": Q_(fetch, "m"), "g": G}
    jonswap_law = value(
        "hasselmann1973_wave_variance", "m**2", U_10=Q_(wind, "m/s"), **at
    )
    hwang = value("hwang_wang2004_wave_variance", "m**2", U_10N=Q_(wind, "m/s"), **at)
    scale = wind**4 / 9.81**2
    assert jonswap_law / scale == pytest.approx(1.6e-4)
    assert hwang / scale == pytest.approx(6.19e-7 * 1000**0.81, rel=5e-3)
    peak = value("hwang_wang2004_peak_frequency", "Hz", U_10N=Q_(wind, "m/s"), **at)
    omega = 2 * np.pi * peak * wind / 9.81
    assert omega == pytest.approx(11.86 * 1000**-0.2368)


def test_the_worked_example_of_the_coastal_engineering_manual() -> None:
    # Example II-2-9: 30 m/s over 50 km, 16087 s, 1.39 m/s and 4.1 m.
    wind, fetch = Q_(30.0, "m/s"), Q_(50.0, "km")
    time = value("cem2015_duration_for_fetch_limited_sea", "s", X=fetch, U_10=wind, g=G)
    assert time == pytest.approx(16087, rel=1e-3)
    u_star = Q_(30 * (0.001 * (1.1 + 0.035 * 30)) ** 0.5, "m/s")
    height = value(
        "cem2015_fetch_limited_wave_height", "m", u_star=u_star, X=fetch, g=G
    )
    assert height == pytest.approx(4.1, abs=0.05)


def test_the_equivalent_fetch_grows_with_the_duration() -> None:
    hours = Q_(np.array([1.0, 4.0]), "hour")
    short, long = value(
        "cem2015_equivalent_fetch", "km", u_star=Q_(0.4, "m/s"), t=hours, g=G
    )
    assert long / short == pytest.approx(8)
    assert short == pytest.approx(
        5.23e-3 * 0.16 / 9.81 * (9.81 * 3600 / 0.4) ** 1.5 / 1000
    )


def test_the_height_from_the_peak_and_its_printed_inverse() -> None:
    # Equation 1.49 of the guide, with its rounded coefficients.
    height = value(
        "hasselmann1976_wave_height_from_peak_frequency",
        "m",
        f_p=Q_(0.15, "Hz"),
        U_10=Q_(12.0, "m/s"),
    )
    assert 0.148 * height**-0.6 * 12**0.2 == pytest.approx(0.15, rel=5e-3)
    assert value("peak_wave_period_from_frequency", "s", f_p=Q_(0.125, "Hz")) == 8


def test_the_energy_flux_of_a_sea() -> None:
    flux = value(
        "deep_water_wave_energy_flux",
        "kW/m",
        H_m0=Q_(1.0, "m"),
        T_e=Q_(1.0, "s"),
        rho_w=Q_(1025.0, "kg/m**3"),
        g=G,
    )
    assert flux == pytest.approx(0.49, abs=1e-3)
    # The energy and the peak periods of a Pierson-Moskowitz spectrum.
    spectrum = pierson_moskowitz(10.75)
    energy = moment(spectrum, -1) / moment(spectrum, 0)
    peak = value("pierson_moskowitz1964_peak_frequency", "Hz", U=Q_(10.75, "m/s"), g=G)
    assert energy * peak == pytest.approx(0.857, abs=2e-3)
    growing = jonswap(0.125, 0.0081, 3.3)
    energy = moment(growing, -1) / moment(growing, 0)
    assert energy * 0.125 == pytest.approx(0.903, abs=2e-3)


def test_a_wave_breaks_lower_over_a_shallow_bottom() -> None:
    length = Q_(50.0, "m")
    deep, shallow = (
        value("miche1944_limiting_wave_height", "m", L=length, d=Q_(d, "m"))
        for d in (100.0, 2.0)
    )
    assert deep == pytest.approx(0.142 * 50)
    assert shallow == pytest.approx(0.142 * 50 * np.tanh(2 * np.pi * 2 / 50))


def test_the_kinds_are_kept_apart() -> None:
    for given, asked in (
        ("PeakWavePeriod", "WaveEnergyPeriod"),
        ("WaveEnergyPeriod", "PeakWavePeriod"),
        ("SpectralSignificantWaveHeight", "LimitingWaveHeight"),
        ("WaterDepth", "Fetch"),
        ("Frequency", "PeakWaveFrequency"),
    ):
        assert not feeds(given, asked), (given, asked)


@pytest.mark.parametrize(
    "word",
    ["JONSWAP", "Pierson-Moskowitz", "fetch", "wave power", "breaking", "Tp", "Hm0"],
)
def test_the_wind_sea_is_found(word: str) -> None:
    found = CATALOG.search(word).formulations
    assert any(F[f.key].family == "wind-sea" for f in found)
