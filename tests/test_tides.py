# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tides: mean longitudes, equilibrium tide, constituents, coefficient."""

from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
LONGITUDES = {
    "s": "iers2010_mean_longitude_of_moon",
    "h": "iers2010_mean_longitude_of_sun",
    "p": "iers2010_mean_longitude_of_lunar_perigee",
    "N": "iers2010_mean_longitude_of_lunar_node",
    "p_1": "iers2010_mean_longitude_of_solar_perigee",
}
#: Doodson multipliers of tau, s, h, p, N' and p1, and the speed in degrees
#: per hour of Simon (2007), tables 5.1a and 5.1b.
CONSTITUENTS = {
    "M2": ((2, 0, 0, 0, 0, 0), 28.98410424),
    "S2": ((2, 2, -2, 0, 0, 0), 30.0),
    "N2": ((2, -1, 0, 1, 0, 0), 28.43972956),
    "K2": ((2, 2, 0, 0, 0, 0), 30.08213728),
    "K1": ((1, 1, 0, 0, 0, 0), 15.04106864),
    "O1": ((1, -1, 0, 0, 0, 0), 13.94303560),
    "P1": ((1, 1, -2, 0, 0, 0), 14.95893136),
    "Q1": ((1, -2, 0, 1, 0, 0), 13.39866092),
}


def longitudes(days: Any) -> dict[str, Any]:
    return {
        name: F[key].evaluate(n=Q_(days, "day")).to("deg")
        for name, key in LONGITUDES.items()
    }


def argument(
    constituent: str, days: float, hours: float, quarters: float = 0.0
) -> float:
    """V at Greenwich, in degrees, ``hours`` after 0 h UT of the day whose
    midnight is ``days`` after J2000.0."""
    at = longitudes(days + hours / 24)
    tau = F["mean_lunar_time"].evaluate(
        t_UT=Q_(hours, "hour"), h=at["h"], s=at["s"], lamda_E=Q_(0.0, "deg")
    )
    m = CONSTITUENTS[constituent][0]
    names = ("m_tau", "m_s", "m_h", "m_p", "m_N", "m_p1")
    multipliers: dict[str, Any] = {
        k: Q_(float(v), "") for k, v in zip(names, m, strict=True)
    }
    found = F["tidal_constituent_argument"].evaluate(
        **multipliers, m_90=Q_(quarters, ""), tau=tau, **at
    )
    return float(found.to("deg").magnitude)


@pytest.mark.parametrize("years", [0.0, 27.0, -40.0])
def test_the_mean_longitudes_agree_with_another_source(years: float) -> None:
    # Simon (2007), table 5.3, p. 116, good to 0.01 degree. Two numbers of
    # the table depart from the IERS and are replaced here: the quadratic term
    # of p, -0.103 (ten times that of the IERS, left out), and the constant of
    # N', 234.555 (the IERS gives 234.955).
    t = years * 365.25 / 36525
    expected = {
        "s": 218.3165 + 481267.8804 * t - 0.0016 * t**2,
        "h": 280.4661 + 36000.7698 * t + 0.0003 * t**2,
        "p": 83.3535 + 4069.0215 * t,
        "N": -(234.955 + 1934.1363 * t + 0.0021 * t**2),
        "p_1": 282.9384 + 1.7195 * t + 0.0005 * t**2,
    }
    for name, value in longitudes(years * 365.25).items():
        gap = (float(value.magnitude) - expected[name] + 180) % 360 - 180
        assert abs(gap) < 0.01, name


@pytest.mark.parametrize("constituent", CONSTITUENTS)
def test_the_speed_of_the_constituents(constituent: str) -> None:
    speed = (argument(constituent, 8000, 20) - argument(constituent, 8000, 0)) / 20
    # The argument reaches some millions of degrees: 1e-6 degree per hour.
    assert speed == pytest.approx(CONSTITUENTS[constituent][1], abs=1e-6)


def test_the_phases_of_the_diurnal_constituents() -> None:
    # At Greenwich on 1 January 2000, 12 h UT: computed with the package
    # UTide, for the phase codes of Simon (2007), pp. 366 to 369.
    for constituent, quarters, expected in (("K1", 1.0, 190.47), ("O1", -1.0, 293.83)):
        found = argument(constituent, -0.5, 12.0, quarters)
        assert found % 360 == pytest.approx(expected, abs=0.01)


def test_the_lunar_day_and_the_longitude() -> None:
    at = longitudes(0.0)
    here, east = (
        F["mean_lunar_time"].evaluate(
            t_UT=Q_(12.0, "hour"), h=at["h"], s=at["s"], lamda_E=Q_(lon, "deg")
        )
        for lon in (0.0, 15.0)
    )
    assert (east - here).to("deg").magnitude == pytest.approx(15)


def equilibrium(body: str, **inputs: Any) -> Any:
    return F[f"equilibrium_tide_of_{body}"].evaluate(**inputs).to("m").magnitude


def test_the_equilibrium_tide_from_the_parameters_of_the_source() -> None:
    # Simon (2007), p. 78: chi = 5.62e-8 for the Moon and 2.58e-8 for the Sun,
    # of which the height at the zenith is a chi, and half of it, below the
    # mean level, where the body is on the horizon.
    a = 6378136.6
    for body, chi, distance in (
        ("moon", 5.62e-8, Q_(384400.0, "km")),
        ("sun", 2.58e-8, Q_(1.0, "au")),
    ):
        common = {"phi_c": Q_(0.0, "deg"), "delta": Q_(0.0, "deg"), "Delta": distance}
        zenith = equilibrium(body, h=Q_(0.0, "deg"), **common)
        horizon = equilibrium(body, h=Q_(90.0, "deg"), **common)
        assert zenith == pytest.approx(a * chi, rel=3e-3)
        assert horizon == pytest.approx(-zenith / 2, rel=1e-12)


def test_the_equilibrium_tide_is_the_second_legendre_polynomial() -> None:
    # Equation 3.26, in the zenith angle, and 3.28, in the hour angle, are
    # the same: computed here over random positions.
    rng = np.random.default_rng(2027)
    phi, delta = rng.uniform(-1.5, 1.5, (2, 200))
    h = rng.uniform(-np.pi, np.pi, 200)
    cosine = np.sin(phi) * np.sin(delta) + np.cos(phi) * np.cos(delta) * np.cos(h)
    a, distance = 6378136.6, 3.8e8
    expected = 0.0123000371 * a * (a / distance) ** 3 * (3 * cosine**2 - 1) / 2
    found = equilibrium(
        "moon",
        phi_c=Q_(phi, "rad"),
        delta=Q_(delta, "rad"),
        h=Q_(h, "rad"),
        Delta=Q_(distance, "m"),
    )
    assert found == pytest.approx(expected, abs=1e-12)


def test_the_earth_yields_to_the_tide() -> None:
    found = F["equilibrium_tide_elastic_earth"].evaluate(
        zeta_L=Q_(0.30, "m"), zeta_S=Q_(0.10, "m")
    )
    assert found.to("m").magnitude == pytest.approx(0.40 * 0.68745, rel=1e-9)


def test_the_nodal_corrections_of_m2() -> None:
    node = Q_(np.array([0.0, 90.0, 180.0]), "deg")
    f = F["iho2017_m2_nodal_factor"].evaluate(N=node).magnitude
    assert f == pytest.approx([0.9636, 1.0005, 1.0382], abs=1e-9)
    u = F["iho2017_m2_nodal_phase"].evaluate(N=node).to("deg").magnitude
    assert u == pytest.approx([0.0, -2.14, 0.0], abs=1e-9)


def test_a_constituent_is_high_when_its_argument_reaches_its_lag() -> None:
    def height(argument: float) -> float:
        found = F["tidal_constituent_height"].evaluate(
            f=Q_(0.9636, ""),
            H=Q_(2.04, "m"),
            V=Q_(argument, "deg"),
            u=Q_(-2.0, "deg"),
            G=Q_(138.0, "deg"),
        )
        return float(found.to("m").magnitude)

    assert height(140.0) == pytest.approx(0.9636 * 2.04)
    assert height(140.0 + 180) == pytest.approx(-0.9636 * 2.04)


def test_the_tidal_coefficient() -> None:
    def laplace(distance: float, apart: float) -> float:
        found = F["laplace_tidal_coefficient"].evaluate(
            i_L=Q_(distance, ""),
            delta_L=Q_(0.0, "deg"),
            alpha_L=Q_(apart, "deg"),
            i_S=Q_(1.0, ""),
            delta_S=Q_(0.0, "deg"),
            alpha_S=Q_(0.0, "deg"),
            m=Q_(0.36, ""),
        )
        return float(found.magnitude)

    # 100 at a mean equinox with the Moon new or full, by the definition of
    # the unit of height (p. 101); the Moon and the Sun in quadrature oppose.
    assert laplace(1.025 ** (1 / 3), 0.0) == pytest.approx(100)
    assert laplace(1.025 ** (1 / 3), 180.0) == pytest.approx(100)
    assert laplace(1.0, 90.0) == pytest.approx(100 * (1 - 0.36) / (1.025 + 0.36))
    by_height = F["tidal_coefficient_from_high_water"].evaluate(
        h_pm=Q_(7.0, "m"), N_mm=Q_(4.0, "m"), U=Q_(3.0, "m")
    )
    assert by_height.magnitude == pytest.approx(100)


def test_the_kinds_of_the_tide_are_kept_apart() -> None:
    assert not feeds("EquilibriumTideHeight", "TidalConstituentHeight")
    assert not feeds("MeanLongitudeOfTheMoon", "EclipticLongitude")
    assert not feeds("MeanLunarTime", "HourAngle")
    assert not feeds("SunEarthDistance", "EarthMoonDistance")


@pytest.mark.parametrize("word", ["tide", "marée", "tidal coefficient", "M2"])
def test_the_tides_are_found(word: str) -> None:
    found = CATALOG.search(word)
    assert any(F[f.key].family == "tides" for f in found.formulations)
