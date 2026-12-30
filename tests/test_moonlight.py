# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the light of the Moon.

Expected values are printed by the sources, or computed with the standard
library from the formulas as the sources print them.
"""

import math

import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
#: The mean distances of table 1 of Miller and Turner (2008).
SUN, MOON = Q_(149598022.6, "km"), Q_(384401, "km")


def value(name: str, unit: str = "", /, **inputs: object) -> float:
    quantities = {
        k: x if hasattr(x, "magnitude") else Q_(x, "") for k, x in inputs.items()
    }
    return float(F[name].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


def degrees(x: float) -> object:
    return Q_(x, "degree")


def test_the_illuminance_of_krisciunas_and_schaefer() -> None:
    full, half = (
        value(
            "krisciunas_schaefer1991_illuminance_outside_atmosphere",
            "lm/ft^2",
            i=degrees(angle),
        )
        for angle in (0, 90)
    )
    # Equations 8 and 9: the magnitude -12.73 at the full Moon.
    assert full == pytest.approx(10 ** (-0.4 * (-12.73 + 16.57)))
    # The half Moon gives about 9 % of the light of the full Moon.
    assert half / full == pytest.approx(0.091, abs=5e-4)


def test_the_extinction_in_magnitudes() -> None:
    air_mass = value("krisciunas_schaefer1991_air_mass", z=degrees(60))
    direct = value(
        "krisciunas_schaefer1991_direct_illuminance",
        "lux",
        I_0=Q_(0.3, "lux"),
        k=0.172,
        X=air_mass,
    )
    assert direct == pytest.approx(0.3 * 10 ** (-0.4 * 0.172 * air_mass))
    # The same light through the law of Beer and Lambert.
    tau = value("optical_depth_from_magnitudes", k=0.172)
    assert 0.3 * value(
        "beer_lambert_transmittance", m=air_mass, tau=tau
    ) == pytest.approx(direct)


@pytest.mark.parametrize(
    ("phase", "luminances"),
    [
        (30, (7216, 1160, 530, 437, 818)),
        (60, (3364, 541, 247, 204, 381)),
        (90, (1351, 217, 99, 82, 153)),
        (120, (391, 63, 29, 24, 44)),
    ],
)
def test_the_luminance_of_the_moonlit_sky(
    phase: float, luminances: tuple[int, ...]
) -> None:
    """Table 2 of Krisciunas and Schaefer (1991), in nanolamberts."""
    outside = F["krisciunas_schaefer1991_illuminance_outside_atmosphere"].evaluate(
        i=Q_(phase, "degree")
    )
    for separation, expected in zip((5, 30, 60, 90, 120), luminances, strict=True):
        luminance = value(
            "krisciunas_schaefer1991_moonlit_sky_luminance",
            "nanolambert",
            rho=degrees(separation),
            I_0=outside,
            k=0.172,
            Z_m=degrees(60),
            Z=degrees(abs(60 - separation)),
        )
        assert luminance == pytest.approx(expected, abs=0.5)


def test_the_full_moon_of_kyba() -> None:
    """The measurement of 14 November 2016: 0.26 lx at 55.5 degrees."""
    near = Q_(351000, "km")
    illuminance = value(
        "kyba2017_horizontal_illuminance",
        "lux",
        I_z=Q_(0.32, "lux"),
        mu=math.sin(math.radians(55.5)),
        d_0=near,
        d=near,
    )
    assert illuminance == pytest.approx(0.26, abs=5e-3)
    far = value(
        "kyba2017_horizontal_illuminance",
        "lux",
        I_z=Q_(0.32, "lux"),
        mu=math.sin(math.radians(26.5)),
        d_0=near,
        d=Q_(391000, "km"),
    )
    assert far == pytest.approx(0.32 * math.sin(math.radians(26.5)) * (351 / 391) ** 2)


def test_the_reflectance_and_the_irradiance_of_the_moon() -> None:
    unit = "W/(m^2*nm)"
    reflectance = value("lunar_disk_reflectance", E_m=Q_(1e-6, unit), E_s=Q_(1, unit))
    assert reflectance == pytest.approx(math.pi * 1e-6 / 6.4177e-5)
    assert value(
        "miller_turner2008_distance_factor", R=SUN, Delta=MOON
    ) == pytest.approx(1)
    assert value(
        "miller_turner2008_distance_factor", R=SUN, Delta=Q_(356500, "km")
    ) == pytest.approx((378022.86 / 350121.86) ** 2)
    irradiance = value(
        "miller_turner2008_full_moon_irradiance",
        "W/m^2",
        alpha=0.116,
        E_0=Q_(1366, "W/m^2"),
        R=SUN,
        Delta=MOON,
    )
    assert irradiance == pytest.approx(
        0.116 * 1366 * (149598022.6 / 149982423.6) ** 2 * (1737.4 / 378022.86) ** 2
    )
