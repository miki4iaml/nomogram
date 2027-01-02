# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the position and the phase of the Moon.

Expected values are printed by the sources, or computed with the standard
library from the formulas as the sources print them.
"""

import math

import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
#: 28 June 1969 at 0 h, the example of Van Flandern and Pulkkinen (1979).
EXAMPLE = Q_(-11144.5, "day")
#: The mean distances of table 1 of Miller and Turner (2008).
SUN, MOON = Q_(149598022.6, "km"), Q_(384401, "km")


def value(name: str, unit: str = "", /, **inputs: object) -> float:
    quantities = {
        k: x if hasattr(x, "magnitude") else Q_(x, "") for k, x in inputs.items()
    }
    return float(F[name].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


def degrees(x: float) -> object:
    return Q_(x, "degree")


def test_the_position_of_the_moon_in_1969() -> None:
    """The ephemeris the source compares with, within the terms left out."""
    longitude = value("van_flandern1979_moon_ecliptic_longitude", "degree", n=EXAMPLE)
    assert longitude % 360 == pytest.approx(249 + 55 / 60 + 3 / 3600, abs=0.22)
    latitude = value("van_flandern1979_moon_ecliptic_latitude", "degree", n=EXAMPLE)
    assert latitude == pytest.approx(-(4 + 51 / 60 + 9 / 3600), abs=0.16)
    distance = value("van_flandern1979_earth_moon_distance", "au", n=EXAMPLE)
    assert distance * 23454.8 == pytest.approx(56.55235, rel=4e-3)


def test_the_four_series_term_by_term() -> None:
    n = EXAMPLE.magnitude

    def turn(a: float, b: float) -> float:
        return 2 * math.pi * (a + b * n)

    moon, sun = turn(0.374897, 0.03629164709), turn(0.993126, 0.00273777850)
    elongation = turn(0.827362, 0.03386319198)
    node = turn(0.259091, 0.03674819520)
    longitude = (
        turn(0.606434, 0.03660110129)
        + math.radians(
            22640 * math.sin(moon)
            - 4586 * math.sin(moon - 2 * elongation)
            + 2370 * math.sin(2 * elongation)
            + 769 * math.sin(2 * moon)
            - 668 * math.sin(sun)
            - 412 * math.sin(2 * node)
        )
        / 3600
    )
    assert value(
        "van_flandern1979_moon_ecliptic_longitude", "rad", n=EXAMPLE
    ) == pytest.approx(longitude, abs=1e-9)
    latitude = (
        math.radians(
            18461 * math.sin(node)
            + 1010 * math.sin(moon + node)
            + 1000 * math.sin(moon - node)
            - 624 * math.sin(node - 2 * elongation)
        )
        / 3600
    )
    assert value(
        "van_flandern1979_moon_ecliptic_latitude", "rad", n=EXAMPLE
    ) == pytest.approx(latitude, abs=1e-9)
    radii = (
        60.36298
        - 3.27746 * math.cos(moon)
        - 0.57994 * math.cos(moon - 2 * elongation)
        - 0.46357 * math.cos(2 * elongation)
    )
    assert value(
        "van_flandern1979_earth_moon_distance", "au", n=EXAMPLE
    ) == pytest.approx(radii / 23454.8)
    obliquity = (
        84428 - 47 * (n / 36525 + 1) + 9 * math.cos(turn(0.347343, -0.00014709391))
    )
    assert value(
        "van_flandern1979_obliquity_of_ecliptic", "degree", n=EXAMPLE
    ) == pytest.approx(obliquity / 3600)


@pytest.mark.parametrize("longitude", [10, 100, 190, 280, 350])
@pytest.mark.parametrize("latitude", [-89, -70, -5, 0, 5, 40, 80])
def test_the_equatorial_coordinates(longitude: float, latitude: float) -> None:
    """Equations 6 of Van Flandern and Pulkkinen (1979), as printed."""
    l, b, e = (math.radians(x) for x in (longitude, latitude, 23.44))
    x = math.cos(b) * math.cos(l)
    y = math.cos(b) * math.sin(l) * math.cos(e) - math.sin(b) * math.sin(e)
    z = math.cos(b) * math.sin(l) * math.sin(e) + math.sin(b) * math.cos(e)
    angles = {
        "l": degrees(longitude),
        "beta": degrees(latitude),
        "epsilon": degrees(23.44),
    }
    declination = value("declination_from_ecliptic_coordinates", "rad", **angles)
    assert math.sin(declination) == pytest.approx(z)
    ascension = value("right_ascension_from_ecliptic_coordinates", "rad", **angles)
    assert math.cos(ascension) == pytest.approx(x / math.hypot(x, y))
    assert math.sin(ascension) == pytest.approx(y / math.hypot(x, y))


def test_the_compositions_of_the_moon() -> None:
    angles = {
        "l": F["van_flandern1979_moon_ecliptic_longitude"].evaluate(n=EXAMPLE),
        "beta": F["van_flandern1979_moon_ecliptic_latitude"].evaluate(n=EXAMPLE),
        "epsilon": F["van_flandern1979_obliquity_of_ecliptic"].evaluate(n=EXAMPLE),
    }
    for whole, part in (
        ("van_flandern1979_declination_of_moon", "declination"),
        ("van_flandern1979_right_ascension_of_moon", "right_ascension"),
    ):
        assert value(whole, "rad", n=EXAMPLE) == pytest.approx(
            value(f"{part}_from_ecliptic_coordinates", "rad", **angles)
        )


def test_the_phase_from_the_elongation() -> None:
    elongation = value(
        "elongation_of_moon",
        "degree",
        l=degrees(150),
        l_s=degrees(30),
        beta=degrees(5),
    )
    cosine = math.cos(math.radians(5)) * math.cos(math.radians(120))
    assert elongation == pytest.approx(math.degrees(math.acos(cosine)))
    # A triangle with a right angle at the Earth.
    phase = value("lunar_phase_angle", "degree", psi=degrees(90), Delta=MOON, R=SUN)
    assert phase == pytest.approx(math.degrees(math.atan2(149598022.6, 384401)))
    # Within 0.16 degrees of the supplement of the elongation.
    assert abs(phase - 90) < 0.16
    assert value(
        "lunar_phase_angle", "degree", psi=degrees(180), Delta=MOON, R=SUN
    ) == pytest.approx(0, abs=1e-6)
    assert value("illuminated_fraction_of_moon", i=degrees(60)) == pytest.approx(0.75)


def test_the_phase_at_the_new_and_at_the_full_moon() -> None:
    for elongation, phase in ((0, 180), (1e-6, 180), (180, 0)):
        assert value(
            "lunar_phase_angle", "degree", psi=degrees(elongation), Delta=MOON, R=SUN
        ) == pytest.approx(phase, abs=1e-5)


def test_the_illuminated_fraction_of_the_almanac_office() -> None:
    # Taylor et al. (2010), pp. 9-11: 1 June 2011 at 0 h, near the new Moon.
    elongation = value(
        "elongation_of_moon",
        "degree",
        l=degrees(60.023691900),
        l_s=degrees(70.189728559),
        beta=degrees(2.094854205),
    )
    # The latitude of the Sun, -0.00003 degrees, is neglected.
    assert elongation == pytest.approx(10.377412659, abs=1e-5)
    phase = value(
        "lunar_phase_angle",
        "degree",
        psi=degrees(10.377412659),
        Delta=Q_(0.0026441632, "au"),
        R=Q_(1.0139593548, "au"),
    )
    assert math.cos(math.radians(phase)) == pytest.approx(-0.983557618, abs=1e-9)
    assert value("illuminated_fraction_of_moon", i=degrees(phase)) == pytest.approx(
        0.008221191, abs=1e-9
    )
