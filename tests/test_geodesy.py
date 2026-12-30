# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the position on the Earth.

Expected values are printed by the sources, or computed with the standard
library from the formulas as the sources print them.
"""

import math

import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

F = catalog().formulations
E2 = 0.00669437999014  # WGS 84, 2 f - f^2


def value(key: str, unit: str, **inputs: object) -> float:
    return float(F[key].evaluate(**inputs).to(unit).magnitude)  # type: ignore[arg-type]


def degrees(x: float) -> object:
    return Q_(x, "deg")


def test_geocentric_coordinates_of_the_iogp_example() -> None:
    # IOGP 373-7-2, p. 96, a point of the North Sea.
    phi = degrees(53 + 48 / 60 + 33.820 / 3600)
    lamda = degrees(2 + 7 / 60 + 46.380 / 3600)
    h = Q_(73.0, "m")
    x = value("wgs84_geocentric_x", "m", phi=phi, lamda=lamda, h=h)
    y = value("wgs84_geocentric_y", "m", phi=phi, lamda=lamda, h=h)
    z = value("wgs84_geocentric_z", "m", phi=phi, h=h)
    # The angles are printed to 0.001 arcsecond, 3 cm.
    assert x == pytest.approx(3771793.968, abs=0.03)
    assert y == pytest.approx(140253.342, abs=0.03)
    assert z == pytest.approx(5124304.349, abs=0.03)


@pytest.mark.parametrize("phi", [-89.0, -45.0, 0.0, 10.0, 48.85, 89.0])
def test_geocentric_latitude(phi: float) -> None:
    psi = value("wgs84_geocentric_latitude", "deg", phi=degrees(phi))
    # Snyder (1987), equation 3-28, as printed.
    printed = math.degrees(math.atan((1 - E2) * math.tan(math.radians(phi))))
    assert psi == pytest.approx(printed, abs=1e-10)
    back = value("wgs84_geodetic_latitude", "deg", psi=degrees(psi))
    assert back == pytest.approx(phi, abs=1e-10)
    # The same angle from the coordinates of the point of the ellipsoid.
    zero = Q_(0.0, "m")
    x = value("wgs84_geocentric_x", "m", phi=degrees(phi), lamda=degrees(0), h=zero)
    z = value("wgs84_geocentric_z", "m", phi=degrees(phi), h=zero)
    assert math.degrees(math.atan2(z, x)) == pytest.approx(psi, abs=1e-10)


def test_latitudes_agree_at_the_poles_and_differ_most_near_45_degrees() -> None:
    for pole in (-90.0, 90.0):
        for key, name in (
            ("wgs84_geocentric_latitude", "phi"),
            ("wgs84_geodetic_latitude", "psi"),
        ):
            assert value(key, "deg", **{name: degrees(pole)}) == pytest.approx(pole)
    gap = 45.1 - value("wgs84_geocentric_latitude", "deg", phi=degrees(45.1))
    assert gap == pytest.approx(0.1924, abs=1e-4)


@pytest.mark.parametrize(
    ("phi", "lamda"), [(-33.9, -70.7), (-33.9, 151.2), (40.0, -105.0), (90.0, 0.0)]
)
def test_geocentric_coordinates_in_every_quadrant(phi: float, lamda: float) -> None:
    f, g = math.radians(phi), math.radians(lamda)
    n = 6378137 / math.sqrt(1 - E2 * math.sin(f) ** 2)
    h = 2500.0
    where = {"phi": degrees(phi), "h": Q_(h, "m")}
    x = value("wgs84_geocentric_x", "m", lamda=degrees(lamda), **where)
    y = value("wgs84_geocentric_y", "m", lamda=degrees(lamda), **where)
    z = value("wgs84_geocentric_z", "m", **where)
    assert x == pytest.approx((n + h) * math.cos(f) * math.cos(g), abs=1e-3)
    assert y == pytest.approx((n + h) * math.cos(f) * math.sin(g), abs=1e-3)
    assert z == pytest.approx(((1 - E2) * n + h) * math.sin(f), abs=1e-3)


def test_kinds_that_must_not_be_taken_for_one_another() -> None:
    assert not feeds("GeocentricLatitude", "GeodeticLatitude")
    assert not feeds("GeodeticLatitude", "GeocentricLatitude")
    assert not feeds("GeocentricCoordinateX", "GeocentricCoordinateY")
    assert not feeds("Longitude", "GeodeticLatitude")
