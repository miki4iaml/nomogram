# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the geometry of the Sun and the Moon.

Expected values are printed by the sources, or computed with the standard
library from the formulas as the sources print them.
"""

import math
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

#: The angle between the Moon and the Sun and their angular radii, in rad, at
#: the maximum of an eclipse, from the ephemeris DE421 by Skyfield (radius of
#: the Sun 696 000 km, of the Moon 0.2725076 equatorial radii of the Earth);
#: and the obscuration the U.S. Naval Observatory computes there, in %.
ECLIPSES = {
    "2017-08-21, Los Angeles": (2.9473133e-3, 4.7341587e-3, 4.5995231e-3, 62.2),
    "2017-08-21, Kentucky": (1.0899780e-4, 4.7442739e-3, 4.5995934e-3, 100.0),
    "2023-10-14, Albuquerque": (1.9821971e-4, 4.4185914e-3, 4.6641614e-3, 89.7),
    "2023-10-14, Houston": (7.2776801e-4, 4.4301389e-3, 4.6642109e-3, 84.9),
    "2024-04-08, New York": (1.0723332e-3, 4.8894376e-3, 4.6455618e-3, 89.9),
    "2026-08-12, Paris": (7.8787532e-4, 4.7468439e-3, 4.5915038e-3, 92.1),
}


def value(key: str, unit: str, **inputs: object) -> float:
    quantities = {
        name: x if hasattr(x, "magnitude") else Q_(x, "") for name, x in inputs.items()
    }
    return float(F[key].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


def degrees(x: float) -> object:
    return Q_(x, "deg")


def almanac(n: float) -> tuple[float, float, float]:
    """Return declination, right ascension (degrees) and distance (au)."""
    g = math.radians(357.528 + 0.9856003 * n)
    longitude = math.radians(
        280.460 + 0.9856474 * n + 1.915 * math.sin(g) + 0.020 * math.sin(2 * g)
    )
    obliquity = math.radians(23.439 - 0.0000004 * n)
    declination = math.asin(math.sin(obliquity) * math.sin(longitude))
    ascension = math.atan2(
        math.cos(obliquity) * math.sin(longitude), math.cos(longitude)
    )
    distance = 1.00014 - 0.01671 * math.cos(g) - 0.00014 * math.cos(2 * g)
    return math.degrees(declination), math.degrees(ascension), distance


@pytest.mark.parametrize("n", [-11144.5, 0.0, 9500.3, 9595.0, 9690.0, 9780.0, 9851.0])
def test_almanac_position_of_the_sun(n: float) -> None:
    declination, ascension, distance = almanac(n)
    days = Q_(n, "day")
    assert value("wmo_declination_of_sun", "deg", n=days) == pytest.approx(
        declination, abs=1e-9
    )
    # In every quadrant, up to whole turns.
    turned = value("wmo_right_ascension_of_sun", "deg", n=days) - ascension
    assert math.remainder(turned, 360) == pytest.approx(0, abs=1e-9)
    assert value("wmo_sun_earth_distance", "au", n=days) == pytest.approx(
        distance, rel=1e-12
    )


def test_almanac_against_a_precise_ephemeris() -> None:
    # 21 December 2026 at 12 h UT: ERFA gives -23.4369 degrees and 0.983758
    # au, and a Greenwich mean sidereal time of 18.004856 h.
    n = Q_(9851.0, "day")
    assert value("wmo_declination_of_sun", "deg", n=n) == pytest.approx(
        -23.4369, abs=0.01
    )
    assert value("wmo_sun_earth_distance", "au", n=n) == pytest.approx(
        0.983758, abs=1e-4
    )
    sidereal = value(
        "wmo_hour_angle",
        "deg",
        n=n,
        t_UT=Q_(12, "h"),
        lamda_E=degrees(0),
        alpha=degrees(0),
    )
    assert sidereal / 15 % 24 == pytest.approx(18.004856, abs=1e-5)


@pytest.mark.parametrize("j", [1, 81, 172, 246, 355])
def test_series_by_the_day_of_the_year(j: int) -> None:
    t = 2 * math.pi * (j - 1) / 365
    declination = (
        0.006918
        - 0.399912 * math.cos(t)
        + 0.070257 * math.sin(t)
        - 0.006758 * math.cos(2 * t)
        + 0.000907 * math.sin(2 * t)
        - 0.002697 * math.cos(3 * t)
        + 0.001480 * math.sin(3 * t)
    )
    assert value("spencer1971_declination", "rad", J=j) == pytest.approx(declination)
    spencer = (
        0.0000075
        + 0.001868 * math.cos(t)
        - 0.032077 * math.sin(t)
        - 0.014615 * math.cos(2 * t)
        - 0.040849 * math.sin(2 * t)
    ) * (720 / math.pi)
    assert value("spencer1971_equation_of_time", "min", J=j) == pytest.approx(spencer)
    wmo = (
        0.0172
        + 0.4281 * math.cos(t)
        - 7.3515 * math.sin(t)
        - 3.3495 * math.cos(2 * t)
        - 9.3619 * math.sin(2 * t)
    )
    assert value("wmo_equation_of_time", "min", J=j) == pytest.approx(wmo)
    # The same series, but for the constant: 0.0155 min.
    assert wmo - spencer == pytest.approx(0.0155, abs=5e-4)


@pytest.mark.parametrize(
    ("j", "declination", "equation"),
    [
        (1, -23.0707, -194.4),
        (80, -0.0755, -452.3),
        (172, 23.4449, -85.4),
        (266, 0.2389, 437.6),
        (355, -23.4400, 138.6),
    ],
)
def test_spencer_against_de421(j: int, declination: float, equation: float) -> None:
    # Apparent Sun of 1950 at 0 h UT, DE 421 through Skyfield 1.55: the errors
    # the source states hold at that hour.
    assert value("spencer1971_declination", "deg", J=j) == pytest.approx(
        declination, abs=math.degrees(0.0006)
    )
    assert value("spencer1971_equation_of_time", "s", J=j) == pytest.approx(
        equation, abs=35
    )


def test_fao56_examples() -> None:
    # Example 8: 3 September (day 246) at 20 degrees south.
    phi = degrees(-20)
    assert value("fao56_inverse_relative_distance", "", J=246) == pytest.approx(
        0.985, abs=5e-4
    )
    assert value("fao56_declination", "rad", J=246) == pytest.approx(0.120, abs=5e-4)
    sunset = value("fao56_sunset_hour_angle_of_day", "rad", phi=phi, J=246)
    assert sunset == pytest.approx(1.527, abs=5e-4)
    assert value(
        "fao56_extraterrestrial_radiation", "MJ/(m^2*day)", phi=phi, J=246
    ) == (pytest.approx(32.2, abs=0.05))
    # Example 9.
    assert value("fao56_daylight_hours", "h", omega_s=Q_(sunset, "rad")) == (
        pytest.approx(11.7, abs=0.05)
    )
    # Chapter 4: 0.1889 h on day 274.
    assert value("fao56_seasonal_correction", "h", J=274) == pytest.approx(
        0.1889, abs=5e-5
    )


def test_daily_radiation_is_the_mean_of_the_instantaneous_flux() -> None:
    phi, declination, factor = math.radians(45), math.radians(20), 0.97
    hours = np.linspace(-math.pi, math.pi, 200001)
    cosine = F["cosine_of_zenith_angle"].evaluate(
        phi=Q_(phi, "rad"), delta=Q_(declination, "rad"), h=Q_(hours, "rad")
    )
    # 0.0820 MJ m-2 min-1, the solar constant of FAO-56, in W/m2.
    irradiance = 0.0820e6 / 60 * factor
    flux = (
        F["toa_incoming_shortwave_flux"]
        .evaluate(mu_0=cosine, S_0=Q_(irradiance, "W/m^2"))
        .to("W/m^2")
        .magnitude
    )
    assert flux.min() == 0
    mean = np.trapezoid(flux, hours) / (2 * math.pi)
    daily = value(
        "fao56_extraterrestrial_radiation_from_angles",
        "W/m^2",
        phi=Q_(phi, "rad"),
        delta=Q_(declination, "rad"),
        omega_s=Q_(math.acos(-math.tan(phi) * math.tan(declination)), "rad"),
        d_r=factor,
    )
    assert daily == pytest.approx(mean, rel=1e-6)


def test_no_sunset_in_the_polar_day() -> None:
    key = "fao56_sunset_hour_angle_of_day"
    assert math.isnan(value(key, "deg", phi=degrees(80), J=172))


def test_zenith_angle() -> None:
    inputs = {"phi": degrees(45), "delta": degrees(20), "h": degrees(30)}
    cosine = value("cosine_of_zenith_angle", "", **inputs)
    assert cosine == pytest.approx(0.817287, abs=1e-6)
    assert value("zenith_angle", "deg", **inputs) == pytest.approx(
        math.degrees(math.acos(cosine)), rel=1e-12
    )
    overhead = {"phi": degrees(20), "delta": degrees(20), "h": degrees(0)}
    assert value("zenith_angle", "deg", **overhead) == pytest.approx(0, abs=1e-5)


def test_zenith_angle_of_a_body_overhead_and_underfoot() -> None:
    # The cosine, rounded, can pass 1 there.
    latitude = np.linspace(-90, 90, 1801)
    zenith = F["zenith_angle"].evaluate(
        phi=Q_(latitude, "deg"), delta=Q_(latitude, "deg"), h=Q_(0, "deg")
    )
    np.testing.assert_allclose(zenith.to("deg").magnitude, 0, atol=1e-6)
    nadir = F["zenith_angle"].evaluate(
        phi=Q_(latitude, "deg"), delta=Q_(-latitude, "deg"), h=Q_(180, "deg")
    )
    np.testing.assert_allclose(nadir.to("deg").magnitude, 180, atol=1e-6)


def test_incidence_angle_of_a_surface_facing_the_sun() -> None:
    rng = np.random.default_rng(1)
    place: dict[str, Any] = {
        "phi": Q_(rng.uniform(-89, 89, 5000), "deg"),
        "delta": Q_(rng.uniform(-23.4, 23.4, 5000), "deg"),
        "h": Q_(rng.uniform(-179, 179, 5000), "deg"),
    }
    z = F["zenith_angle"].evaluate(**place)
    azimuth = F["azimuth_of_celestial_body"].evaluate(**place)
    facing = F["incidence_angle"].evaluate(**place, beta_s=z, gamma_s=azimuth)
    np.testing.assert_allclose(facing.to("deg").magnitude, 0, atol=1e-6)
    cosine = F["cosine_of_incidence_angle_from_azimuth"].evaluate(
        z=z, A=azimuth, beta_s=z, gamma_s=azimuth
    )
    angle = F["incidence_angle_from_cosine"].evaluate(mu_i=cosine)
    np.testing.assert_allclose(angle.to("deg").magnitude, 0, atol=1e-5)


def test_the_angles_are_the_arccosines_of_their_cosines() -> None:
    rng = np.random.default_rng(2)
    place: dict[str, Any] = {
        "phi": Q_(rng.uniform(-90, 90, 5000), "deg"),
        "delta": Q_(rng.uniform(-30, 30, 5000), "deg"),
        "h": Q_(rng.uniform(-360, 360, 5000), "deg"),
    }
    surface: dict[str, Any] = {
        "beta_s": Q_(rng.uniform(0, 180, 5000), "deg"),
        "gamma_s": Q_(rng.uniform(0, 360, 5000), "deg"),
    }
    for angle, cosine, inputs in (
        ("zenith_angle", "cosine_of_zenith_angle", place),
        ("incidence_angle", "cosine_of_incidence_angle", place | surface),
    ):
        mu = F[cosine].evaluate(**inputs).magnitude
        np.testing.assert_allclose(
            np.cos(F[angle].evaluate(**inputs).to("rad").magnitude), mu, atol=1e-14
        )
        given: dict[str, Any] = {F[f"{angle}_from_cosine"].names[0]: Q_(mu, "")}
        back = F[f"{angle}_from_cosine"].evaluate(**given)
        assert np.isfinite(back.magnitude).all()


def test_azimuth_due_north() -> None:
    south_of_the_sun = {"phi": degrees(-40), "delta": degrees(20)}
    key = "azimuth_of_celestial_body"
    assert math.isnan(value(key, "deg", **south_of_the_sun, h=degrees(0)))
    assert value(key, "deg", **south_of_the_sun, h=degrees(360)) % 360 == (
        pytest.approx(0, abs=1e-9)
    )


def test_daily_radiation_without_a_sunset() -> None:
    # Allen et al. (1998), equation 21, with a sunset hour angle of pi or 0.
    key = "fao56_extraterrestrial_radiation_from_angles"
    place = {"phi": degrees(80), "delta": degrees(23.4), "d_r": 1.0}
    polar_day = value(key, "MJ/(m^2*day)", **place, omega_s=degrees(180))
    assert polar_day == pytest.approx(
        24 * 60 * 0.0820 * math.sin(math.radians(80)) * math.sin(math.radians(23.4)),
        rel=1e-9,
    )
    assert value(key, "MJ/(m^2*day)", **place, omega_s=degrees(0)) == 0


@pytest.mark.parametrize(
    "key",
    [
        "krisciunas_schaefer1991",
        "kasten1965",
        "kasten_young1989",
        "young1994",
        "pickering2002",
        "gueymard2003",
        "plane_parallel",
    ],
)
def test_no_air_mass_below_the_horizon(key: str) -> None:
    formulation = F[f"{key}_air_mass"]
    angles: dict[str, Any] = {
        formulation.inputs[0].identifier: Q_([89.0, 90.5, 95.0, 120.0], "deg")
    }
    air_mass = formulation.evaluate(**angles).magnitude
    np.testing.assert_array_equal(np.isnan(air_mass), [False, True, True, True])


def test_the_two_hour_angles_agree() -> None:
    n = Q_(9851.0, "day")
    ascension = F["wmo_right_ascension_of_sun"].evaluate(n=n)
    place = {"t_UT": Q_(12, "h"), "lamda_E": degrees(30)}
    sidereal = value("wmo_hour_angle", "deg", n=n, alpha=ascension, **place)
    solar = value(
        "hour_angle_from_equation_of_time",
        "deg",
        E_q=F["wmo_equation_of_time"].evaluate(J=Q_(355, "")),
        **place,
    )
    # The series errs by up to 35 s, 0.15 degree.
    assert math.remainder(sidereal - solar, 360) == pytest.approx(0, abs=0.15)
    assert solar == pytest.approx(30.54, abs=0.01)


def test_refraction() -> None:
    air = {"p": Q_(1013.25, "hPa"), "t": Q_(15, "degC")}

    def refraction(key: str, z: float) -> float:
        return value(key, "deg", z=degrees(z), **air)

    assert refraction("wmo_refraction", 60) == pytest.approx(
        0.00452 * 1013.25 * math.tan(math.pi / 3) / 288
    )
    assert refraction("wmo_refraction_low_sun", 90) == pytest.approx(
        1013.25 * 0.1594 / 288
    )
    assert refraction("wmo_refraction_low_sun", 85) == pytest.approx(0.16095, abs=1e-5)
    # The two expressions meet within 0.001 degree at 75 degrees.
    assert refraction("wmo_refraction", 74.999) == pytest.approx(
        refraction("wmo_refraction_low_sun", 75), abs=1e-3
    )
    assert math.isnan(refraction("wmo_refraction", 80))
    # The refraction raises the Sun.
    apparent = value("apparent_zenith_angle", "deg", z=degrees(90), r=degrees(0.5608))
    assert apparent == pytest.approx(89.4392)


def test_air_mass_and_effective_cosine() -> None:
    assert value("plane_parallel_air_mass", "", z=degrees(75)) == pytest.approx(
        1 / math.cos(math.radians(75))
    )
    key = "ecmwf_ifs_effective_cosine"
    assert value(key, "", mu_a=1) == pytest.approx(1)
    ratio = 0.001277
    assert value(key, "", mu_a=0) == pytest.approx(
        ratio / math.sqrt(ratio * (2 + ratio))
    )
    assert value(key, "", mu_a=0.5) == pytest.approx(
        ratio / (math.sqrt(0.25 + ratio * (2 + ratio)) - 0.5)
    )


def test_kinds_that_must_not_be_taken_for_one_another() -> None:
    assert not feeds("ApparentZenithAngle", "TrueZenithAngle")
    assert feeds("ApparentZenithAngle", "ZenithAngle")
    assert feeds("SunsetHourAngle", "HourAngle")
    assert not feeds("EffectiveCosineOfZenithAngle", "CosineOfZenithAngle")
    assert not feeds("ToaIncomingShortwaveFlux", "DailyExtraterrestrialRadiation")
    assert feeds("DailyExtraterrestrialRadiation", "ToaIncomingShortwaveFlux")
    assert not feeds("EquationOfTime", "UniversalTimeOfDay")


def test_search_by_cf_name() -> None:
    results = CATALOG.search(kind="ZenithAngle", section="formulations")
    assert "zenith_angle" in {entry.key for entry in results}
    kind = CATALOG.kinds["ToaIncomingShortwaveFlux"]
    assert kind.cf_standard_names == ("toa_incoming_shortwave_flux",)


@pytest.mark.parametrize("latitude", [-33.9, 0.0, 48.85])
@pytest.mark.parametrize("hour", [-70.0, 0.0, 25.0])
@pytest.mark.parametrize(("tilt", "azimuth"), [(30, 180), (90, 90), (60, 300)])
def test_incidence_angle(
    latitude: float, hour: float, tilt: float, azimuth: float
) -> None:
    # Equation 5.1 of Gilman et al. (2018), from the azimuth of the Sun.
    phi, delta, h = (math.radians(x) for x in (latitude, 23.0, hour))
    north = math.cos(phi) * math.sin(delta) - math.sin(phi) * math.cos(
        delta
    ) * math.cos(h)
    east = -math.cos(delta) * math.sin(h)
    up = math.sin(phi) * math.sin(delta) + math.cos(phi) * math.cos(delta) * math.cos(h)
    sun, zenith = math.atan2(east, north), math.acos(up)
    beta, gamma = math.radians(tilt), math.radians(azimuth)
    expected = math.sin(zenith) * math.cos(sun - gamma) * math.sin(beta)
    expected += math.cos(zenith) * math.cos(beta)
    assert value(
        "cosine_of_incidence_angle",
        "",
        phi=degrees(latitude),
        delta=degrees(23),
        h=degrees(hour),
        beta_s=degrees(tilt),
        gamma_s=degrees(azimuth),
    ) == pytest.approx(expected, abs=1e-12)


def test_incidence_angle_of_simple_surfaces() -> None:
    def cosine(h: float, tilt: float, azimuth: float) -> float:
        return value(
            "cosine_of_incidence_angle",
            "",
            phi=degrees(45),
            delta=degrees(20),
            h=degrees(h),
            beta_s=degrees(tilt),
            gamma_s=degrees(azimuth),
        )

    zenith = value(
        "cosine_of_zenith_angle", "", phi=degrees(45), delta=degrees(20), h=degrees(30)
    )
    assert cosine(30, 0, 123) == pytest.approx(zenith, abs=1e-12)
    assert cosine(30, 180, 123) == pytest.approx(-zenith, abs=1e-12)
    # At noon the Sun is 25 degrees south of the zenith.
    assert cosine(0, 25, 180) == pytest.approx(1, abs=1e-12)
    # In the morning a wall facing east is lit, one facing west is not.
    assert cosine(-60, 90, 90) > 0 > cosine(-60, 90, 270)


# The first four: pvlib 0.13.0, solar_azimuth_analytical.
@pytest.mark.parametrize(
    ("latitude", "declination", "hour", "expected"),
    [
        (48.85, 20, -60, 98.988737),
        (48.85, 20, 0, 180),
        (-33.9, -10, 75, 269.881455),
        (10, 23, 30, 298.159462),
        (0, 0, -30, 90),
        (0, 0, 30, 270),
    ],
)
def test_azimuth(
    latitude: float, declination: float, hour: float, expected: float
) -> None:
    found = value(
        "azimuth_of_celestial_body",
        "deg",
        phi=degrees(latitude),
        delta=degrees(declination),
        h=degrees(hour),
    )
    assert found == pytest.approx(expected, abs=1e-5)


def test_azimuth_all_around() -> None:
    # Against the arctangent of two arguments, down to next to the north.
    phi, delta = math.radians(-20), math.radians(15)
    for hour in (-179, -120, -45, -0.01, 0.01, 60, 150):
        h = math.radians(hour)
        south = math.atan2(
            math.sin(h),
            math.cos(h) * math.sin(phi) - math.tan(delta) * math.cos(phi),
        )
        assert value(
            "azimuth_of_celestial_body",
            "deg",
            phi=degrees(-20),
            delta=degrees(15),
            h=degrees(hour),
        ) == pytest.approx(math.degrees(south) + 180, abs=1e-6)
    due_north = value(
        "azimuth_of_celestial_body",
        "deg",
        phi=degrees(-20),
        delta=degrees(15),
        h=degrees(0),
    )
    assert math.isnan(due_north)


@pytest.mark.parametrize("hour", [-70, 5, 40])
@pytest.mark.parametrize(("tilt", "facing"), [(30, 180), (90, 90), (60, 300)])
def test_two_ways_to_the_angle_of_incidence(
    hour: float, tilt: float, facing: float
) -> None:
    place = {"phi": degrees(48.85), "delta": degrees(20), "h": degrees(hour)}
    surface = {"beta_s": degrees(tilt), "gamma_s": degrees(facing)}
    direct = value("cosine_of_incidence_angle", "", **place, **surface)
    by_azimuth = value(
        "cosine_of_incidence_angle_from_azimuth",
        "",
        z=F["zenith_angle"].evaluate(**place),  # type: ignore[arg-type]
        A=F["azimuth_of_celestial_body"].evaluate(**place),  # type: ignore[arg-type]
        **surface,
    )
    assert by_azimuth == pytest.approx(direct, abs=1e-12)
    assert value("incidence_angle", "deg", **place, **surface) == pytest.approx(
        math.degrees(math.acos(direct)), abs=1e-9
    )


def test_longitudes_are_counted_from_the_equinox_of_the_date() -> None:
    # One turn takes the tropical period, not the sidereal one of J2000.0:
    # 365.2422 days and not 365.2564, 27.32158 days and not 27.32166.
    def rate(key: str) -> float:
        return next(c.value for c in F[key].coefficients if c.identifier == "L_1")

    sun = 360 / rate("wmo_ecliptic_longitude_from_anomaly")
    moon = 1 / rate("van_flandern1979_moon_ecliptic_longitude")
    assert sun == pytest.approx(365.2422, abs=2e-4)
    assert moon == pytest.approx(27.32158, abs=1e-5)


def test_elevation_angle_of_a_celestial_body() -> None:
    zenith = Q_(np.array([0.0, 60.0, 90.0, 120.0]), "deg")
    found = F["elevation_angle_of_celestial_body"].evaluate(z=zenith)
    np.testing.assert_allclose(found.to("deg").magnitude, [90, 30, 0, -30], atol=1e-12)
    # Negative below the horizon, but no direction beyond the vertical.
    bounds = CATALOG.bounds_of("ElevationAngleOfCelestialBody")
    assert bounds is not None
    assert (bounds.low, bounds.high, bounds.unit) == (-90, 90, "DEG")
    # The angle is not the length of the same name.
    assert not feeds("ElevationAngleOfCelestialBody", "Altitude", CATALOG.kinds)
    for term in ("altitude", "elevation"):
        kinds = {
            meaning.kind
            for entry in CATALOG.search(term, section="trade_terms")
            for meaning in CATALOG.trade_terms[entry.key].meanings
        }
        assert "ElevationAngleOfCelestialBody" in kinds


@pytest.mark.parametrize("place", ECLIPSES)
def test_the_obscuration_of_an_eclipse_is_that_of_the_usno(place: str) -> None:
    *angles, percent = ECLIPSES[place]
    tau, moon, sun = (Q_(a, "rad") for a in angles)
    found = value(
        "ecmwf_ifs_solar_eclipse_obscuration", "", tau=tau, eps_M=moon, eps_S=sun
    )
    assert 100 * found == pytest.approx(percent, abs=0.05)


def test_the_obscuration_is_the_common_area_of_two_disks() -> None:
    f = F["ecmwf_ifs_solar_eclipse_obscuration"]
    sun = 0.0046
    x, y = np.meshgrid(*[(np.arange(2000) + 0.5) / 1000 - 1] * 2)
    disk = x**2 + y**2 < 1
    for moon in (0.0044, 0.0046, 0.0049):
        for tau in (0.0, 0.0001, 0.0002, 0.0004, 0.002, 0.007, 0.0091, 0.01):
            hidden = (x - tau / sun) ** 2 + y**2 < (moon / sun) ** 2
            found = f.evaluate(
                tau=Q_(tau, "rad"), eps_M=Q_(moon, "rad"), eps_S=Q_(sun, "rad")
            ).magnitude
            expected = (disk & hidden).sum() / disk.sum()
            assert found == pytest.approx(expected, abs=1e-4), (moon, tau)


def test_the_obscuration_is_continuous_at_the_contacts() -> None:
    f = F["ecmwf_ifs_solar_eclipse_obscuration"]
    for moon, sun, inner in ((0.0049, 0.0046, 1.0), (0.0044, 0.0047, (44 / 47) ** 2)):
        for contact, limit in ((abs(moon - sun), inner), (moon + sun, 0.0)):
            tau = contact * (1 + np.linspace(-1e-9, 1e-9, 2001))
            found = f.evaluate(
                tau=Q_(tau, "rad"), eps_M=Q_(moon, "rad"), eps_S=Q_(sun, "rad")
            ).magnitude
            assert np.max(np.abs(found - limit)) < 1e-6, (moon, contact)


def test_an_eclipse_is_found_by_its_name() -> None:
    found = CATALOG.search("solar eclipse").refs
    assert "formulations.ecmwf_ifs_solar_eclipse_obscuration" in found


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("kasten1965", [1.9928, 3.8081, 10.323, 36.51]),
        ("kasten_young1989", [1.9943, 3.8129, 10.306, 37.92]),
        ("young1994", [1.9917, 3.7964, 10.059, 31.73]),
        ("pickering2002", [1.9932, 3.8082, 10.334, 38.75]),
        ("gueymard2003", [1.9949, 3.8151, 10.310, 38.18]),
    ],
)
def test_the_air_mass_down_to_the_horizon(name: str, expected: list[float]) -> None:
    angles = (0, 60, 75, 85, 90)
    found = [value(f"{name}_air_mass", "", z=Q_(z, "degree")) for z in angles]
    assert found[0] == pytest.approx(1, abs=2e-3)
    assert found[1:] == pytest.approx(expected, rel=3e-4)


def test_the_declination_of_cooper() -> None:
    solstice = value("cooper1969_declination", "degree", J=172)
    assert solstice == pytest.approx(23.4498, abs=1e-4)
    worst = max(
        abs(
            value("cooper1969_declination", "degree", J=day)
            - value("spencer1971_declination", "degree", J=day)
        )
        for day in range(1, 366)
    )
    assert worst == pytest.approx(1.4, abs=0.05)


def test_the_air_mass_of_krisciunas_and_schaefer() -> None:
    air_mass = value("krisciunas_schaefer1991_air_mass", "", z=degrees(60))
    assert air_mass == pytest.approx(1 / (0.5 + 0.025 * math.exp(-5.5)))
    horizon = value("krisciunas_schaefer1991_air_mass", "", z=degrees(90))
    assert horizon == pytest.approx(40)


def test_the_sidereal_time_of_the_iers() -> None:
    # Skyfield 1.x gives 5.932808293 degrees at JD(UT1) 2458845.25, with
    # Terrestrial Time in the precession: 0.0001 seconds of arc apart.
    n = Q_(7300.25, "day")
    formulas = CATALOG.formulations
    rotation = formulas["iers2010_earth_rotation_angle"].evaluate(n=n)
    turn = 0.7790572732640 + 1.00273781191135448 * 7300.25
    assert rotation.to("turn").magnitude == pytest.approx(turn, rel=1e-14)
    sidereal = formulas["iers2010_greenwich_mean_sidereal_time"].evaluate(
        theta=rotation, n_TT=n
    )
    assert sidereal.to("degree").magnitude % 360 == pytest.approx(5.932808293, abs=1e-7)
    # The sidereal time of WMO-No. 8, within half a second of arc.
    hour_angle = formulas["wmo_hour_angle"].evaluate(
        n=n, t_UT=Q_(18, "hour"), lamda_E=Q_(0, "degree"), alpha=Q_(0, "radian")
    )
    assert hour_angle.to("degree").magnitude % 360 == pytest.approx(
        5.932808293, abs=0.5 / 3600
    )
