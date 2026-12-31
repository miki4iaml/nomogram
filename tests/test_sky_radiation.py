# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the radiation of the clear and the cloudy sky, and air masses.

Expected values are computed apart, with the standard library, from the
formulas as the works that cite them print them. The temperatures of the
older ones are converted to the scale of their time, about 0.01 K away, a
change of up to 0.07 W/m2 that the expected values leave out.
"""

import math

import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
SIGMA = 5.670374419e-8
#: 15 degC and 10 hPa of vapour, and the clear sky of Brutsaert (1975) there.
T, E = Q_(288.15, "K"), Q_(10, "hPa")
BLACK = SIGMA * 288.15**4
CLEAR = Q_(299.91, "W/m^2")
ZENITH = Q_(60, "degree")


def value(name: str, unit: str = "", /, **inputs: object) -> float:
    formulation = F[name]
    quantities = {
        k: x if hasattr(x, "magnitude") else Q_(x, "") for k, x in inputs.items()
    }
    known = {i.identifier for i in formulation.inputs}
    used = {k: x for k, x in quantities.items() if k in known}
    return float(formulation.evaluate(**used).to(unit).magnitude)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("angstrom1918", 309.42),
        ("brunt1932", 283.42),
        ("swinbank1963", 303.95),
        ("idso_jackson1969", 305.55),
        ("brutsaert1975", 299.91),
        ("satterlund1979", 317.01),
        ("idso1981", 316.04),
        ("monteith_unsworth1990", 295.37),
        ("konzelmann1994", 309.13),
        ("prata1996", 303.44),
        ("dilley_obrien1998", 293.94),
    ],
)
def test_the_longwave_radiation_of_a_clear_sky(name: str, expected: float) -> None:
    w = F["prata1996_precipitable_water"].evaluate(T=T, e=E)
    result = value(f"{name}_clear_sky", "W/m^2", T=T, e=E, w=w)
    assert result == pytest.approx(expected, abs=0.08)
    # Between two thirds of the black body and the black body.
    assert 0.66 * BLACK < result < BLACK


def test_the_precipitable_water_is_in_millimetres_of_water() -> None:
    w = value("prata1996_precipitable_water", "kg/m^2", T=T, e=E)
    assert w == pytest.approx(4650 * 1.0 / 288.15, rel=1e-9)


@pytest.mark.parametrize(
    ("name", "half", "overcast"),
    [
        ("brutsaert1982", 332.9, 365.9),
        ("jacobs1978", 338.9, 377.9),
        ("maykut_church1973", 309.7, 365.9),
        ("sugita_brutsaert1993", 302.6, 314.8),
        ("unsworth_monteith1975", 338.1, 376.4),
        ("kimball1982", 333.8, 367.6),
    ],
)
def test_the_clouds_add_longwave_radiation(
    name: str, half: float, overcast: float
) -> None:
    clouds = Q_(288.15 - 11, "K")
    found = [
        value(f"{name}_cloudy_sky", "W/m^2", L_clr=CLEAR, T=T, e=E, T_c=clouds, c=c)
        for c in (0.0, 0.5, 1.0)
    ]
    assert found == pytest.approx([299.91, half, overcast], abs=0.06)


def test_clouds_seen_through_the_solar_radiation() -> None:
    crawford = [
        value("crawford_duchon1999_cloudy_sky", "W/m^2", L_clr=CLEAR, T=T, s=s)
        for s in (1.2, 1.0, 0.5, 0.0)
    ]
    # Above the radiation of a clear sky, no cloud (p. 476).
    assert crawford == pytest.approx([299.91, 299.91, 345.4, BLACK], abs=0.06)
    lhomme = [
        value("lhomme2007_cloudy_sky", "W/m^2", L_clr=CLEAR, s=s) for s in (0.5, 0.0)
    ]
    assert lhomme == pytest.approx([359.9, 410.9], abs=0.06)


def test_whole_formulas_with_their_own_clear_sky() -> None:
    vapour = 0.601 + 5.95e-5 * 10 * math.exp(1500 / 288.15)
    lowland = 1 - 0.35 * math.exp(-100 / 288.15)
    mountain = 1 - 0.43 * math.exp(-115 / 288.15)
    for name, clear, half in (
        ("marshunova1961_cloudy_sky", 0.67 + 0.05 * math.sqrt(10), 1.1375),
        ("andreas_ackley1982_cloudy_sky", vapour, 1.0675),
        ("iziomon2003_lowland", lowland, 1.0875),
        ("iziomon2003_mountain", mountain, 1.125),
    ):
        found = [value(name, "W/m^2", T=T, e=E, c=c) for c in (0.0, 0.5)]
        assert found == pytest.approx([BLACK * clear, BLACK * clear * half], rel=2e-4)
    assert BLACK * lowland == pytest.approx(294.22, abs=0.02)


def test_the_elevation_lowers_the_longwave_radiation() -> None:
    result = value(
        "deacon1970_elevation_correction", "W/m^2", L_0=CLEAR, z=Q_(1, "km"), T=T
    )
    assert result == pytest.approx(286.23, abs=0.02)


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("haurwitz1945_clear_sky", 487.90),
        ("daneshyar1978_direct", 850.05),
        ("daneshyar1978_diffuse", 14.29 + 21.04 * math.pi / 6),
        ("meinel1976_direct", 1367 * 0.7 ** (2**0.678)),
        ("kasten_czeplak1980_clear_sky", 425.0),
        ("berger_duffie1979_clear_sky", 478.45),
        ("adnot1979_clear_sky", 428.72),
        ("robledo_soler2000_clear_sky", 483.62),
    ],
)
def test_the_solar_radiation_of_a_clear_sky(name: str, expected: float) -> None:
    result = value(name, "W/m^2", z=ZENITH, I_0=Q_(1367, "W/m^2"))
    assert result == pytest.approx(expected, abs=0.02)


def test_the_clouds_remove_solar_radiation() -> None:
    clear = Q_(500, "W/m^2")
    kasten = value("kasten_czeplak1980_cloudy_sky", "W/m^2", S_clr=clear, c=0.5)
    assert kasten == pytest.approx(500 * 0.92895, abs=0.01)
    noon = Q_(45, "degree")
    reed = value("reed1977_cloudy_sky", "W/m^2", S_clr=clear, c=0.5, beta=noon)
    assert reed == pytest.approx(500 * 0.7755, abs=0.01)


def test_photosynthetically_active_radiation() -> None:
    assert value("tsubo_walker2005_daily", k_t=0.5) == pytest.approx(0.4720, abs=1e-4)
    assert value("tsubo_walker2005_hourly", k_t=0.5) == pytest.approx(0.4763, abs=1e-4)
    photons = value("mccree1972_photon_flux", "umol/m^2/s", Q=Q_(400, "W/m^2"))
    assert photons == pytest.approx(1828, rel=1e-9)
    # The photons of a black body as hot as the Sun, between 0.4 and 0.7 um.
    waves = [400e-9 + 1e-10 * i for i in range(3001)]
    energy = [w**-5 / math.expm1(0.014387768775 / (w * 5772)) for w in waves]
    joule = 6.62607015e-34 * 299792458 * 6.02214076e23
    ratio = sum(b * w for b, w in zip(energy, waves, strict=True)) / sum(energy)
    assert ratio / joule * 1e6 == pytest.approx(4.57, abs=0.01)


def test_the_net_longwave_flux_over_the_sea() -> None:
    sea, air, dew = 289.15, 288.15, 281.0
    cloud, eps, k = 0.5, 0.97, 0.70
    inputs = {
        "T_s": Q_(sea, "K"),
        "T_a": Q_(air, "K"),
        "T_d": Q_(dew, "K"),
        "e_a": Q_(13.6, "hPa"),
        "q": Q_(8.4, "g/kg"),
        "c": cloud,
        "k": k,
        "epsilon": eps,
    }
    square = cloud * cloud
    clouds = 10.77 * square + 2.34 * cloud - 18.44
    jump = 4 * (sea - air)
    expected = {
        "hastenrath_lamb1978_net_longwave_flux": eps
        * (sea**4 * (0.39 - 0.056 * math.sqrt(8.4)) * (1 - k * square) + jump * sea**3),
        "berliand1952_net_longwave_flux": eps
        * (
            air**4 * (0.39 - 0.05 * math.sqrt(13.6)) * (1 - 0.6823 * square)
            + jump * air**3
        ),
        "bignami1995_net_longwave_flux": eps * sea**4
        - air**4 * (0.653 + 0.00535 * 13.6) * (1 + 0.1762 * square),
        "josey2003_net_longwave_flux": eps * sea**4 - 0.955 * (air + clouds) ** 4,
        "josey2003_net_longwave_flux_from_dew_point": eps * sea**4
        - 0.955 * (air + clouds + 0.84 * (dew - air + 4.01)) ** 4,
    }
    for name, loss in expected.items():
        result = value(name, "W/m^2", **inputs)
        assert result == pytest.approx(-SIGMA * loss, rel=2e-4), name
        # The sea loses some tens of watts per square metre.
        assert -110 < result < -30, name
    clark = value("clark1974_net_longwave_flux", "W/m^2", **inputs, C=cloud)
    berliand = value("berliand1952_net_longwave_flux", "W/m^2", **inputs)
    assert berliand == pytest.approx(clark, rel=0.03)


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("larsen_barkstrom1977_sea_albedo", [0.0446, 0.0725, 0.1450]),
        ("payne1972_sea_albedo", [0.0400, 0.0882, 0.2580]),
    ],
)
def test_the_albedo_of_the_sea(name: str, expected: list[float]) -> None:
    found = [value(name, mu_0=mu) for mu in (1.0, 0.5, 0.1)]
    assert found == pytest.approx(expected, abs=6e-5)


def test_formulas_not_read_in_the_original_say_so() -> None:
    family = CATALOG.families["sky-radiation"]
    assert family.requires == ("boundary-layer", "surface-radiation")
    for key in ("brunt1932", "swinbank1963", "kimball1982"):
        assert CATALOG.references[key].status.value == "to-confirm"


def test_the_elevation_at_noon_is_one_of_a_celestial_body() -> None:
    assert CATALOG.bounds_of("NoonSolarElevation") == CATALOG.bounds_of(
        "ElevationAngleOfCelestialBody"
    )
