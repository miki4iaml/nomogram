# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the radiation at the surface.

Expected values are printed by the sources, or computed with the standard
library from the formulas as the sources print them.
"""

import math
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import compose, feeds
from nomogram.semantics import semantic_catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
SIGMA = 5.670374419e-8
DAILY = "MJ/(m^2*day)"


def value(key: str, unit: str, /, **inputs: object) -> float:
    quantities = {
        name: x if hasattr(x, "magnitude") else Q_(x, "") for name, x in inputs.items()
    }
    return float(F[key].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


def flux(x: float) -> object:
    return Q_(x, "W/m^2")


def test_shortwave_balance() -> None:
    down = value(
        "downwelling_shortwave_flux",
        "W/m^2",
        mu_0=0.5,
        S_dir=flux(600),
        S_diff=flux(100),
    )
    assert down == pytest.approx(400)
    albedo = value("surface_albedo", "", S_up=flux(24), S_down=flux(down))
    assert albedo == pytest.approx(0.06)
    net = value(
        "net_downward_shortwave_flux", "W/m^2", S_down=flux(down), S_up=flux(24)
    )
    assert net == pytest.approx(376)
    assert value(
        "net_downward_shortwave_flux_from_albedo",
        "W/m^2",
        alpha=albedo,
        S_down=flux(down),
    ) == pytest.approx(net)


def test_longwave_balance() -> None:
    skin, down = Q_(288.15, "K"), flux(300)
    up = value("upwelling_longwave_flux", "W/m^2", epsilon=0.99, T_s=skin, L_down=down)
    assert up == pytest.approx(0.99 * SIGMA * 288.15**4 + 0.01 * 300)
    assert value(
        "net_downward_longwave_flux", "W/m^2", L_down=down, L_up=flux(up)
    ) == pytest.approx(300 - up)
    assert value(
        "net_downward_longwave_flux_of_black_surface", "W/m^2", L_down=down, T_s=skin
    ) == pytest.approx(300 - SIGMA * 288.15**4)


def test_balance_of_the_atmosphere_closes() -> None:
    # The upwelling flux of the albedo gives the albedo back.
    s_up = value("upwelling_shortwave_flux", "W/m^2", alpha=0.2, S_down=flux(200))
    assert s_up == pytest.approx(40)
    out = value("toa_outgoing_shortwave_flux", "W/m^2", A_p=0.3, F_TOA=flux(340))
    assert out == pytest.approx(102)
    assert value(
        "planetary_albedo", "", S_toa_up=flux(out), F_TOA=flux(340)
    ) == pytest.approx(0.3)
    s_toa = value(
        "toa_net_downward_shortwave_flux",
        "W/m^2",
        F_TOA=flux(340),
        S_toa_up=flux(out),
    )
    l_toa = value("toa_net_downward_longwave_flux", "W/m^2", L_toa_up=flux(240))
    assert l_toa == -240
    olr = value("toa_outgoing_longwave_flux", "W/m^2", L_toa_net=flux(l_toa))
    assert olr == 240
    top = value(
        "toa_net_downward_radiative_flux",
        "W/m^2",
        S_toa_net=flux(s_toa),
        L_toa_net=flux(l_toa),
    )
    assert top == pytest.approx(-2)
    # What enters at the top is absorbed by the atmosphere or by the surface.
    s_net, l_net = 160.0, -55.0
    s_abs = value(
        "atmosphere_net_shortwave_absorption",
        "W/m^2",
        S_toa_net=flux(s_toa),
        S_net=flux(s_net),
    )
    l_abs = value(
        "atmosphere_net_longwave_absorption",
        "W/m^2",
        L_toa_net=flux(l_toa),
        L_net=flux(l_net),
    )
    assert s_abs == pytest.approx(78)
    assert l_abs == pytest.approx(-185)
    assert s_abs + l_abs + s_net + l_net == pytest.approx(top)


def test_planetary_albedo_is_not_the_surface_albedo() -> None:
    assert not feeds("PlanetaryAlbedo", "SurfaceAlbedo")
    assert not feeds("ToaOutgoingLongwaveFlux", "UpwellingLongwaveFlux")


def test_a_mean_over_a_day_enters_a_balance_but_an_instant_is_not_a_day() -> None:
    for name in ("DownwellingShortwaveFlux", "ClearSkyDownwellingShortwaveFlux"):
        assert feeds(f"DailyMean{name}", name)
        assert not feeds(name, f"DailyMean{name}")
    kinds = {
        key: CATALOG.formulations[key].output.kind
        for key in ("fao56_clear_sky_solar_radiation", "haurwitz1945_clear_sky")
    }
    assert len(set(kinds.values())) == 2


def test_fao56_examples_10_to_12() -> None:
    extraterrestrial = Q_(25.1, DAILY)
    solar = value(
        "fao56_solar_radiation",
        DAILY,
        n=Q_(7.1, "h"),
        N=Q_(10.9, "h"),
        R_a=extraterrestrial,
    )
    assert solar == pytest.approx(14.5, abs=0.06)
    # The station is at sea level: 0.75 R_a.
    clear_sky = "fao56_clear_sky_solar_radiation"
    clear = value(clear_sky, DAILY, z=Q_(0, "m"), R_a=extraterrestrial)
    assert clear == pytest.approx(18.8, abs=0.05)
    high = value(clear_sky, DAILY, z=Q_(1000, "m"), R_a=extraterrestrial)
    assert high == pytest.approx((0.75 + 2e-5 * 1000) * 25.1)
    longwave = value(
        "fao56_net_outgoing_longwave_radiation",
        DAILY,
        t_max=Q_(25.1, "degC"),
        t_min=Q_(19.1, "degC"),
        e_a=Q_(2.1, "kPa"),
        R_rel=14.5 / 18.8,
    )
    assert longwave == pytest.approx(
        4.903e-9
        * ((25.1 + 273.16) ** 4 + (19.1 + 273.16) ** 4)
        / 2
        * (0.34 - 0.14 * math.sqrt(2.1))
        * (1.35 * 14.5 / 18.8 - 0.35)
    )
    assert longwave == pytest.approx(3.5, abs=0.05)
    net = value(
        "net_downward_radiative_flux",
        DAILY,
        S_net=Q_(11.1, DAILY),
        L_nup=Q_(3.5, DAILY),
    )
    assert net == pytest.approx(7.6)
    # The same balance, the longwave flux counted downward.
    same = value(
        "net_downward_radiative_flux_from_net_fluxes",
        DAILY,
        S_net=Q_(11.1, DAILY),
        L_net=Q_(-3.5, DAILY),
    )
    assert same == pytest.approx(net)
    # Example 11: R_s = 14.5 and R_so = 18.8, 0.77.
    relative = value(
        "relative_shortwave_radiation", "", R_s=Q_(14.5, DAILY), R_so=Q_(18.8, DAILY)
    )
    assert relative == pytest.approx(0.77, abs=0.005)


def test_the_relative_shortwave_radiation_is_limited_to_1() -> None:
    inputs = {
        "t_max": Q_(25.1, "degC"),
        "t_min": Q_(19.1, "degC"),
        "e_a": Q_(2.1, "kPa"),
    }
    assert math.isnan(
        value("fao56_net_outgoing_longwave_radiation", DAILY, R_rel=1.1, **inputs)
    )


@pytest.mark.parametrize(
    ("key", "ratio"),
    [
        ("anderson1954_angstrom", 1.107 - 0.405 * math.exp(-0.22)),
        ("anderson1954_brunt", 0.682 + 0.036 * math.sqrt(10)),
        (
            "anderson1954_modified_angstrom",
            0.752 + 0.048 - 0.542 * math.exp(-7.81),
        ),
        ("anderson1954_straight_line", 0.740 + 0.049),
    ],
)
def test_anderson_clear_sky(key: str, ratio: float) -> None:
    inputs = {"T": Q_(288.15, "K"), "e": Q_(10, "hPa")}
    # The air temperature is carried to the IPTS-48, within 0.01 K.
    assert value(key, "W/m^2", **inputs) == pytest.approx(
        ratio * SIGMA * 288.15**4, rel=2e-4
    )
    inputs["e"] = Q_(2.0, "hPa")
    assert math.isnan(value(key, "W/m^2", **inputs))


@pytest.mark.parametrize(
    ("line", "modified"),
    [
        (0.856, 0.864),
        (0.857, 0.865),
        (0.846, 0.861),
        (0.829, 0.837),
        (0.806, 0.817),
        (0.767, 0.771),
        (0.764, 0.756),
        (0.795, 0.806),
        (0.855, 0.863),
        (0.843, 0.852),
    ],
)
def test_the_sign_of_the_modified_angstrom_form(line: float, modified: float) -> None:
    # Table 11: the vapour pressure from the straight line gives the
    # modified form with a decreasing exponential, not the one printed.
    # The line that differs most is that of 19 March 1951, by 0.0077.
    e = Q_((line - 0.740) / 0.0049, "hPa")
    t = Q_(288.15, "K")
    ratio = value("anderson1954_modified_angstrom", "W/m^2", T=t, e=e) / value(
        "anderson1954_straight_line", "W/m^2", T=t, e=e
    )
    assert ratio * line == pytest.approx(modified, abs=0.008)


@pytest.mark.parametrize(
    ("t", "e", "tenths", "h", "printed"),
    [
        (22.8, 18.4, 3, 37, 743.0),
        (24.5, 26.4, 7, 14, 829.4),
        (18.5, 19.5, 10, 1.6, 822.2),
        (20.6, 14.1, 3, 32, 710.1),
        (4.1, 5.2, 7, 31, 544.3),
        (8.9, 4.9, 1, 60, 565.9),
    ],
)
def test_anderson_cloudy_sky(
    t: float, e: float, tenths: int, h: float, printed: float
) -> None:
    # Table 12, in calories per square centimetre and day.
    computed = value(
        "anderson1954_cloudy_sky",
        "W/m^2",
        T=Q_(t + 273.15, "K"),
        e=Q_(e, "hPa"),
        C=tenths / 10,
        h=Q_(1000 * h, "ft"),
    )
    assert computed * 86400 / 4.184e4 == pytest.approx(printed, rel=0.011)
    a = 0.740 + 0.025 * tenths * math.exp(-0.0584 * h)
    b = 0.00490 - 0.00054 * tenths * math.exp(-0.060 * h)
    assert computed == pytest.approx((a + b * e) * SIGMA * (t + 273.15) ** 4, rel=2e-4)


def test_polar_sky() -> None:
    for cover in (0.0, 0.5, 1.0):
        assert value(
            "koniglanglo_augstein1994", "W/m^2", T=Q_(250, "K"), C=cover
        ) == pytest.approx((0.765 + 0.22 * cover**3) * SIGMA * 250**4)


def test_direct_irradiance_and_sea_albedo() -> None:
    assert value(
        "slob_monna_direct_irradiance", "W/m^2", T_L=4, mu_0=0.5
    ) == pytest.approx(1367 * math.exp(-4 / 5.6))
    for mu in (0.1, 0.5, 1.0):
        assert value("ecmwf_ifs_sea_direct_albedo", "", mu_0=mu) == pytest.approx(
            0.037 / (1.1 * mu**1.4 + 0.15)
        )


@pytest.mark.parametrize("cloud", [0.0, 1.0])
def test_net_longwave_flux_over_the_sea(cloud: float) -> None:
    loss = (
        0.97 * SIGMA * 283.15**4 * (0.39 - 0.050 * math.sqrt(9)) * (1 - 0.7 * cloud**2)
        + 4 * 0.97 * SIGMA * 283.15**3
    )
    computed = value(
        "clark1974_net_longwave_flux",
        "W/m^2",
        T_s=Q_(283.15, "K"),
        T_a=Q_(282.15, "K"),
        e_a=Q_(9, "hPa"),
        C=cloud,
        k=0.7,
    )
    # Negative: the sea loses heat.
    assert computed == pytest.approx(-loss, rel=2e-4)


def test_kinds_that_must_not_be_taken_for_one_another() -> None:
    assert feeds("ClearSkyDownwellingLongwaveFlux", "DownwellingLongwaveFlux")
    assert not feeds("DownwellingLongwaveFlux", "ClearSkyDownwellingLongwaveFlux")
    assert not feeds("NetUpwardLongwaveFlux", "NetDownwardLongwaveFlux")
    assert not feeds("DirectBeamAlbedo", "SurfaceAlbedo")
    assert not feeds("ClearnessIndex", "RelativeShortwaveRadiation")
    assert not feeds("DirectNormalShortwaveFlux", "DownwellingShortwaveFlux")


@pytest.mark.parametrize(
    ("tilt", "sky", "ground"), [(0, 100, 0), (60, 75, 40), (90, 50, 80), (180, 0, 160)]
)
def test_tilted_surface(tilt: float, sky: float, ground: float) -> None:
    beta = Q_(tilt, "deg")
    assert value(
        "isotropic_sky_diffuse_flux_on_tilted_surface",
        "W/m^2",
        S_diff=flux(100),
        beta_s=beta,
    ) == pytest.approx(sky, abs=1e-9)
    assert value(
        "ground_reflected_flux_on_tilted_surface",
        "W/m^2",
        alpha=0.2,
        S_down=flux(800),
        beta_s=beta,
    ) == pytest.approx(ground, abs=1e-9)


# Values of pvlib 0.13.0, function perez, run in an ephemeral environment:
# 1367 W/m2 outside the atmosphere, the air mass of Kasten and Young (1989).
# Its coefficients are rounded to three decimals. One case per class of
# clearness, then the Sun low and behind the surface.
@pytest.mark.parametrize(
    ("diffuse", "direct", "zenith", "tilt", "mu_i", "air_mass", "expected"),
    [
        (200, 5, 40, 30, 0.941749, 1.304224, 184.051),
        (250, 30, 50, 30, 0.888377, 1.553407, 251.643),
        (250, 80, 30, 60, 0.839912, 1.153992, 210.962),
        (200, 150, 45, 90, 0.612372, 1.412595, 123.090),
        (150, 200, 60, 45, 0.883883, 1.994293, 175.651),
        (120, 350, 50, 30, 0.939693, 1.553407, 153.758),
        (100, 500, 35, 40, 0.990594, 1.219874, 126.722),
        (80, 900, 33.7, 30, 0.894327, 1.201146, 88.683),
        (60, 300, 86, 90, -0.997564, 12.302083, 25.143),
    ],
)
def test_perez_against_pvlib(
    diffuse: float,
    direct: float,
    zenith: float,
    tilt: float,
    mu_i: float,
    air_mass: float,
    expected: float,
) -> None:
    system = CATALOG.systems["perez1990_sky_diffuse_flux_on_tilted_surface"]
    solution = system.evaluate(
        S_diff=Q_(diffuse, "W/m^2"),
        S_dir=Q_(direct, "W/m^2"),
        z=Q_(zenith, "deg"),
        m=Q_(air_mass, ""),
        I_0=Q_(1367, "W/m^2"),
        mu_i=Q_(mu_i, ""),
        beta_s=Q_(tilt, "deg"),
    )
    found = float(solution["S_diff_t"].to("W/m^2").magnitude)
    assert found == pytest.approx(expected, rel=1.5e-3)


def test_perez_without_brightening_is_isotropic() -> None:
    # A negative F_1 is taken as 0.
    found = value(
        "perez1990_sky_diffuse_flux_on_tilted_surface",
        "W/m^2",
        S_diff=flux(100),
        F_1=-0.3,
        F_2=0,
        mu_i=0.8,
        z=Q_(40, "deg"),
        beta_s=Q_(60, "deg"),
    )
    assert found == pytest.approx(75)


@pytest.mark.parametrize(("mu_i", "expected"), [(0.5, 460), (-0.5, 60)])
def test_sum_on_a_tilted_surface(mu_i: float, expected: float) -> None:
    assert value(
        "shortwave_flux_on_tilted_surface",
        "W/m^2",
        S_dir=flux(800),
        mu_i=mu_i,
        S_diff_t=flux(50),
        S_refl_t=flux(10),
    ) == pytest.approx(expected)


@pytest.mark.parametrize("k_t", [0.1, 0.4, 0.75, 0.9])
def test_diffuse_fraction(k_t: float) -> None:
    # Equation 33 of Ruiz-Arias et al. (2010).
    expected = 0.952 - 1.041 * math.exp(-math.exp(2.300 - 4.702 * k_t))
    assert value("ruizarias2010_diffuse_fraction", "", k_t=k_t) == pytest.approx(
        expected
    )
    # The coefficients of table 4.
    m = 1.5
    sigmoid = 2.808 - 5.759 * k_t + 2.276 * k_t**2 - 0.125 * m + 0.013 * m**2
    found = value("ruizarias2010_diffuse_fraction_with_air_mass", "", k_t=k_t, m=m)
    assert found == pytest.approx(0.944 - 1.538 * math.exp(-math.exp(sigmoid)))
    # The two fits agree on the same data.
    assert found == pytest.approx(expected, abs=0.06)


def test_direct_and_diffuse_parts_of_a_global_flux() -> None:
    system = CATALOG.systems["ruizarias2010_direct_and_diffuse_fluxes"]
    parts = system.evaluate(
        S_down=Q_(800, "W/m^2"), F_TOA=Q_(1088.8, "W/m^2"), mu_0=Q_(0.8, "")
    )
    k_t = 800 / 1088.8
    k_d = 0.952 - 1.041 * math.exp(-math.exp(2.300 - 4.702 * k_t))
    assert parts["k_t"].magnitude == pytest.approx(k_t)
    assert parts["S_diff"].to("W/m^2").magnitude == pytest.approx(800 * k_d)
    assert parts["S_dir"].to("W/m^2").magnitude == pytest.approx(800 * (1 - k_d) / 0.8)
    # The two parts give the global flux back.
    total = F["downwelling_shortwave_flux"].evaluate(
        mu_0=Q_(0.8, ""), S_dir=parts["S_dir"], S_diff=parts["S_diff"]
    )
    assert total.to("W/m^2").magnitude == pytest.approx(800)


NIGHT_AND_DAY = Q_(np.array([-0.5, 0.0, 0.5]), "")


def test_the_direct_beam_is_0_with_the_sun_down() -> None:
    direct = F["direct_normal_shortwave_flux_from_transmittance"]
    transmittance = F["direct_transmittance_of_layer"]
    # The transmittance has no value below the horizon; the flux does without it.
    tau = Q_(0.2, "")
    alone = transmittance.evaluate(tau=tau, mu_0=NIGHT_AND_DAY)
    assert np.isnan(alone.magnitude[0])
    expected = [0.0, 0.0, 1361 * math.exp(-0.4)]
    found = direct.evaluate(mu_0=NIGHT_AND_DAY, S_0=flux(1361), Tr=alone)
    np.testing.assert_allclose(found.to("W/m^2").magnitude, expected)
    chain = compose(direct, {"Tr": transmittance}, {"mu_0": "mu_0"})
    found = chain.evaluate(mu_0=NIGHT_AND_DAY, S_0=flux(1361), tau=tau)
    np.testing.assert_allclose(found.to("W/m^2").magnitude, expected)


def test_an_unknown_beam_does_not_reach_a_surface_turned_away() -> None:
    unknown = Q_(np.nan, "W/m^2")
    behind = Q_(np.array([-0.3, 0.3]), "")
    beam = F["direct_shortwave_flux_on_tilted_surface"].evaluate(
        S_dir=unknown, mu_i=behind
    )
    np.testing.assert_array_equal(beam.magnitude, [0, np.nan])
    total = F["shortwave_flux_on_tilted_surface"].evaluate(
        S_dir=unknown, mu_i=behind, S_diff_t=flux(40), S_refl_t=flux(5)
    )
    np.testing.assert_allclose(total.to("W/m^2").magnitude, [45, np.nan])


def test_the_global_flux_is_the_diffuse_one_with_the_sun_down() -> None:
    direct = Q_(np.array([np.nan, np.nan, 900.0]), "W/m^2")
    found = F["downwelling_shortwave_flux"].evaluate(
        mu_0=NIGHT_AND_DAY, S_dir=direct, S_diff=flux(20)
    )
    np.testing.assert_allclose(found.to("W/m^2").magnitude, [20, 20, 470])
    # An unknown cosine gives no value, neither 0 nor the diffuse flux.
    found = F["downwelling_shortwave_flux"].evaluate(
        mu_0=Q_(np.nan, ""), S_dir=flux(900), S_diff=flux(20)
    )
    assert np.isnan(found.magnitude)


# Values of pvlib 0.13.0, function reindl, with 1361 W/m2 outside the
# atmosphere; the last with the Sun behind the surface.
@pytest.mark.parametrize(
    ("diffuse", "direct", "zenith", "tilt", "mu_i", "expected"),
    [
        (126, 871, 33.7, 30, 0.8943272, 129.6839),
        (250, 80, 30, 60, 0.8399115, 201.0067),
        (200, 150, 45, 90, 0.6123724, 126.5873),
        (60, 300, 80, 90, -0.9848078, 29.0241),
        (100, 0, 40, 60, 0.8, 75),
    ],
)
def test_hdkr(
    diffuse: float,
    direct: float,
    zenith: float,
    tilt: float,
    mu_i: float,
    expected: float,
) -> None:
    assert value(
        "hdkr_sky_diffuse_flux_on_tilted_surface",
        "W/m^2",
        S_diff=flux(diffuse),
        S_dir=flux(direct),
        I_0=flux(1361),
        mu_i=mu_i,
        mu_0=math.cos(math.radians(zenith)),
        beta_s=Q_(tilt, "deg"),
    ) == pytest.approx(expected, abs=1e-3)


@pytest.mark.parametrize(("mu_i", "expected"), [(0.5, 400), (0, 0), (-0.5, 0)])
def test_direct_flux_on_a_tilted_surface(mu_i: float, expected: float) -> None:
    assert value(
        "direct_shortwave_flux_on_tilted_surface", "W/m^2", S_dir=flux(800), mu_i=mu_i
    ) == pytest.approx(expected)


ZENITH_KINDS = {"ZenithAngle", "TrueZenithAngle", "ApparentZenithAngle"}
#: Formulas that hold below the horizon: geometry, a flux that is 0 there or
#: the diffuse one, and the refraction, whose sources state their range.
BY_NIGHT = {
    "zenith_angle_from_cosine",
    "cosine_of_incidence_angle_from_azimuth",
    "elevation_angle_of_celestial_body",
    "apparent_zenith_angle",
    "wmo_refraction",
    "wmo_refraction_low_sun",
    "toa_incoming_shortwave_flux",
    "downwelling_shortwave_flux",
    "direct_normal_shortwave_flux_from_transmittance",
}
DAYLIGHT = [
    key
    for key, f in F.items()
    if {v.kind for v in f.inputs} & {*ZENITH_KINDS, "CosineOfZenithAngle"}
    and key not in BY_NIGHT
]


@pytest.mark.parametrize("basis", ["all", "physical"])
def test_no_formula_of_daylight_gives_a_value_at_night(basis: Any) -> None:
    assert set(F) >= BY_NIGHT
    assert len(DAYLIGHT) >= 32
    zenith = np.radians([91, 100, 120, 170])
    units = semantic_catalog().units
    for key in DAYLIGHT:
        inputs: dict[str, Any] = {}
        for v in F[key].inputs:
            if v.kind in ZENITH_KINDS:
                inputs[v.identifier] = Q_(zenith, "rad")
            elif v.kind == "CosineOfZenithAngle":
                inputs[v.identifier] = Q_(np.cos(zenith), "")
            else:  # any admissible value: a sky clearness is above 1
                x = 2.0 if v.kind == "SkyClearness" else 0.5
                inputs[v.identifier] = Q_(x, units[v.unit].pint)
        found = F[key].evaluate(basis=basis, **inputs)
        assert np.isnan(found.magnitude).all(), key
