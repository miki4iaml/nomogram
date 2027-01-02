# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the clouds, and for the humidity over ice.

Expected values are printed by the sources, or computed with the standard
library from the formulas, in the units of the code of ECMWF (ecRad) where
the formula is the one that code writes.
"""

import math

import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations


def value(name: str, unit: str = "", /, **inputs: object) -> float:
    quantities = {
        k: x if hasattr(x, "magnitude") else Q_(x, "") for k, x in inputs.items()
    }
    return float(F[name].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


# --- Humidity ---------------------------------------------------------


def test_humidity_over_ice_and_over_water() -> None:
    T = Q_(218, "K")
    p_liq = F["schumann2012_saturation_vapour_pressure_liquid"].evaluate(T=T)
    p_ice = F["schumann2012_saturation_vapour_pressure_ice"].evaluate(T=T)
    over_ice = value("schumann2012_relative_humidity_ice", U=0.6, T=T)
    assert over_ice == pytest.approx(0.6 * float(p_liq / p_ice))
    assert over_ice > 0.6
    generic = value(
        "relative_humidity_ice_from_relative_humidity",
        U=0.6,
        p_liq=p_liq,
        p_ice=p_ice,
    )
    assert generic == pytest.approx(over_ice)
    back = value(
        "relative_humidity_from_relative_humidity_ice",
        RH_i=generic,
        p_liq=p_liq,
        p_ice=p_ice,
    )
    assert back == pytest.approx(0.6)


@pytest.mark.parametrize(
    ("temperature", "saturation"),
    [
        (300.0, "ecmwf_ifs_saturation_water"),
        (262.0, "ecmwf_ifs_saturation_mixed_phase"),
        (220.0, "ecmwf_ifs_saturation_ice"),
    ],
)
def test_the_relative_humidity_of_the_ifs(temperature: float, saturation: str) -> None:
    p, q, T = Q_(50000, "Pa"), 1e-4, Q_(temperature, "K")
    ratio = 0.621981
    e = 50000 * q / (ratio + (1 - ratio) * q)
    e_sat = float(F[saturation].evaluate(T=T).to("Pa").magnitude)
    got = value("ecmwf_ifs_relative_humidity", "percent", p=p, q=q, T=T)
    assert got == pytest.approx(100 * e / e_sat, rel=1e-6)


def test_the_humidity_at_which_stratiform_clouds_form() -> None:
    def threshold(p: float) -> float:
        name = "ecmwf_ifs_cloud_formation_relative_humidity"
        return value(name, p=Q_(p, "hPa"), p_s=Q_(1000, "hPa"))

    assert threshold(500) == 0.8
    assert threshold(800) == pytest.approx(0.8)
    assert threshold(900) == pytest.approx(0.8 + 0.2 * 0.25)
    assert threshold(1000) == pytest.approx(1)


def test_ice_nucleates_at_the_lower_of_two_thresholds() -> None:
    homogeneous = "ecmwf_ifs_homogeneous_nucleation_relative_humidity"
    lowered = "ecmwf_ifs_ice_nucleation_relative_humidity"
    freezing = 2.583 - 220 / 207.8
    for ratio, expected in ((1.7, freezing), (1.4, 1.4)):
        state = {"T": Q_(220, "K"), "q_w": ratio * 1e-4, "q_i": 1e-4}
        assert value(homogeneous, **state) == pytest.approx(expected)
        assert value(lowered, **state) == pytest.approx((1 + expected) / 2)
    warm = {"T": Q_(240, "K"), "q_w": 1.3e-4, "q_i": 1e-4}
    assert math.isnan(value(homogeneous, **warm))


def test_the_mean_humidity_at_which_cirrus_form() -> None:
    name = "ecmwf_ifs_grid_box_ice_nucleation_relative_humidity"
    assert value(name, RH_crit=0.8, RH_lim=1.25) == pytest.approx(1)


def test_the_humidity_of_a_model_is_not_that_over_water() -> None:
    for other in ("RelativeHumidity", "RelativeHumidityWithRespectToIce"):
        assert not feeds("MixedPhaseRelativeHumidity", other)


def test_the_highest_humidity_with_ice_clouds() -> None:
    name = "ecmwf_ifs_maximum_specific_humidity"
    for fraction, expected in ((1, 1e-4), (0, 1.25e-4), (0.5, 1.125e-4)):
        assert value(name, q_s=1e-4, a=fraction, RH_lim=1.25) == pytest.approx(expected)


def test_ice_crystals_at_water_saturation() -> None:
    crystals = value(
        "meyers1992_ice_crystal_number",
        "1/m^3",
        e_w=Q_(286.5, "Pa"),
        e_i=Q_(259.9, "Pa"),
    )
    expected = 1000 * math.exp(12.96 * (286.5 - 259.9) / 259.9 - 0.639)
    assert crystals == pytest.approx(expected)


# --- Droplets ---------------------------------------------------------


def test_the_water_content_within_a_cloud() -> None:
    liquid = value(
        "ecmwf_ifs_in_cloud_liquid_water_content",
        "g/m^3",
        rho=Q_(1.2, "kg/m^3"),
        q_l=1e-4,
        a=0.4,
    )
    ice = value(
        "ecmwf_ifs_in_cloud_ice_water_content",
        "g/m^3",
        rho=Q_(0.4, "kg/m^3"),
        q_i=1e-5,
        a=0.2,
    )
    assert liquid == pytest.approx(0.3)
    assert ice == pytest.approx(0.02)


def test_the_aerosol_the_wind_raises() -> None:
    def mass(wind: float) -> float:
        name = "ecmwf_ifs_aerosol_mass_from_wind"
        return value(name, "ug/m^3", W=Q_(wind, "m/s"))

    assert mass(10) == pytest.approx(math.exp(0.16 * 10 + 1.45))
    assert mass(15) == pytest.approx(math.exp(0.13 * 15 + 1.89))
    # The limit is the value at 30 m/s, as the source rounds it.
    assert mass(30) == pytest.approx(327, abs=0.05)
    assert mass(40) == 327


@pytest.mark.parametrize(
    ("surface", "c", "d", "polynomial"),
    [
        ("sea", 1.2, 0.5, (-1.15e-3, 0.963, 5.30)),
        ("land", 2.21, 0.3, (-2.10e-4, 0.568, -27.9)),
    ],
)
def test_the_droplets_the_aerosol_gives(
    surface: str, c: float, d: float, polynomial: tuple[float, float, float]
) -> None:
    aerosol = value(
        f"ecmwf_ifs_aerosol_number_{surface}", "1/cm^3", q_a=Q_(20, "ug/m^3")
    )
    assert aerosol == pytest.approx(10**c * 20**d)
    droplets = value(
        f"martin1994_droplet_number_{surface}", "1/cm^3", N_a=Q_(aerosol, "1/cm^3")
    )
    a, b, constant = polynomial
    assert droplets == pytest.approx(a * aerosol**2 + b * aerosol + constant)


def test_too_little_aerosol_over_land_gives_no_number() -> None:
    name = "martin1994_droplet_number_land"
    assert math.isnan(value(name, "1/cm^3", N_a=Q_(40, "1/cm^3")))


def test_the_shape_factors_the_source_prints() -> None:
    name = "droplet_spectrum_shape_factor"
    assert value(name, D=0.33) == pytest.approx(0.77, abs=0.005)
    assert value(name, D=0.43) == pytest.approx(0.69, abs=0.005)
    assert value(name, D=0) == 1


def test_the_effective_radius_of_droplets() -> None:
    cloud = {"rho_w": Q_(1000, "kg/m^3"), "k": 0.77, "N_d": Q_(50, "1/cm^3")}
    # The units of ecRad: g/m3, cm-3, and a factor 100 for micrometres.
    pure = value(
        "martin1994_droplet_effective_radius", "um", LWC=Q_(0.3, "g/m^3"), **cloud
    )
    volume = 3 * 0.3 / (4 * math.pi * 50 * 0.77)
    assert pure == pytest.approx(100 * volume ** (1 / 3))
    name = "wood2000_droplet_effective_radius"
    dry = value(name, "um", L=Q_(0.3, "g/m^3"), R=Q_(0, "g/m^3"), **cloud)
    assert dry == pytest.approx(pure)
    phi = 0.1 / 0.3
    factor = (1 + phi) ** (2 / 3) / (1 + 0.2 * (0.222 / 0.77) ** (1 / 3) * phi)
    drizzle = value(name, "um", L=Q_(0.3, "g/m^3"), R=Q_(0.1, "g/m^3"), **cloud)
    assert drizzle == pytest.approx(factor * 100 * (volume * 4 / 3) ** (1 / 3))


def test_the_factor_of_drizzle_from_the_moments_of_the_radii() -> None:
    # Droplets and drizzle drops, their volume radii in the ratio 0.2: the
    # effective radius, the third moment over the second, gives the factor.
    k, k_r, phi = 0.77, 0.222, 0.5
    droplets, drops = 1.0, 5.0
    third = 1 + phi
    second = k ** (1 / 3) / droplets + phi * k_r ** (1 / 3) / drops
    volume = third ** (1 / 3) / k ** (1 / 3)
    contents = {"L": Q_(0.2, "g/m^3"), "R": Q_(0.1, "g/m^3")}
    factor = value("wood2000_drizzle_factor", k=k, **contents)
    assert factor == pytest.approx(third / second / volume)


def test_no_value_without_a_cloud() -> None:
    air = {"rho": Q_(1.2, "kg/m^3"), "a": 0}
    name = "ecmwf_ifs_in_cloud_liquid_water_content"
    assert math.isnan(value(name, "g/m^3", q_l=1e-4, **air))
    water = {"L": Q_(0, "g/m^3"), "R": Q_(0.1, "g/m^3")}
    assert math.isnan(value("wood2000_drizzle_factor", k=0.77, **water))
    assert math.isnan(value("acha_optical_depth_ratio", e_1=0, e_2=0.3))


def test_droplets_of_one_size() -> None:
    # 100 droplets of 10 um per cm3: the radius from their area, and from
    # their number with a shape factor of 1, is theirs.
    radius, number = 10e-6, 100e6
    water = Q_(number * 4 / 3 * math.pi * radius**3 * 1e6, "g/m^3")
    rho_w = Q_(1000, "kg/m^3")
    from_area = value(
        "effective_radius_from_projected_area",
        "um",
        LWC=water,
        rho_w=rho_w,
        A=Q_(number * math.pi * radius**2, "1/m"),
    )
    from_number = value(
        "martin1994_droplet_effective_radius",
        "um",
        LWC=water,
        rho_w=rho_w,
        k=1,
        N_d=Q_(number, "1/m^3"),
    )
    assert from_area == pytest.approx(10)
    assert from_number == pytest.approx(10)


# --- Ice particles ----------------------------------------------------


def test_the_effective_size_of_ice_particles() -> None:
    diameter = value(
        "sun_rikus1999_ice_effective_diameter",
        "um",
        IWC=Q_(0.01, "g/m^3"),
        T=Q_(220, "K"),
    )
    content = 45.8966 * 0.01**0.2214 + 0.7957 * 0.01**0.2535 * (220 - 83.15)
    assert diameter == pytest.approx((1.2351 + 0.0105 * (220 - 273.15)) * content)
    radius = value("sun_rikus1999_ice_effective_radius", "um", D_e=Q_(diameter, "um"))
    assert radius == pytest.approx(0.64952 * diameter, rel=1e-5)


@pytest.mark.parametrize(
    ("diameter", "latitude", "expected"),
    [(10, 60, 25), (24, 90, 24), (100, 0, 100), (200, 0, 155)],
)
def test_the_limits_of_the_size_of_ice_particles(
    diameter: float, latitude: float, expected: float
) -> None:
    limited = value(
        "ecmwf_ifs_limited_ice_effective_diameter",
        "um",
        D_0=Q_(diameter, "um"),
        phi=Q_(latitude, "deg"),
    )
    assert limited == pytest.approx(expected)


# --- Overlap ----------------------------------------------------------


def test_the_overlap_of_two_layers() -> None:
    linear, smooth = (
        [value(name, "km", phi=Q_(phi, "deg")) for phi in (-45, 0, 45)]
        for name in ("shonk2010_decorrelation_length", "ecmwf_ifs_decorrelation_length")
    )
    assert linear == pytest.approx([2.899 - 0.02759 * 45, 2.899, 2.899 - 0.02759 * 45])
    assert smooth == pytest.approx([0.75 + 2.149 / 2, 2.899, 0.75 + 2.149 / 2])
    name = "hogan_illingworth2000_overlap_parameter"
    assert value(name, Delta_z=Q_(0, "km"), z_0=Q_(2, "km")) == 1
    apart = value(name, Delta_z=Q_(500, "m"), z_0=Q_(2, "km"))
    assert apart == pytest.approx(math.exp(-0.25))


# --- Emission and extinction ------------------------------------------


def test_the_emissivity_of_a_cloud() -> None:
    emissivity = value(
        "smith_shi1992_cloud_emissivity",
        k_abs=Q_(158, "m^2/kg"),
        W=Q_(10, "g/m^2"),
    )
    assert emissivity == pytest.approx(1 - math.exp(-1.58))


def test_the_visibility_in_fog() -> None:
    fog = Q_(0.1, "g/m^3")
    old = value("slingo1989_extinction_liquid", "1/m", Q=fog, r_e=Q_(10, "um"))
    new = value("gultepe2006_extinction_liquid", "1/m", Q=fog, N=Q_(50, "1/cm^3"))
    assert old == pytest.approx(0.1 * (0.02672 + 0.132))
    visibility = value("ecmwf_ifs_visibility", "km", beta_tot=Q_(new, "1/m"))
    assert visibility == pytest.approx(1.002 / 5**0.6473)


def test_the_extinction_of_large_ice_particles_is_twice_their_area() -> None:
    # 3 / (2 rho_ice r_e), the limit of geometric optics, with the effective
    # radius that sun_rikus1999_ice_effective_radius gives for this size.
    content, size = Q_(0.02, "g/m^3"), Q_(100, "um")
    radius = value("sun_rikus1999_ice_effective_radius", "m", D_e=size)
    extinction = value("fu1996_extinction_ice", "1/m", Q=content, D_e=size)
    assert extinction == pytest.approx(3 * 0.02e-3 / (2 * 917 * radius), rel=5e-3)


@pytest.mark.parametrize(
    ("excess", "deviation"), [(1.02, 0.0013), (1.1, 0.0326), (0.5, 1.0049)]
)
def test_the_saturation_adjustment_departs_from_its_equation(
    excess: float, deviation: float
) -> None:
    T, p = 300.0, 100000.0
    _, latent, q_sat = ifs_saturation(T, p)
    q_v = excess * q_sat
    low, high = T - 40, T + 40
    for _ in range(60):
        middle = (low + high) / 2
        if C_PD * (middle - T) > latent * (q_v - ifs_saturation(middle, p)[2]):
            high = middle
        else:
            low = middle
    adjusted = value(
        "ecmwf_ifs_saturation_adjustment_temperature",
        "K",
        T=Q_(T, "K"),
        p=Q_(p, "Pa"),
        q_v=q_v,
    )
    assert adjusted - low == pytest.approx(deviation, abs=1e-4)


def test_the_extinction_of_each_kind_of_water() -> None:
    content = Q_(0.02, "g/m^3")
    old_ice = value("fu1996_extinction_ice", "1/m", Q=content, D_e=Q_(60, "um"))
    assert old_ice == pytest.approx(0.02 * (2.52061 / 60 - 9.45458e-5))
    parts = {
        "beta_liq": 1e-3,
        "beta_ice": value("stoelinga_warner1999_extinction_ice", "1/m", Q=content),
        "beta_rain": value("ecmwf_ifs_extinction_rain", "1/m", Q=content),
        "beta_snow": value("ecmwf_ifs_extinction_snow", "1/m", Q=content),
    }
    assert parts["beta_ice"] == pytest.approx(163.9e-3 * 0.02)
    assert parts["beta_rain"] == pytest.approx(5e-3 * 0.02**0.75)
    assert parts["beta_snow"] == pytest.approx(4e-3 * 0.02**0.78)
    total = value(
        "ecmwf_ifs_extinction_hydrometeors",
        "1/m",
        **{k: Q_(x, "1/m") for k, x in parts.items()},
    )
    assert total == pytest.approx(sum(parts.values()))


def test_the_visibility_of_clean_air_and_in_rain() -> None:
    def visibility(hydrometeors: float) -> float:
        beta = value(
            "ecmwf_ifs_total_extinction",
            "1/m",
            beta_aer=Q_(0, "1/m"),
            beta_hyd=Q_(hydrometeors, "1/m"),
        )
        return value("ecmwf_ifs_visibility", "km", beta_tot=Q_(beta, "1/m"))

    assert visibility(0) == pytest.approx(100)
    rain = value("ecmwf_ifs_extinction_rain", "1/m", Q=Q_(0.01, "g/m^3"))
    alone = math.log(50) / rain / 1000
    assert visibility(rain) == pytest.approx(1 / (1 / 100 + 1 / alone))


# --- Contrails --------------------------------------------------------


def test_the_extinction_efficiency_of_small_and_large_particles() -> None:
    def efficiency(radius: float) -> float:
        return value(
            "schumann2012_extinction_efficiency",
            r_eff=Q_(radius, "um"),
            lamda=Q_(550, "nm"),
        )

    phase = 4 * math.pi * 0.01 * 0.31 / 0.55
    assert efficiency(0.01) == pytest.approx(phase**2 / 2, rel=1e-3)
    assert efficiency(1000) == pytest.approx(2, abs=1e-3)


def test_the_optical_depth_of_a_contrail() -> None:
    radius = value("schumann2012_ice_effective_radius", "um", r=Q_(4.5, "um"))
    assert radius == pytest.approx(5)
    extinction = value(
        "schumann2012_contrail_extinction",
        "1/m",
        Q_ext=2,
        rho=Q_(0.4, "kg/m^3"),
        I=1e-5,
        rho_ice=Q_(917, "kg/m^3"),
        r_eff=Q_(radius, "um"),
    )
    assert extinction == pytest.approx(3 * 2 * 0.4e-5 / (4 * 917 * 5e-6))
    depth = value(
        "schumann2012_contrail_optical_depth",
        beta=Q_(extinction, "1/m"),
        D_eff=Q_(300, "m"),
    )
    assert depth == pytest.approx(300 * extinction)


# Ice water content (mg/m3), effective diameter (um), extinction (km-1),
# vertical extension (m) and optical depth of the contrails of three
# aircraft, measured in flight 80 to 118 s after their passage: Jessberger
# et al. (2013), table 2, doi 10.5194/acp-13-11965-2013 (CC BY 3.0). The
# content is given to 25 %, the diameter to 29 %.
@pytest.mark.parametrize(
    ("ice", "diameter", "extinction", "extension", "depth"),
    [
        (4.1, 5.2, 2.1, 120, 0.25),
        (4.0, 5.8, 2.5, 220, 0.55),
        (5.2, 5.9, 3.2, 290, 0.94),
    ],
)
def test_contrails_measured_in_flight(
    ice: float, diameter: float, extinction: float, extension: float, depth: float
) -> None:
    computed = value(
        "schumann2012_contrail_extinction",
        "1/km",
        Q_ext=2,
        rho=Q_(0.387, "kg/m^3"),
        I=ice * 1e-6 / 0.387,
        rho_ice=Q_(917, "kg/m^3"),
        r_eff=Q_(diameter / 2, "um"),
    )
    assert computed == pytest.approx(extinction, rel=math.hypot(0.25, 0.29))
    name = "schumann2012_contrail_optical_depth"
    measured = {"beta": Q_(extinction, "1/km"), "D_eff": Q_(extension, "m")}
    assert value(name, **measured) == pytest.approx(depth, abs=0.015)


# --- Infrared images --------------------------------------------------


def test_the_radiance_above_a_cloud() -> None:
    unit = "W/m^2/um/sr"
    sky = {"R_ac": Q_(0.2, unit), "t_ac": 0.95, "R_clr": Q_(9, unit)}

    def radiance(emissivity: float) -> float:
        name = "acha_cloudy_radiance"
        return value(name, unit, e_c=emissivity, B_c=Q_(2, unit), **sky)

    assert radiance(0) == pytest.approx(9)
    assert radiance(1) == pytest.approx(0.2 + 0.95 * 2)
    assert radiance(0.3) == pytest.approx(0.7 * 9 + 0.3 * 2.1)


def test_the_emissivities_of_two_channels() -> None:
    beta = value("acha_optical_depth_ratio", e_1=0.3, e_2=0.35)
    assert beta == pytest.approx(math.log(0.65) / math.log(0.7))
    second = value("acha_emissivity_second_channel", e_1=0.3, beta=beta)
    assert second == pytest.approx(0.35)


def test_the_ratio_beta_is_that_of_the_optical_depths() -> None:
    # One cloud, seen in two channels: its emissivities, from its optics,
    # give back the ratio computed from the optics alone.
    first = {"omega_1": 0.5, "g_1": 0.9, "sigma_1": Q_(0.4, "1/km")}
    second = {"omega_2": 0.45, "g_2": 0.95, "sigma_2": Q_(0.5, "1/km")}
    optics = value("parol1991_optical_depth_ratio", **first, **second)
    depths = (0.4 * (1 - 0.45), 0.5 * (1 - 0.45 * 0.95))
    emissivities = [1 - math.exp(-depth) for depth in depths]
    seen = value("acha_optical_depth_ratio", e_1=emissivities[0], e_2=emissivities[1])
    assert optics == pytest.approx(seen)
    mixed = value("acha_optical_depth_ratio_mixed_phase", f=0.25, beta_w=1.2, beta_i=1)
    assert mixed == pytest.approx(1.15)


def test_the_visible_optical_depth_from_the_infrared() -> None:
    # A cloud of optical depth 0.8 in the visible, seen at 60 degrees.
    infrared = 0.4 * (1 - 0.5 * 0.9)
    emissivity = 1 - math.exp(-infrared / 0.5)
    absorbed = value("acha_infrared_optical_depth", mu=0.5, e_c=emissivity)
    assert absorbed == pytest.approx(infrared)
    visible = value(
        "acha_visible_optical_depth",
        sigma_vis=Q_(0.8, "1/km"),
        sigma_11=Q_(0.4, "1/km"),
        tau_abs=absorbed,
        omega_11=0.5,
        g_11=0.9,
    )
    assert visible == pytest.approx(0.8)
    assert math.isnan(value("acha_infrared_optical_depth", mu=0.5, e_c=1))


# --- Energy of the phase changes (ECMWF IFS) --------------------------

C_PD, L_V0, L_S0, T_0 = 1004.709, 2.5008e6, 2.8345e6, 273.16


def ifs_saturation(T: float, p: float) -> tuple[float, float, float]:
    """Liquid fraction, latent heat and q_sat, from 12.9 to 12.15."""
    alpha = min(1.0, max(0.0, (T - 250.16) / 23) ** 2)
    over_water = 611.21 * math.exp(17.502 * (T - T_0) / (T - 32.19))
    over_ice = 611.21 * math.exp(22.587 * (T - T_0) / (T + 0.7))
    ratio = 0.621981 * (alpha * over_water + (1 - alpha) * over_ice) / p
    q_sat = ratio / (1 - (1 / 0.621981 - 1) * ratio)
    return alpha, alpha * L_V0 + (1 - alpha) * L_S0, q_sat


@pytest.mark.parametrize("T", [240.0, 263.0, 290.0])
def test_the_saturation_functions_of_the_ifs(T: float) -> None:
    p = Q_(80000, "Pa")
    _, latent, q_sat = ifs_saturation(T, 80000)
    kelvins = Q_(T, "K")
    computed = value("ecmwf_ifs_latent_heat_mixed_phase", "J/kg", T=kelvins)
    assert computed == pytest.approx(latent)
    computed = value("ecmwf_ifs_saturation_specific_humidity", T=kelvins, p=p)
    assert computed == pytest.approx(q_sat)
    step = 1e-3
    above, below = (ifs_saturation(T + d, 80000)[2] for d in (step, -step))
    slope = value("ecmwf_ifs_saturation_specific_humidity_slope", "1/K", T=kelvins, p=p)
    assert slope == pytest.approx((above - below) / (2 * step), rel=1e-6)


@pytest.mark.parametrize("T", [240.0, 263.0, 290.0])
def test_the_saturation_adjustment_conserves_the_enthalpy(T: float) -> None:
    # The heat released by the water condensed warms the air: to the second
    # order of the excess of vapour, 1 % here.
    p = Q_(80000, "Pa")
    alpha, latent, q_sat = ifs_saturation(T, 80000)
    q_v = 1.01 * q_sat
    name = "ecmwf_ifs_saturation_adjustment_temperature"
    adjusted = value(name, "K", T=Q_(T, "K"), p=p, q_v=q_v)
    condensed = value(
        "ecmwf_ifs_condensate_after_adjustment", q_v=q_v, T_adj=Q_(adjusted, "K"), p=p
    )
    assert adjusted > T
    assert C_PD * (adjusted - T) == pytest.approx(latent * condensed, abs=1)
    liquid = value("ecmwf_ifs_condensate_liquid", alpha=alpha, q_li=condensed)
    ice = value("ecmwf_ifs_condensate_ice", alpha=alpha, q_li=condensed)
    assert liquid + ice == pytest.approx(condensed)
    # Drier air is cooled by the water that evaporates into it, and has
    # condensed nothing.
    cooled = value(name, "K", T=Q_(T, "K"), p=p, q_v=0.99 * q_sat)
    assert cooled < T
    assert math.isnan(
        value(
            "ecmwf_ifs_condensate_after_adjustment",
            q_v=0.99 * q_sat,
            T_adj=Q_(cooled, "K"),
            p=p,
        )
    )


WATER = {"q_v": 0.008, "q_l": 0.001, "q_i": 0.0002, "q_r": 0.0005, "q_s": 0.0001}
HEIGHT = {"Phi": Q_(10000, "m^2/s^2")}


@pytest.mark.parametrize("T", [255.0, 280.0])
def test_the_forms_of_the_moist_enthalpy(T: float) -> None:
    def enthalpy(form: str, **water: float) -> float:
        name = f"ecmwf_ifs_moist_enthalpy{form}"
        return value(name, "J/kg", T=Q_(T, "K"), **water, **HEIGHT)

    total = value("ecmwf_ifs_total_water", **WATER)
    assert total == pytest.approx(0.0098)
    liquid = enthalpy("_liquid_reference", **WATER)
    vapour = enthalpy("_vapour_reference", **WATER)
    # 12.27 minus 12.28: the latent heat brought back to 0 K, which does not
    # depend on the temperature, times the total water.
    constant = L_V0 + (4218 - 4 * 461.5250) * T_0
    assert liquid - vapour == pytest.approx(total * constant, rel=1e-4)
    # 12.30 at the triple point: 12.32 and the enthalpy of the total water.
    opened = enthalpy("_open_system", **WATER)
    kept = {k: WATER[k] for k in ("q_v", "q_i", "q_s")}
    approximate = enthalpy("", **kept)
    assert opened == pytest.approx(approximate + total * 102e3, abs=300)


def test_the_moist_enthalpy_at_the_triple_point() -> None:
    at = {"T": Q_(T_0, "K"), **HEIGHT}
    opened = value("ecmwf_ifs_moist_enthalpy_open_system", "J/kg", **at, **WATER)
    kept = {k: WATER[k] for k in ("q_v", "q_i", "q_s")}
    approximate = value("ecmwf_ifs_moist_enthalpy", "J/kg", **at, **kept)
    assert opened == pytest.approx(approximate + 0.0098 * 102e3, abs=1e-3)


@pytest.mark.parametrize("T", [240.0, 300.0])
def test_the_two_forms_for_an_open_system_agree(T: float) -> None:
    # 12.30 and 12.31, with the reference enthalpies of Marquet (2015): the
    # rounding of these leaves 0.2 kJ per kg of water.
    at = {"T": Q_(T, "K"), **HEIGHT, **WATER}
    name = "ecmwf_ifs_moist_enthalpy_open_system"
    gap = value(f"{name}_vapour", "J/kg", **at) - value(name, "J/kg", **at)
    assert gap == pytest.approx(0.0098 * (2603e3 - 102e3 - L_V0))
    # The constant the IFS prints is that of Marquet, a term taken off.
    shift = (4 * 461.5250 - C_PD) * T_0
    assert 2603e3 - shift == pytest.approx(2373e3, abs=500)


def test_the_moist_static_energy_of_the_convection() -> None:
    computed = value(
        "ecmwf_ifs_moist_static_energy",
        "J/kg",
        T=Q_(280, "K"),
        L=Q_(L_V0, "J/kg"),
        q=0.008,
        z=Q_(1000, "m"),
    )
    assert computed == pytest.approx(C_PD * 280 + L_V0 * 0.008 + 9806.65)


def test_the_weight_and_the_heat_of_the_condensates() -> None:
    T = Q_(280, "K")
    warm = value("ecmwf_ifs_virtual_temperature_condensates", "K", T=T, **WATER)
    dry = value("ecmwf_ifs_virtual_temperature", "K", T=T, q=WATER["q_v"])
    assert dry - warm == pytest.approx(280 * 0.0018)
    heat = value("ecmwf_ifs_moist_specific_heat", "J/kg/K", **WATER)
    parts = 0.9902 * C_PD + 0.008 * 1846.1 + 0.0015 * 4218 + 0.0003 * 2106
    assert heat == pytest.approx(parts, rel=1e-6)


def test_the_enthalpy_flux_counts_the_water_exchanged() -> None:
    fluxes = {
        "F_s": Q_(-20, "W/m^2"),
        "F_q": Q_(-120, "W/m^2"),
        "F_i": Q_(1e-5, "kg/m^2/s"),
    }
    simple = value("ecmwf_ifs_enthalpy_flux", "W/m^2", **fluxes)
    assert simple == pytest.approx(-140 - 333700 * 1e-5)
    # At the triple point, rain equal to the evaporation: the two agree.
    rain = Q_(120 / L_V0, "kg/m^2/s")
    name = "ecmwf_ifs_enthalpy_flux_open_system"
    balanced = value(name, "W/m^2", T=Q_(T_0, "K"), F_prs=rain, **fluxes)
    assert balanced == pytest.approx(simple)
    # Evaporation alone takes away the enthalpy of its water.
    alone = value(name, "W/m^2", T=Q_(T_0, "K"), F_prs=Q_(0, "kg/m^2/s"), **fluxes)
    assert alone - simple == pytest.approx(-102e3 * 120 / L_V0)
