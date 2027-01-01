# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Sound channel, thermocline, mixing and dissipation with the depth."""

from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

# The canonical values of Porter (1992), p. 22.
MUNK = {
    "c_1": Q_(1500.0, "m/s"),
    "epsilon": Q_(0.00737, ""),
    "z_1": Q_(1300.0, "m"),
    "B": Q_(1300.0, "m"),
}


def value(key: str, to: str, **inputs: Any) -> Any:
    return F[key].evaluate(**inputs).to(to).magnitude


def sound(z: Any) -> Any:
    return value("munk_sound_speed_profile", "m/s", z=Q_(z, "m"), **MUNK)


def test_the_profile_of_munk_is_the_table_of_kraken() -> None:
    # Porter (1992), p. 124.
    table = {
        0: 1548.52,
        200: 1530.29,
        250: 1526.69,
        400: 1517.78,
        600: 1509.49,
        800: 1504.30,
        1000: 1501.38,
        1200: 1500.14,
        1400: 1500.12,
        1600: 1501.02,
        1800: 1502.57,
        2000: 1504.62,
        2200: 1507.02,
    }
    depths = np.array(list(table), dtype=float)
    assert sound(depths) == pytest.approx(np.array(list(table.values())), abs=0.0051)


def test_the_gradient_changes_sign_at_the_axis() -> None:
    def gradient(z: float) -> float:
        g = value("munk_sound_speed_gradient", "1/s", z=Q_(z, "m"), **MUNK)
        return float(g)

    assert gradient(1300.0) == pytest.approx(0, abs=1e-15)
    for z in (100.0, 3000.0):
        assert gradient(z) == pytest.approx((sound(z + 1) - sound(z - 1)) / 2, rel=1e-5)
    # Far below, the effect of the pressure alone: 0.017 1/s.
    assert gradient(5000.0) == pytest.approx(0.0170, abs=1e-4)
    # A depth counted upward is refused.
    assert np.isnan(sound(-1000.0))


def test_the_critical_depth_has_the_speed_of_the_surface() -> None:
    surface = Q_(float(sound(0.0)), "m/s")
    deep = value("munk_critical_depth", "m", c_0=surface, **MUNK)
    assert deep == pytest.approx(4800, abs=1)
    assert sound(deep) == pytest.approx(sound(0.0))
    # A colder surface brings it up; slower than the axis, there is none.
    colder = value("munk_critical_depth", "m", c_0=Q_(1530.0, "m/s"), **MUNK)
    assert 1300 < colder < deep
    with pytest.warns(UserWarning, match="no root"):
        none = value("munk_critical_depth", "m", c_0=Q_(1490.0, "m/s"), **MUNK)
    assert np.isnan(none)


def test_a_sound_ray_bends_towards_the_slower_water() -> None:
    def radius(gradient: float, angle: float = 0.0) -> float:
        r = value(
            "sound_ray_radius_of_curvature",
            "km",
            c_0=Q_(1500.0, "m/s"),
            g=Q_(gradient, "1/s"),
            theta_0=Q_(angle, "deg"),
        )
        return float(r)

    # Faster below, in a mixed layer: back to the surface, which a duct needs.
    assert radius(0.0165) == pytest.approx(-90.9, abs=0.1)
    # Slower below, in a thermocline: towards the bottom.
    assert radius(-0.1) == pytest.approx(15)
    assert radius(-0.1, 60.0) == pytest.approx(30)
    assert np.isnan(radius(-0.1, 90.0))
    assert np.isnan(radius(-0.1, 180.0))
    # A ray that starts horizontal in a linear gradient follows Snell's law.
    r, depth = abs(radius(0.0165)) * 1e3, 10.0
    cosine = (r - depth) / r
    assert (1500 - 0.0165 * depth) / 1500 == pytest.approx(cosine)


def test_the_longest_waves_the_ducts_trap() -> None:
    surface = "urick1979_surface_duct_longest_wavelength"
    # Urick (1979), p. 5-5: 160 ft and 770 ft, read on figure 3.
    assert value(surface, "ft", H=Q_(160.0, "ft")) == pytest.approx(10, rel=0.07)
    assert value(surface, "ft", H=Q_(770.0, "ft")) == pytest.approx(100, rel=0.02)
    # Figure 3: lambda_max = 0.0047 H^(3/2).
    assert value(surface, "ft", H=Q_(1.0, "ft")) == pytest.approx(0.0047, rel=0.02)
    deep = value(
        "urick1979_deep_channel_longest_wavelength",
        "ft",
        s=Q_(0.02, ""),
        d=Q_(3000.0, "ft"),
    )
    # Page 4-6: 1066 ft and 4.69 Hz, for 5000 ft/s.
    assert deep == pytest.approx(1066, abs=1)
    assert 5000 / deep == pytest.approx(4.69, abs=0.01)


def test_the_thermocline_of_munk() -> None:
    warm, cold = Q_(10.0, "degC"), Q_(1.0, "degC")
    scale, top = Q_(900.0, "m"), Q_(1000.0, "m")

    def temperature(z: float) -> float:
        t = value(
            "munk_deep_thermocline_temperature",
            "degC",
            z=Q_(z, "m"),
            z_0=top,
            T_0=warm,
            T_d=cold,
            H=scale,
        )
        return float(t)

    assert temperature(1000) == pytest.approx(10)
    assert temperature(1900) == pytest.approx(1 + 9 / np.e)
    assert np.isnan(temperature(500))
    # Stewart (2008), p. 124: 1.2 cm/day and 1.3e-4 m2/s.
    # with a scale of the order of one kilometre.
    computed = value(
        "munk_thermocline_diffusivity",
        "m**2/s",
        W=Q_(1.2, "cm/day"),
        H=Q_(936.0, "m"),
    )
    assert computed == pytest.approx(1.3e-4, rel=1e-3)
    # The profile balances the upwelling and the mixing: W T' = A T'', z upward.
    t = np.array([temperature(z) for z in (1999.0, 2000.0, 2001.0)])
    slope, curvature = (t[0] - t[2]) / 2, t[0] - 2 * t[1] + t[2]
    assert slope / curvature == pytest.approx(900, rel=1e-3)


def test_the_convection_deepens_the_surface_layer() -> None:
    n2 = 1e-5
    flux = 5e-8  # About 100 W/m2 lost by a water at 20 degC.

    def depth(days: float, b_0: float = flux) -> float:
        h = value(
            "vanroekel2018_convective_deepening",
            "m",
            B_0=Q_(b_0, "W/kg"),
            t=Q_(days, "day"),
            N__2=Q_(n2, "1/s**2"),
        )
        return float(h)

    assert depth(4) == pytest.approx(2 * depth(1))
    assert np.isnan(depth(1, -flux))
    # The entrainment of 0.2 of the flux: a / (1 - 2 a) = 0.2 (E.10), and the
    # layer deepens as the square root of 2 / (1 - 2 a).
    a = 0.2 / 1.4
    exact = np.sqrt(2 / (1 - 2 * a) * flux * 86400 / n2)
    assert depth(1) == pytest.approx(exact)


def test_the_diffusivities_of_the_deep_sea() -> None:
    osborn = value(
        "osborn1980_diffusivity",
        "m**2/s",
        Gamma=Q_(0.2, ""),
        epsilon=Q_(1e-9, "W/kg"),
        N__2=Q_(2e-5, "1/s**2"),
    )
    assert osborn == pytest.approx(1e-5)
    # CVMix (2012), caption of figure 3.1: 0.3e-4 and 0.1e-4 at the surface.
    for where, surface, middle in (
        ("high_latitudes", 0.3e-4, 0.75e-4),
        ("low_latitudes", 0.1e-4, 0.65e-4),
    ):
        key = f"bryan_lewis1979_diffusivity_{where}"
        assert value(key, "m**2/s", z=Q_(0.0, "m")) == pytest.approx(surface, abs=1e-6)
        assert value(key, "m**2/s", z=Q_(2500.0, "m")) == pytest.approx(middle)
        # Figure 3.1: 1.2e-4 at 5000 m, for both.
        deep = value(key, "m**2/s", z=Q_(5000.0, "m"))
        assert deep == pytest.approx(1.2e-4, abs=2e-6)
        assert np.isnan(value(key, "m**2/s", z=Q_(-4000.0, "m")))


def test_the_breaking_waves_add_to_the_dissipation() -> None:
    friction, height = Q_(0.01, "m/s"), Q_(2.0, "m")

    def both(z: float) -> tuple[float, float]:
        depth = Q_(z, "m")
        wall = value("wall_layer_dissipation", "W/kg", u_s=friction, z=depth)
        breaking = value(
            "burgers1996_breaking_wave_dissipation",
            "W/kg",
            u_s=friction,
            H_ws=height,
            z=depth,
        )
        return float(wall), float(breaking)

    wall, breaking = both(10.0)
    assert wall == pytest.approx(2.5e-7)
    # Page 1: a factor 15 H_ws / z.
    assert breaking / wall == pytest.approx(3)
    # Both relations of the source agree for F = 15 / (0.3 kappa) u*^3, that
    # is 125 u*^3, near the 150 u*^3 it uses (p. 2).
    terray = value(
        "terray1996_breaking_wave_dissipation",
        "W/kg",
        F=Q_(1025 * 150 * 0.01**3, "W/m**2"),
        rho=Q_(1025.0, "kg/m**3"),
        H_ws=height,
        z=Q_(10.0, "m"),
    )
    assert terray / breaking == pytest.approx(1.2)
    assert np.isnan(both(0.0)[0])


def test_the_kinds_of_the_profiles_are_kept_apart() -> None:
    def kind_of(key: str, name: str) -> str:
        return next(q.kind for q in F[key].inputs if q.identifier == name)

    ray = "sound_ray_radius_of_curvature"
    assert feeds(F["munk_sound_speed_gradient"].output.kind, kind_of(ray, "g"))
    eos80 = F["chen_millero1977_speed_of_sound"].output.kind
    assert feeds(eos80, kind_of(ray, "c_0"))
    flow = "CriticalFlowDepth"
    assert not feeds(F["munk_critical_depth"].output.kind, flow)
    dissipation = F["wall_layer_dissipation"].output.kind
    assert feeds(dissipation, kind_of("osborn1980_diffusivity", "epsilon"))
    assert not feeds(dissipation, kind_of("vanroekel2018_convective_deepening", "B_0"))
    stratification = F["teos10_square_of_buoyancy_frequency"].output.kind
    assert feeds(stratification, kind_of("osborn1980_diffusivity", "N__2"))


@pytest.mark.parametrize(
    "word",
    ["SOFAR", "abyssal recipes", "wave breaking", "surface duct", "critical depth"],
)
def test_the_profiles_are_found(word: str) -> None:
    found = [F[f.key].family for f in CATALOG.search(word).formulations]
    assert "ocean-profiles" in found


# --- Convection -------------------------------------------------------


def buoyancy_flux(longwave: float, shortwave: float) -> float:
    flux = value(
        "thermal_buoyancy_flux_of_sea",
        "W/kg",
        Q_H=Q_(-20.0, "W/m^2"),
        Q_E=Q_(-120.0, "W/m^2"),
        L_net=Q_(longwave, "W/m^2"),
        S_net=Q_(shortwave, "W/m^2"),
        f_d=Q_(0.7, ""),
        alpha_w=Q_(2e-4, "1/K"),
        rho_w=Q_(1025.0, "kg/m^3"),
        c_w=Q_(4190.0, "J/(kg*K)"),
        g=Q_(9.8, "m/s^2"),
    )
    return float(flux)


def test_the_sea_loses_buoyancy_at_night_and_gains_some_by_day() -> None:
    # By hand: 9.8 x 2e-4 x 200 / (1025 x 4190).
    assert buoyancy_flux(-60.0, 0.0) == pytest.approx(9.127e-8, rel=1e-3)
    assert buoyancy_flux(-60.0, 800.0) < 0


def test_the_buoyancy_flux_of_published_simulations() -> None:
    # Wagner et al., arXiv:2306.13204, table 1: 1000 W/m2 and 4.8e-7 m2/s3.
    flux = value(
        "thermal_buoyancy_flux_of_sea",
        "m^2/s^3",
        Q_H=Q_(-1000.0, "W/m^2"),
        Q_E=Q_(0.0, "W/m^2"),
        L_net=Q_(0.0, "W/m^2"),
        S_net=Q_(0.0, "W/m^2"),
        f_d=Q_(0.0, ""),
        alpha_w=Q_(2e-4, "1/K"),
        rho_w=Q_(1024.0, "kg/m^3"),
        c_w=Q_(3991.0, "J/(kg*K)"),
        g=Q_(9.81, "m/s^2"),
    )
    assert flux == pytest.approx(4.8e-7, rel=2e-3)


def test_the_convection_in_the_sea() -> None:
    def obukhov(loss: float) -> float:
        speed, flux = Q_(0.01, "m/s"), Q_(loss, "W/kg")
        return float(value("obukhov_length_in_sea", "m", u_sw=speed, B_0=flux))

    assert obukhov(1e-7) == pytest.approx(-25.0)
    assert obukhov(-1e-7) == pytest.approx(25.0)
    speed = "convective_velocity_scale_in_sea"
    depth = Q_(100.0, "m")
    found = value(speed, "m/s", h=depth, B_0=Q_(1e-7, "W/kg"))
    assert found == pytest.approx(1e-5 ** (1 / 3))
    assert np.isnan(value(speed, "m/s", h=depth, B_0=Q_(-1e-7, "W/kg")))


def test_the_convective_velocity_of_the_sea_feeds_no_formula_of_the_air() -> None:
    from nomogram.comparison import feeds

    assert not feeds("ConvectiveVelocityScaleInSea", "ConvectiveVelocityScale")
    assert not feeds("ConvectiveVelocityScale", "ConvectiveVelocityScaleInSea")
