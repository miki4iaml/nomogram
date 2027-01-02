# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Speed, rays, ducts and losses of the sound in the sea."""

import math
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations


def value(key: str, to: str, **inputs: Any) -> Any:
    return F[key].evaluate(**inputs).to(to).magnitude


def db(number: float) -> Any:
    return Q_(number, "dB")


def db_per_km(number: float) -> Any:
    return Q_(number, "dB/km")


def of_water(t: float, s: float) -> dict[str, Any]:
    return {"T": Q_(t, "degC"), "S": Q_(s, "permille")}


def test_the_simple_speeds_follow_chen_and_millero() -> None:
    # At the surface, where the depth and the pressure agree.
    for t, s in ((5, 35), (15, 35), (25, 35), (15, 38)):
        # The Practical Salinity as the source writes it.
        reference = value(
            "chen_millero1977_speed_of_sound",
            "m/s",
            scale="ignore",
            S=Q_(float(s), ""),
            t=Q_(float(t), "degC"),
            p=Q_(0.0, "bar"),
        )
        coppens = value(
            "coppens1981_speed_of_sound",
            "m/s",
            Z=Q_(0.0, "km"),
            phi=Q_(45.0, "deg"),
            **of_water(t, s),
        )
        medwin = value(
            "medwin1975_speed_of_sound", "m/s", z=Q_(0.0, "m"), **of_water(t, s)
        )
        assert coppens == pytest.approx(reference, abs=0.3)
        assert medwin == pytest.approx(reference, abs=0.5)


def test_the_depth_term_of_medwin() -> None:
    def speed(z: float) -> float:
        inputs = of_water(10, 35)
        return float(value("medwin1975_speed_of_sound", "m/s", z=Q_(z, "m"), **inputs))

    assert speed(1000.0) - speed(0.0) == pytest.approx(16.0)
    assert speed(1000.0) == pytest.approx(1449.2 + 46 - 5.5 + 0.29 + 16)


def test_the_latitude_changes_the_depth_of_coppens() -> None:
    def speed(phi: float) -> float:
        return float(
            value(
                "coppens1981_speed_of_sound",
                "m/s",
                Z=Q_(4.0, "km"),
                phi=Q_(phi, "deg"),
                **of_water(2, 35),
            )
        )

    surface = 1449.05 + 2 * (4.57 - 2 * (0.0521 - 0.00023 * 2))
    assert speed(45) == pytest.approx(surface + 16.3 * 4 + 0.18 * 16)
    assert speed(0) < speed(45) < speed(90)
    assert speed(90) - speed(0) == pytest.approx(0.37, abs=0.01)


def test_the_duct_traps_its_first_mode_at_the_cutoff() -> None:
    # N = 1 at the cutoff that Urick gives from the thickness alone.
    thickness, speed, gradient = Q_(50.0, "m"), Q_(1500.0, "m/s"), Q_(0.016, "1/s")
    wavelength = value(
        "urick1979_surface_duct_longest_wavelength",
        "m",
        H=thickness,
    )
    modes = value(
        "marsh_schulkin1962_trapped_modes",
        "",
        f=Q_(1500.0 / wavelength, "Hz"),
        c_0=speed,
        Z_1=thickness,
        gamma_0=gradient,
    )
    assert modes == pytest.approx(1.0, abs=0.1)


def test_a_duct_of_uniform_temperature_by_urick_and_coppens() -> None:
    # Coppens et al. (1979), p. 39: 25, 50, 75 and 100 m.
    radius = value(
        "sound_ray_radius_of_curvature",
        "m",
        c_0=Q_(1500.0, "m/s"),
        g=Q_(0.017, "1/s"),
        theta_0=Q_(0.0, "deg"),
    )
    assert radius < 0
    skip = value(
        "surface_duct_skip_distance",
        "m",
        R=Q_(radius, "m"),
        H=Q_(np.array([25.0, 50.0, 75.0, 100.0]), "m"),
    )
    assert skip == pytest.approx(np.array([4200, 5940, 7270, 8400]), rel=0.002)
    # The transition range, from the limiting ray then directly.
    thickness, source = Q_(100.0, "m"), Q_(20.0, "m")
    angle = value(
        "sound_duct_limiting_ray_angle",
        "rad",
        H=thickness,
        d_s=source,
        R=Q_(radius, "m"),
    )
    by_angle = value(
        "sound_duct_transition_range", "m", H=thickness, theta=Q_(angle, "rad")
    )
    direct = value("coppens1979_transition_range", "m", D=thickness, z_s=source)
    assert by_angle == pytest.approx(direct, rel=0.005)


@pytest.mark.parametrize(
    ("source", "thickness", "printed"),
    [
        (20, [25, 50, 75, 100], [1170, 960, 1060, 1170]),
        (40, [50, 75, 100], [1660, 1330, 1360]),
        (80, [100], [2350]),
        (20, [40], [940]),
    ],
)
def test_the_transition_ranges_of_coppens(
    source: float, thickness: list[float], printed: list[float]
) -> None:
    computed = value(
        "coppens1979_transition_range",
        "m",
        D=Q_(np.array(thickness, dtype=float), "m"),
        z_s=Q_(float(source), "m"),
    )
    assert computed == pytest.approx(np.array(printed), abs=6)


def test_the_bottom_of_colossus() -> None:
    # Colossus Revisited, pp. 20 to 24. It prints 1191 m at 9.45 degrees, where
    # its formula gives 1202 m.
    def critical(sediment: float) -> float:
        return float(
            value(
                "seabed_critical_grazing_angle",
                "deg",
                c_1=Q_(1528.0, "m/s"),
                c_2=Q_(sediment, "m/s"),
            )
        )

    assert critical(1749) == pytest.approx(29.12, abs=0.01)
    assert critical(1549) == pytest.approx(9.45, abs=0.02)
    depth = Q_(100.0, "m")
    for angle, distance in ((29.12, 359), (9.45, 1191)):
        cycle = value(
            "seabed_critical_cycle_distance", "m", D=depth, theta_c=Q_(angle, "deg")
        )
        assert cycle == pytest.approx(distance, rel=0.01)
    skip = value(
        "colossus1985_bottom_skip_distance",
        "km",
        D=depth,
        c_m=Q_(1500.0, "m/s"),
        g=Q_(-0.2, "1/s"),
    )
    assert skip == pytest.approx(2.45, abs=0.005)
    assert np.isnan(critical(1500))


def test_the_path_through_layers_is_an_arc() -> None:
    # Two halves of a layer of constant gradient make the whole; the ray that
    # leaves horizontally is that of the skip distance, for small angles.
    c, g = 1500.0, 0.017

    def cross(angle: float, first: float, second: float) -> tuple[float, float]:
        speeds = {"c_1": Q_(first, "m/s"), "c_2": Q_(second, "m/s")}
        x = value(
            "sound_ray_distance_in_layer",
            "m",
            theta_1=Q_(90 - angle, "deg"),
            g=Q_(g, "1/s"),
            **speeds,
        )
        out = value("snell_sound_ray_angle", "deg", theta_1=Q_(angle, "deg"), **speeds)
        return float(x), float(out)

    whole, end = cross(5.0, c, c + g * 200)
    upper, middle = cross(5.0, c, c + g * 100)
    lower, again = cross(middle, c + g * 100, c + g * 200)
    assert upper + lower == pytest.approx(whole, rel=1e-9)
    assert again == pytest.approx(end, rel=1e-9)
    # Exact arc: radius c / (g cos(theta)).
    radius = c / (g * math.cos(math.radians(5.0)))
    chord = radius * (math.sin(math.radians(5.0)) - math.sin(math.radians(end)))
    assert whole == pytest.approx(chord, rel=1e-9)
    assert np.isnan(cross(1.0, c, c + g * 200)[0])


def test_the_example_of_lacombe() -> None:
    # H. Lacombe, "Le reperage radio-acoustique et la propagation du son dans
    # la mer", pp. 378 and 379: off Tunisia, a source at 10 m, a bottom at
    # 350 m. He prints 3 degrees, about 2500 m and 2900 m. The gradient below
    # 150 m is not given: 0.016 s-1, that of the pressure, is assumed.
    depths = np.array([10.0, 50.0, 150.0, 350.0])
    speeds = np.array([1528.6, 1513.4, 1507.6, 1507.6 + 0.016 * 200])

    def angle(start: float, first: float, second: Any) -> Any:
        return value(
            "snell_sound_ray_angle",
            "deg",
            theta_1=Q_(start, "deg"),
            c_1=Q_(first, "m/s"),
            c_2=Q_(second, "m/s"),
        )

    def reach(z: Any, c: Any, grazing: Any) -> float:
        layers = value(
            "sound_ray_distance_in_layer",
            "m",
            theta_1=Q_(90 - grazing, "deg"),
            c_1=Q_(c[:-1], "m/s"),
            c_2=Q_(c[1:], "m/s"),
            g=Q_(np.diff(c) / np.diff(z), "1/s"),
        )
        return float(layers.sum())

    # The ray that goes up, grazes the surface, at 1530.8 m/s, and comes down.
    grazing = float(angle(0.0, 1530.8, 1528.6))
    assert grazing == pytest.approx(3.07, abs=0.005)
    level = reach(depths, speeds, angle(0.0, 1528.6, speeds[:-1]))
    assert level == pytest.approx(2456, abs=2)
    assert level == pytest.approx(2500, rel=0.03)
    down = reach(depths, speeds, angle(0.0, 1530.8, speeds[:-1]))
    up = reach(np.array([0.0, 10.0]), np.array([1530.8, 1528.6]), np.array([0.0]))
    assert down + 2 * up == pytest.approx(2924, abs=2)
    assert down + 2 * up == pytest.approx(2900, rel=0.02)


def test_the_gradient_and_the_depth_excess() -> None:
    gradient = value(
        "sound_speed_gradient_between_levels",
        "1/s",
        c_1=Q_(1528.6, "m/s"),
        c_2=Q_(1513.4, "m/s"),
        z_1=Q_(10.0, "m"),
        z_2=Q_(50.0, "m"),
    )
    assert gradient == pytest.approx(-0.38)
    excess = value(
        "sound_channel_depth_excess", "m", D=Q_(3000.0, "m"), z_c=Q_(3600.0, "m")
    )
    assert excess == -600


def test_the_convergence_zone_is_two_arcs() -> None:
    # A profile of two straight lines: the exact distance of the ray that is
    # horizontal at both ends, where the speed is c_0.
    c_0, c_e, upper, lower = 1530.0, 1500.0, 800.0, 2000.0
    exact = sum(
        2 * math.sqrt(c_0**2 - c_e**2) * height / (c_0 - c_e)
        for height in (upper, lower)
    )
    zone = value(
        "coppens1979_convergence_zone_range",
        "m",
        Z=Q_(upper + lower, "m"),
        c_0=Q_(c_0, "m/s"),
        c_e=Q_(c_e, "m/s"),
    )
    assert zone == pytest.approx(exact, rel=0.02)


def test_the_example_of_coppens() -> None:
    # Page 39: 40 m, a source at 20 m, 2 kHz and sea state 3.
    def loss(r: float) -> float:
        return float(
            value(
                "coppens1979_surface_duct_transmission_loss",
                "dB",
                r=Q_(r, "m"),
                r_t=Q_(940.0, "m"),
                r_s=Q_(5300.0, "m"),
                a=db_per_km(0.15),
                b=db(4.4),
            )
        )

    bounce = value(
        "schulkin1968_loss_per_bounce", "dB", n=Q_(3.0, ""), f=Q_(2.0, "kHz")
    )
    assert bounce == pytest.approx(4.4, abs=0.05)
    for r in (2000.0, 10000.0, 30000.0):
        assert loss(r) == pytest.approx(10 * math.log10(r) + 9.8e-4 * r + 30, abs=0.4)
    assert loss(500.0) == pytest.approx(20 * math.log10(500) + 0.075)
    zone = value(
        "coppens1979_convergence_zone_transmission_loss",
        "dB",
        r_CZ=Q_(50.0, "km"),
        a=db_per_km(0.01),
        G=db(10.0),
    )
    assert zone == pytest.approx(20 * math.log10(50000) + 0.5 - 10)


def test_the_absorptions_agree_in_their_common_range() -> None:
    water = {**of_water(4, 35), "pH": Q_(8.0, "")}
    for f in (1.0, 3.0, 10.0, 30.0):
        frequency = Q_(f, "kHz")
        ainslie = value(
            "ainslie_mccolm1998_sound_absorption",
            "dB/km",
            f=frequency,
            z=Q_(0.0, "km"),
            **water,
        )
        mellen = value(
            "mellen1987_sound_absorption",
            "dB/km",
            f=frequency,
            D=Q_(0.0, "km"),
            **water,
        )
        thorp = value("thorp_sound_absorption", "dB/km", f=frequency)
        assert mellen == pytest.approx(ainslie, rel=0.25)
        assert thorp == pytest.approx(ainslie, rel=0.25)


def relaxation(f: float, f_r: float) -> float:
    return f * f * f_r / (f * f + f_r * f_r)


def test_each_term_of_the_absorptions() -> None:
    # Away from the reference values, 10 degC, 30 permille, 2 km and pH 7.7,
    # the terms computed apart from the coefficients of the two sources.
    f, t, s, z, ph = 20.0, 10.0, 30.0, 2.0, 7.7
    inputs = {
        "f": Q_(f, "kHz"),
        "T": Q_(t, "degC"),
        "S": Q_(s, "permille"),
        "pH": Q_(ph, ""),
    }
    sulphate = 0.5 * 10 ** (-0.1) * relaxation(f, 73.39)
    boric = 0.1 * 0.50119 * relaxation(f, 1.25056)
    carbonate = 0.03 * 0.50119 * relaxation(f, 9.69497)
    mellen = value("mellen1987_sound_absorption", "dB/km", D=Q_(z, "km"), **inputs)
    assert mellen == pytest.approx(30 / 35 * (sulphate + boric + carbonate), rel=1e-4)
    boric = 0.106 * 0.58525 * relaxation(f, 1.06083)
    sulphate = 0.52 * 1.232558 * 0.857143 * 0.716531 * relaxation(f, 75.6337)
    water = 0.00049 * 400 * 0.613842
    ainslie = value(
        "ainslie_mccolm1998_sound_absorption", "dB/km", z=Q_(z, "km"), **inputs
    )
    assert ainslie == pytest.approx(boric + sulphate + water, rel=1e-4)


def test_a_less_alkaline_sea_absorbs_less_low_frequencies() -> None:
    def absorption(ph: float) -> float:
        return float(
            value(
                "ainslie_mccolm1998_sound_absorption",
                "dB/km",
                f=Q_(0.5, "kHz"),
                z=Q_(0.0, "km"),
                pH=Q_(ph, ""),
                **of_water(10, 35),
            )
        )

    assert absorption(7.7) < 0.7 * absorption(8.0)


def test_the_losses_of_the_waves() -> None:
    # With h = 0.4 n^2, the two forms of Schulkin are one.
    frequency = Q_(4.0, "kHz")
    by_state = value("schulkin1968_loss_per_bounce", "dB", n=Q_(3.0, ""), f=frequency)
    by_height = value(
        "schulkin1968_loss_per_bounce_wave_height",
        "dB",
        h=Q_(0.4 * 9, "ft"),
        f=frequency,
    )
    assert by_height == pytest.approx(by_state, rel=0.005)
    # Coppens et al. (1979), p. 37: fair agreement from 3 to 5 kHz.
    for f in (3.0, 4.0, 5.0):
        inputs = {"n": Q_(3.0, ""), "f": Q_(f, "kHz")}
        baker = value("baker1975_loss_per_bounce", "dB", **inputs)
        schulkin = value("schulkin1968_loss_per_bounce", "dB", **inputs)
        assert baker == pytest.approx(schulkin, rel=0.25)
    assert baker == pytest.approx(0.63 * 2.744 * 5)


def test_the_radio_wavelengths_of_purves() -> None:
    # Table 1: 16, 80, 400 and 2000 ft for 1, 10, 100 and 1000 cm.
    computed = value(
        "purves1974_longest_trapped_wavelength",
        "cm",
        d=Q_(np.array([16.0, 80.0, 400.0, 2000.0]), "ft"),
    )
    assert computed == pytest.approx(np.array([1.0, 10.0, 100.0, 1000.0]), rel=0.26)


@pytest.mark.parametrize(
    "text", ["limiting ray", "convergence zone", "transmission loss", "boric acid"]
)
def test_the_trade_terms_are_found(text: str) -> None:
    found = {F[f.key].family for f in CATALOG.search(text).formulations}
    assert "ocean-acoustics" in found
