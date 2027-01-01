# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Vertical grids, horizontal mixing and limits of the ocean models."""

from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations


def value(key: str, to: str, **inputs: Any) -> Any:
    return F[key].evaluate(**inputs).to(to).magnitude


def test_the_grid_orca2_is_the_table_of_nemo() -> None:
    # Table F.1, page 296: the tops of the cells, then their centres.
    tops = {1: 0, 10: 90.35, 15: 150.03, 20: 429.72, 25: 2057.13, 31: 5000.00}
    centres = {1: 5.00, 10: 95.49, 20: 511.53, 25: 2289.77, 30: 4749.91}
    key = "nemo_orca2_level_height"
    for table, half in ((tops, 0.0), (centres, 0.5)):
        k = Q_(np.array(list(table), dtype=float) + half, "")
        expected = -np.array(list(table.values()))
        assert value(key, "m", k=k) == pytest.approx(expected, abs=0.02)
    for outside in (0.0, 31.5):
        assert np.isnan(value(key, "m", k=Q_(outside, "")))


def test_the_rescaled_height_goes_from_the_bottom_to_the_surface() -> None:
    def rescaled(z: float, eta: float) -> float:
        inputs = {"z": Q_(z, "m"), "eta": Q_(eta, "m"), "h": Q_(50.0, "m")}
        return float(value("rescaled_height_in_sea", "m", **inputs))

    for eta in (-2.0, 0.0, 3.0):
        assert rescaled(eta, eta) == pytest.approx(0)
        assert rescaled(-50.0, eta) == pytest.approx(-50)
    assert rescaled(-20.0, 0.0) == pytest.approx(-20)
    assert np.isnan(rescaled(4.0, 3.0))


@pytest.mark.parametrize(
    "key", ["roms_original_height_of_level", "roms_height_of_level"]
)
def test_the_levels_of_roms_follow_the_surface_and_the_bottom(key: str) -> None:
    def height(sigma: float, stretching: float, **changes: float) -> float:
        lengths = {"h": 400.0, "h_c": 20.0, "eta": 1.5, **changes}
        z = value(
            key,
            "m",
            sigma=Q_(sigma, ""),
            C=Q_(stretching, ""),
            **{name: Q_(length, "m") for name, length in lengths.items()},
        )
        return float(z)

    assert height(0.0, 0.0) == pytest.approx(1.5)
    assert height(-1.0, -1.0) == pytest.approx(-400)
    # Computed apart from the package.
    expected = {
        "roms_original_height_of_level": -161.1075,
        "roms_height_of_level": -161.0119,
    }
    assert height(-0.5, -0.4) == pytest.approx(expected[key], abs=1e-4)
    # Without stretching, C = sigma: levels evenly spaced.
    assert height(-0.25, -0.25) == pytest.approx(1.5 - 401.5 / 4)


def test_only_the_original_form_needs_a_small_thickness() -> None:
    inputs = {
        "sigma": Q_(-0.5, ""),
        "C": Q_(-0.1, ""),
        "h": Q_(10.0, "m"),
        "h_c": Q_(250.0, "m"),
        "eta": Q_(0.0, "m"),
    }
    assert np.isnan(value("roms_original_height_of_level", "m", **inputs))
    # Much less deep than h_c: close to evenly spaced, -5 m.
    present = value("roms_height_of_level", "m", **inputs)
    assert present == pytest.approx(10 * (250 * -0.5 + 10 * -0.1) / 260)
    assert present == pytest.approx(-5, abs=0.2)


def stretching(author: str, sigma: Any, first: float, second: float) -> Any:
    names = {
        "song_haidvogel1994": ("theta", "b"),
        "shchepetkin2010": ("theta_s", "theta_b"),
    }[author]
    parameters = dict(zip(names, (Q_(first, ""), Q_(second, "")), strict=True))
    key = f"{author}_stretching"
    return value(key, "", sigma=Q_(sigma, ""), **parameters)


@pytest.mark.parametrize(
    ("author", "first", "second"),
    [("song_haidvogel1994", 6.0, 0.8), ("shchepetkin2010", 7.0, 2.0)],
)
def test_the_stretchings_are_monotonic(
    author: str, first: float, second: float
) -> None:
    sigma = np.linspace(-1, 0, 21)
    c = stretching(author, sigma, first, second)
    assert (c[0], c[-1]) == pytest.approx((-1, 0), abs=1e-12)
    assert np.all(np.diff(c) > 0)
    # Finer near the surface than an even spacing, and nearer the bottom than
    # with almost no stretching to it.
    assert c[-1] - c[-2] < 0.05
    surface = stretching(author, sigma, first, 1e-6)
    assert c[1] - c[0] < (surface[1] - surface[0]) / 2
    assert np.isnan(stretching(author, -0.5, 0.0, second))


def test_the_stretchings_by_hand() -> None:
    # The surface alone: sinh(-3) / sinh(6).
    surface = np.sinh(-3) / np.sinh(6)
    assert stretching("song_haidvogel1994", -0.5, 6.0, 0.0) == pytest.approx(surface)
    mixed = stretching("song_haidvogel1994", -0.3, 6.0, 0.8)
    assert mixed == pytest.approx(-0.0677981, abs=1e-7)
    first = (1 - np.cosh(3.5)) / (np.cosh(7) - 1)
    both = np.expm1(2 * first) / (1 - np.exp(-2))
    assert stretching("shchepetkin2010", -0.5, 7.0, 2.0) == pytest.approx(both)


def test_a_solid_rotation_does_not_deform() -> None:
    def rate(dudx: float, dvdy: float, dudy: float, dvdx: float) -> float:
        gradients = {"dudx": dudx, "dvdy": dvdy, "dudy": dudy, "dvdx": dvdx}
        inputs = {name: Q_(g, "1/s") for name, g in gradients.items()}
        return float(value("horizontal_deformation_rate", "1/s", **inputs))

    assert rate(0.0, 0.0, -1e-5, 1e-5) == 0
    # Nor does a uniform divergence; a shear is its own rate.
    assert rate(1e-5, 1e-5, 0.0, 0.0) == 0
    assert rate(0.0, 0.0, 1e-5, 0.0) == pytest.approx(1e-5)
    assert rate(1e-5, -1e-5, 0.0, 0.0) == pytest.approx(2e-5)


def test_the_viscosity_of_smagorinsky_grows_as_the_area_of_the_cells() -> None:
    def viscosity(dx: float, dy: float) -> float:
        inputs = {"dx": Q_(dx, "km"), "dy": Q_(dy, "km")}
        nu = value(
            "smagorinsky1963_horizontal_viscosity",
            "m^2/s",
            c_s=Q_(3.5, ""),
            D=Q_(1e-5, "1/s"),
            **inputs,
        )
        return float(nu)

    # Square cells: a length dx / (2 pi).
    assert viscosity(10, 10) == pytest.approx((3.5 * 1e4 / (2 * np.pi)) ** 2 * 1e-5)
    assert viscosity(20, 20) == pytest.approx(4 * viscosity(10, 10))
    assert viscosity(10, 20) == pytest.approx(viscosity(20, 10))
    assert np.isnan(viscosity(0, 10))


def test_the_limits_of_stability() -> None:
    def courant(u: float) -> float:
        inputs = {"u": Q_(u, "m/s"), "dt": Q_(1, "hour"), "dx": Q_(7.2, "km")}
        return float(value("courant_number", "", **inputs))

    assert courant(1.0) == pytest.approx(0.5)
    assert courant(-1.0) == courant(1.0)

    # 5000 m deep and cells of 10 km: 222 m/s, hence 28 s.
    step = value(
        "croco_longest_barotropic_time_step",
        "s",
        g=Q_(9.81, "m/s^2"),
        h=Q_(5000.0, "m"),
        dx=Q_(10.0, "km"),
        dy=Q_(10.0, "km"),
    )
    speed = np.sqrt(9.81 * 5000)
    assert step == pytest.approx(0.89 * 1e4 / (speed * np.sqrt(2)))
    assert step == pytest.approx(28.4, abs=0.1)

    mixing = value(
        "leapfrog_largest_stable_mixing", "m^2/s", dx=Q_(10.0, "km"), dt=Q_(1000, "s")
    )
    assert mixing == pytest.approx(12500)


def test_the_linear_friction_is_the_quadratic_one_at_its_speed() -> None:
    water = {"rho": Q_(1026.0, "kg/m^3"), "U": Q_(0.4, "m/s")}
    linear = value("linear_bottom_stress", "Pa", r=Q_(4e-4, "m/s"), **water)
    quadratic = value(
        "quadratic_bottom_stress",
        "Pa",
        C_D=Q_(1e-3, ""),
        e_b=Q_(0.0, "m^2/s^2"),
        **water,
    )
    assert linear == pytest.approx(quadratic)
    for other in ("BottomDragCoefficient", "Speed", "Velocity"):
        assert not feeds("LinearBottomFrictionCoefficient", other)


@pytest.mark.parametrize("word", ["ROMS", "CFL", "Smagorinsky", "vertical grid"])
def test_the_grids_are_found(word: str) -> None:
    found = {f.family for f in CATALOG.search(word).formulations}
    assert "ocean-numerics" in found
