# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Geostrophic currents, heat content, steric height, radius of deformation."""

from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
G = Q_(9.81, "m/s**2")


def value(key: str, unit: str, **inputs: Any) -> Any:
    return F[key].evaluate(**inputs).to(unit).magnitude


def coriolis(latitude: float) -> Any:
    return F["coriolis_parameter"].evaluate(phi=Q_(latitude, "deg"))


def radius(key: str, latitude: float, speed: float = 2.7) -> float:
    return float(value(key, "km", c=Q_(speed, "m/s"), phi=Q_(latitude, "deg")))


def test_the_coriolis_parameter_changes_sign_at_the_equator() -> None:
    assert coriolis(90).magnitude == pytest.approx(1.4584e-4)
    assert coriolis(0).magnitude == 0
    assert coriolis(-30).magnitude == pytest.approx(-7.292e-5)


def test_the_surface_current_turns_around_a_high_sea() -> None:
    # North of a hump of the sea the surface falls northward: the current goes
    # east in the northern hemisphere, clockwise, and west in the southern.
    eastward = "stewart2008_surface_geostrophic_eastward_current"
    northward = "stewart2008_surface_geostrophic_northward_current"
    north = value(eastward, "m/s", s_y=Q_(-1e-5, ""), f=coriolis(45), g=G)
    south = value(eastward, "m/s", s_y=Q_(-1e-5, ""), f=coriolis(-45), g=G)
    west = value(northward, "m/s", s_x=Q_(1e-5, ""), f=coriolis(45), g=G)
    # Figure 10.2: 1 m over 100 km is a strong current, about 1 m/s.
    assert north == pytest.approx(0.951, abs=1e-3)
    assert south == pytest.approx(-north)
    assert west == pytest.approx(north)


# Stewart (2008), tables 10.2 and 10.3: geopotential anomaly of each layer,
# in m2/s2, from the surface to 2000 dbar, on both sides of the Gulf Stream.
STATION_61 = (
    "0.046 0.396 0.423 0.424 0.752 0.755 0.644 0.574 0.522 0.948 0.894 0.871 "
    "1.704 1.668 1.588 1.432 1.242 1.045 0.808 0.619 0.546 0.517 0.504 0.497 "
    "1.232 1.221"
)
STATION_64 = (
    "0.051 0.461 0.513 0.466 0.645 0.464 0.340 0.302 0.280 0.501 0.437 0.397 "
    "0.667 0.527 0.468 0.447 0.437 0.432 0.431 0.431 0.431 0.433 0.434 0.433 "
    "1.080 1.075"
)


@pytest.mark.parametrize(
    ("first", "velocity"), [(0, 0.95), (12, 0.71), (14, 0.48), (19, 0.08)]
)
def test_the_gulf_stream_between_two_stations(first: int, velocity: float) -> None:
    # Table 10.4, relative to 2000 dbar. Seen towards the east, station 64,
    # in the north, is on the left: A.
    south, north = (
        sum(float(x) for x in layers.split()[first:])
        for layers in (STATION_61, STATION_64)
    )
    assert value(
        "stewart2008_relative_geostrophic_velocity",
        "m/s",
        dPhi_A=Q_(north, "m**2/s**2"),
        dPhi_B=Q_(south, "m**2/s**2"),
        f=Q_(0.88104e-4, "1/s"),
        L=Q_(110935, "m"),
    ) == pytest.approx(velocity, abs=0.006)


def test_the_thermal_wind_agrees_with_the_slope_of_the_surface() -> None:
    # Denser water in the north, over 1000 m, and no current below: the same
    # current as the slope of the sea that cancels the pressure at the bottom.
    rho, drho, distance, depth = 1027.0, 1.0, 100e3, 1000.0
    f = coriolis(38)
    common = {
        "rho": Q_(rho, "kg/m**3"),
        "f": f,
        "g": G,
    }
    light, dense = Q_(rho, "kg/m**3"), Q_(rho + drho, "kg/m**3")
    eastward = "teos10_thermal_wind_eastward"
    apart = Q_(distance, "m")
    shear = value(eastward, "1/s", dy=apart, rho_n=dense, rho_s=light, **common)
    # Lighter water in the north reverses it.
    assert value(
        eastward, "1/s", dy=apart, rho_n=light, rho_s=dense, **common
    ) == pytest.approx(-shear)
    surface = value(
        "stewart2008_surface_geostrophic_eastward_current",
        "m/s",
        s_y=Q_(-drho * depth / rho / distance, ""),
        f=f,
        g=G,
    )
    assert shear > 0
    assert shear * depth == pytest.approx(surface)
    assert value(
        "teos10_thermal_wind_northward",
        "1/s",
        dx=apart,
        rho_e=dense,
        rho_w=light,
        **common,
    ) == pytest.approx(-shear)


def test_the_ekman_layer_of_the_source() -> None:
    wind = Q_(10.0, "m/s")
    depth = "ekman1905_layer_depth_from_wind"
    # Table 9.3, rounded to 5 or 10 m.
    for speed, latitude, stated in (
        (5, 15, 75),
        (10, 15, 150),
        (20, 15, 300),
        (5, 45, 45),
        (10, 45, 90),
        (20, 45, 180),
    ):
        assert value(
            depth, "m", U_10=Q_(speed, "m/s"), phi=Q_(latitude, "deg")
        ) == pytest.approx(stated, rel=0.02)
    # The speed at the surface at 15 degrees, 2.5 % of the wind, and the same
    # one in the southern hemisphere.
    surface = "ekman1905_surface_speed_from_wind"
    assert value(surface, "m/s", U_10=wind, phi=Q_(15, "deg")) == pytest.approx(
        0.25, abs=3e-3
    )
    assert value(surface, "m/s", U_10=wind, phi=Q_(-45, "deg")) == pytest.approx(
        value(surface, "m/s", U_10=wind, phi=Q_(45, "deg"))
    )
    # The constant 7.6 from the other equations and the values of page 139.
    f, stress, rho = coriolis(45), 1.25 * 2.6e-3 * 100, Q_(1027.0, "kg/m**3")
    speed = value(surface, "m/s", U_10=wind, phi=Q_(45, "deg"))
    viscosity = (stress / 1027 / speed) ** 2 / f.magnitude
    assert value(
        "stewart2008_ekman_surface_speed",
        "m/s",
        tau=Q_(stress, "Pa"),
        rho=rho,
        f=f,
        A_z=Q_(viscosity, "m**2/s"),
    ) == pytest.approx(speed)
    assert value(
        "stewart2008_ekman_layer_depth", "m", A_z=Q_(viscosity, "m**2/s"), f=f
    ) == pytest.approx(value(depth, "m", U_10=wind, phi=Q_(45, "deg")), rel=3e-3)


def test_the_drifting_buoys_give_half_of_the_speed() -> None:
    wind = {"U_10": Q_(10.0, "m/s"), "phi": Q_(30.0, "deg")}
    speed = value("ralph_niiler2000_surface_speed_from_wind", "m/s", **wind)
    assert speed == pytest.approx(0.0068 * 10 / np.sqrt(0.5))
    theory = value("ekman1905_surface_speed_from_wind", "m/s", **wind)
    assert speed / theory == pytest.approx(0.5, abs=0.04)
    depth = value("ralph_niiler2000_layer_depth_from_wind", "m", **wind)
    assert depth == pytest.approx(7.12 * 10 / np.sqrt(0.5))


def test_the_ekman_layer_lies_below_the_surface() -> None:
    domain = F["stewart2008_ekman_current_across_wind"].domains[0]
    assert set(domain.bounds) == {"D_E", "z"}


@pytest.mark.parametrize("latitude", [35.0, -35.0])
def test_the_ekman_spiral_carries_the_transport(latitude: float) -> None:
    f, rho = coriolis(latitude), Q_(1027.0, "kg/m**3")
    stress, viscosity = Q_(0.1, "Pa"), Q_(0.05, "m**2/s")
    speed = F["stewart2008_ekman_surface_speed"].evaluate(
        tau=stress, rho=rho, f=f, A_z=viscosity
    )
    layer = F["stewart2008_ekman_layer_depth"].evaluate(A_z=viscosity, f=f)
    depths = np.linspace(0, 6 * layer.magnitude, 20001)
    across, along = (
        value(
            f"stewart2008_ekman_current_{part}_wind",
            "m/s",
            V_0=speed,
            D_E=layer,
            z=Q_(depths, "m"),
        )
        for part in ("across", "along")
    )
    # 45 degrees from the wind at the surface, opposite at the depth D_E.
    assert across[0] == pytest.approx(along[0])
    opposite = value(
        "stewart2008_ekman_current_across_wind", "m/s", V_0=speed, D_E=layer, z=layer
    )
    assert opposite == pytest.approx(-np.exp(-np.pi) * across[0])
    transport = value("stewart2008_ekman_transport", "m**2/s", tau=stress, rho=rho, f=f)
    assert np.trapezoid(across, depths) == pytest.approx(transport, rel=1e-4)
    assert np.trapezoid(along, depths) == pytest.approx(0, abs=1e-4 * transport)


def test_the_heat_of_a_layer() -> None:
    layer = {"rho": Q_(1026.0, "kg/m**3"), "dz": Q_(700.0, "m")}
    conservative = "griffies2016_heat_content_from_conservative_temperature"
    warm, cool, freezing = (
        value(conservative, "J/m**2", Theta=Q_(t, "degC"), **layer)
        for t in (10.1, 10.0, 0.0)
    )
    assert cool == pytest.approx(3991.868 * 1026 * 700 * 10)
    assert freezing == 0
    # 0.1 degC over 700 m in ten years: 0.9 W/m2.
    assert (warm - cool) / (10 * 365.25 * 86400) == pytest.approx(0.91, abs=0.01)
    assert value(
        "griffies2016_heat_content_from_potential_temperature",
        "J/m**2",
        theta=Q_(10.0, "degC"),
        **layer,
    ) == pytest.approx(cool)


def test_a_lighter_ocean_stands_higher() -> None:
    change = value(
        "griffies2016_global_steric_sea_level_change",
        "mm",
        V_0=Q_(1.335e18, "m**3"),
        A=Q_(3.619e14, "m**2"),
        rho_n=Q_(1035.0 * (1 - 1e-5), "kg/m**3"),
        rho_0=Q_(1035.0, "kg/m**3"),
    )
    assert change == pytest.approx(1.335e18 / 3.619e14 * 1e-5 * 1000)


def test_the_speed_of_the_internal_waves() -> None:
    first, second = (
        value(
            "nurser_bacon2014_internal_wave_speed",
            "m/s",
            N__2=Q_(4e-6, "1/s**2"),
            H=Q_(4000.0, "m"),
            m=Q_(rank, ""),
        )
        for rank in (1, 2)
    )
    assert first == pytest.approx(2e-3 * 4000 / np.pi)
    assert second == pytest.approx(first / 2)


def test_the_radius_of_deformation_from_the_equator_to_the_pole() -> None:
    away, near, anywhere = (
        "chelton1998_rossby_radius",
        "chelton1998_equatorial_rossby_radius",
        "hallberg2014_rossby_radius",
    )
    assert radius(anywhere, 0) == pytest.approx(radius(near, 0))
    assert radius(anywhere, 60) == pytest.approx(radius(away, 60), rel=3e-3)
    for latitude, below in ((10, 0.08), (30, 0.01)):
        ratio = radius(anywhere, latitude) / radius(away, latitude)
        assert 1 - ratio == pytest.approx(below, abs=5e-3)
    assert radius(away, -40) == pytest.approx(radius(away, 40))
    # The two laws of the first source do not join at 5 degrees.
    assert radius(away, 5) == pytest.approx(212, abs=1)
    assert radius(near, 5) == pytest.approx(243, abs=1)
    assert np.isnan(radius(near, 30))


def test_the_kinds_are_kept_apart() -> None:
    for given, asked in (
        ("EastwardSeaSurfaceSlope", "NorthwardSeaSurfaceSlope"),
        ("Geopotential", "GeopotentialAnomalyOfSeaLayer"),
        ("SeaWaterPotentialTemperature", "SeaWaterConservativeTemperature"),
        ("WavePhaseSpeed", "InternalGravityWaveSpeed"),
        ("SeaWaterPotentialDensity", "SeaWaterDensity"),
    ):
        assert not feeds(given, asked), (given, asked)


@pytest.mark.parametrize(
    "word",
    [
        "Coriolis",
        "geostrophic",
        "dynamic height",
        "ocean heat content",
        "thermosteric",
        "deformation radius",
        "Coriolis force",
        "Ekman spiral",
        "upwelling",
    ],
)
def test_the_ocean_dynamics_is_found(word: str) -> None:
    found = CATALOG.search(word).formulations
    assert F[found[0].key].family == "ocean-dynamics"
