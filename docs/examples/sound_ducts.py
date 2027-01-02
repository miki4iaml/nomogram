# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""From a measured profile to the sound ducts of the sea.

The blocks of ``docs/sound-ducts.md`` are lines of this script, and the
tests compute again every value the page states.

Run from the repository::

    uv run python docs/examples/sound_ducts.py
"""

import sys
from pathlib import Path
from typing import Any

import numpy as np

from nomogram.catalog import catalog
from nomogram.units import Q_

DATA = Path(__file__).parent / "data" / "argo_6901032.csv"
F = catalog().formulations
PSS78 = catalog().scales["pss78"]


def value(key: str, unit: str, **inputs: Any) -> Any:
    """Evaluate a formulation and give its numbers in ``unit``."""
    return F[key].evaluate(**inputs).to(unit).magnitude


def read(cycle: int) -> tuple[Any, Any, Any]:
    """Pressure (dbar), temperature (degC) and Practical Salinity."""
    rows = np.loadtxt(DATA, delimiter=",", skiprows=1)
    return tuple(rows[rows[:, 0] == cycle, 1:].T)


def sound(p: Any, t: Any, s: Any, latitude: float) -> tuple[Any, Any]:
    """Depth (m) and speed of sound (m/s) at the levels of a profile."""
    z = value(
        "unesco1983_depth_from_pressure",
        "m",
        p=Q_(p, "dbar"),
        phi=Q_(latitude, "deg"),
    )
    c = value(
        "chen_millero1977_speed_of_sound",
        "m/s",
        S=Q_(PSS78.to_reference(s), "kg/kg"),
        t=Q_(t, "degC"),
        p=Q_(p, "dbar"),
    )
    return z, c


def ducts(c: Any, least: float = 0.2) -> list[tuple[int, int]]:
    """Every minimum of the speed, and the lower limit of its duct.

    A minimum counts when the speed rises by ``least`` (m/s) on each side
    before it is lower again. Where nothing above is slower, the surface,
    which reflects, is the upper side, and no rise is asked there.
    """
    found = []
    for i in range(len(c)):
        above = np.flatnonzero(c[:i] <= c[i])
        below = np.flatnonzero(c[i + 1 :] < c[i])
        end = i + 1 + below[0] if below.size else len(c)
        walls = [c[i:end].max()]
        if above.size:
            walls.append(c[above[-1] + 1 : i + 1].max())
        if min(walls) - c[i] >= least:
            found.append((i, i + int(np.argmax(c[i:end]))))
    return found


def surface_duct(z: Any, c: Any, base: int, source: float) -> dict[str, float]:
    """Cutoff and rays of the duct from the surface to the level ``base``."""
    thickness = Q_(float(z[base]), "m")
    wavelength = value("urick1979_surface_duct_longest_wavelength", "m", H=thickness)
    g = F["sound_speed_gradient_between_levels"].evaluate(
        c_1=Q_(c[0], "m/s"),
        c_2=Q_(c[base], "m/s"),
        z_1=Q_(z[0], "m"),
        z_2=Q_(z[base], "m"),
    )
    radius = F["sound_ray_radius_of_curvature"].evaluate(
        c_0=Q_(c[0], "m/s"), g=g, theta_0=Q_(0.0, "deg")
    )
    angle = F["sound_duct_limiting_ray_angle"].evaluate(
        H=thickness, d_s=Q_(source, "m"), R=radius
    )
    return {
        "thickness": float(z[base]),
        "cutoff": float(c[0] / wavelength),
        "gradient": float(g.to("1/s").magnitude),
        "angle": float(angle.to("deg").magnitude),
        "skip": float(value("surface_duct_skip_distance", "m", R=radius, H=thickness)),
        "transition": float(
            value("sound_duct_transition_range", "m", H=thickness, theta=angle)
        ),
    }


def deep_ray(z: Any, c: Any, start: int) -> tuple[float, float]:
    """Critical depth, and range where a ray horizontal at ``start`` is so again.

    The speed is the largest at ``start`` above the axis of the channel.
    """
    below = start + 1 + int(np.flatnonzero(c[start + 1 :] >= c[start])[0])
    part = slice(below - 1, below + 1)
    critical = float(np.interp(c[start], c[part], z[part]))
    # Just short of the turning point, where the square root vanishes.
    depth = np.append(z[start:below], critical)
    speed = np.append(c[start:below], c[start] * (1 - 1e-12))
    layers = value(
        "sound_ray_distance_in_layer",
        "m",
        theta_1=Q_(np.arcsin(speed[:-1] / c[start]), "rad"),
        c_1=Q_(speed[:-1], "m/s"),
        c_2=Q_(speed[1:], "m/s"),
        g=Q_(np.diff(speed) / np.diff(depth), "1/s"),
    )
    return critical, 2 * float(layers.sum())


def compute() -> dict[str, Any]:
    """Every value of the page."""
    autumn, winter = read(7), read(20)
    z, c = sound(*autumn, 43.38)
    minima = ducts(c)
    base = minima[0][1]
    axis = int(np.argmin(c))
    critical, zone = deep_ray(z, c, base)
    by_rule = value(
        "coppens1979_convergence_zone_range",
        "m",
        Z=Q_(critical - z[base], "m"),
        c_0=Q_(c[base], "m/s"),
        c_e=Q_(c[axis], "m/s"),
    )
    water: dict[str, Any] = {
        "T": Q_(autumn[1][axis], "degC"),
        "S": Q_(PSS78.to_reference(autumn[2][axis]), "kg/kg"),
        "z": Q_(float(z[axis]), "m"),
        "pH": Q_(8.1, ""),
    }
    losses = {}
    for f in (1.0, 10.0):
        a = F["ainslie_mccolm1998_sound_absorption"].evaluate(f=Q_(f, "kHz"), **water)
        loss = value(
            "coppens1979_convergence_zone_transmission_loss",
            "dB",
            r_CZ=Q_(zone, "m"),
            a=a,
            G=Q_(10.0, "dB"),
        )
        losses[f] = (float(a.to("dB/km").magnitude), float(loss))
    z_winter, c_winter = sound(*winter, 42.53)
    # An afternoon: 0.3 degC more at the first level, nothing more at 10 m.
    warm = autumn[1] + 0.3 * np.clip((10 - z) / (10 - z[0]), 0, 1)
    z_warm, c_warm = sound(autumn[0], warm, autumn[2], 43.38)
    return {
        "levels": {"surface": c[0], "base": c[base], "axis": c[axis]},
        "minima": [(float(z[i]), float(c[i])) for i, _ in minima],
        "surface": surface_duct(z, c, base, 10.0),
        "axis": float(z[axis]),
        "critical": critical,
        "zone": zone,
        "zone by rule": float(by_rule),
        "losses": losses,
        "winter": [float(z_winter[i]) for i, _ in ducts(c_winter)],
        "winter speeds": (float(c_winter[0]), float(c_winter[-1])),
        "warm": [float(z_warm[i]) for i, _ in ducts(c_warm)],
    }


def main() -> None:
    """Print the values of the page."""
    for name, found in compute().items():
        sys.stdout.write(f"{name}: {found}\n")


if __name__ == "__main__":
    main()
