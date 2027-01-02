# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""From a sounding to a column: water, CAPE and CIN, layer by layer.

The blocks of ``docs/sounding-column.md`` are lines of this script, and the
tests compute again every value the page states.

Run from the repository::

    uv run python docs/examples/sounding_column.py
"""

import sys
from pathlib import Path
from typing import Any

import numpy as np

from nomogram.catalog import catalog
from nomogram.units import Q_

DATA = Path(__file__).parent / "data" / "norman_1999-05-04.csv"
F = catalog().formulations


def value(key: str, unit: str, **inputs: Any) -> Any:
    """Evaluate a formulation and give its numbers in ``unit``."""
    return F[key].evaluate(**inputs).to(unit).magnitude


def mixing_ratio(dew_point: Any, p: Any) -> Any:
    """Mixing ratio in kg/kg of air of a given dew point, in degC."""
    e = F["bolton1980"].evaluate(t=Q_(dew_point, "degC"), basis="physical")
    return value(
        "bechtold2015_mixing_ratio_from_vapour_pressure", "", e=e, p=Q_(p, "hPa")
    )


def virtual(t: Any, r: Any) -> Any:
    """Virtual temperature in K of air at t, in degC."""
    key = "bechtold2015_virtual_temperature_mixing_ratio"
    return value(key, "K", T=Q_(t + 273.15, "K"), r=Q_(r, ""))


def parcel(t: float, t_d: float, p_0: float, p: Any) -> tuple[Any, Any, float]:
    """Temperature (degC) and mixing ratio at p of a parcel from p_0."""
    start, dew = Q_(t + 273.15, "K"), Q_(t_d + 273.15, "K")
    level = F["bolton1980_lcl_temperature_dew_point"].evaluate(T=start, T_d=dew)
    # With the departure as reference, its temperature is its potential one.
    p_lcl = F["ecmwf_ifs_lcl_pressure"].evaluate(
        T_LCL=level, theta=start, p_0=Q_(p_0, "hPa")
    )
    dry = value(
        "temperature_of_rising_unsaturated_parcel",
        "degC",
        T_0=start,
        p_0=Q_(p_0, "hPa"),
        p=Q_(p, "hPa"),
    )
    risen = value(
        "temperature_of_rising_saturated_parcel",
        "degC",
        T_L=level,
        p_L=p_lcl,
        p=Q_(np.minimum(p, p_lcl.to("hPa").magnitude), "hPa"),
    )
    above = p < p_lcl.to("hPa").magnitude
    temperature = np.where(above, risen, dry)
    r = np.where(above, mixing_ratio(risen, p), mixing_ratio(t_d, p_0))
    return temperature, r, float(p_lcl.to("hPa").magnitude)


def cut(p: Any, up: Any, around: Any) -> tuple[Any, Any, Any]:
    """Add the levels where the parcel and the air have the same T_v."""
    x, gap = np.log(p), up - around
    i = np.flatnonzero(gap[:-1] * gap[1:] < 0)
    zero = x[i] + (x[i + 1] - x[i]) * gap[i] / (gap[i] - gap[i + 1])
    order = np.argsort(-np.append(x, zero))
    return tuple(  # type: ignore[return-value]
        np.append(y, np.interp(-zero, -x, y))[order] for y in (p, up, around)
    )


def energies(p: Any, up: Any, around: Any) -> Any:
    """Work of the buoyancy across each layer, in J/kg."""
    return value(
        "parcel_buoyancy_energy_of_layer",
        "J/kg",
        T_vp=Q_((up[:-1] + up[1:]) / 2, "K"),
        T_ve=Q_((around[:-1] + around[1:]) / 2, "K"),
        p_b=Q_(p[:-1], "hPa"),
        p_t=Q_(p[1:], "hPa"),
    )


def sorted_by_sign(p: Any, layers: Any, p_lcl: float) -> tuple[float, float]:
    """CAPE and CIN: the layers on both sides of the free convection.

    The free convection begins with the first buoyant layer that reaches above
    the condensation level. Above the equilibrium level, the parcel is heavier
    again: these layers belong to neither sum. Without free convection, the
    CAPE is 0 and the CIN, which has no upper limit, is NaN.
    """
    free = np.flatnonzero((layers > 0) & (p[1:] < p_lcl))
    if free.size == 0:
        return 0.0, float("nan")
    below, above = layers[: free[0]], layers[free[0] :]
    return float(above[above > 0].sum()), float(below[below < 0].sum())


def water(p: Any, r: Any) -> float:
    """Precipitable water of the column, in kg/m2."""
    q = value("specific_humidity_from_mixing_ratio", "", r=Q_(r, ""))
    layers = value(
        "precipitable_water_of_layer",
        "kg/m^2",
        q=Q_((q[:-1] + q[1:]) / 2, ""),
        p_b=Q_(p[:-1], "hPa"),
        p_t=Q_(p[1:], "hPa"),
    )
    return float(layers.sum())


def column(p: Any, t: Any, t_d: Any, *, cutting: bool = True) -> dict[str, float]:
    """CAPE, CIN and water of a profile, for the parcel of its first level."""
    r = mixing_ratio(t_d, p)
    risen, r_parcel, p_lcl = parcel(t[0], t_d[0], p[0], p)
    profile = (p, virtual(risen, r_parcel), virtual(t, r))
    levels = cut(*profile) if cutting else profile
    cape, cin = sorted_by_sign(levels[0], energies(*levels), p_lcl)
    return {
        "p_lcl": p_lcl,
        "cape": cape,
        "cin": cin,
        "water": water(p, r),
        "w_max": float(value("maximum_updraught_speed", "m/s", E=Q_(cape, "J/kg"))),
    }


def cape_from_theta_e(p: Any, t: Any, t_d: Any) -> float:
    """CAPE by the approximate form of the IFS, from theta_e."""
    start, r = Q_(t[0] + 273.15, "K"), mixing_ratio(t_d, p)
    level = F["bolton1980_lcl_temperature_dew_point"].evaluate(
        T=start, T_d=Q_(t_d[0] + 273.15, "K")
    )
    up = value(
        "bolton1980_equivalent_potential_temperature",
        "K",
        T=start,
        p=Q_(p[0], "hPa"),
        r=Q_(r[0], ""),
        T_L=level,
    )
    around = value(
        "bolton1980_saturated_equivalent_potential_temperature",
        "K",
        T=Q_(t + 273.15, "K"),
        p=Q_(p, "hPa"),
    )
    t_v = virtual(t, r)
    levels = cut(p, t_v * up / around, t_v)
    p_lcl = parcel(t[0], t_d[0], p[0], p)[2]
    return sorted_by_sign(levels[0], energies(*levels), p_lcl)[0]


def sampled(p: Any, levels: Any, y: Any) -> Any:
    """Profile y(p) at other levels, straight in ln p."""
    return np.interp(-np.log(levels), -np.log(p), y)


def compute() -> dict[str, dict[str, float]]:
    """The column by all the levels, then by other choices of levels."""
    p, t, t_d = np.loadtxt(DATA, delimiter=",", skiprows=1, unpack=True)
    fine = np.exp(np.linspace(np.log(p[0]), np.log(p[-1]), 600))
    standard = np.array([p[0], 925, 850, 700, 500, 400, 300, p[-1]])

    def at(levels: Any, **options: Any) -> dict[str, float]:
        return column(levels, sampled(p, levels, t), sampled(p, levels, t_d), **options)

    return {
        "theta-e": {
            "cape": cape_from_theta_e(fine, sampled(p, fine, t), sampled(p, fine, t_d))
        },
        "fine": at(fine),
        "sounding": column(p, t, t_d),
        "sounding, not cut": column(p, t, t_d, cutting=False),
        "standard": at(standard),
        "standard, not cut": at(standard, cutting=False),
    }


def main() -> None:
    """Print the table of the page."""
    for name, found in compute().items():
        row = ", ".join(f"{k} {v:.1f}" for k, v in found.items())
        sys.stdout.write(f"{name}: {row}\n")


if __name__ == "__main__":
    main()
