# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Four thermodynamic diagrams, a sounding and the profile of a model.

``docs/thermodynamic-diagrams.md`` shows lines of this script and states the
values of ``compute`` (a test checks them); ``main`` only draws the three
figures besides.

Run from the repository (extra ``viz`` installed)::

    uv run python docs/examples/thermodynamic_diagrams.py docs/images
"""

import sys
from pathlib import Path
from typing import Any

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

import nomogram as nomo
from nomogram.units import Q_

sys.path.insert(0, str(Path(__file__).parent))

import sounding_column as sounding

mpl.use("Agg")  # render to a file, without a display

DATA = Path(__file__).parent / "data"
value, F = sounding.value, sounding.F
#: Height of a factor e of pressure on the paper, in degrees of the axis.
TALL = 40.0


def theta(t: Any, p: Any) -> Any:
    """Potential temperature in K of air at t, in degC, and p, in hPa."""
    return value(
        "metpy171_potential_temperature",
        "K",
        T=Q_(t + 273.15, "K"),
        p=Q_(p, "hPa"),
    )


def emagram(t: Any, p: Any) -> tuple[Any, Any]:
    """Temperature, and the logarithm of the pressure, upward."""
    return t, TALL * np.log(1000 / p)


def skewed(t: Any, p: Any) -> tuple[Any, Any]:
    """The emagram, each isotherm leaning by 45 degrees."""
    x, y = emagram(t, p)
    return x + y, y


def tephigram(t: Any, p: Any) -> tuple[Any, Any]:
    """Temperature and entropy, turned by 45 degrees."""
    phi = 273.15 * np.log(theta(t, p) / 273.15)
    return t + phi, phi - t


def stuve(t: Any, p: Any) -> tuple[Any, Any]:
    """Temperature, and the pressure to the power R_d/c_pd, upward."""
    return t, 200 * (1 - (p / 1000) ** (2 / 7))


DIAGRAMS = {
    "Emagram": emagram,
    "Skewed emagram, 45°": skewed,
    "Tephigram": tephigram,
    "Stüve": stuve,
}


def area(x: Any, y: Any) -> float:
    """Area enclosed by a loop."""
    return float(abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))) / 2)


def energy_per_area(diagram: Any) -> list[float]:
    """Energy of small loops over their area on the paper, the first being 1."""
    angle = np.linspace(0, 2 * np.pi, 200, endpoint=False)
    found = []
    for p_0, t_0 in ((950, 15), (700, 0), (400, -30), (200, -55)):
        t, p = t_0 + 2 * np.cos(angle), p_0 * np.exp(0.02 * np.sin(angle))
        energy = area(t, np.log(p))  # over R_d: the work of a cycle
        found.append(energy / area(*diagram(t, p)))
    return [e / found[0] for e in found]


def families(p: Any) -> dict[str, list[Any]]:
    """The curves of the background, as temperatures in degC at p."""
    grid = Q_(p, "hPa")
    dry = [
        value(
            "metpy171_temperature_from_potential_temperature",
            "degC",
            theta=Q_(start + 273.15, "K"),
            p=grid,
        )
        for start in range(-40, 161, 20)
    ]
    saturated = [
        value(
            "temperature_on_pseudoadiabat",
            "degC",
            theta_E=F["bolton1980_saturated_equivalent_potential_temperature"].evaluate(
                T=Q_(start + 273.15, "K"), p=Q_(1000, "hPa")
            ),
            p=grid,
        )
        for start in range(-20, 41, 10)
    ]
    mixing = [
        value("metpy171_dew_point_from_mixing_ratio", "degC", p=grid, r=Q_(r, "g/kg"))
        for r in (0.5, 1, 2, 5, 10, 20)
    ]
    return {"dry": dry, "saturated": saturated, "mixing": mixing}


def read(name: str) -> tuple[Any, Any, Any]:
    """Pressure (hPa), temperature and dew point (degC) of a profile."""
    table = np.genfromtxt(DATA / name, delimiter=",", names=True)
    t = table["T"]
    if "e" in (table.dtype.names or ()):  # the sounding: kelvins, vapour pressure
        t, e = t - 273.15, table["e"]
    else:  # the model: degrees Celsius, relative humidity
        saturation = F["bolton1980"].evaluate(t=Q_(t, "degC"), basis="physical")
        e = saturation.to("hPa").magnitude * table["RH"] / 100
    return table["p"], t, value("metpy171_dew_point", "degC", e=Q_(e, "hPa"))


def march(t_l: float, p_l: float, p: Any, steps: int) -> Any:
    """Saturated parcel by its lapse rate, with a constant latent heat.

    ``steps`` of Euler between two levels; temperatures in degC.
    """
    found, t, x = [], t_l, np.log(p_l)
    for level in np.log(p):
        thick = (level - x) / steps
        for _ in range(steps):
            rate = value(
                "saturated_adiabatic_lapse_rate",
                "K/m",
                T=Q_(t + 273.15, "K"),
                r_s=Q_(sounding.mixing_ratio(t, np.exp(x)), ""),
                L_v=Q_(2.50084e6, "J/kg"),
            )
            # Hydrostatic: dz = -R_d T / g dln(p), and dT = -rate dz.
            t += rate * 287.0597 * (t + 273.15) / 9.80665 * thick
            x += thick
        found.append(t)
    return np.array(found)


def ascent(name: str, steps: int | None = None) -> dict[str, Any]:
    """The parcel of the first level of a profile, and what it finds.

    Its saturated part conserves the equivalent potential temperature of
    Bolton, or follows :func:`march` if ``steps`` is given.
    """
    p, t, t_d = read(name)
    risen, r_parcel, p_lcl = sounding.parcel(t[0], t_d[0], p[0], p)
    if steps is not None:
        above = p < p_lcl
        level = F["bolton1980_lcl_temperature_dew_point"].evaluate(
            T=Q_(t[0] + 273.15, "K"), T_d=Q_(t_d[0] + 273.15, "K")
        )
        start = float(level.to("degC").magnitude)
        risen = np.append(risen[~above], march(start, p_lcl, p[above], steps))
        r_parcel = np.append(
            r_parcel[~above], sounding.mixing_ratio(risen[above], p[above])
        )
    air = sounding.virtual(t, sounding.mixing_ratio(t_d, p))
    levels = sounding.cut(p, sounding.virtual(risen, r_parcel), air)
    layers = sounding.energies(*levels)
    cape, cin = sounding.sorted_by_sign(levels[0], layers, p_lcl)
    free = np.flatnonzero((layers > 0) & (levels[0][1:] < p_lcl))
    return {
        "profile": (p, t, t_d),
        "parcel": risen,
        "lcl": p_lcl,
        "lfc": float(levels[0][free[0]]),
        "el": float(levels[0][free[-1] + 1]),
        "cape": cape,
        "cin": cin,
        "water": sounding.water(p, sounding.mixing_ratio(t_d, p)),
    }


def winds() -> dict[str, Any]:
    """The wind of the sounding, and its shear in the lowest 6 km."""
    table = np.genfromtxt(DATA / SOUNDING, delimiter=",", names=True)
    p, t, t_d = read(SOUNDING)
    t_v = sounding.virtual(t, sounding.mixing_ratio(t_d, p))
    thick = value(
        "ecmwf_ifs_hypsometric_geopotential",
        "m^2/s^2",
        Phi_1=Q_(0, "m^2/s^2"),
        T_v=Q_((t_v[:-1] + t_v[1:]) / 2, "K"),
        p_1=Q_(p[:-1], "hPa"),
        p_2=Q_(p[1:], "hPa"),
    )
    z = np.append(0, np.cumsum(thick)) / 9.80665

    def at(height: Any) -> tuple[Any, Any]:
        return tuple(np.interp(height, z, table[name]) for name in "uv")

    def mean(top: float) -> tuple[float, float]:
        """Mean wind from the ground to a height."""
        levels = np.linspace(0, top, 601)
        return tuple(  # type: ignore[return-value]
            float(np.trapezoid(w, levels) / top) for w in at(levels)
        )

    def difference(low: Any, high: Any) -> Any:
        return value(
            "wind_vector_difference",
            "m/s",
            u_1=Q_(low[0], "m/s"),
            v_1=Q_(low[1], "m/s"),
            u_2=Q_(high[0], "m/s"),
            v_2=Q_(high[1], "m/s"),
        )

    low, high = mean(500), mean(6000)
    shear = float(difference(low, high))
    km = at(np.arange(0, 6001, 1000.0))
    return {
        "z": z,
        "u": table["u"],
        "v": table["v"],
        "low": low,
        "high": high,
        "shear": shear,
        "0-6 km": float(difference(at(0), at(6000))),
        "total": float(np.sum(difference([w[:-1] for w in km], [w[1:] for w in km]))),
        "brn": float(
            value(
                "thunderstorm_bulk_richardson_number",
                "",
                E=Q_(ascent(SOUNDING)["cape"], "J/kg"),
                dM=Q_(shear, "m/s"),
            )
        ),
    }


SOUNDING = "trappes_2026-06-20.csv"
MODEL = "arpege_trappes_2026-06-20.csv"


def compute() -> dict[str, Any]:
    """Every value the page states."""
    return {
        "areas": {name: energy_per_area(d) for name, d in DIAGRAMS.items()},
        "sounding": ascent(SOUNDING),
        "model": ascent(MODEL),
        "winds": winds(),
        "march": {
            name: {steps: ascent(name, steps)["cape"] for steps in (1, 4, 16)}
            for name in (SOUNDING, MODEL)
        },
    }


# --- Figures: formatting only ------------------------------------------------

BACKGROUND: dict[str, dict[str, Any]] = {
    "dry": {"color": "C1", "label": "dry adiabats"},
    "saturated": {"color": "C2", "label": "saturated pseudoadiabats"},
    "mixing": {"color": "C4", "linestyle": ":", "label": "saturation mixing ratio"},
}
ISOBARS = (1000, 850, 700, 500, 400, 300, 200, 150)


def _background(axes: Any, diagram: Any, curves: Any, p: Any) -> None:
    """The five families of curves, and the limits of the paper."""
    upright = diagram in (emagram, stuve)
    coldest = -70.0 if upright else -35.0
    isotherm = np.linspace(-130, 60, 200)
    for level in ISOBARS:
        x, y = diagram(isotherm, np.full(200, float(level)))
        axes.plot(x, y, color="0.8", linewidth=0.8, zorder=0)
    for t in range(-120, 51, 10):
        x, y = diagram(np.full(p.size, float(t)), p)
        axes.plot(x, y, color="0.8", linewidth=0.8, zorder=0)
    for name, style in BACKGROUND.items():
        for curve in curves[name]:
            shown = p >= 400 if name == "mixing" else p > 0
            x, y = diagram(curve[shown], p[shown])
            axes.plot(
                x, y, linewidth=0.7, alpha=0.7, zorder=1, **(style | {"label": None})
            )
    corners = [
        diagram(np.array([t]), np.array([q])) for t, q in ((coldest, 1050), (42, 1050))
    ]
    bottom = min(float(y[0]) for _, y in corners)
    top = float(diagram(np.array([-60.0]), np.array([150.0]))[1][0])
    axes.set_xlim(float(corners[0][0][0]), float(corners[1][0][0]))
    axes.set_ylim(bottom, top)
    if not upright:  # the isotherms at 45 degrees on the paper
        axes.set_aspect("equal")
    left, right = axes.get_xlim()
    for level in ISOBARS[:-1]:
        x, y = diagram(isotherm, np.full(200, float(level)))
        height = np.interp(left, x, y)
        axes.annotate(
            f"{level}", (left, height), xytext=(-3, 0), textcoords="offset points",
            ha="right", va="center", fontsize=7, annotation_clip=False,
        )  # fmt: skip
    for t in range(-40, 41, 20):
        x, y = diagram(np.full(p.size, float(t)), p)
        foot = float(np.interp(bottom, y, x))
        if left <= foot <= right:
            axes.annotate(
                f"{t}", (foot, bottom), xytext=(0, -3), textcoords="offset points",
                ha="center", va="top", fontsize=7, annotation_clip=False,
            )  # fmt: skip
    axes.set_xticks([])
    axes.set_yticks([])


def _profile(axes: Any, diagram: Any, found: Any, line: str, name: str) -> None:
    p, t, t_d = found["profile"]
    shown = p >= 150
    for values, colour, what in ((t, "C3", "temperature"), (t_d, "C0", "dew point")):
        x, y = diagram(values[shown], p[shown])
        axes.plot(x, y, line, color=colour, linewidth=1.8, label=f"{what}{name}")


def _parcel(axes: Any, diagram: Any, found: Any) -> None:
    p, t, t_d = found["profile"]
    fine = np.geomspace(p[0], 150, 120)
    x, y = diagram(sounding.parcel(t[0], t_d[0], p[0], fine)[0], fine)
    axes.plot(x, y, "k--", linewidth=1.3, label="parcel of the first level")


def _finish(figure: Any, axes: Any, output: Path) -> None:
    handles, labels = axes.get_legend_handles_labels()
    for style in BACKGROUND.values():
        handles.append(mpl.lines.Line2D([], [], linewidth=1, **style))
        labels.append(style["label"])
    figure.legend(handles, labels, loc="lower center", ncols=3, fontsize="small")
    figure.text(
        0.02, 0.97, "Pressure in hPa on the left, temperature in °C below",
        fontsize="small", va="top",
    )  # fmt: skip
    # No metadata in the image (the image metadata hook refuses it).
    figure.savefig(output, dpi=90, metadata={"Software": None})
    plt.close(figure)


def _hodograph(found: Any, output: Path) -> None:
    figure, axes = plt.subplots(figsize=(6.4, 6))
    angle = np.linspace(0, 2 * np.pi, 200)
    for speed in (5, 10, 15):
        x, y = speed * np.cos(angle), speed * np.sin(angle)
        axes.plot(x, y, color="0.8", linewidth=0.8, zorder=0)
    z = np.append(found["z"][found["z"] < 6000], 6000)
    u, v = (np.interp(z, found["z"], found[w]) for w in "uv")
    axes.plot(u, v, color="C0", label="wind, 0 to 6 km")
    for height in range(7):
        u, v = (np.interp(1000 * height, found["z"], found[w]) for w in "uv")
        axes.plot(u, v, "o", color="C0", markersize=5)
        axes.annotate(f"{height} km", (u, v), xytext=(5, 4), textcoords="offset points")
    axes.annotate(
        "", found["high"], found["low"], arrowprops={"arrowstyle": "->", "color": "C3"}
    )
    axes.plot([], [], color="C3", label="from the mean of 0-500 m to that of 0-6 km")
    axes.set(xlim=(-2, 15), ylim=(-2, 15), aspect="equal")
    axes.set_xlabel("eastward wind / (m/s)")
    axes.set_ylabel("northward wind / (m/s)")
    axes.legend(fontsize="small", loc="lower right")
    figure.tight_layout()
    nomo.plot.sign(figure, axes=axes)
    figure.savefig(output, dpi=90, metadata={"Software": None})
    plt.close(figure)


def main(directory: str) -> None:
    """Write the three figures in ``directory``."""
    results = compute()
    p = np.geomspace(1050, 130, 70)
    curves = families(p)
    figure, grid = plt.subplots(2, 2, figsize=(9, 9.6))
    for axes, (name, diagram) in zip(grid.flat, DIAGRAMS.items(), strict=True):
        _background(axes, diagram, curves, p)
        _profile(axes, diagram, results["sounding"], "-", "")
        _parcel(axes, diagram, results["sounding"])
        axes.set_title(name, fontsize="medium")
    figure.subplots_adjust(0.06, 0.1, 0.98, 0.92, 0.12, 0.13)
    nomo.plot.sign(figure)
    _finish(figure, grid.flat[0], Path(directory) / "thermodynamic-diagrams.png")

    figure, axes = plt.subplots(figsize=(8, 7.4))
    _background(axes, skewed, curves, p)
    _profile(axes, skewed, results["sounding"], "-", ", sounding")
    _profile(axes, skewed, results["model"], ":", ", ARPEGE")
    _parcel(axes, skewed, results["sounding"])
    figure.subplots_adjust(0.06, 0.14, 0.98, 0.93)
    nomo.plot.sign(figure)
    _finish(figure, axes, Path(directory) / "thermodynamic-diagrams-model.png")
    _hodograph(results["winds"], Path(directory) / "hodograph.png")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
