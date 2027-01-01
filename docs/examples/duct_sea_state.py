# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The evaporation duct over a young sea, a developed sea and a swell: the
roughness the waves give the sea by four formulations of the catalog, the
surface layer of COARE 3.6 over known waves, and the height of the duct.

The steps from the scales to the duct are those of ``evaporation_duct.py``.
The lines shown in ``docs/duct-sea-state.md`` are lines of this script (a
test checks it); ``main`` only formats and saves the figure besides.

Run from the repository (extra ``viz`` installed)::

    uv run python docs/examples/duct_sea_state.py docs/images/duct-sea-state.png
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

import evaporation_duct as duct

mpl.use("Agg")  # render to a file, without a display

ONE = "dimensionless"
WINDS = (6.0, 10.0)  # m/s, at 10 m
#: Air minus sea (K) and relative humidity (%) at 10 m.
AIRS = {"cooler air": (-1.0, 75.0), "same": (0.0, 80.0), "warmer air": (1.0, 75.0)}
SEA = 26.0  # degC, the skin of the sea
#: Phase speed of the peak over the wind at 10 m: young to developed.
AGES = np.linspace(0.4, 1.2, 17)
#: A swell from elsewhere: 2 m, 12 s, so 18.7 m/s in deep water.
SWELL_HEIGHT, SWELL_PERIOD = 2.0, 12.0
GRAVITY = Q_(9.80665, "m/s**2")


def waves(wind: float) -> dict[str, np.ndarray]:
    """Height and speed of the peak of the sea of each age, the swell last.

    The height of a wind sea from the wind and the wave age is the line the
    code of COARE 3.6 takes where no height is given: not in the catalog.
    """
    swell = duct.value(
        "deep_water_peak_phase_speed", "m/s", T_p=Q_(SWELL_PERIOD, "s"), g=GRAVITY
    )
    height = wind**2 * (0.02 * AGES**1.1 - 0.0025)
    return {
        "c_p": np.append(AGES * wind, swell),
        "H_m0": np.append(height, SWELL_HEIGHT),
    }


def weather(wind: float, air_minus_sea: float, rh: float, n: int) -> dict[str, Any]:
    """Measurements at 10 m, n times, in the columns of evaporation_duct.py."""
    same = np.ones(n)
    e_s = duct.value("buck1981", "hPa", t=Q_(SEA, "degC"))
    e = 0.98 * e_s  # the salt of the sea, as in COARE
    q_surf = duct.value(
        "ecmwf_ifs_specific_humidity_from_vapour_pressure",
        "g/kg",
        e=Q_(e, "hPa"),
        p=Q_(1015.0, "hPa"),
    )
    return {
        "u": wind * same,
        "zu": 10 * same,
        "zt": 10 * same,
        "zq": 10 * same,
        "ta": (SEA + air_minus_sea) * same,
        "rh": rh * same,
        "P": 1015 * same,
        "lat": 45 * same,
        "zi": 600 * same,
        "T_skin": SEA * same,
        "Qs": q_surf * same,
    }


def scales_over(
    m: dict[str, Any], a: dict[str, Any], sea: dict[str, np.ndarray]
) -> dict[str, np.ndarray]:
    """The scales of COARE 3.6 over waves of known height and speed."""
    system = duct.CATALOG.systems["coare36_surface_layer_waves"]
    duct.CALLED.update(e.formulation.key for e in system.equations)
    solution = system.evaluate(
        H_m0=Q_(sea["H_m0"], "m"),
        c_p=Q_(sea["c_p"], "m/s"),
        T=a["T"],
        T_surf=a["T_surf"],
        q=a["q"],
        q_surf=a["q_surf"],
        U=Q_(m["u"], "m/s"),
        z_u=Q_(m["zu"], "m"),
        z_t=Q_(m["zt"], "m"),
        z_q=Q_(m["zq"], "m"),
        z_i=Q_(m["zi"], "m"),
        nu=a["nu"],
        g=a["g"],
    )
    units = {"u_s": "m/s", "T_s": "K", "q_s": "kg/kg", "L": "m", "z_0M": "m"}
    return {k: np.asarray(solution[k].to(u).magnitude) for k, u in units.items()}


def roughness(
    sea: dict[str, np.ndarray], u_s: np.ndarray, nu: Any
) -> dict[str, np.ndarray]:
    """Four laws of the roughness length (m), at the same friction velocity."""
    speed, height = Q_(sea["c_p"], "m/s"), Q_(sea["H_m0"], "m")
    friction = Q_(u_s, "m/s")

    def whole(charnock: Any) -> np.ndarray:
        """With the part of a smooth flow."""
        return duct.value(
            "edson2013_roughness_length_momentum",
            "m",
            alpha=Q_(charnock, ONE),
            u_s=friction,
            nu=nu,
            g=GRAVITY,
        )

    def charnock(key: str) -> np.ndarray:
        """Of the part due to the waves."""
        part = duct.value(key, "m", H_m0=height, u_s=friction, c_p=speed)
        return duct.value(
            "charnock_coefficient_from_roughness_length",
            ONE,
            z_r=Q_(part, "m"),
            u_s=friction,
            g=GRAVITY,
        )

    by_age = duct.value(
        "edson2013_charnock_coefficient_wave_age", ONE, u_s=friction, c_p=speed
    )
    period: Any = 2 * np.pi * speed / GRAVITY  # of the peak, in deep water
    length = duct.value("peak_wavelength", "m", c_p=speed, T_p=period)
    return {
        "Edson et al. 2013, wave age": whole(by_age),
        "Edson et al. 2013, age and height": whole(
            charnock("edson2013_roughness_length_sea_state")
        ),
        "COARE 3.6, age and height": whole(
            charnock("coare36_roughness_length_sea_state")
        ),
        "Taylor and Yelland 2001, steepness": duct.value(
            "taylor_yelland2001_roughness_length",
            "m",
            H_m0=height,
            L_p=Q_(length, "m"),
        ),
    }


def minimum(m: dict[str, Any], a: dict[str, Any], scales: Any) -> np.ndarray:
    """The height of the minimum of M (m), from the profiles of COARE."""
    return duct.lowest(duct.modified_refractivity(m, a, scales))


def compute() -> dict[str, Any]:
    """The roughness and the duct for each wind, air and sea."""
    duct.CALLED.clear()
    cases, laws, seas = {}, {}, {}
    for wind in WINDS:
        sea = seas[wind] = waves(wind)
        for name, (difference, rh) in AIRS.items():
            m = weather(wind, difference, rh, len(sea["c_p"]))
            a = duct.air(m)
            scales = scales_over(m, a, sea)
            # The same over a skin 0.2 K cooler, its humidity following it.
            cooler = {**a, "T_surf": a["T_surf"] - Q_(0.2, "K")}
            less = duct.value(
                "coare36_surface_humidity_of_cool_skin",
                "kg/kg",
                q_sub=a["q_surf"],
                T_sub=a["T_surf"],
                T_surf=cooler["T_surf"],
                L_e=Q_(2.44e6, "J/kg"),
            )
            cooler["q_surf"] = Q_(less, "kg/kg")
            cases[wind, name] = {
                "scales": scales,
                "heights": {
                    "minimum of M": minimum(m, a, scales),
                    **duct.duct_heights(a, scales),
                },
                "cooler skin": minimum(m, cooler, scales_over(m, cooler, sea)),
            }
            if name == "cooler air":
                laws[wind] = roughness(sea, scales["u_s"], a["nu"])
    return {
        "seas": seas,
        "cases": cases,
        "laws": laws,
        "called": sorted(duct.CALLED),
    }


def main(output: str) -> None:
    """Draw the roughness and the height of the duct against the wave age."""
    results = compute()

    # Formatting only: the panels, their labels, the size and the signature;
    # the labels and the grid follow the preset of the documentation.
    documentation = nomo.display.DisplayOptions.DOCUMENTATION
    label = nomo.display.axis_label
    figure, (left, right) = plt.subplots(1, 2)
    for index, (law, z_0) in enumerate(results["laws"][10.0].items()):
        style = ("-", "--", "-.", ":")[index]
        left.plot(AGES, 1e3 * z_0[:-1], color=f"C{index}", linestyle=style, label=law)
    left.set_ylim(0, None)
    left.set_ylabel(label("Roughness length", "z_0", "mm", options=documentation))
    left.set_title("Four laws of the roughness, wind of 10 m/s")
    for index, name in enumerate(AIRS):
        for wind, style in zip(WINDS, ("-", "--"), strict=True):
            lowest = results["cases"][wind, name]["heights"]["minimum of M"]
            difference = AIRS[name][0]
            text = (
                f"air {abs(difference):.0f} K {name.split()[0]}, {wind:.0f} m/s"
                if difference
                else ""
            )
            right.plot(
                AGES,
                lowest[:-1],
                color=f"C{index + 4}",
                linestyle=style,
                label=text or f"air as warm as the sea, {wind:.0f} m/s",
            )
    right.set_ylim(0, None)
    right.set_ylabel(label("Evaporation duct height", None, "m", options=documentation))
    right.set_title("Height of the duct, minimum of M")
    for axes in (left, right):
        axes.set_xlabel(label("Wave age", "c_p / U_{10}", "", options=documentation))
        axes.legend(fontsize="small")
        if documentation.grid:
            axes.grid(alpha=0.3)
    figure.set_size_inches(14, 6)
    figure.tight_layout()
    nomo.plot.sign(figure, axes=right)
    # No metadata in the image (the image metadata hook refuses it).
    figure.savefig(output, dpi=90, metadata={"Software": None})


if __name__ == "__main__":
    main(sys.argv[1])
