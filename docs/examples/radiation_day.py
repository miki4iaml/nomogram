# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""One clear day of a SURFRAD station against the formulas of the catalog:
the position of the Sun, the solar and longwave radiation of a clear sky, and
the radiation balance at the surface.

``docs/radiation-day.md`` states the values this script computes (a test
checks them); ``main`` only formats and saves the figure besides.

Run from the repository (extra ``viz`` installed)::

    uv run python docs/examples/radiation_day.py docs/images/radiation-day.png
"""

import sys
from datetime import datetime
from pathlib import Path
from typing import Any

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

import nomogram as nomo
from nomogram.catalog import catalog
from nomogram.units import Q_

mpl.use("Agg")  # render to a file, without a display

#: One minute in ten of a day at Desert Rock (see data/NOTICE.md).
DATA = Path(__file__).parent / "data" / "surfrad_dra_2024-06-14.csv"
F = catalog().formulations
LATITUDE, LONGITUDE = Q_(36.62, "degree"), Q_(-116.02, "degree")
#: Days from J2000.0 (2000-01-01 12:00) to the start of the day of the data.
MIDNIGHT = (datetime(2024, 6, 14) - datetime(2000, 1, 1, 12)).total_seconds() / 86400
#: Total solar irradiance at 1 au, nominal value of the IAU (2015).
SOLAR_CONSTANT = Q_(1361, "W/m**2")
FLUX = "W/m**2"
#: The formulas compared with the measurements, by the name the page gives.
SOLAR = {
    "Haurwitz (1945)": "haurwitz1945_clear_sky",
    "Robledo and Soler (2000)": "robledo_soler2000_clear_sky",
    "Berger and Duffie (1979)": "berger_duffie1979_clear_sky",
    "Adnot et al. (1979)": "adnot1979_clear_sky",
    "Kasten and Czeplak (1980)": "kasten_czeplak1980_clear_sky",
}
LONGWAVE = {
    "Prata (1996)": "prata1996_clear_sky",
    "Konzelmann et al. (1994)": "konzelmann1994_clear_sky",
    "Idso (1981)": "idso1981_clear_sky",
    "Angstrom (1918)": "angstrom1918_clear_sky",
    "Brutsaert (1975)": "brutsaert1975_clear_sky",
    "Dilley and O'Brien (1998)": "dilley_obrien1998_clear_sky",
    "Satterlund (1979)": "satterlund1979_clear_sky",
    "Brunt (1932)": "brunt1932_clear_sky",
    "Monteith and Unsworth (1990)": "monteith_unsworth1990_clear_sky",
    "Swinbank (1963)": "swinbank1963_clear_sky",
    "Idso and Jackson (1969)": "idso_jackson1969_clear_sky",
}


def measurements() -> dict[str, np.ndarray]:
    """The data of the station, by column."""
    lines = DATA.read_text(encoding="utf-8").splitlines()
    rows = [line.split(",") for line in lines if not line.startswith("#")]
    table = np.array(rows[1:], dtype=float)
    return {name: table[:, i] for i, name in enumerate(rows[0])}


def sun(m: dict[str, np.ndarray]) -> dict[str, Any]:
    """The Sun at the middle of each minute, the data being dated at its end:
    zenith angles, true and apparent, their cosine and the irradiance outside
    the atmosphere at the distance of the day."""
    hours = m["hour"] + (m["minute"] - 0.5) / 60
    n = Q_(MIDNIGHT + hours / 24, "day")
    declination = F["wmo_declination_of_sun"].evaluate(n=n)
    hour_angle = F["wmo_hour_angle"].evaluate(
        n=n,
        t_UT=Q_(hours % 24, "hour"),
        lamda_E=LONGITUDE,
        alpha=F["wmo_right_ascension_of_sun"].evaluate(n=n),
    )
    place = {"phi": LATITUDE, "delta": declination, "h": hour_angle}
    z = F["zenith_angle"].evaluate(**place)
    # Each expression of the refraction gives no value outside its own range:
    # below 75 degrees, above, and none for a Sun below the horizon.
    air = {"p": Q_(m["pressure"], "hPa"), "t": Q_(m["temp"], "degC"), "z": z}
    high = F["wmo_refraction"].evaluate(**air).to("degree").magnitude
    low = F["wmo_refraction_low_sun"].evaluate(**air).to("degree").magnitude
    refraction = Q_(np.where(np.isnan(high), low, high), "degree")
    distance = F["wmo_sun_earth_distance"].evaluate(n=n)
    relative = F["inverse_square_relative_sun_earth_distance"].evaluate(R=distance)
    return {
        "true": z,
        "apparent": F["apparent_zenith_angle"].evaluate(z=z, r=refraction),
        "cosine": F["cosine_of_zenith_angle"].evaluate(**place),
        "irradiance": (SOLAR_CONSTANT * relative).to(FLUX),
    }


def compute() -> dict[str, Any]:
    """The Sun, the fluxes measured and those of each formula, in W/m2."""
    m = measurements()
    position = sun(m)
    # A shaded or masked thermopile reads slightly below zero at night: set to
    # zero, as the station does before its balance.
    direct, diffuse, upwelling = (
        Q_(np.maximum(m[name], 0), FLUX) for name in ("direct_n", "diffuse", "uw_solar")
    )
    shortwave = F["downwelling_shortwave_flux"].evaluate(
        mu_0=position["cosine"], S_dir=direct, S_diff=diffuse
    )
    longwave = Q_(m["dw_ir"], FLUX)
    net_solar = F["net_downward_shortwave_flux"].evaluate(
        S_down=shortwave, S_up=upwelling
    )
    net_longwave = F["net_downward_longwave_flux"].evaluate(
        L_down=longwave, L_up=Q_(m["uw_ir"], FLUX)
    )
    net = F["net_downward_radiative_flux_from_net_fluxes"].evaluate(
        S_net=net_solar, L_net=net_longwave
    )
    t = Q_(m["temp"], "degC").to("K")
    e = F["vapour_pressure_from_relative_humidity"].evaluate(
        RH=Q_(m["rh"], "percent"), e_s=F["sonntag1990"].evaluate(T=t)
    )
    values = {
        "z": position["true"],
        "I_0": position["irradiance"],
        "T": t,
        "e": e,
        "w": F["prata1996_precipitable_water"].evaluate(T=t, e=e),
    }

    def computed(key: str) -> np.ndarray:
        inputs = {v.identifier: values[v.identifier] for v in F[key].inputs}
        flux: np.ndarray = F[key].evaluate(**inputs).to(FLUX).magnitude
        return flux

    return {
        "m": m,
        "sun": position,
        "sunlit": position["true"].to("degree").magnitude < 90,
        "vapour_pressure": e.to("hPa").magnitude,
        "shortwave": shortwave.to(FLUX).magnitude,
        "longwave": m["dw_ir"],
        "net": net.to(FLUX).magnitude,
        "albedo": F["surface_albedo"].evaluate(S_up=upwelling, S_down=shortwave),
        "solar": {name: computed(key) for name, key in SOLAR.items()},
        "clear_longwave": {name: computed(key) for name, key in LONGWAVE.items()},
    }


def solar_deviations(results: dict[str, Any]) -> dict[str, tuple[float, float]]:
    """The deviation of each formula from the solar radiation measured, in
    per cent: at its maximum, and of the energy of the day."""
    lit, measured = results["sunlit"], results["shortwave"]
    top = int(np.nanargmax(measured))
    return {
        name: (
            100 * float(flux[top] / measured[top] - 1),
            100 * float(np.nansum(flux[lit]) / np.nansum(measured[lit]) - 1),
        )
        for name, flux in results["solar"].items()
    }


def longwave_deviations(results: dict[str, Any]) -> dict[str, tuple[float, float]]:
    """The mean deviation of each formula from the longwave radiation
    measured, in W/m2: the Sun below the horizon, and above."""
    lit = results["sunlit"]
    return {
        name: (
            float(np.mean((flux - results["longwave"])[~lit])),
            float(np.mean((flux - results["longwave"])[lit])),
        )
        for name, flux in results["clear_longwave"].items()
    }


def main(output: str) -> None:
    """Write the fluxes measured along the day and those of the formulas."""
    results = compute()
    m = results["m"]
    hours = m["hour"] + m["minute"] / 60

    # Formatting only: the axes, their labels, the size and the signature;
    # the labels and the grid follow the preset of the documentation.
    documentation = nomo.display.DisplayOptions.DOCUMENTATION
    figure, (left, right) = plt.subplots(1, 2)
    panels = (
        (left, "shortwave", "solar", tuple(SOLAR), "Downwelling solar radiation"),
        (
            right,
            "longwave",
            "clear_longwave",
            ("Prata (1996)", "Angstrom (1918)", "Brutsaert (1975)", "Swinbank (1963)"),
            "Downwelling longwave radiation",
        ),
    )
    label = nomo.display.axis_label
    for axes, measured, formulas, names, title in panels:
        axes.plot(
            hours, results[measured], color="black", linewidth=3, label="measured"
        )
        for name, style in zip(
            names, ("-", "--", "-.", ":", (0, (5, 1))), strict=False
        ):
            axes.plot(hours, results[formulas][name], linestyle=style, label=name)
        axes.set_xlabel(label("Universal time", None, "h", options=documentation))
        axes.set_ylabel(label("Flux", None, "W/m²", options=documentation))
        axes.set_xlim(0, 24)
        axes.set_xticks(range(0, 25, 3))
        axes.set_title(title)
        axes.legend(fontsize="small")
        if documentation.grid:
            axes.grid(alpha=0.3)
    figure.suptitle("Desert Rock (Nevada), 14 June 2024")
    figure.set_size_inches(14, 5.5)
    figure.tight_layout()
    nomo.plot.sign(figure, axes=right)
    # No metadata in the image (the image metadata hook refuses it).
    figure.savefig(output, dpi=90, metadata={"Software": None})


if __name__ == "__main__":
    main(sys.argv[1])
