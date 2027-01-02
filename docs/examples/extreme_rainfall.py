# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""One rain of ten years by the formulas of several countries.

``docs/extreme-rainfall.md`` states the values this script computes (a test
checks them) and shows its figure.

Run from the repository (extra ``viz`` installed)::

    uv run python docs/examples/extreme_rainfall.py docs/images/extreme-rainfall.png
"""

import sys
from typing import Any

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

import nomogram as nomo
from nomogram.catalog import catalog
from nomogram.units import Q_

mpl.use("Agg")  # render to a file, without a display

F = catalog().formulations
TEN_YEARS = Q_(10, "year")
#: The formulas of the page, by the name of its table.
RELATIONS = {
    "India (Kothyari et al. 1990)": "kothyari1990_intensity_india_without_depth",
    "Northern India (Ram Babu et al. 2006)": "ram_babu2006_intensity_northern_india",
    "Western India (Ram Babu et al. 2006)": "ram_babu2006_intensity_western_india",
    "Southern India (Ram Babu et al. 2006)": "ram_babu2006_intensity_southern_india",
    "Sweden (Dahlström 2010)": "dahlstrom2010_intensity_sweden",
    "Sweden (Dahlström 2021)": "dahlstrom2021_depth_sweden",
    "London (Dahlström 2021)": "dahlstrom2021_depth_london",
}
#: The Spanish norm gives the shape only: the ratio to the intensity of the day.
SPAIN = "norma_5_2_ic_intensity_factor"


def intensities(hours: Any, period: Any = TEN_YEARS) -> dict[str, Any]:
    """Intensity (mm/h) of each formula for durations in hours."""
    duration = Q_(np.asarray(hours, dtype=float), "hour")
    found = {}
    for name, key in RELATIONS.items():
        value = F[key].evaluate(T=period, t=duration)
        if F[key].output.kind == "MaximumRainfallDepth":
            value = F["astee2017_mean_rainfall_intensity"].evaluate(h=value, d=duration)
        found[name] = value.to("mm/h").magnitude
    return found


def spanish_shape(hours: Any, index: float) -> Any:
    """Intensity over that of 24 hours, by the norm, for a torrentiality index."""
    ratio = [
        F[SPAIN].evaluate(r=Q_(index, ""), t=Q_(t, "hour")).magnitude
        for t in (np.asarray(hours, dtype=float), 24.0)
    ]
    return ratio[0] / ratio[1]


def main(output: str) -> None:
    """Draw the intensities, then their shapes, to ``output``."""
    documentation = nomo.display.DisplayOptions.DOCUMENTATION
    hours = np.geomspace(1, 24, 100)
    values = intensities(hours)
    figure, (left, right) = plt.subplots(1, 2)
    styles = ("-", "--", "-.", ":", (0, (5, 1)), (0, (3, 1, 1, 1)), (0, (1, 1)))
    for (name, value), style in zip(values.items(), styles, strict=True):
        left.plot(hours, value, linestyle=style, label=name)
        right.plot(hours, value / value[-1], linestyle=style, label=name)
    right.plot(hours, spanish_shape(hours, 10), color="black", label="Spain, index 10")
    label = nomo.display.axis_label
    left.set_ylabel(label("Mean intensity", None, "mm/h", options=documentation))
    right.set_ylabel("Intensity over that of 24 hours")
    left.set_title("Intensity of the rain of ten years")
    right.set_title("Its shape")
    for axes in (left, right):
        axes.set_xscale("log")
        axes.set_yscale("log")
        axes.set_xlim(1, 24)
        axes.set_xticks([1, 2, 3, 6, 12, 24], ["1", "2", "3", "6", "12", "24"])
        axes.minorticks_off()
        axes.set_xlabel(label("Duration", None, "h", options=documentation))
        axes.legend(fontsize="small")
        axes.grid(alpha=0.3)
    left.set_yticks([3, 5, 10, 20, 50], ["3", "5", "10", "20", "50"])
    right.set_yticks([1, 2, 5, 10, 15], ["1", "2", "5", "10", "15"])
    figure.set_size_inches(14, 5.5)
    figure.tight_layout()
    nomo.plot.sign(figure, axes=right)
    # No metadata in the image (the image metadata hook refuses it).
    figure.savefig(output, dpi=90, metadata={"Software": None})


if __name__ == "__main__":
    main(sys.argv[1])
