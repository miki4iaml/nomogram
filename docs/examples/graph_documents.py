# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The documents the graph figures of the documentation are drawn from:
the loop of COARE 3.6, a branch of the tree of kinds, and the kinds and the
chain of formulations of the family of contrails, as ``nomogram.graph``
exports them.

They are written as JSON in ``data/graphs/``, beside this script. A test
compares them with fresh exports, so that a figure never shows what the
catalog no longer says; ``graph_figures.py`` draws the figures from them,
with protee, outside nomogram's lock. They are also examples of the format
``protee-node-link/0`` for whoever reads it.

Run from the repository::

    uv run python docs/examples/graph_documents.py
"""

import json
import sys
from pathlib import Path
from typing import Any

from nomogram.catalog import catalog
from nomogram.graph import kind_graph, system_graph
from nomogram.systems import Equation, System

DATA = Path(__file__).resolve().parent / "data" / "graphs"
#: The system whose loop docs/coare-system.md draws.
SYSTEM = "coare36_surface_layer"
#: The kinds of the branch drawn in docs/graphs.md.
BRANCH = ["RelativeHumidity", "RelativeHumidityWithRespectToIce"]
#: The kinds the family contrail adds, drawn in docs/contrails.md, with
#: the slope of the mixing line, a kind of QUDT it takes.
CONTRAIL = [
    "OverallPropulsionEfficiency",
    "LowerHeatingValue",
    "EmissionIndexOfWaterVapour",
    "ContrailFactor",
    "ContrailAvailableMoisturePerDegree",
    "MixingLineSlope",
    "SaturationVapourPressureSlopeOverWater",
    "SaturationVapourPressureSlopeOverIce",
    "ContrailMaximumThresholdTemperature",
    "ContrailMaximumThresholdTemperatureWithRespectToIce",
    "ContrailThresholdTemperature",
    "ContrailThresholdTemperatureWithRespectToIce",
    "ContrailPlumeWaterSaturationOnsetTemperature",
    "ContrailPlumeWaterSaturationEndTemperature",
    "ContrailPlumeIceSaturationOnsetTemperature",
    "ContrailPlumeIceSaturationEndTemperature",
    "ContrailCriticalTemperatureAtFixedMixing",
    "ContrailCriticalRelativeHumidity",
]
#: The chain of formulations of docs/contrails.md, from the engine and the
#: fuel to the threshold temperature and the critical relative humidity.
CHAIN = [
    "schumann1996_overall_propulsion_efficiency",
    "schumann1996_emission_index_water_vapour",
    "schumann1996_mixing_line_slope",
    "schumann1996_maximum_threshold_temperature_liquid",
    "schumann1996_threshold_temperature_liquid",
    "schumann2012_critical_relative_humidity",
]


def chain_system() -> System:
    """The chain of the guide to contrails, as a system without a loop,
    built for the figure, each equation solved in turn."""
    formulations = catalog().formulations
    return System(
        key="contrail_chain",
        label="From the engine and the fuel to the threshold of contrail formation",
        equations=tuple(Equation(formulations[key]) for key in CHAIN),
        start={},
    )


def documents() -> dict[str, dict[str, Any]]:
    """The four documents, by the name of their file."""
    return {
        "coare36-surface-layer": system_graph(SYSTEM),
        "kinds-relative-humidity": kind_graph(BRANCH),
        "kinds-contrail": kind_graph(CONTRAIL),
        "contrail-chain": system_graph(chain_system()),
    }


def text(document: dict[str, Any]) -> str:
    """The JSON text of a document, as written in ``data/graphs/``."""
    return json.dumps(document, ensure_ascii=False, indent=1) + "\n"


def main(directory: str | None = None) -> None:
    target = DATA if directory is None else Path(directory)
    target.mkdir(parents=True, exist_ok=True)
    for name, document in documents().items():
        (target / f"{name}.json").write_text(
            text(document), encoding="utf-8", newline="\n"
        )


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
