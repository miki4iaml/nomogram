# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the groundwater and the wells.

Expected values are printed by the sources or computed by independent
programs, named in each test.
"""

import math
from typing import Any

import mpmath
import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

Input = tuple[float, str]


def value(name: str, unit: str, /, **inputs: Input) -> float:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    return float(F[name].evaluate(**quantities).to(unit).magnitude)


# --- Flow and storage -------------------------------------------------


def test_transmissivity_and_darcy() -> None:
    # Heath (1983), p. 26: 50 m/d over 100 m.
    transmissivity = value(
        "aquifer_transmissivity", "m^2/day", K=(50, "m/day"), b=(100, "m")
    )
    assert transmissivity == pytest.approx(5000, rel=1e-12)
    discharge = value(
        "darcy1856_groundwater_discharge",
        "m^3/day",
        K=(50, "m/day"),
        A=(100 * 1000, "m^2"),
        i=(0.001, "1"),
    )
    assert discharge == pytest.approx(transmissivity * 1000 * 0.001, rel=1e-12)


def test_storage_coefficient() -> None:
    result = value(
        "aquifer_storage_coefficient", "1", V=(200, "m^3"), A=(1, "km^2"), s=(2, "m")
    )
    assert result == pytest.approx(1e-4, rel=1e-12)


def test_kozeny_carman_is_a_permeability_times_the_fluid() -> None:
    water: dict[str, Input] = {"rho": (1000, "kg/m^3"), "mu": (1e-3, "Pa*s")}
    result = value(
        "kozeny_carman_hydraulic_conductivity",
        "m/s",
        n_e=(0.3, "1"),
        D_m=(1, "mm"),
        **water,
    )
    permeability = 0.3**3 / (180 * 0.7**2) * 1e-6
    assert result == pytest.approx(
        value(
            "hydraulic_conductivity_from_permeability",
            "m/s",
            k=(permeability, "m^2"),
            **water,
        ),
        rel=1e-12,
    )
    assert result == pytest.approx(0.0030020357, rel=1e-8)


# --- Wells ------------------------------------------------------------


def test_well_function_against_the_exponential_integral() -> None:
    u = np.concatenate([np.logspace(-8, 0, 60), np.linspace(1.01, 100, 400)])
    result = F["kumbhakar2024_well_function"].evaluate(u=Q_(u, "1"))
    exact = np.array([float(mpmath.e1(x)) for x in u])
    # The source announces 0.05 %; the largest deviation is 0.052 %, near 2.
    assert np.max(np.abs(np.asarray(result.magnitude) / exact - 1)) < 5.2e-4
    assert math.isnan(value("kumbhakar2024_well_function", "1", u=(0, "1")))


def test_theis_drawdown() -> None:
    # Computed by anaflow 1.2.0, with the exponential integral itself.
    test: dict[str, Input] = {
        "Q": (0.01, "m^3/s"),
        "T": (1e-3, "m^2/s"),
        "S": (1e-4, "1"),
        "r": (30, "m"),
    }
    for hours, expected in ((1, 3.5843272), (24, 6.1085835)):
        assert value(
            "theis1935_drawdown", "m", t=(hours, "hour"), **test
        ) == pytest.approx(expected, rel=1e-6)
    # Lohman (1972), table 6: drawdowns in a theoretical aquifer.
    aquifer: dict[str, Input] = {
        "Q": (96000, "ft^3/day"),
        "T": (13700, "ft^2/day"),
        "S": (2e-4, "1"),
    }
    for feet, minutes, printed in ((200, 1, 0.66), (200, 10, 1.86), (400, 1, 0.16)):
        assert value(
            "theis1935_drawdown", "ft", r=(feet, "ft"), t=(minutes, "min"), **aquifer
        ) == pytest.approx(printed, abs=0.02)


def test_cooper_jacob_leaves_out_the_terms_of_the_series() -> None:
    test: dict[str, Input] = {
        "Q": (0.01, "m^3/s"),
        "T": (1e-3, "m^2/s"),
        "S": (1e-4, "1"),
        "r": (30, "m"),
        "t": (1, "hour"),
    }
    u = 30**2 * 1e-4 / (4 * 1e-3 * 3600)
    difference = value("theis1935_drawdown", "m", **test) - value(
        "cooper_jacob1946_drawdown", "m", **test
    )
    assert difference == pytest.approx(
        0.01 / (4 * math.pi * 1e-3) * (u - u**2 / 4), rel=1e-3
    )


def test_steady_pumping_tests() -> None:
    # Wells at 10 m and 100 m: computed by anaflow 1.2.0 for the confined
    # aquifer, by integration of the equation of flow with SciPy for the other.
    wells: dict[str, Input] = {"r_1": (10, "m"), "r_2": (100, "m")}
    assert value(
        "thiem1906_confined_transmissivity",
        "m^2/s",
        Q=(0.01, "m^3/s"),
        s_1=(5.4131738, "m"),
        s_2=(1.7484958, "m"),
        **wells,
    ) == pytest.approx(1e-3, rel=1e-7)
    assert value(
        "thiem1906_unconfined_hydraulic_conductivity",
        "m/s",
        Q=(0.02, "m^3/s"),
        h_1=(15, "m"),
        h_2=(15.48091444, "m"),
        **wells,
    ) == pytest.approx(1e-3, rel=1e-7)


def test_pumping_test_of_wichita() -> None:
    # Lohman (1972), p. 12: the drawdowns observed, 26.8 ft of water, then
    # 1000 US gallons a minute and 3.40 ft over a tenfold distance.
    for observed, corrected in ((5.91, 5.26), (4.58, 4.19)):
        assert value(
            "jacob1963_corrected_drawdown", "ft", s=(observed, "ft"), b=(26.8, "ft")
        ) == pytest.approx(corrected, abs=0.005)
    assert value(
        "thiem1906_confined_transmissivity",
        "ft^2/day",
        Q=(1000 * 231 * 0.0254**3, "m^3/min"),
        r_1=(100, "ft"),
        r_2=(1000, "ft"),
        s_1=(4.05, "ft"),
        s_2=(0.65, "ft"),
    ) == pytest.approx(20700, rel=0.005)
    assert math.isnan(
        value("jacob1963_corrected_drawdown", "m", s=(6, "m"), b=(5, "m"))
    )


# --- Search -----------------------------------------------------------


def test_the_formulas_are_found_by_their_trade_names() -> None:
    for words, key in (
        ("Theis", "theis1935_drawdown"),
        ("pumping test", "thiem1906_confined_transmissivity"),
        ("Dupuit", "thiem1906_unconfined_hydraulic_conductivity"),
        ("Kozeny-Carman", "kozeny_carman_hydraulic_conductivity"),
        ("E1", "kumbhakar2024_well_function"),
        ("Darcy's law", "darcy1856_groundwater_discharge"),
        ("Cooper-Jacob", "cooper_jacob1946_drawdown"),
        ("cone of depression", "theis1935_drawdown"),
    ):
        assert key in {f.key for f in CATALOG.search(words).formulations}
