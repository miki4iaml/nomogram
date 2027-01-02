# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the rivers, the canals and the weirs.

Expected values are printed by the sources or computed by independent
programs, named in each test.
"""

import math
from typing import Any

import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

Input = tuple[float, str]


def value(name: str, unit: str, /, **inputs: Input) -> float:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    return float(F[name].evaluate(**quantities).to(unit).magnitude)


# --- Speed and discharge ----------------------------------------------


def test_manning_mean_velocity() -> None:
    # Computed by fluids 1.3.1; TR-55, example 3-1, prints 2.05 ft/s.
    assert value(
        "manning_mean_velocity",
        "m/s",
        R=(0.2859, "m"),
        S=(0.005236, "1"),
        n=(0.03, "1"),
    ) == pytest.approx(1.0467781958, rel=1e-9)
    assert value(
        "manning_mean_velocity", "ft/s", R=(0.957, "ft"), S=(0.005, "1"), n=(0.05, "1")
    ) == pytest.approx(2.05, abs=0.01)


def test_manning_discharge_and_conveyance() -> None:
    # HEC-22 (2024), example 6.1: 55.7 ft3/s for a slope of 0.01.
    section: dict[str, Input] = {
        "A": (11.8, "ft^2"),
        "R": (0.93, "ft"),
        "n": (0.03, "1"),
    }
    discharge = value("manning_discharge", "ft^3/s", S=(0.01, "1"), **section)
    assert discharge == pytest.approx(55.7, abs=0.1)
    conveyance = value("manning_conveyance", "ft^3/s", **section)
    assert conveyance * math.sqrt(0.01) == pytest.approx(discharge, rel=1e-9)


def test_chezy_and_its_links() -> None:
    # Computed by fluids 1.3.1.
    chezy = value("chezy_coefficient_from_manning", "1", R=(5, "m"), n=(0.05, "1"))
    assert chezy == pytest.approx(26.1532097, rel=1e-8)
    assert value(
        "chezy_mean_velocity", "m/s", C=(26.153, "1"), R=(5, "m"), S=(0.001, "1")
    ) == pytest.approx(1.84929636, rel=1e-8)


def test_the_three_velocities_agree() -> None:
    bed: dict[str, Input] = {"R": (1.5, "m"), "S": (0.0008, "1")}
    chezy = value("chezy_coefficient_from_manning", "1", R=(1.5, "m"), n=(0.03, "1"))
    friction = 8 * 9.81 / chezy**2
    assert value(
        "chezy_coefficient_from_friction_factor", "1", f=(friction, "1")
    ) == pytest.approx(chezy, rel=1e-12)
    by_manning = value("manning_mean_velocity", "m/s", n=(0.03, "1"), **bed)
    by_chezy = value("chezy_mean_velocity", "m/s", C=(chezy, "1"), **bed)
    by_darcy = value("darcy_weisbach_mean_velocity", "m/s", f=(friction, "1"), **bed)
    assert by_chezy == pytest.approx(by_manning, rel=1e-12)
    assert by_darcy == pytest.approx(by_manning, rel=1e-12)


# --- Friction ---------------------------------------------------------


@pytest.mark.parametrize(
    ("reynolds", "roughness", "fluids"),
    [
        (1e5, 1e-3, 0.0221745359),
        (1e6, 1e-4, 0.0134414377),
        (1e4, 0.05, 0.0738012756),
    ],
)
def test_colebrook(reynolds: float, roughness: float, fluids: float) -> None:
    f = value("colebrook_friction_factor", "1", Re=(reynolds, "1"), e=(roughness, "1"))
    root = math.sqrt(f)
    argument = 2.51 / (reynolds * root) + roughness / 3.71
    assert 1 / root == pytest.approx(-2 * math.log10(argument), rel=1e-9)
    # fluids 1.3.1 takes 3.7 where the source prints 3.71.
    assert f == pytest.approx(fluids, rel=2e-3)


def test_colebrook_is_for_turbulent_flows() -> None:
    assert math.isnan(
        value("colebrook_friction_factor", "1", Re=(2000, "1"), e=(0.001, "1"))
    )


def test_velocity_in_a_pipe() -> None:
    # The friction factor cancels in an exact solution, for a pipe of 0.3 m.
    diameter, slope, roughness, viscosity = 0.3, 0.01, 1e-3, 1.2e-6
    speed = math.sqrt(2 * 9.81 * diameter * slope)
    exact = (
        -2
        * speed
        * math.log10(roughness / 3.71 + 2.51 * viscosity / (diameter * speed))
    )
    solution = CATALOG.systems["pipe_or_channel_velocity"].evaluate(
        R=Q_(diameter / 4, "m"),
        S=Q_(slope, "1"),
        e=Q_(roughness, "1"),
        nu=Q_(viscosity, "m^2/s"),
    )
    assert float(solution.values["V"].to("m/s").magnitude) == pytest.approx(
        exact, rel=1e-8
    )


def test_roughness_of_the_grains() -> None:
    # 0.034 D^(1/6) in feet, the other form of the source: 1.1 % apart.
    metric = value("laursen1963_manning_coefficient_from_grains", "1", D_50=(20, "mm"))
    assert metric == pytest.approx(0.034 * (0.020 / 0.3048) ** (1 / 6), rel=0.015)


# --- Critical flow ----------------------------------------------------


def test_froude_number() -> None:
    # Computed by fluids 1.3.1, with g = 9.80665 m/s2.
    assert value("froude_number", "1", V=(3, "m/s"), y=(0.8, "m")) == pytest.approx(
        1.0710652 * math.sqrt(9.80665 / 9.81), rel=1e-7
    )


def test_critical_flow_has_the_least_energy() -> None:
    # Found by a search of the least of y + q^2 / (2 g y^2).
    depths = [0.5 + 1e-5 * i for i in range(50_000)]
    energy, depth = min((y + 4 / (2 * 9.81 * y**2), y) for y in depths)
    critical = value("critical_depth", "m", q=(2, "m^2/s"))
    assert critical == pytest.approx(depth, abs=1e-4)
    assert value("minimum_specific_energy", "m", y_c=(critical, "m")) == pytest.approx(
        energy, rel=1e-8
    )
    assert value(
        "froude_number", "1", V=(2 / critical, "m/s"), y=(critical, "m")
    ) == pytest.approx(1, rel=1e-9)


def test_backwater_of_a_sill() -> None:
    # HDS-6, section 2.14.5, p. 2.77 to 2.79: 0.93 m2/s over a sill of 1.22 m
    # gives 0.45, 1.89 and 1.87 m.
    unit_discharge = (0.93, "m^2/s")
    critical = value("critical_depth", "m", q=unit_discharge)
    assert critical == pytest.approx(0.45, abs=0.006)
    head = 1.22 + value("minimum_specific_energy", "m", y_c=(critical, "m"))
    assert head == pytest.approx(1.89, abs=0.005)
    depth = value(
        "subcritical_depth_from_specific_energy",
        "m",
        H=(head, "m"),
        q=unit_discharge,
    )
    assert depth == pytest.approx(1.87, abs=0.006)
    assert depth > critical


# --- Weirs and gauging stations ---------------------------------------


def test_ideal_weir_is_critical_on_its_crest() -> None:
    discharge = value("ideal_weir_discharge", "m^3/s", L=(2, "m"), h=(0.6, "m"))
    assert value("critical_depth", "m", q=(discharge / 2, "m^2/s")) == pytest.approx(
        0.4, rel=1e-9
    )
    assert value(
        "weir_discharge", "m^3/s", C_w=(0.385, "1"), L=(2, "m"), h=(0.6, "m")
    ) == pytest.approx(discharge, rel=1e-3)


@pytest.mark.parametrize(
    ("ratio", "reduction"),
    [(0, 1), (0.2, 0.964569), (0.5, 0.845386), (0.8, 0.616307), (1, 0)],
)
def test_submerged_weir(ratio: float, reduction: float) -> None:
    # Computed by pyopenchannel, commit b823f242.
    assert value(
        "submerged_weir_discharge",
        "m^3/s",
        Q=(3, "m^3/s"),
        h_1=(0.5, "m"),
        h_2=(0.5 * ratio, "m"),
    ) == pytest.approx(3 * reduction, abs=3e-6)


def test_rating_curve() -> None:
    # Kennedy (1984), p. 6: Q = 125 (G - e)^1.7 in feet, its coefficient
    # written here for meters.
    coefficient = 125 * 0.3048**3 / 0.3048**1.7
    curve: dict[str, Input] = {
        "e": (1, "ft"),
        "P": (coefficient, "1"),
        "b": (1.7, "1"),
    }
    assert value(
        "kennedy1984_rating_curve", "ft^3/s", G=(3, "ft"), **curve
    ) == pytest.approx(125 * 2**1.7, rel=1e-9)
    assert math.isnan(
        value("kennedy1984_rating_curve", "ft^3/s", G=(0.5, "ft"), **curve)
    )


# --- Search -----------------------------------------------------------


def test_the_formulas_are_found_by_their_trade_names() -> None:
    for words, key in (
        ("Strickler", "manning_mean_velocity"),
        ("Colebrook-White", "colebrook_friction_factor"),
        ("stage-discharge relation", "kennedy1984_rating_curve"),
        ("broad-crested weir", "weir_discharge"),
        ("Darcy-Weisbach", "darcy_weisbach_mean_velocity"),
    ):
        assert key in {f.key for f in CATALOG.search(words).formulations}
