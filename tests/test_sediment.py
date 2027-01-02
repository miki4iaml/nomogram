# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the sediment and the soil erosion.

Expected values are those of worked examples of the sources, or computed by
independent programs, named in each test.
"""

import math
from typing import Any

import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

Input = tuple[float, str]


def value(name: str, unit: str, /, **inputs: Input) -> float:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    return float(F[name].evaluate(**quantities).to(unit).magnitude)


# --- Motion of the grains ---------------------------------------------


def test_scour_of_a_contraction() -> None:
    # HEC-18 (2012), example 1, p. 6.26: 2800 ft3/s through 40 ft, median
    # diameter of 15 mm. The source finds 3.2 m.
    grain = 1.25 * 0.015
    flow: dict[str, Input] = {
        "n": (0.040 * grain ** (1 / 6), "1"),
        "Q": (2800, "ft^3/s"),
        "W": (40, "ft"),
    }
    bed: dict[str, Input] = {"theta_c": (0.039, "1"), "D": (grain, "m")}
    depth = value(
        "scoured_depth_of_a_contracted_channel", "m", S_s=(2.65, "1"), **flow, **bed
    )
    assert depth == pytest.approx(3.2, abs=0.05)
    # At that depth the flow pulls the bed just enough to move the grains.
    speed = Q_(2800, "ft^3/s").to("m^3/s").magnitude / (40 * 0.3048 * depth)
    assert value(
        "bed_shear_stress_from_manning",
        "Pa",
        rho=(1000, "kg/m^3"),
        n=flow["n"],
        V=(speed, "m/s"),
        y=(depth, "m"),
    ) == pytest.approx(
        value(
            "shields1936_critical_shear_stress",
            "Pa",
            rho_s=(2650, "kg/m^3"),
            rho=(1000, "kg/m^3"),
            **bed,
        ),
        rel=1e-9,
    )


# --- Bedload ----------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "threshold", "expected"),
    [
        ("meyer_peter_muller1948_bedload_rate", 0.047, 0.0976121),
        ("wong_parker2006_bedload_rate", 0.0495, 0.0450534),
    ],
)
def test_bedload_starts_at_a_threshold(
    name: str, threshold: float, expected: float
) -> None:
    assert value(name, "1", theta=(0.1, "1")) == pytest.approx(expected, rel=1e-5)
    assert value(name, "1", theta=(threshold, "1")) == 0
    assert value(name, "1", theta=(threshold / 2, "1")) == 0


def test_bedload_of_the_example_of_hds6() -> None:
    # HDS-6 (2001), p. 4.38 and 4.39: 137 t a day and a meter.
    mean, d90 = 0.00201, 0.0028
    whole = value(
        "shields_parameter_of_a_uniform_flow",
        "1",
        y=(2.99, "m"),
        S=(0.0005, "1"),
        S_s=(2.65, "1"),
        D=(mean, "m"),
    )
    theta = value(
        "grain_shields_parameter",
        "1",
        theta=(whole, "1"),
        r_b=(0.84, "1"),
        n_b=(0.014, "1"),
        D_90=(d90, "m"),
    )
    rate = value(
        "bedload_rate_per_unit_width",
        "m^2/day",
        q_star=(
            value("meyer_peter_muller1948_bedload_rate", "1", theta=(theta, "1")),
            "1",
        ),
        S_s=(2.65, "1"),
        D=(mean, "m"),
    )
    assert rate * 2.65 == pytest.approx(137, rel=0.02)


# --- Hydraulic geometry -----------------------------------------------


def test_width_depth_and_velocity_give_the_discharge() -> None:
    # Leopold and Maddock (1953), figure 3B: about 245 ft, 1.7 ft and 2.4 ft/s
    # for 1000 ft3/s; the exponents are the means at a station, p. 9.
    flow = Q_(1000, "ft^3/s").to("m^3/s").magnitude
    product = 1.0
    for part, unit, size, name, exponent in (
        ("width", "ft", 245, "a", "b"),
        ("depth", "ft", 1.7, "c", "f"),
        ("velocity", "ft/s", 2.4, "k", "m"),
    ):
        power = {"b": 0.26, "f": 0.40, "m": 0.34}[exponent]
        coefficient = size * 0.3048 / flow**power
        found = value(
            f"leopold_maddock1953_river_{part}",
            unit,
            **{
                name: (coefficient, "1"),
                "Q": (1000, "ft^3/s"),
                exponent: (power, "1"),
            },
        )
        assert found == pytest.approx(size, rel=1e-12)
        product *= found
    assert product == pytest.approx(1000, rel=0.001)


# --- Soil loss --------------------------------------------------------


@pytest.mark.parametrize(
    ("percent", "steepness", "exponent"),
    [(5, 0.569326, 0.400920), (12, 1.501640, 0.545707), (30, 4.327444, 0.658085)],
)
def test_slope_factors(percent: float, steepness: float, exponent: float) -> None:
    # Computed with the equations of InVEST, written with the angle.
    slope: Input = (percent / 100, "1")
    assert value("rusle2_slope_steepness_factor", "1", p=slope) == pytest.approx(
        steepness, rel=1e-5
    )
    assert value(
        "rusle2_slope_length_exponent", "1", p=slope, c=(1, "1")
    ) == pytest.approx(exponent, rel=1e-5)


def test_the_factors_are_one_for_the_plot_of_reference() -> None:
    nine: Input = (0.09, "1")
    for name in (
        "rusle2_slope_steepness_factor",
        "rusle2_interrill_slope_steepness_factor",
    ):
        assert value(name, "1", p=nine) == pytest.approx(1, abs=0.02)


def test_universal_soil_loss_equation() -> None:
    ones: dict[str, Input] = dict.fromkeys("LSCP", (1.0, "1"))
    plot = value(
        "universal_soil_loss_equation", "t/ha/yr", R=(1000, "1"), K=(0.03, "1"), **ones
    )
    assert plot == pytest.approx(30, rel=1e-12)
    assert plot == pytest.approx(
        value(
            "storm_soil_loss_of_a_unit_plot", "t/ha", EI_30=(1000, "1"), K=(0.03, "1")
        )
    )


def test_the_two_shields_parameters_are_not_interchangeable() -> None:
    assert not feeds("GrainShieldsParameter", "ShieldsParameter")


def test_grains_that_float_have_no_value() -> None:
    assert math.isnan(
        value(
            "shields_parameter_of_a_uniform_flow",
            "1",
            y=(1, "m"),
            S=(0.001, "1"),
            S_s=(1, "1"),
            D=(0.01, "m"),
        )
    )


# --- Search -----------------------------------------------------------


def test_the_formulas_are_found_by_their_trade_names() -> None:
    for words, key in (
        ("Shields", "shields1936_critical_shear_stress"),
        ("bedload", "meyer_peter_muller1948_bedload_rate"),
        ("Meyer-Peter", "meyer_peter_muller1948_bedload_rate"),
        ("scour", "scoured_depth_of_a_contracted_channel"),
        ("hydraulic geometry", "leopold_maddock1953_river_width"),
        ("Shields number", "shields_parameter_of_a_uniform_flow"),
        ("soil erodibility", "universal_soil_loss_equation"),
        ("rainfall erosivity", "universal_soil_loss_equation"),
        ("USLE", "universal_soil_loss_equation"),
        ("soil erosion", "universal_soil_loss_equation"),
        ("LS factor", "rusle2_slope_steepness_factor"),
    ):
        assert key in {f.key for f in CATALOG.search(words).formulations}, words
