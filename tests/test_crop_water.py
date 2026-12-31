# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the crops and the water they find.

Expected values are those of the examples of FAO-56 Rev. 1 (Pereira et al.
2025), or computed by independent programs, named in each test.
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


@pytest.mark.parametrize(
    ("wind", "humidity", "expected"), [(1.3, 75, 1.07), (4.6, 44, 1.30)]
)
def test_crop_coefficient_for_the_climate(
    wind: float, humidity: float, expected: float
) -> None:
    # Example 6.6: maize 2 m high, near Taipei and near Mocha.
    assert value(
        "crop_coefficient_adjusted_for_climate",
        "1",
        K_tab=(1.20, "1"),
        u_2=(wind, "m/s"),
        RH_min=(humidity, "percent"),
        h=(2, "m"),
    ) == pytest.approx(expected, abs=0.005)


def test_largest_coefficient_and_ground_cover() -> None:
    # Example 7.4: cotton 1 m high in an arid climate.
    basal: Input = (0.9, "1")
    height: Input = (1, "m")
    largest = value(
        "maximum_crop_coefficient",
        "1",
        K_cb=basal,
        u_2=(3, "m/s"),
        RH_min=(20, "percent"),
        h=height,
    )
    assert largest == pytest.approx(1.30, abs=0.005)
    assert value(
        "fraction_of_soil_covered_by_a_crop",
        "1",
        K_cb=basal,
        K_cmin=(0.15, "1"),
        K_cmax=(largest, "1"),
        h=height,
    ) == pytest.approx(0.53, abs=0.005)


def test_largest_coefficient_exceeds_the_basal_one() -> None:
    # A calm and humid climate: the second branch of the maximum.
    assert value(
        "maximum_crop_coefficient",
        "1",
        K_cb=(1.15, "1"),
        u_2=(1, "m/s"),
        RH_min=(80, "percent"),
        h=(2, "m"),
    ) == pytest.approx(1.20, rel=1e-12)


@pytest.mark.parametrize(
    ("evaporated", "expected"),
    [(0, 1), (4.73, 1), (9.45, 0.96), (13.98, 0.55), (16.57, 0.31), (20, 0)],
)
def test_reduction_of_the_evaporation(evaporated: float, expected: float) -> None:
    # Example 7.3: a bare loam, day after day.
    assert value(
        "soil_evaporation_reduction",
        "1",
        D_e=(evaporated, "mm"),
        REW=(9, "mm"),
        TEW=(20, "mm"),
    ) == pytest.approx(expected, abs=0.005)


def test_evaporation_stops_when_the_layer_is_dry() -> None:
    assert math.isnan(
        value(
            "soil_evaporation_reduction",
            "1",
            D_e=(21, "mm"),
            REW=(9, "mm"),
            TEW=(20, "mm"),
        )
    )


def test_water_held_by_a_soil() -> None:
    # Example 8.2: a silt, and roots down to 0.8 m.
    soil: dict[str, Input] = {"theta_FC": (0.32, "1"), "theta_WP": (0.12, "1")}
    total = value("total_available_water", "mm", Z_r=(0.8, "m"), **soil)
    assert total == pytest.approx(160, rel=1e-12)
    readily = value("readily_available_water", "mm", p=(0.4, "1"), TAW=(total, "mm"))
    assert readily == pytest.approx(64, rel=1e-12)
    # The same soil, computed by hand.
    evaporable = value("total_evaporable_water", "mm", Z_e=(0.1, "m"), **soil)
    assert evaporable == pytest.approx(26, rel=1e-12)


@pytest.mark.parametrize(
    ("depletion", "stress", "actual"),
    [
        (55.0, 1.00, 5.5),
        (66.0, 0.98, 5.4),
        (71.4, 0.92, 5.1),
        (76.5, 0.87, 4.8),
    ],
)
def test_crop_that_lacks_water(depletion: float, stress: float, actual: float) -> None:
    # Example 8.2: a tomato crop left without water.
    coefficient = value(
        "water_stress_coefficient",
        "1",
        D_r=(depletion, "mm"),
        RAW=(64, "mm"),
        TAW=(160, "mm"),
    )
    assert coefficient == pytest.approx(stress, abs=0.005)
    crop: dict[str, Input] = {"K_c": (1.1, "1"), "ET_o": (5, "mm/day")}
    assert value(
        "crop_evapotranspiration_under_water_stress",
        "mm/day",
        K_s=(coefficient, "1"),
        **crop,
    ) == pytest.approx(actual, abs=0.05)
    assert value("crop_evapotranspiration", "mm/day", **crop) == pytest.approx(5.5)


def test_part_taken_without_stress() -> None:
    fraction = "depletion_fraction_from_evapotranspiration"
    tabulated: Input = (0.5, "1")
    assert value(fraction, "1", p_tab=tabulated, ET_c=(5, "mm/day")) == pytest.approx(
        0.5
    )
    assert value(fraction, "1", p_tab=tabulated, ET_c=(8, "mm/day")) == pytest.approx(
        0.38
    )


def test_rainfall_that_saturates_a_canopy() -> None:
    # By the form of Valente et al. (1997) as coded in hydrotools (NOAA),
    # the same without throughfall nor trunks.
    canopy: dict[str, Input] = {"p": (0, "1"), "p_t": (0, "1"), "S": (1.2, "mm")}
    name = "gash1979_canopy_saturation_rainfall"
    assert value(
        name, "mm", R=(5, "mm/hour"), E=(0.2, "mm/hour"), **canopy
    ) == pytest.approx(1.224660, abs=1e-6)
    # With throughfall and trunks: -25 ln(1 - 0.2/4.25).
    assert value(
        name,
        "mm",
        R=(5, "mm/hour"),
        E=(0.2, "mm/hour"),
        S=(1, "mm"),
        p=(0.1, "1"),
        p_t=(0.05, "1"),
    ) == pytest.approx(1.205053, abs=1e-6)
    # Without evaporation, the canopy fills up with its own capacity.
    assert value(
        name, "mm", R=(5, "mm/hour"), E=(1e-6, "mm/hour"), **canopy
    ) == pytest.approx(1.2, rel=1e-6)
    # An evaporation above the rain that it catches never lets it fill up.
    assert math.isnan(value(name, "mm", R=(5, "mm/hour"), E=(6, "mm/hour"), **canopy))


def test_the_formulas_are_found_by_their_trade_names() -> None:
    for words, key in (
        ("ETc", "crop_evapotranspiration"),
        ("Kc", "crop_evapotranspiration"),
        ("Kcb", "maximum_crop_coefficient"),
        ("Ks", "water_stress_coefficient"),
        ("permanent wilting point", "total_available_water"),
        ("Kc mid", "crop_coefficient_adjusted_for_climate"),
        ("TAW", "total_available_water"),
        ("soil water reserve", "total_available_water"),
        ("interception", "gash1979_canopy_saturation_rainfall"),
    ):
        assert key in {f.key for f in CATALOG.search(words).formulations}
