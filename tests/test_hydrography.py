# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Hydrography: reduction of soundings, uncertainties of a survey."""

from math import exp
from statistics import NormalDist
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations


def metres(key: str, **inputs: Any) -> Any:
    return F[key].evaluate(**inputs).to("m").magnitude


def test_a_sounding_is_reduced_and_may_dry() -> None:
    level = Q_(np.array([3.2, -0.3]), "m")
    found = metres("reduced_depth", d_m=Q_(2.0, "m"), h_w=level)
    assert found == pytest.approx([-1.2, 2.3])


def test_the_vertical_uncertainty_accepted_by_an_order() -> None:
    # Order 1a of S-44: 0.5 m near the surface, 1.3 % of the depth far below.
    depth = Q_(np.array([0.0, 40.0, 4000.0]), "m")
    found = metres(
        "iho_s44_maximum_vertical_uncertainty", a=Q_(0.5, "m"), b=Q_(0.013), d=depth
    )
    assert found == pytest.approx([0.5, 0.7214, 52.0], abs=3e-3)


def test_the_horizontal_uncertainty_accepted_by_an_order() -> None:
    found = metres(
        "iho_s44_maximum_horizontal_uncertainty",
        a=Q_(5.0, "m"),
        b=Q_(5.0, "percent"),
        d=Q_(40.0, "m"),
    )
    assert found == pytest.approx(7.0)


def test_the_factors_of_the_95_percent_level() -> None:
    one, two = (
        metres(f"iho_s44_{way}_uncertainty", **{name: Q_(1.0, "m")})
        for way, name in (("vertical", "sigma_z"), ("horizontal", "sigma_h"))
    )
    normal = NormalDist()
    assert normal.cdf(one) - normal.cdf(-one) == pytest.approx(0.95, abs=1e-4)
    assert 1 - exp(-(two**2) / 2) == pytest.approx(0.95, abs=5e-4)


def test_the_kinds_are_kept_apart() -> None:
    for given, asked in (
        ("MeasuredDepth", "ReducedDepth"),
        ("ReducedDepth", "MeasuredDepth"),
        ("TotalVerticalUncertainty", "MaximumAllowableVerticalUncertainty"),
        ("TotalHorizontalUncertainty", "TotalVerticalUncertainty"),
        ("DepthStandardDeviation", "TotalVerticalUncertainty"),
    ):
        assert not feeds(given, asked), (given, asked)


@pytest.mark.parametrize(
    "word",
    ["TVU", "sounding", "chart datum", "bathymetry", "hydrography"],
)
def test_the_hydrography_is_found(word: str) -> None:
    found = CATALOG.search(word).formulations
    assert any(F[f.key].family == "hydrography" for f in found)


def test_the_french_name_of_the_hydrography_finds_its_family() -> None:
    assert "families.hydrography" in CATALOG.search("hydrographie").refs
