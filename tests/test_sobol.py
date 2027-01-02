# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The shares of a variance: known ones, and those refused."""

from __future__ import annotations

import math
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import compose
from nomogram.sensitivity import RemarkKind, _solves
from nomogram.sobol import _checked_levels, sobol_indices
from nomogram.units import Q_

F = catalog().formulations
HA = compose(
    F["mass_concentration_ideal_gas"],
    {"e_s": F["sonntag1990_magnus"]},
    bind={"t": "T"},
)
CLIMATE: dict[str, Any] = {
    "T": (Q_(0, "degC"), Q_(40, "degC")),
    "RH": (Q_(10, "percent"), Q_(100, "percent")),
}


class Model:
    """A function of numbers, by someone else."""

    key = "model"

    def __init__(self, function: Any, count: int) -> None:
        self.function = function
        names = "abcdefg"[:count]
        self.inputs: Any = tuple(SimpleNamespace(identifier=n, kind=n) for n in names)
        self.output: Any = SimpleNamespace(identifier="y", kind="y")

    def evaluate(self, **values: Any) -> Any:
        numbers = [values[v.identifier].magnitude for v in self.inputs]
        return Q_(self.function(*numbers), "")


def unit(count: int, low: float = 0, high: float = 1) -> dict[str, Any]:
    return {name: (Q_(low, ""), Q_(high, "")) for name in "abcdefg"[:count]}


def test_the_function_of_ishigami() -> None:
    """Its indices are known exactly (a = 7, b = 0.1)."""
    a, b = 7.0, 0.1
    model = Model(
        lambda x, y, z: np.sin(x) + a * np.sin(y) ** 2 + b * z**4 * np.sin(x), 3
    )
    found = sobol_indices(model, unit(3, -math.pi, math.pi), levels=16)
    v1 = 0.5 * (1 + b * math.pi**4 / 5) ** 2
    v2, v13 = a**2 / 8, b**2 * math.pi**8 * 8 / 225
    total = v1 + v2 + v13
    for found_ones, expected in (
        (found.first_order, (v1, v2, 0)),
        (found.total_order, (v1 + v13, v2, v13)),
    ):
        for one, share in zip(found_ones.values(), expected, strict=True):
            assert one == pytest.approx(share / total, abs=1e-3)
    only = found.outputs["y"]
    assert only.standard_deviation.magnitude == pytest.approx(
        math.sqrt(total), rel=1e-3
    )
    assert only.settled is True


def test_absolute_humidity_over_a_climate() -> None:
    found = sobol_indices(HA, CLIMATE)
    assert found.levels == 16
    assert found.first_order["T"] == pytest.approx(0.559, abs=5e-4)
    assert found.first_order["RH"] == pytest.approx(0.316, abs=5e-4)
    # Two inputs: what neither does alone, they do together.
    for name, other in (("T", "RH"), ("RH", "T")):
        alone = found.first_order[other]
        assert found.total_order[name] == pytest.approx(1 - alone, abs=1e-12)
    text = str(found)
    assert "T from 0 °C to 40 °C" in text
    assert "55.9 %" in text


def test_the_order_of_inputs_and_coefficients_is_kept() -> None:
    """A coefficient is taken apart from the inputs, and keeps its index."""
    c, magnus = "sonntag1990_magnus.C", F["sonntag1990_magnus"]
    value = next(x.value for x in magnus.coefficients if x.identifier == "C")
    over = {
        c: (Q_(0.5 * value, ""), Q_(1.5 * value, "")),
        "RH": (Q_(45, "percent"), Q_(55, "percent")),
        "T": (Q_(19, "degC"), Q_(21, "degC")),
    }
    found = sobol_indices(HA, over, levels=5)
    assert list(found.first_order) == [c, "RH", "T"]
    shares = list(found.first_order.values())
    assert shares[0] > 0.9
    # Products of independent factors: the relative variances, from the ranges.
    expected = 1 / (1 + 0.2**2 + 0.117**2)
    assert shares[0] == pytest.approx(expected, abs=5e-3)


def test_a_narrow_peak_and_a_jump_are_refused() -> None:
    def peak(x: Any, y: Any) -> Any:
        return np.exp(-(((x - 0.437) / 0.004) ** 2)) + 1e-3 * y

    hidden = sobol_indices(Model(peak, 2), unit(2))
    assert hidden.outputs["y"].settled is False
    assert all(math.isnan(one) for one in hidden.first_order.values())
    assert "Not settled for 1 of 1" in str(hidden)
    jump = sobol_indices(Model(lambda x, y: (x > 0.37) * (1 + y), 2), unit(2), levels=6)
    assert jump.outputs["y"].change > 0.01
    assert math.isnan(jump.total_order["a"])


def test_a_combination_without_a_result_leaves_no_index() -> None:
    cold = {**CLIMATE, "T": (Q_(-60, "degC"), Q_(40, "degC"))}
    found = sobol_indices(HA, cold)
    assert all(math.isnan(one) for one in found.first_order.values())
    (remark,) = found.outputs["rho_v"].remarks
    assert remark.kind is RemarkKind.OUTSIDE_DOMAIN
    anyway = sobol_indices(HA, cold, outside="ignore")
    assert anyway.first_order["T"] > 0.4


def test_values_may_be_arrays() -> None:
    model = Model(lambda x, y, z: x + z * y, 3)
    found = sobol_indices(model, unit(2), {"c": Q_([0.0, 1.0, 2.0], "")})
    assert found.first_order["b"] == pytest.approx([0, 0.5, 0.8])
    assert "medians of 3 values" in str(found)
    ends = (Q_([0.0, 0.0], ""), Q_([1.0, 2.0], ""))
    wide = sobol_indices(Model(lambda x, y: x + y, 2), {**unit(1), "b": ends})
    assert wide.first_order["b"] == pytest.approx([0.5, 0.8])


def test_a_system_and_its_outputs() -> None:
    system = catalog().systems["schumann1996_threshold_temperature"]
    over = {
        "G": (Q_(1.5, "Pa/K"), Q_(1.7, "Pa/K")),
        "U": (Q_(35, "percent"), Q_(45, "percent")),
    }
    found = sobol_indices(system, over, levels=4)
    assert found.outputs["T_LM"].first_order["U"] == pytest.approx(0, abs=1e-9)
    # As the first order of the GUM: 0.60 and 0.24 K for the same widths.
    share = found.outputs["T_LC"].first_order["G"]
    assert share == pytest.approx(0.86, abs=0.01)
    with pytest.raises(ValueError, match="several outputs"):
        _ = found.first_order


def test_the_levels_follow_the_cost() -> None:
    assert [_checked_levels("f", None, n, 0, False) for n in range(2, 7)] == [
        16,
        16,
        11,
        7,
        5,
    ]
    assert _checked_levels("f", None, 6, 0, True) == 4
    assert _checked_levels("f", None, 0, 4, True) == 6
    with pytest.raises(ValueError, match="too many combinations"):
        _checked_levels("f", 16, 5, 0, False)
    with pytest.raises(ValueError, match="from 4 to 16"):
        _checked_levels("f", 3, 2, 0, False)
    assert not _solves(HA)
    assert _solves(F["bolton1980_wet_bulb_potential_temperature"])


@pytest.mark.parametrize(
    ("over", "at", "error", "said"),
    [
        ({"T": CLIMATE["T"]}, {"RH": Q_(50, "percent")}, ValueError, "two to 6"),
        (CLIMATE, {"T": Q_(20, "degC")}, ValueError, "cannot both"),
        ({**CLIMATE, "x": CLIMATE["T"]}, {}, ValueError, "not an input"),
        ({**CLIMATE, "T": Q_([0, 40], "degC")}, {}, TypeError, "two ends"),
        ({**CLIMATE, "T": CLIMATE["T"][::-1]}, {}, ValueError, "lowest end"),
        (CLIMATE, {"p": Q_(1, "hPa")}, TypeError, "unexpected: p"),
    ],
)
def test_what_is_refused(over: Any, at: Any, error: type[Exception], said: str) -> None:
    with pytest.raises(error, match=said):
        sobol_indices(HA, over, at)


@pytest.mark.parametrize("width", [0.01, 0.1, 0.3])
def test_coefficients_alone(width: float) -> None:
    magnus = F["sonntag1990_magnus"]
    over = {
        f"sonntag1990_magnus.{c.identifier}": (
            Q_((1 - width) * c.value, ""),
            Q_((1 + width) * c.value, ""),
        )
        for c in magnus.coefficients
        if c.identifier in "AB"
    }
    found = sobol_indices(magnus, over, {"t": Q_(20, "degC")})
    (only,) = found.outputs.values()
    assert only.settled is True
    assert sum(only.total_order.values()) >= 1


def test_five_factors_of_a_smooth_result() -> None:
    model = Model(lambda a, b, c, d, e: np.exp(a + b + c + d + e), 5)
    found = sobol_indices(model, unit(5))
    assert found.outputs["y"].variance_ratio == pytest.approx(1, abs=0.02)
    # A product: the relative variance of each factor is known.
    v = (math.e**2 - 1) / 2 / (math.e - 1) ** 2 - 1
    alone = v / ((1 + v) ** 5 - 1)
    assert list(found.first_order.values()) == pytest.approx([alone] * 5, rel=1e-4)


def test_a_result_that_does_not_vary() -> None:
    found = sobol_indices(Model(lambda a, b: 3 + 0 * a * b, 2), unit(2))
    only = found.outputs["y"]
    assert only.mean.magnitude == pytest.approx(3)
    assert only.standard_deviation.magnitude == 0
    assert "Does not vary" in str(found)
    assert "Not settled" not in str(found)


def test_ranges_keep_their_shape_and_cannot_change() -> None:
    ends = (Q_([0.0], ""), Q_([1.0], ""))
    found = sobol_indices(Model(lambda a, b: a + b, 2), {**unit(2), "b": ends})
    assert np.shape(found.first_order["a"]) == (1,)
    with pytest.raises(ValueError, match="read-only"):
        found.over["b"][0].magnitude[0] = 5
    wrong: Any = 5.0
    with pytest.raises(TypeError, match="whole number"):
        sobol_indices(Model(lambda a, b: a + b, 2), unit(2), levels=wrong)
