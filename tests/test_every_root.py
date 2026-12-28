# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Every root of an implicit equation, and a residual zero to the precision
of its data.

The search of ``nomogram._roots`` with the slope of the residual: critical
points (Rolle) for two roots in one cell of the grid and for double roots;
the criterion of a zero, |left - right| <= 8 eps size, at each end, at
each critical point and between two roots; the relative bounds of the
output, taken exactly. Then the formulations that need it: the threshold
of Schumann (1996) at liquid saturation, a pair of close roots of
kappa-Koehler, the M profile of Paulus (1990), the pole of Appleman
(1953), the monotonicity of an implicit equation within a relative bound,
and a system whose loop holds one.
"""

import math
import sys
import warnings
from collections.abc import Callable
from typing import Any

import mpmath
import numpy as np
import pytest
from bundled_catalog import with_families

from nomogram import _roots
from nomogram.catalog import load_catalog
from nomogram.model import Formulation, RootWarning
from nomogram.monotonicity import monotonicity
from nomogram.systems import ConvergenceWarning, Equation, System
from nomogram.units import Q_

CATALOG = with_families(("contrail",))
F = CATALOG.formulations
EPS = float(np.finfo(float).eps)

SOURCE = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"
"""


def every(
    members: object,
    low: float,
    high: float,
    *inputs: object,
    slope: object = None,
    within: object = None,
) -> _roots.Roots:
    return _roots.solve(
        members,  # type: ignore[arg-type]
        list(inputs),
        low,
        high,
        slope=slope,  # type: ignore[arg-type]
        within=within,  # type: ignore[arg-type]
    )


def roots_of(found: _roots.Roots) -> list[list[float]]:
    rows = np.atleast_2d(found.every)
    return [[float(v) for v in row if not math.isnan(v)] for row in rows]


# --- The search --------------------------------------------------------------


def test_a_double_root_is_a_critical_point_where_the_residual_is_zero() -> None:
    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return (y - 2.0) ** 2, 0 * y

    def slope(y: np.ndarray) -> np.ndarray:
        return 2 * (y - 2.0)

    found = every(members, 0.0, 10.0, slope=slope)
    assert found.status == _roots.ONE
    assert found.value == pytest.approx(2.0, abs=1e-15)
    assert found.double.tolist() == [True]
    # Without the slope, no change of sign: none found.
    assert every(members, 0.0, 10.0).status == _roots.NONE


def test_a_double_root_on_a_sample_of_the_grid_is_double() -> None:
    # The residual and its slope are exactly 0 at the sample 1.0: no cell
    # sees the slope change sign strictly.
    assert 1.0 in _roots.grid(0.0, 10.0)

    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return (y - 1.0) ** 2 * (y - 3.0), 0 * y

    def slope(y: np.ndarray) -> np.ndarray:
        return (y - 1.0) * (3.0 * y - 7.0)

    found = every(members, 0.0, 10.0, slope=slope)
    assert roots_of(found)[0] == pytest.approx([1.0, 3.0], abs=1e-12)
    assert found.double.tolist() == [True, False]


def test_a_slope_zero_at_an_end_of_a_cell_closes_its_search_at_once() -> None:
    # y**2 = x: the slope is exactly 0 at the end 0 of the search, where
    # the critical point is; halving towards it took some 60 evaluations.
    calls: list[int] = []

    def members(y: np.ndarray, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return y**2, x + 0 * y

    def slope(y: np.ndarray, x: np.ndarray) -> np.ndarray:
        calls.append(np.size(y))
        return np.asarray(2 * y + 0 * x)

    found = every(members, 0.0, 10.0, np.array([0.25, 4.0]), slope=slope)
    assert roots_of(found) == [[0.5], [2.0]]
    assert len(calls) <= 4


def test_a_jump_beside_a_critical_point_is_no_root() -> None:
    # One root, m - 1e-5, and a jump across 0 at m + 5e-6, in the cell of
    # the grid that holds the minimum m: the residual falls from the ends of
    # that cell to below a millionth there, but is far from zero to the
    # precision of the data, so the jump is no root.
    cell = 6.031746031746032
    assert cell in _roots.grid(0.0, 10.0)
    m = cell - 4e-5
    j = m + 5e-6

    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return np.where(y < j, (y - m) ** 2 - 1e-10, (y - m) ** 2 + 1e-10), 0 * y

    def slope(y: np.ndarray) -> np.ndarray:
        return np.asarray(2 * (y - m))

    found = every(members, 0.0, 10.0, slope=slope)
    assert roots_of(found) == [[pytest.approx(m - 1e-5, abs=1e-12)]]
    assert int(found.status) == _roots.ONE


@pytest.mark.parametrize("written", ["literal", "exp"])
def test_two_close_roots_beside_a_sample_whose_size_misses_them(
    written: str,
) -> None:
    # A pair 1e-9 apart, one root a sample of the grid: its bracket, cut
    # at the critical point, falls from the scale of the cell only, and the
    # size |left| + |right| misses how ill-conditioned the roots are (their
    # centre a literal, or under exp); each lies within its slope times
    # the spacing of floats, so that both are found.
    sample = 9.999999350618369
    assert sample in _roots.grid(0.0, 10.0)
    gap = 1e-9
    centre = sample - gap / 2

    if written == "literal":

        def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            return (y - centre) ** 2, 0 * y + (gap / 2) ** 2

        def slope(y: np.ndarray) -> np.ndarray:
            return np.asarray(2 * (y - centre))

    else:
        m = math.exp(centre)

        def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            return (np.exp(y) - m) ** 2, 0 * y + (m * gap / 2) ** 2

        def slope(y: np.ndarray) -> np.ndarray:
            return np.asarray(2 * (np.exp(y) - m) * np.exp(y))

    found = every(members, 0.0, 10.0, slope=slope)
    assert int(found.status) == _roots.SEVERAL
    assert roots_of(found)[0] == pytest.approx([centre - gap / 2, sample], abs=1e-13)


def test_a_slope_zero_at_a_sample_with_a_critical_point_inside_its_cell() -> None:
    # The slope is exactly 0 at the sample 1.0 and changes sign again just
    # beside it: the minimum inside the cell [1, 1.111], and the two roots
    # on either side of it, are found.
    assert 1.0 in _roots.grid(0.0, 10.0)
    k = 0.002

    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        d = y - 1.0
        return np.where(d < 0, k + d**2, k - d**2 + 102 * d**4), 0 * y

    def slope(y: np.ndarray) -> np.ndarray:
        d = y - 1.0
        return np.asarray(np.where(d < 0, 2 * d, -2 * d + 408 * d**3))

    # k - d**2 + 102 d**4 = 0: d**2 = (1 -+ sqrt(1 - 408 k)) / 204.
    low, high = (
        1.0 + math.sqrt((1 + s * math.sqrt(1 - 408 * k)) / 204) for s in (-1, 1)
    )
    found = every(members, 0.0, 10.0, slope=slope)
    assert roots_of(found)[0] == pytest.approx([low, high], rel=1e-12)


def test_two_roots_in_one_cell_lie_either_side_of_its_critical_point() -> None:
    # 2.3 and 2.301 fall in one cell of the grid, the residual of one
    # sign at both its ends.
    samples = _roots.grid(0.0, 10.0)
    assert not ((samples >= 2.3) & (samples <= 2.301)).any()

    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return (y - 2.3) * (y - 2.301), 0 * y

    def slope(y: np.ndarray) -> np.ndarray:
        return 2 * y - 4.601

    found = every(members, 0.0, 10.0, slope=slope)
    assert found.status == _roots.SEVERAL
    assert roots_of(found)[0] == pytest.approx([2.3, 2.301], rel=1e-14)
    assert found.double.tolist() == [False, False]
    assert np.isnan(found.value)
    assert every(members, 0.0, 10.0).status == _roots.NONE


def test_an_end_where_the_residual_is_zero_to_its_precision_is_a_root() -> None:
    # y**2 = 4 (1 - 2 eps): its root lies an ulp below 2, and the
    # residual keeps its sign on [2, 3].
    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return y * y, 4.0 * (1 - 2 * EPS) + 0 * y

    found = every(members, 2.0, 3.0)
    assert found.status == _roots.ONE
    assert found.value == 2.0
    assert found.double.tolist() == [False]
    # Beyond the criterion, no root.
    far = every(lambda y: (y * y, 4.0 * (1 - 1e-12) + 0 * y), 2.0, 3.0)
    assert far.status == _roots.NONE


def test_a_bound_of_each_row_is_taken_exactly() -> None:
    # The root c, on the bound of its row, then a bound below the root.
    c = np.array([1.0 / 3.0, 0.7])
    found = every(
        lambda y, c: (y, c),
        0.0,
        10.0,
        c,
        within=(np.zeros(2), np.array([1.0 / 3.0, 0.5])),
    )
    assert found.status.tolist() == [_roots.ONE, _roots.NONE]
    assert found.value[0] == 1.0 / 3.0


def test_an_infinite_member_proves_no_zero() -> None:
    # At y = 0, 1/y is infinite: the end is no root, whatever its size.
    found = every(lambda y: (1 / y, 2.0 + 0 * y), 0.0, 1.0)
    assert found.value == pytest.approx(0.5, rel=1e-15)
    assert found.status == _roots.ONE


def test_two_exact_zeros_of_the_grid_stay_two() -> None:
    # 0.1 and 1 are samples; the residual is not zero between them.
    found = every(
        lambda y: ((y - 1.0) * (y - 0.1), 0 * y), 0.0, 10.0, slope=lambda y: 2 * y - 1.1
    )
    assert found.status == _roots.SEVERAL
    assert roots_of(found)[0] == [0.1, 1.0]


@pytest.mark.parametrize("slope", [None, lambda y: 0 * y])
def test_a_residual_identically_zero_gives_no_root(slope: Any) -> None:
    found = every(lambda y: (0 * y, 0 * y), 0.0, 1.0, slope=slope)
    assert found.status == _roots.CONTINUUM
    assert roots_of(found) == [[]]


def test_a_residual_zero_to_its_precision_over_the_interval_gives_no_root() -> None:
    # One rounding above 0 everywhere: both ends, and their middle, are
    # zero to the precision of the data; the value is no end of it.
    found = every(lambda y: (1.0 + EPS + 0 * y, 1.0 + 0 * y), 0.0, 10.0)
    assert found.status == _roots.CONTINUUM
    assert np.isnan(found.value)


def test_a_residual_identically_zero_over_a_stretch_gives_no_root() -> None:
    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        inside = (y >= 2.0) & (y <= 3.0)
        return np.where(inside, 0.0, (y - 2.5) ** 2 - 0.25), 0 * y

    def slope(y: np.ndarray) -> np.ndarray:
        return np.where((y >= 2.0) & (y <= 3.0), 0.0, 2 * (y - 2.5))

    assert every(members, 0.0, 10.0, slope=slope).status == _roots.CONTINUUM


def test_an_exact_zero_needs_no_scale() -> None:
    # A size undefined at the root (an input of 0 times an infinite
    # partial derivative) does not hide a residual exactly 0 there.
    found = _roots.solve(
        lambda y: ((y - 2.7) ** 2, 0 * y),
        [],
        0.0,
        10.0,
        slope=lambda y: 2 * (y - 2.7),
        size=lambda y: np.full(np.shape(y), np.nan),
    )
    assert (int(found.status), float(found.value)) == (_roots.ONE, 2.7)
    assert found.double.tolist() == [True]


def test_an_input_of_zero_adds_nothing_to_the_size() -> None:
    entry = (
        SOURCE
        + """
[formulations.f]
label = "f"
expression = "(y - 1.2345)**2 + sqrt(x) == 0"
fixed_units = true
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }]
"""
    )
    f = load_catalog([entry]).formulations["f"]
    size = f._criterion_functions[1]
    assert float(size(1.2345, 0.0)) == 0.0
    assert f.evaluate(x=Q_(0.0, ""), search=(0.0, 10.0)).magnitude == 1.2345


PAIR = (
    SOURCE
    + """
[formulations.pair]
label = "pair"
expression = "q == (y - m)**2"
fixed_units = true
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [
  { identifier = "q", kind = "DimensionlessRatio", unit = "UNITLESS", description = "q" },
  { identifier = "m", kind = "DimensionlessRatio", unit = "UNITLESS", description = "m" },
]
"""
)


@pytest.mark.parametrize("side", [1.0, -1.0])
def test_two_close_roots_beside_a_sample_are_both_found(side: float) -> None:
    # One root of the pair a thousandth of their gap from a sample: the
    # bracket from the critical point to that sample starts from residuals
    # of 1e-23 already, small beside those of the cell.
    samples = _roots.grid(0.0, 10.0)
    sample = float(samples[np.argmin(np.abs(samples - 6.03))])
    gap = 6e-11
    m = sample - side * (1e-3 * gap + gap / 2)
    f = load_catalog([PAIR]).formulations["pair"]
    found = f._every_root(
        {"q": np.array((gap / 2) ** 2), "m": np.array(m)}, (0.0, 10.0)
    )
    assert found.status == _roots.SEVERAL
    assert roots_of(found)[0] == pytest.approx([m - gap / 2, m + gap / 2], abs=1e-13)


SCALE = (
    SOURCE
    + """
[formulations.scaled]
label = "scaled"
expression = "a * y - a * c == 0"
fixed_units = true
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [
  { identifier = "a", kind = "DimensionlessRatio", unit = "UNITLESS", description = "a" },
  { identifier = "c", kind = "DimensionlessRatio", unit = "UNITLESS", description = "c" },
]
"""
)


@pytest.mark.parametrize(("ulps", "root"), [(20, True), (32, False)])
def test_the_size_of_the_terms_scales_the_criterion(ulps: int, root: bool) -> None:
    # At 2 + n ulps the residual is 1e3 n ulps: within 8 machine epsilons
    # of |a (y - c)| + |c a| + |a y| + |a c|, some 6000, at 20 ulps, not
    # at 32; |left| + |right|, the terms alone or the partials alone would
    # see no root at 20 ulps, nor would a factor of 4.
    f = load_catalog([SCALE]).formulations["scaled"]
    end = 2.0 + ulps * math.ulp(2.0)
    found = f._every_root({"a": np.array(1e3), "c": np.array(2.0)}, (end, 10.0))
    if root:
        assert (int(found.status), float(found.value)) == (_roots.ONE, end)
    else:
        assert found.status == _roots.NONE


def test_the_junctions_of_pieces_are_samples() -> None:
    assert 3.3 in _roots.grid(0.0, 10.0, [3.3, math.inf])
    assert 30.0 not in _roots.grid(0.0, 10.0, [30.0])


def test_a_condition_on_the_output_alone_gives_a_junction() -> None:
    entry = (
        SOURCE
        + """
[formulations.f]
label = "f"
expression = "x == piecewise((y, y < 2.5), (2 * y - 2.5, y >= 2.5))"
fixed_units = true
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }]
"""
    )
    f = load_catalog([entry]).formulations["f"]
    assert f._criterion_functions[2] == (2.5,)
    assert f.evaluate(x=Q_(2.5, "")).magnitude == 2.5


def test_a_junction_finds_the_root_at_a_kink() -> None:
    # |y - a| written in pieces, a a coefficient: its root, where the
    # pieces meet, is no sample of the grid and no change of sign.
    entry = (
        SOURCE
        + """
[formulations.kink]
label = "kink"
expression = "x == piecewise((a - y, y < a), (y - a, y >= a))"
fixed_units = true
coefficients = { a = 2.3 }
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }]
"""
    )
    f = load_catalog([entry]).formulations["kink"]
    assert f._criterion_functions[2] == (2.3,)
    assert 2.3 not in _roots.grid(0.0, 10.0)
    assert f.evaluate(x=Q_(0.0, ""), search=(0.0, 10.0)).magnitude == 2.3
    with pytest.warns(RootWarning, match="several roots"):
        f.evaluate(x=Q_(1e-3, ""), search=(0.0, 10.0))


@pytest.mark.parametrize("sloped", [True, False])
@pytest.mark.parametrize("junction", [5.55, math.sqrt(2.0), 1e-3])
def test_a_crossing_at_a_continuous_junction(junction: float, sloped: bool) -> None:
    # exp(y) = x, x its value at the junction within a few floats: no sample
    # may give an exact zero, and h changes sign between two floats.
    x = math.exp(junction) * (1.0 + np.arange(-40, 41) * 2.0**-53)
    found = _roots.solve(
        lambda y, x: (np.exp(y), x),
        [x],
        0.0,
        10.0,
        slope=(lambda y, _: np.exp(y)) if sloped else None,
        junctions=[junction],
    )
    assert (found.status == _roots.ONE).all()
    assert not found.double.any()
    assert found.value == pytest.approx(np.full(x.size, junction), rel=1e-12, abs=1e-14)


def test_a_jump_across_zero_at_a_junction_is_no_root() -> None:
    above = np.logspace(-9, 1, 41)
    found = _roots.solve(
        lambda y, a: (np.where(y < 5.55, y - 5.55 - 1e-7, y - 5.55 + a), 0 * y),
        [above],
        0.0,
        10.0,
        slope=lambda y, _: 0 * y + 1.0,
        junctions=[5.55],
    )
    assert (found.status == _roots.NONE).all()


def test_no_root_where_a_power_vanishes_beside_a_junction_at_0() -> None:
    # y^1.5 is 0 at the float beside 0, though not zero for y > 0.
    found = _roots.solve(
        lambda y, x: (np.where(y <= 0, 1.0, np.abs(y) ** 1.5), x),
        [np.array([0.0])],
        -10.0,
        10.0,
        slope=lambda y, _: np.where(y <= 0, 0.0, 1.5 * np.sqrt(np.abs(y))),
        junctions=[0.0],
    )
    assert (found.status == _roots.NONE).all()


@pytest.mark.parametrize("junction", [0.0, 5.55, 1e-3])
def test_the_roots_of_two_pieces_beside_a_fixed_jump(junction: float) -> None:
    # Two lines meet at a junction with a jump, from 1e-6 to 1 off zero on
    # either side: their roots, known in closed form, may lie closer to it
    # than any other sample of the grid, one on each side.
    rng = np.random.default_rng(3)
    n = 4000
    slopes = [rng.choice([-1, 1], n) * 10 ** rng.uniform(-1, 1, n) for _ in "ab"]
    values = [rng.choice([-1, 1], n) * 10 ** rng.uniform(-6, 0, n) for _ in "ab"]
    roots = np.stack([junction - v / a for a, v in zip(slopes, values, strict=True)])
    held = (roots >= -10) & (roots <= 10)
    held &= np.stack([roots[0] < junction, roots[1] >= junction])

    def line(y: Any, *lines: Any) -> tuple[Any, Any]:
        a, b, c, d = lines
        left = y < junction
        return np.where(left, a, b), np.where(left, c, d)

    def members(y: Any, *lines: Any) -> tuple[Any, Any]:
        a, v = line(y, *lines)
        return a * (y - junction) + v, 0 * y

    def size(y: Any, *lines: Any) -> Any:
        a, v = line(y, *lines)
        return np.abs(a * y) + np.abs(a * junction) + np.abs(v)

    found = _roots.solve(
        members,
        [*slopes, *values],
        -10.0,
        10.0,
        slope=lambda y, *lines: line(y, *lines)[0],
        size=size,
        junctions=[junction],
    )
    number = held.sum(axis=0)
    assert (np.isfinite(found.every).sum(axis=1) == number).all()
    one = number == 1
    assert (found.status[one] == _roots.ONE).all()
    expected = np.where(held[0], roots[0], roots[1])[one]
    assert found.value[one] == pytest.approx(expected, abs=1e-12)
    both = number == 2
    assert found.every[both] == pytest.approx(roots[:, both].T, abs=1e-12)
    assert not found.double.any()


@pytest.mark.parametrize(
    ("written", "low", "x", "roots", "double"),
    [
        # One side reaches 0 at the junction, the other jumps there: h
        # changes sign across it, a simple root.
        ("x == piecewise((4 - y, y < 5), (y - 5, y >= 5))", 0, 0, [4, 5], [0, 0]),
        ("x == piecewise((y - 5, y <= 5), (6 - y, y > 5))", 0, 0, [5, 6], [0, 0]),
        # ... where h is zero to the precision of the data at the floats
        # beside the junction too (10 + x rounds), or on the root a few
        # floats off it.
        (
            "x + 10 == piecewise((y + 4.9, y <= 5.1), (16.1 - y, y > 5.1))",
            0,
            0,
            [5.1, 6.1],
            [0, 0],
        ),
        (
            "x + 10 == piecewise((y + 4.9, y <= 5.1), (16.1 - y, y > 5.1))",
            0,
            -1e-14,
            [5.1 - 1e-14, 6.1 + 1e-14],
            [0, 0],
        ),
        # ... or at 0, where the floats beside it are denormal and the band
        # where h is zero to the precision of the data spans several cells
        # of the grid.
        (
            "x + 1e3 == piecewise((y + 1e3, y <= 0), (1001 - y, y > 0))",
            -5,
            0,
            [0, 1],
            [0, 0],
        ),
        # ... or at the bottom of the interval searched: the root of that
        # end.
        ("x == piecewise((y - 5, y <= 5), (6 - y, y > 5))", 5, 0, [5, 6], [0, 0]),
        # Both sides reach 0 there: a V, a double root; also where the
        # bottom of the interval lies just past the band where h is zero to
        # the precision of the data, h not zero there.
        ("x == piecewise((5 - y, y < 5), (y - 5, y >= 5))", 0, 0, [5], [1]),
        (
            "x + 10 == piecewise((15 - y, y <= 5), (y + 5, y > 5))",
            float(5 - 50 * np.spacing(5.0)),
            0,
            [5],
            [1],
        ),
        ("x + 10 == piecewise((10 - y, y < 0), (y + 10, y >= 0))", -5, 0, [0], [1]),
    ],
)
def test_a_kink_at_a_junction_kept_in_the_grid(
    written: str, low: float, x: float, roots: list[float], double: list[int]
) -> None:
    # The junction, a number of the expression, is a sample of the grid:
    # the sign of h beyond it, in the next cell, tells a simple root from a
    # double one.
    def formulation(extra: str = "") -> Formulation:
        entry = (
            SOURCE
            + f"""
[formulations.f]
label = "f"
expression = "{written}"
{extra}
fixed_units = true
citations = [{{ reference = "src" }}]
output = {{ identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }}
inputs = [{{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }}]

[[formulations.f.domains]]
bounds = {{ y = [{low}, 10.0] }}
criterion = "c"
"""
        )
        return load_catalog([entry]).formulations["f"]

    found = formulation()._every_root({"x": np.array(x)}, None)
    assert roots_of(found) == [pytest.approx(roots, abs=1e-14)]
    assert found.double.tolist() == [bool(twice) for twice in double]
    # The crossings: of two neighbouring simple roots of a residual that is
    # continuous, opposite; a double root touches zero, both ways. Taking
    # one gives its root where it is alone.
    ways = {}
    for way in ("rising", "falling"):
        crossed = formulation(f'root = {{ crossing = "{way}" }}')
        every = crossed._every_root({"x": np.array(x)}, None)
        assert every.crossing is not None
        ways[way] = every.crossing.tolist()
        wanted = (_roots.RISING if way == "rising" else _roots.FALLING, _roots.TOUCHING)
        taken = [
            r
            for r, c in zip(roots, every.crossing.tolist(), strict=True)
            if c in wanted
        ]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RootWarning)
            value = float(crossed.evaluate(x=Q_(x, "")).magnitude)
        if len(taken) == 1:
            assert value == pytest.approx(taken[0], abs=1e-14)
        else:
            assert math.isnan(value)
    assert ways["rising"] == ways["falling"]
    assert [c == _roots.TOUCHING for c in ways["rising"]] == [bool(d) for d in double]


@pytest.mark.parametrize("kink", [1e-300, 1e-200])
def test_a_v_on_a_tiny_junction_next_to_the_bottom(kink: float) -> None:
    # h = |y - kink| at a junction of the grid next to 0, the bottom of the
    # interval: the steps past the kink, from the spacing of the floats at
    # the larger end of its cell, overshoot 0 and are brought back to it,
    # where h is not zero.
    def members(y: np.ndarray, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return np.where(y <= kink, kink - y, y - kink), x + 0.0 * y

    def slope(y: np.ndarray, x: np.ndarray) -> np.ndarray:
        return np.where(y <= kink, -1.0, 1.0) + 0.0 * y

    found = _roots.solve(
        members,
        [np.array([0.0])],
        0.0,
        10.0,
        slope=slope,
        junctions=(kink,),
    )
    assert roots_of(found) == [[kink]]
    assert found.double.tolist() == [[True]]


#: A V of slopes -1 and 2, called with its kink at y = m, an input: the
#: junction moves with it and is no sample of the grid.
VEE = """
[formulations.vee]
label = "vee"
expression = "piecewise((-z, z < 0), (2 * z, z >= 0))"
fixed_units = true
citations = [{ reference = "src" }]
output = { identifier = "t", kind = "DimensionlessRatio", unit = "UNITLESS", description = "t" }
inputs = [{ identifier = "z", kind = "DimensionlessRatio", unit = "UNITLESS", description = "z" }]
"""
M = 7.1


def around_m(written: str, extra: str = "", called: str = VEE) -> Formulation:
    """An equation in y, m and d, with y between 0 and 10."""
    entry = (
        SOURCE
        + called
        + f"""
[formulations.f]
label = "f"
expression = "{written}"
{extra}
fixed_units = true
citations = [{{ reference = "src" }}]
output = {{ identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }}
inputs = [
  {{ identifier = "m", kind = "DimensionlessRatio", unit = "UNITLESS", description = "m" }},
  {{ identifier = "d", kind = "DimensionlessRatio", unit = "UNITLESS", description = "d" }},
]

[[formulations.f.domains]]
bounds = {{ y = [0.0, 10.0] }}
criterion = "c"
"""
    )
    return load_catalog([entry]).formulations["f"]


def test_m_lies_inside_a_cell_of_the_grid() -> None:
    samples = _roots.grid(0.0, 10.0)
    i = np.searchsorted(samples, M)
    assert samples[i - 1] < M - 0.01 < M + 0.01 < samples[i]


@pytest.mark.parametrize("d", [1e-2, 1e-4, 1e-8])
def test_two_roots_either_side_of_a_moving_kink_in_one_cell(d: float) -> None:
    # The slope jumps at the kink, where the residual is -d: the cell's
    # critical point, taken there all the same, splits its two roots.
    f = around_m("vee(z = y - m) == d", 'calls = { vee = "vee" }')
    values = {"m": np.array(M), "d": np.array(d)}
    found = f._every_root(values, None)
    assert found.status == _roots.SEVERAL
    assert roots_of(found) == [pytest.approx([M - d, M + d / 2], abs=1e-12)]
    first = around_m(
        "vee(z = y - m) == d",
        'calls = { vee = "vee" }\nroot = { crossing = "falling" }',
    )
    assert first.evaluate(m=Q_(M, ""), d=Q_(d, "")).magnitude == pytest.approx(
        M - d, abs=1e-12
    )


@pytest.mark.parametrize(
    ("d", "status", "roots"),
    [
        (0.0, _roots.ONE, [M]),
        (1e-16, _roots.ONE, [M]),
        (-1e-8, _roots.NONE, []),
        (-1e-2, _roots.NONE, []),
    ],
)
def test_a_moving_kink_at_or_above_zero(
    d: float, status: int, roots: list[float]
) -> None:
    # At the kink, a residual zero to its precision makes one double root;
    # above zero, none.
    f = around_m("vee(z = y - m) == d", 'calls = { vee = "vee" }')
    found = f._every_root({"m": np.array(M), "d": np.array(d)}, None)
    assert found.status == status
    assert roots_of(found) == [pytest.approx(roots, abs=1e-12)]
    if d == 0:
        # At the float of the three around the kink where h is exactly 0.
        assert roots_of(found) == [[M]]


@pytest.mark.parametrize(
    ("written", "d", "status"),
    [
        ("1 / (y - m) ** 2 == d", 1e6, _roots.SEVERAL),
        ("1 / (y - m) ** 2 == d", 1e12, _roots.SEVERAL),
        ("1 / (y - m) ** 2 == d", -1e6, _roots.NONE),
        ("-1 / (y - m) ** 2 == d", -1e6, _roots.SEVERAL),
        ("-1 / (y - m) ** 2 == d", 1e6, _roots.NONE),
    ],
)
def test_two_roots_either_side_of_a_pole_in_one_cell(
    written: str, d: float, status: int
) -> None:
    # The slope changes sign across the pole without the residual changing
    # its own: the pole, the cell's critical point, splits the two roots
    # and is no root itself.
    f = around_m(written)
    found = f._every_root({"m": np.array(M), "d": np.array(d)}, None)
    assert found.status == status
    gap = abs(d) ** -0.5
    expected = [M - gap, M + gap] if status == _roots.SEVERAL else []
    assert roots_of(found) == [pytest.approx(expected, rel=1e-12)]


@pytest.mark.parametrize("order", [2, 20, 30])
def test_two_roots_either_side_of_a_pole_that_overflows(order: int) -> None:
    # h is infinite at the float of the pole, the cell's critical point: it
    # still has a sign, and each side has its bracket.
    def members(y: np.ndarray, m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return 1.0 / (y - m) ** order, 0.01**-order + 0 * y

    def slope(y: np.ndarray, m: np.ndarray) -> np.ndarray:
        return np.asarray(-order / (y - m) ** (order + 1))

    with np.errstate(all="ignore"):
        found = every(members, 0.0, 10.0, np.array([M]), slope=slope)
    assert found.status == _roots.SEVERAL
    assert roots_of(found) == [pytest.approx([M - 0.01, M + 0.01], rel=1e-12)]


@pytest.mark.parametrize(("left", "right"), [(1.0, 2.0), (2.0, 1.0), (1.0, 1.0000001)])
def test_a_root_beside_a_kink_where_the_residual_jumps(
    left: float, right: float
) -> None:
    # Left of m, h = left (m - y) + 0.1 > 0; right of it, h = right (y - m)
    # - 0.02, one root: whichever side the point of the kink lies, each side
    # is read at its own float.
    def members(y: np.ndarray, m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        z = y - m
        return np.where(z < 0, -left * z + 0.1, right * z - 0.02), 0 * y

    def slope(y: np.ndarray, m: np.ndarray) -> np.ndarray:
        return np.where(y - m < 0, -left, right) + 0.0 * y

    found = every(members, 0.0, 10.0, np.array([M]), slope=slope)
    assert found.status == _roots.ONE
    assert roots_of(found) == [pytest.approx([M + 0.02 / right], rel=1e-12)]


@pytest.mark.parametrize(
    ("piece", "roots"),
    [
        ("piecewise((-z - 0.05, z <= 0), (2 * z, z > 0))", [M - 0.05, M]),
        ("piecewise((-z - 0.05, z < 0), (2 * z, z >= 0))", [M - 0.05, M]),
        ("piecewise((-z, z < 0), (2 * z - 0.05, z >= 0))", [M, M + 0.025]),
        ("piecewise((-z, z <= 0), (2 * z - 0.05, z > 0))", [M, M + 0.025]),
    ],
)
def test_a_root_on_each_side_of_a_kink_where_one_side_reaches_zero(
    piece: str, roots: list[float]
) -> None:
    # One side reaches 0 at the kink, the other jumps from -0.05 there and
    # crosses 0 further: the root at the float beside the kink does not
    # close the bracket of the other side. h changes sign across the kink:
    # two simple roots, one of each crossing.
    called = VEE.replace("piecewise((-z, z < 0), (2 * z, z >= 0))", piece)
    f = around_m("vee(z = y - m) == d", 'calls = { vee = "vee" }', called)
    found = f._every_root({"m": np.array(M), "d": np.array(0.0)}, None)
    assert found.status == _roots.SEVERAL
    assert roots_of(found) == [pytest.approx(roots, abs=1e-12)]
    assert found.double.tolist() == [False, False]
    for way, root in (("falling", roots[0]), ("rising", roots[1])):
        crossed = around_m(
            "vee(z = y - m) == d",
            f'calls = {{ vee = "vee" }}\nroot = {{ crossing = "{way}" }}',
            called,
        )
        value = crossed.evaluate(m=Q_(M, ""), d=Q_(0.0, ""))
        assert value.magnitude == pytest.approx(root, abs=1e-12)


def crossings_around_m(piece: str, d: float) -> list[tuple[float, float]]:
    """The roots of vee(z = y - m) == d, vee the piece, with their crossing."""
    called = VEE.replace("piecewise((-z, z < 0), (2 * z, z >= 0))", piece)
    f = around_m(
        "vee(z = y - m) == d",
        'calls = { vee = "vee" }\nroot = { crossing = "rising" }',
        called,
    )
    found = f._every_root({"m": np.array(M), "d": np.array(d)}, None)
    assert found.crossing is not None
    every, crossing = found.every.tolist(), found.crossing.tolist()
    return [(r, c) for r, c in zip(every, crossing, strict=True) if not math.isnan(r)]


@pytest.mark.parametrize(
    ("piece", "ulps", "near"),
    [
        # A V that dips below 0 by a few floats about m: a double root, at
        # the precision of the data, then the root beyond.
        ("piecewise((-z, z < 0), (z, 0 <= z < 1), (2 - z, z >= 1))", 1, M),
        ("piecewise((-2 * z, z < 0), (z, 0 <= z < 1), (2 - z, z >= 1))", 1, M),
        # A jump where one side reaches 0 within a float: a simple root.
        (
            "piecewise((-z - 0.05, z < 0), (2 * z, 0 <= z < 1), (4 - 2 * z, z >= 1))",
            0.5,
            M - 0.05,
        ),
        (
            "piecewise((-2 * z - 0.05, z < 0), (z, 0 <= z < 1), (2 - z, z >= 1))",
            1.5,
            M - 0.025,
        ),
    ],
)
def test_the_crossings_about_a_kink_within_a_few_floats(
    piece: str, ulps: float, near: float
) -> None:
    # Every float around the kink where the residual is zero to the
    # precision of the data is a root; a run of them is one, simple where
    # the residual has opposite signs on either side of it, double where it
    # has the same; the root beyond, at m + 2, is never lost.
    found = crossings_around_m(piece, ulps * np.spacing(M))
    if near == M:
        (first, touching), (last, falling) = found
        assert first == pytest.approx(M, abs=4 * np.spacing(M))
        assert touching == _roots.TOUCHING
    else:
        (first, down), (second, up), (last, falling) = found
        assert first == pytest.approx(near, abs=1e-12)
        assert down == _roots.FALLING
        assert second == pytest.approx(M, abs=4 * np.spacing(M))
        assert up == _roots.RISING
    assert last == pytest.approx(M + 2, abs=1e-12)
    assert falling == _roots.FALLING


@pytest.mark.parametrize(("left", "right"), [(1.0, 2.0), (2.0, 1.0), (1.0, 1.0)])
@pytest.mark.parametrize("dip", [1e-20, 4e-16, 1e-15])
def test_a_kink_that_dips_below_zero_within_a_float(
    left: float, right: float, dip: float
) -> None:
    # h = left (m - y) or right (y - m), less dip: two roots, m - dip / left
    # and m + dip / right, which round to m, a double root, but for a dip
    # of more than a float about m.
    def members(y: np.ndarray, m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        z = y - m
        return np.where(z < 0, -left * z, right * z), dip + 0 * y

    def slope(y: np.ndarray, m: np.ndarray) -> np.ndarray:
        return np.where(y - m < 0, -left, right) + 0.0 * y

    found = every(members, 0.0, 10.0, np.array([M]), slope=slope)
    if dip < np.spacing(M):
        assert found.status == _roots.ONE
        assert roots_of(found) == [[M]]
        assert found.double.tolist() == [[True]]
    else:
        assert found.status == _roots.SEVERAL
        ((low, high),) = roots_of(found)
        assert low < M < high
        assert (low, high) == pytest.approx(
            (M - dip / left, M + dip / right), abs=np.spacing(M)
        )


# --- Schumann (1996), equation 11, at liquid saturation ----------------------

G = Q_(1.49, "Pa/K")
T_LM = 230.23997738687473


def schumann_eq11(written: str) -> Formulation:
    """Equation 11 with the fit of Schumann (2012), written another way."""
    source = F["schumann1996_threshold_temperature_liquid"]
    a = [c.value for c in source.coefficients]
    p = "100 * exp({0} / {{t}} + {1} + {2} * {{t}} + {3} * {{t}}**2 + {4} * ln({{t}}))"
    p = p.format(*(repr(v) for v in a))
    right = f"T_LM - ({p.format(t='T_LM')} - U * {p.format(t='T_LC')}) / G"
    expression = written.format(left="T_LC", right=right)
    entry = (
        SOURCE
        + f"""
[formulations.f]
label = "f"
expression = "{expression}"
fixed_units = true
citations = [{{ reference = "src" }}]
output = {{ identifier = "T_LC", kind = "ThermodynamicTemperature", unit = "K", description = "T_LC" }}
inputs = [
  {{ identifier = "T_LM", kind = "ThermodynamicTemperature", unit = "K", description = "T_LM" }},
  {{ identifier = "U", kind = "RelativeHumidity", unit = "UNITLESS", description = "U" }},
  {{ identifier = "G", kind = "MixingLineSlope", unit = "PA-PER-K", description = "G" }},
]

[[formulations.f.domains]]
at_most = {{ T_LC = "T_LM" }}
criterion = "Below the maximum threshold."
"""
    )
    return load_catalog([entry]).formulations["f"]


def threshold(f: Formulation, u: float, t_lm: float = T_LM) -> tuple[float, list[str]]:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        found = f.evaluate(T_LM=Q_(t_lm, "K"), U=Q_(u, ""), G=G)
    return float(found.to("K").magnitude), [str(w.message) for w in caught]


def schumann_right(u: float, t_lm: float = T_LM) -> tuple[Any, Any]:
    """The right member of equation 11 in mpmath at 40 digits, and its
    context."""
    source = F["schumann1996_threshold_temperature_liquid"]
    ctx = mpmath.MPContext()
    ctx.dps = 40
    a = [ctx.mpf(c.value) for c in source.coefficients]

    def p(t: Any) -> Any:
        return 100 * ctx.exp(
            a[0] / t + a[1] + a[2] * t + a[3] * t**2 + a[4] * ctx.log(t)
        )

    t_lm_, g, u_ = ctx.mpf(t_lm), ctx.mpf(1.49), ctx.mpf(u)
    return ctx, lambda t: t_lm_ - (p(t_lm_) - u_ * p(t)) / g


def schumann_oracle(u: float, t_lm: float = T_LM, top: float = T_LM) -> float:
    """The root of equation 11 in [t_lm - 20, top], where the residual
    goes from below 0 to above, mpmath at 40 digits, by bisection."""
    ctx, right = schumann_right(u, t_lm)
    low, high = ctx.mpf(t_lm) - 20, ctx.mpf(top)
    for _ in range(140):
        middle = (low + high) / 2
        if middle - right(middle) < 0:
            low = middle
        else:
            high = middle
    return float(low)


def moved(written: str, root: float, u: float) -> float:
    """How far a residual of two machine epsilons of the members of a
    writing of equation 11 moves its root, by its slope there (mpmath)."""
    ctx, right = schumann_right(u)
    million = ctx.mpf(10) ** 6
    members: Callable[[Any], tuple[Any, Any]] = {
        "{left} == {right}": lambda t: (t, right(t)),
        "1e6 * {left} == 1e6 * ({right})": lambda t: (million * t, million * right(t)),
        "ln({left}) == ln({right})": lambda t: (ctx.log(t), ctx.log(right(t))),
    }[written]

    def residual(t: Any) -> Any:
        left, right_ = members(t)
        return left - right_

    t = ctx.mpf(root)
    size = max(abs(m) for m in members(t))
    return float(2 * EPS * size / abs(ctx.diff(residual, t)))


@pytest.mark.parametrize(
    "written",
    [
        "{left} == {right}",
        "1e6 * {left} == 1e6 * ({right})",
        "ln({left}) == ln({right})",
    ],
)
def test_the_threshold_at_liquid_saturation_is_t_lm(written: str) -> None:
    f = (
        F["schumann1996_threshold_temperature_liquid"]
        if written == "{left} == {right}"
        else schumann_eq11(written)
    )
    t_lm = F["schumann1996_maximum_threshold_temperature_liquid"].evaluate(G=G)
    assert float(t_lm.to("K").magnitude) == T_LM
    # On the end, exactly: the double root of the tangent mixing line.
    for u in (1.0, 1 - 1e-15, 1 + 1e-15):
        assert threshold(f, u) == (T_LM, [])
    below, said = threshold(f, 1 - 1e-12)
    exact = schumann_oracle(1 - 1e-12)
    # Ill-conditioned there: within 1e-7 K, or what two roundings of the
    # members of this writing move the root, for the logarithm.
    limit = max(1e-7, moved(written, exact, 1 - 1e-12))
    assert below == pytest.approx(exact, abs=limit)
    assert below - T_LM == pytest.approx(-1.396e-5, abs=limit + 1e-8)
    assert said == []
    above, said = threshold(f, 1 + 1e-12)
    assert math.isnan(above)
    assert any("no root" in s for s in said)
    # A bound below the tangent point: the end, its residual 0.
    assert threshold(f, 1.0, T_LM - 0.01) == (T_LM - 0.01, [])
    # Above it, two roots under the bound, 0.02 K apart.
    beyond, said = threshold(f, 1.0, T_LM + 0.01)
    assert math.isnan(beyond)
    assert any("several roots" in s for s in said)
    middle, said = threshold(f, 0.42)
    assert middle - T_LM == pytest.approx(-7.731, abs=1e-3)
    assert middle == pytest.approx(schumann_oracle(0.42), abs=1e-9)


@pytest.mark.parametrize("below", [1e-14, 2e-14, 5e-14, 8e-14])
def test_near_liquid_saturation_the_threshold_is_t_lm_within_its_limit(
    below: float,
) -> None:
    # Just below U = 1 the residual at T_LM is still zero to the precision
    # of its members: the threshold is the end of its interval, T_LM, some
    # 4e-6 K at most above the exact root, as the documentation states.
    f = F["schumann1996_threshold_temperature_liquid"]
    assert threshold(f, 1 - below) == (T_LM, [])
    assert 0 < T_LM - schumann_oracle(1 - below) <= 4e-6


def test_the_two_roots_under_a_bound_above_the_tangent_point() -> None:
    f = F["schumann1996_threshold_temperature_liquid"]
    found = f._every_root(
        {"T_LM": np.array(T_LM + 0.01), "U": np.array(1.0), "G": np.array(1.49)}, None
    )
    assert found.status == _roots.SEVERAL
    low, high = (float(v) for v in found.every)
    assert high == T_LM + 0.01
    assert low == pytest.approx(schumann_oracle(1.0, T_LM + 0.01, T_LM), abs=1e-9)
    assert found.double.tolist() == [False, False]


def test_a_search_that_ends_at_the_tangent_point_gives_it() -> None:
    f = F["schumann1996_threshold_temperature_liquid"]
    values = {"T_LM": np.array(T_LM), "U": np.array(1.0), "G": np.array(1.49)}
    # The residual is exactly 0 at a score of samples less than 5e-7 K
    # below T_LM: one double root, the end.
    found = f._every_root(values, (200.0, T_LM))
    assert (int(found.status), float(found.value)) == (_roots.ONE, T_LM)
    assert found.double.tolist() == [True]
    # An interval within the band where the residual is zero to its
    # precision (some 4e-6 K): no root to tell there.
    narrow = f._every_root(values, (T_LM - 1e-6, T_LM + 1e-6))
    assert narrow.status == _roots.CONTINUUM


def test_a_writing_that_loses_its_digits_answers_in_its_noise() -> None:
    # Adding 1e6 to both members leaves 1e-10 of the residual's digits:
    # near the tangent point, the root lies where that noise does.
    f = schumann_eq11("{left} + 1e6 == {right} + 1e6")
    assert threshold(f, 1.0)[0] == pytest.approx(T_LM, abs=1e-3)
    assert threshold(f, 0.42)[0] == pytest.approx(schumann_oracle(0.42), abs=1e-6)


# --- kappa-Koehler, a pair of close roots ----------------------------------

KOEHLER = (
    SOURCE
    + """
[formulations.kohler]
label = "kappa-Koehler, wet diameter"
expression = "S == (D**3 - D_d**3) / (D**3 - D_d**3 * (1 - kappa)) * exp(A / D)"
fixed_units = true
output = { identifier = "D", kind = "Height", unit = "M", description = "wet diameter" }
inputs = [
  { identifier = "S", kind = "RelativeHumidity", unit = "UNITLESS", description = "saturation ratio" },
  { identifier = "D_d", kind = "Height", unit = "M", description = "dry diameter" },
  { identifier = "kappa", kind = "RelativeHumidity", unit = "UNITLESS", description = "hygroscopicity" },
  { identifier = "A", kind = "Height", unit = "M", description = "Kelvin length" },
]

[[formulations.kohler.citations]]
reference = "src"

[[formulations.kohler.domains]]
at_least = { D = "D_d" }
criterion = "The wet diameter is at least the dry one."
"""
)


def test_a_pair_of_close_roots_is_never_lost() -> None:
    a, dry, kappa = 2.1e-9, 100e-9, 0.6
    ctx = mpmath.MPContext()
    ctx.dps = 40
    a_, dry_, kappa_ = ctx.mpf(a), ctx.mpf(dry), ctx.mpf(kappa)

    def s_of(d: Any) -> Any:
        return (d**3 - dry_**3) / (d**3 - dry_**3 * (1 - kappa_)) * ctx.exp(a_ / d)

    def slope(d: Any) -> Any:
        return ctx.diff(s_of, d)

    critical = ctx.findroot(
        slope, (ctx.mpf("0.5e-6"), ctx.mpf("2e-6")), solver="anderson"
    )
    peak = s_of(critical)

    def bisect(residual: Any, low: Any, high: Any) -> Any:
        # Down to 1e-30 of the root: what 40 digits hold.
        below = residual(low) < 0
        while high - low > ctx.mpf("1e-30") * high:
            middle = (low + high) / 2
            if (residual(middle) < 0) == below:
                low = middle
            else:
                high = middle
        return low

    def oracle(s: float) -> list[Any]:
        target = ctx.mpf(s)
        if target >= peak:
            return []
        ends = [(dry_ * (1 + ctx.mpf("1e-30")), critical)]
        if target > 1:  # S tends to 1 from above as D grows
            ends.append((critical, a_ / (target - 1) * 10))
        return [bisect(lambda d: s_of(d) - target, *end) for end in ends]

    deltas = np.concatenate(
        [-np.logspace(-16, -6, 41), [0.0], np.logspace(-16, -1, 151)]
    )
    s = np.array([float(peak * (1 - d)) for d in deltas])
    f = load_catalog([KOEHLER]).formulations["kohler"]
    ones = np.ones(s.shape)
    found = f._every_root(
        {"S": s, "D_d": dry * ones, "kappa": kappa * ones, "A": a * ones}, None
    )
    for delta, target, row, double in zip(
        deltas, s, found.every, found.double, strict=True
    ):
        roots = [float(v) for v in row if not math.isnan(v)]
        twice = len(roots) == 1 and bool(double[0])
        expected = oracle(target)
        if abs(delta) <= 1e-15:
            assert twice, delta
            assert roots[0] == pytest.approx(float(critical), rel=1e-12)
        elif 1e-15 < delta < 1e-13:
            assert len(roots) == 2 or twice, delta
        elif -1e-13 < delta < -1e-15:
            assert not roots or twice, delta
        elif delta <= -1e-13:
            assert not roots, delta
        else:
            assert len(roots) == len(expected), delta
            for got, exact in zip(roots, expected, strict=True):
                # Within what a residual of a few roundings of S moves a
                # root, its slope small near the double root.
                moved = 4 * EPS * target / abs(float(slope(exact) * exact))
                assert abs(got / float(exact) - 1) <= max(1e-9, moved), delta
    with pytest.warns(RootWarning, match="several roots"):
        f.evaluate(
            S=Q_(float(peak * (1 - ctx.mpf("1e-6"))), ""),
            D_d=Q_(dry, "m"),
            kappa=Q_(kappa, ""),
            A=Q_(a, "m"),
        )


# --- Paulus (1990), the M profile of an evaporation duct -------------------

PAULUS = (
    SOURCE
    + """
[formulations.m]
label = "M profile of an evaporation duct"
expression = "M == M_0 + 0.125 * z - 0.125 * (delta + z_0) * ln((z + z_0) / z_0)"
fixed_units = true
output = { identifier = "z", kind = "Height", unit = "M", description = "height" }
inputs = [
  { identifier = "M", kind = "RelativeHumidity", unit = "UNITLESS", description = "modified refractivity" },
  { identifier = "M_0", kind = "RelativeHumidity", unit = "UNITLESS", description = "at the surface" },
  { identifier = "delta", kind = "Height", unit = "M", description = "duct height" },
  { identifier = "z_0", kind = "Height", unit = "M", description = "roughness length" },
]

[[formulations.m.citations]]
reference = "src"
"""
)


def test_the_heights_of_a_modified_refractivity_are_double_at_the_duct() -> None:
    m0, delta, z0 = 325.0, 13.0, 1.5e-4
    lowest = m0 + 0.125 * delta - 0.125 * (delta + z0) * math.log((delta + z0) / z0)
    ctx = mpmath.MPContext()
    ctx.dps = 40

    def heights(target: float) -> list[float]:
        c, z0_ = ctx.mpf(delta) + ctx.mpf(z0), ctx.mpf(z0)
        k = (ctx.mpf(target) - ctx.mpf(m0)) / ctx.mpf("0.125") + z0_
        big = k / c + ctx.log(c / z0_)
        return sorted(
            float(ctx.re(-ctx.lambertw(-ctx.exp(-big), b)) * c - z0_) for b in (0, -1)
        )

    f = load_catalog([PAULUS]).formulations["m"]

    def found(target: float, search: Any = None) -> Any:
        values = {"M": np.array(target), "M_0": np.array(m0)}
        values |= {"delta": np.array(delta), "z_0": np.array(z0)}
        return f._every_root(values, search)

    double = found(lowest)
    assert (int(double.status), float(double.value)) == (_roots.ONE, 13.0)
    assert double.double.tolist() == [True]
    pair = found(lowest + 1e-6)
    assert pair.status == _roots.SEVERAL
    assert roots_of(pair)[0] == pytest.approx(heights(lowest + 1e-6), rel=1e-9)
    assert roots_of(pair)[0] == pytest.approx([12.9856, 13.0144], abs=1e-4)
    surface = found(m0, (0.0, 40.0))
    assert (int(surface.status), float(surface.value)) == (_roots.ONE, 0.0)


# --- Appleman (1953), a pole inside ------------------------------------------


def test_the_pole_of_appleman_is_no_root_and_the_bound_stays() -> None:
    f = F["appleman1953_critical_temperature_fixed_mixing"]
    # The bound of the critical temperature at the triple point leaves out
    # the other roots, from the boiling point up to about 650 K (not always
    # below 10 % of relative humidity) and, below saturation, beyond 1e9 K.
    assert f._search_interval(None)[1] == 273.16
    values = {"f_w": np.array([0.0, 60.0, 100.0]), "p": np.full(3, 100.0)}
    values["dT"] = np.full(3, 60.0)
    assert (f._every_root(values, (255.0, 262.0)).status == _roots.NONE).all()
    assert (f._every_root(values, None).status == _roots.ONE).all()
    found = f.evaluate(
        basis="physical", f_w=Q_(0.0, "percent"), p=Q_(100.0, "hPa"), dT=Q_(60.0, "K")
    )
    # On ITS-90: the root lies at 178.45 K on the IPTS-48 scale of the
    # equation, its output converted.
    assert found.to("K").magnitude == pytest.approx(178.49, abs=0.01)
    p = np.array(
        [10.0, 20.0, 30.0, 50.0, 70.0, 100.0, 150.0, 200.0, 300.0, 500.0, 1000.0]
    )
    grid = np.meshgrid(
        p, np.geomspace(0.5, 60.0, 25), [0.0, 40.0, 80.0, 100.0], indexing="ij"
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        swept = f.evaluate(
            outside="ignore",
            p=Q_(grid[0], "hPa"),
            dT=Q_(grid[1], "K"),
            f_w=Q_(grid[2], "percent"),
        )
    assert swept.magnitude.size == 1100
    assert not np.isnan(swept.magnitude).any()


# --- Monotonicity within a relative bound ------------------------------------


def test_the_threshold_is_proven_increasing_in_u_below_saturation() -> None:
    f = F["schumann1996_threshold_temperature_liquid"]
    box = {"G": (1.49, math.nextafter(1.49, math.inf))}
    box["T_LM"] = (T_LM, math.nextafter(T_LM, math.inf))
    below = monotonicity(f, "U", {**box, "U": (0.0, 0.99)})
    assert (below.status, below.direction, below.strict) == (
        "proven",
        "increasing",
        True,
    )
    # The default interval of T_LC ends at T_LM, its bound, and starts
    # above 0 K.
    low, high = below.over["T_LC"]
    assert 0.0 < low < 1e-300
    assert high == math.nextafter(T_LM, math.inf)
    # Up to saturation, h_T vanishes at the corner: unproven, never refuted.
    up = monotonicity(f, "U", {**box, "U": (0.0, 1.0)})
    assert (up.status, up.direction) == ("unproven", None)


BOUNDED = (
    SOURCE
    + """
[formulations.r]
label = "r"
expression = "y + 2e-3 * y**2 == x + 2e-3 * x**2 - 5 * (1 - U)"
fixed_units = true
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [
  { identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" },
  { identifier = "U", kind = "DimensionlessRatio", unit = "UNITLESS", description = "U" },
]

[[formulations.r.domains]]
bounds = { y = [200, 300] }
criterion = "y within 200 and 300."

[[formulations.r.domains]]
SIDE = { y = "x" }
criterion = "y bounded by x."
"""
)


def test_the_unknown_s_interval_follows_its_relative_bound() -> None:
    most = load_catalog([BOUNDED.replace("SIDE", "at_most")]).formulations["r"]
    least = load_catalog([BOUNDED.replace("SIDE", "at_least")]).formulations["r"]
    box = {"U": (0.0, 1.0), "x": (220.0, 250.0)}
    assert monotonicity(most, "U", box).over["y"] == (200.0, 250.0)
    assert monotonicity(least, "U", box).over["y"] == (220.0, 300.0)
    # Below where the unknown is sought: no root there, which is said.
    with pytest.raises(ValueError, match="no value of y lies where its root"):
        monotonicity(most, "U", {"U": (0.0, 1.0), "x": (150.0, 180.0)})
    # The interval of the bound missing, or not one: said as for any input.
    with pytest.raises(ValueError, match="give an interval for x"):
        monotonicity(most, "U", {"U": (0.0, 1.0)})
    malformed: dict[str, Any] = {"U": (0.0, 1.0), "x": (230.0,)}
    with pytest.raises(ValueError, match="not enough values"):
        monotonicity(most, "U", malformed)


def test_a_root_at_zero_keeps_zero_in_the_unknown_s_interval() -> None:
    # y = 0 solves y (y + 1 - x) = 0 for every x: the output is constant,
    # never strictly increasing; 0 is kept, the residual defined there.
    entry = (
        SOURCE
        + """
[formulations.z]
label = "z"
expression = "y * (y + 1 - x) == 0"
fixed_units = true
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }]

[[formulations.z.domains]]
bounds = { y = [0, 10] }
criterion = "y within 0 and 10."

[[formulations.z.domains]]
at_most = { y = "x" }
criterion = "y at most x."
"""
    )
    f = load_catalog([entry]).formulations["z"]
    found = monotonicity(f, "x", {"x": (0.0, 0.5)})
    assert found.over["y"] == (0.0, 0.5)
    assert not found.strict


@pytest.mark.parametrize(
    ("expression", "moved"),
    [
        ("y + 0.1 * atan(2 / y) == x", True),
        ("y + sqrt(y - 11) == x", True),
        ("y + 0.1 * ln(y) == x", True),
        ("sqrt(y) + y == x", False),
    ],
)
def test_zero_leaves_the_unknown_s_interval_where_the_residual_is_undefined(
    expression: str, moved: bool
) -> None:
    # Undefined at 0 for SymPy: infinite, a range of values (atan of an
    # infinite argument) or not real. Defined there, 0 stays, and the slope
    # infinite at 0 leaves strictness unproven.
    entry = (
        SOURCE
        + f"""
[formulations.w]
label = "w"
expression = "{expression}"
fixed_units = true
citations = [{{ reference = "src" }}]
output = {{ identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }}
inputs = [{{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }}]

[[formulations.w.domains]]
bounds = {{ y = [0, 10] }}
criterion = "y within 0 and 10."
"""
    )
    from nomogram.monotonicity import _undefined_at_zero

    f = load_catalog([entry]).formulations["w"]
    assert _undefined_at_zero(f) is moved
    if expression.startswith(("y + 0.1", "sqrt")):
        found = monotonicity(f, "x", {"x": (1.0, 5.0)})
        assert found.over["y"][0] == (sys.float_info.min if moved else 0.0)
        assert found.direction == "increasing"
        assert found.strict is moved


@pytest.mark.parametrize("value", ["1e-400", "3e-324", "2.5e-324", "4.9e-324"])
def test_a_sign_is_kept_below_the_smallest_float(value: str) -> None:
    from nomogram.monotonicity import _float

    tiny = mpmath.mpf(value)
    assert _float(tiny, -1) == math.ulp(0.0)
    assert _float(-tiny, 1) == -math.ulp(0.0)
    assert _float(-tiny, -1) == -math.ulp(0.0)
    assert _float(tiny, 1) == math.ulp(0.0)
    assert _float(mpmath.mpf(0), -1) == 0.0


# --- A loop through an implicit equation ------------------------------------

HELPER = (
    SOURCE
    + """
[formulations.humidity]
label = "U, a loop through T_LC that leaves it as it is"
expression = "U_0 + 1e-300 * T_LC"
fixed_units = true
output = { identifier = "U", kind = "RelativeHumidity", unit = "UNITLESS", description = "U" }
inputs = [
  { identifier = "U_0", kind = "RelativeHumidity", unit = "UNITLESS", description = "U" },
  { identifier = "T_LC", kind = "ThermodynamicTemperature", unit = "K", description = "T_LC" },
]

[[formulations.humidity.citations]]
reference = "src"
"""
)


def loop(helper: str = HELPER, key: str = "humidity") -> System:
    eq11 = F["schumann1996_threshold_temperature_liquid"]
    return System(
        "loop",
        "A loop through equation 11",
        (Equation(load_catalog([helper]).formulations[key]), Equation(eq11)),
        start={"T_LC": "300"},
    )


@pytest.mark.parametrize("u", [0.42, 1.0])
@pytest.mark.parametrize("start", [T_LM + 5.0, T_LM + 0.5, None])
def test_a_loop_keeps_the_threshold_below_its_bound(u: float, start: Any) -> None:
    # None: the first guess of the system, 300 K.
    eq11 = F["schumann1996_threshold_temperature_liquid"]
    first: dict[str, Any] = {}
    if start is not None:
        first["start"] = {"T_LC": Q_(start, "K")}
    solution = loop().evaluate(T_LM=Q_(T_LM, "K"), U_0=Q_(u, ""), G=G, **first)
    found = float(solution["T_LC"].to("K").magnitude)
    direct = float(
        eq11.evaluate(T_LM=Q_(T_LM, "K"), U=Q_(u, ""), G=G).to("K").magnitude
    )
    assert found <= T_LM
    assert found == pytest.approx(direct, abs=1e-9)


COUPLED = (
    SOURCE
    + """
[formulations.coupled]
label = "U, linear in T_LC"
expression = "U_0 + c * (T_LC - T_LM)"
fixed_units = true
output = { identifier = "U", kind = "RelativeHumidity", unit = "UNITLESS", description = "U" }
inputs = [
  { identifier = "U_0", kind = "RelativeHumidity", unit = "UNITLESS", description = "U" },
  { identifier = "c", kind = "DimensionlessRatio", unit = "UNITLESS", description = "c" },
  { identifier = "T_LC", kind = "ThermodynamicTemperature", unit = "K", description = "T_LC" },
  { identifier = "T_LM", kind = "ThermodynamicTemperature", unit = "K", description = "T_LM" },
]

[[formulations.coupled.citations]]
reference = "src"
"""
)


@pytest.mark.parametrize("start", [T_LM + 1e-3, None])
def test_a_loop_whose_passes_fail_starts_again_from_its_first_guess(
    start: Any,
) -> None:
    # Not a contraction: from above T_LM, the passes take U beyond 1,
    # where equation 11 has no root. Newton's method then starts from the
    # first guess and reaches the one solution below T_LM.
    eq11 = F["schumann1996_threshold_temperature_liquid"]
    u0, c = 0.2, -0.1

    def gap(t: float) -> float:
        u = Q_(u0 + c * (t - T_LM), "")
        found = eq11.evaluate(T_LM=Q_(T_LM, "K"), U=u, G=G)
        return float(found.to("K").magnitude) - t

    # U from 0.9 to 0.3, below saturation.
    low, high = T_LM - 7.0, T_LM - 1.0
    assert gap(low) > 0 > gap(high)
    for _ in range(80):
        middle = 0.5 * (low + high)
        low, high = (middle, high) if gap(middle) > 0 else (low, middle)
    first: dict[str, Any] = {}
    if start is not None:
        first["start"] = {"T_LC": Q_(start, "K")}
    solution = loop(COUPLED, "coupled").evaluate(
        T_LM=Q_(T_LM, "K"), U_0=Q_(u0, ""), c=Q_(c, ""), G=G, **first
    )
    found = float(solution["T_LC"].to("K").magnitude)
    assert found == pytest.approx(low, abs=1e-8)
    assert found - T_LM == pytest.approx(-5.537153, abs=1e-6)


def test_a_loop_without_a_root_says_so() -> None:
    # Above liquid saturation, equation 11 has no root below T_LM, from
    # any first guess: NaN, and the reason.
    with pytest.warns(ConvergenceWarning, match="not solved"):
        solution = loop().evaluate(
            T_LM=Q_(T_LM, "K"),
            U_0=Q_(1 + 1e-9, ""),
            G=G,
            start={"T_LC": Q_(T_LM + 5.0, "K")},
        )
    assert math.isnan(solution["T_LC"].magnitude)
