# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Which inputs make a result vary, over ranges where they all change.

:func:`sobol_indices` divides the variance of a result between the inputs,
each crossing its range while the others cross theirs: what
:func:`nomogram.sensitivity.sensitivity` does not say, which changes one input
or one group at a time.

Every combination of a few levels of each input is computed, a full factorial
design, with the levels at the nodes of Gauss and Legendre, where a weighted
sum is an integral. Nothing is drawn at random. Two checks say whether that is
enough; otherwise there is no index.

The number of combinations grows too fast beyond six inputs or coefficients:
the derivatives, or the effect of each alone, tell first which ones matter.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from types import MappingProxyType
from typing import Any

import numpy as np

from nomogram.comparison import Evaluable
from nomogram.model import Basis, Outside, ScaleConversion
from nomogram.sensitivity import (
    Remark,
    RemarkKind,
    _difference_unit,
    _end_to_end,
    _Result,
    _Run,
    _scalar,
    _shown,
    _solves,
)
from nomogram.systems import System
from nomogram.units import Q_

__all__ = ["OutputIndices", "SobolIndices", "sobol_indices"]

#: The most inputs and coefficients that vary together.
_MOST = 6

#: The fewest and the most levels of each.
_LEVELS = (4, 16)

#: The most combinations: of the inputs, where the formula gives the result
#: or where an equation is solved for it; of the coefficients, which are
#: taken one after the other.
_EXPLICIT, _SOLVED, _COEFFICIENTS = 20_000, 4_096, 1_296

#: The points, and of the coefficients among them, the variance is checked at.
_CHECKED, _CHECKED_COEFFICIENTS = 4_096, 256

#: A standard deviation below this share of the mean is rounding.
_ROUNDING = 1e-12

#: The most an index may change with one level less, and the variance differ
#: from that of other points.
_SETTLED, _SAME_VARIANCE = 0.01, 0.05


@dataclass(frozen=True)
class OutputIndices:
    """What makes one output vary.

    Attributes
    ----------
    output : str
        Identifier of the output.
    first_order : mapping of str to float or numpy.ndarray
        The share of the variance that each input explains alone, by name.
        NaN where the checks fail, or a combination has no result.
    total_order : mapping of str to float or numpy.ndarray
        The share lost if that input stopped varying: the first, and all it
        does together with others. They add up to more than 1 when inputs
        act together.
    mean : pint.Quantity
        The mean of the result over the ranges; NaN where the checks fail.
    standard_deviation : pint.Quantity
        The square root of its variance; 0 for a result that does not vary,
        which has no indices.
    change : float or numpy.ndarray
        The most an index changed with one level less: 0.01 at most.
    variance_ratio : float or numpy.ndarray
        The variance over that of other points, spread evenly: 1 within 0.05.
        A narrow peak between the levels shows here.
    settled : bool or numpy.ndarray of bool
        Whether both checks pass. They are checks, not a proof: a jump close
        to the end of a range may escape them.
    remarks : tuple of Remark
        Why some combinations have no result.
    """

    output: str
    first_order: Mapping[str, Any]
    total_order: Mapping[str, Any]
    mean: Any
    standard_deviation: Any
    change: Any
    variance_ratio: Any
    settled: Any
    remarks: tuple[Remark, ...] = ()

    def __str__(self) -> str:
        """The table of the indices; medians for arrays."""
        title = (
            f"{self.output}: mean {_shown(self.mean)}, standard deviation "
            f"{_shown(self.standard_deviation)}"
        )
        size = np.size(self.settled)
        if size > 1:
            title += f" (medians of {size} values)"
        width = max(map(len, self.first_order))
        lines = [title, f"{'':{width}}  alone   in all"]
        for name, one in self.first_order.items():
            shares = (_share(one), _share(self.total_order[name]))
            lines.append(f"{name:{width}}  {shares[0]}  {shares[1]}".rstrip())
        constant = np.asarray(self.standard_deviation.magnitude) == 0
        if np.any(constant):
            lines.append(f"Does not vary for {int(np.sum(constant))} of {size}.")
        unsettled = int(np.sum(~np.asarray(self.settled) & ~constant))
        if unsettled:
            lines.append(
                f"Not settled for {unsettled} of {size}: "
                "a jump, a narrow peak or a missing result; take narrower ranges."
            )
        lines.extend(f"{remark}." for remark in self.remarks)
        return "\n".join(lines)


@dataclass(frozen=True)
class SobolIndices:
    """What :func:`sobol_indices` gives.

    Attributes
    ----------
    key : str
        Key of the formulation, composition, inverse or system.
    over : mapping of str to (pint.Quantity, pint.Quantity)
        The ranges, each value in them being as likely, whatever the others.
    at : mapping of str to pint.Quantity
        The values of the inputs that do not vary.
    levels : int
        How many values of each input are combined.
    outputs : mapping of str to OutputIndices
        By output.
    """

    key: str
    over: Mapping[str, tuple[Any, Any]]
    at: Mapping[str, Any]
    levels: int
    outputs: Mapping[str, OutputIndices]

    @property
    def _only(self) -> OutputIndices:
        if len(self.outputs) != 1:
            names = ", ".join(self.outputs)
            msg = f"{self.key} has several outputs: take one of outputs[...], {names}"
            raise ValueError(msg)
        return next(iter(self.outputs.values()))

    @property
    def first_order(self) -> Mapping[str, Any]:
        """The indices of each input alone, when there is one output."""
        return self._only.first_order

    @property
    def total_order(self) -> Mapping[str, Any]:
        """The indices with what inputs do together, when there is one output."""
        return self._only.total_order

    def __str__(self) -> str:
        """One table by output, then what the indices suppose."""
        ranges = [
            f"{name} from {_shown(low)} to {_shown(high)}"
            for name, (low, high) in self.over.items()
        ]
        return "\n".join(
            [
                f"{self.key}: shares of the variance, {self.levels} levels",
                *(str(one) for one in self.outputs.values()),
                f"Uniform and independent: {'; '.join(ranges)}.",
            ]
        )


def sobol_indices(
    target: Evaluable | System,
    over: Mapping[str, tuple[Any, Any]],
    at: Mapping[str, Any] | None = None,
    *,
    levels: int | None = None,
    output: str | Iterable[str] | None = None,
    outside: Outside = "nan",
    basis: Basis = "all",
    scale: ScaleConversion = "convert",
) -> SobolIndices:
    """Divide the variance of a result between the inputs that vary.

    Parameters
    ----------
    target : Formulation, Composition, Partial, NumericalInverse or System
        What to evaluate, or any other
        :class:`~nomogram.comparison.Evaluable`.
    over : mapping of str to (pint.Quantity, pint.Quantity)
        The two ends of the range of each input that varies, two to six of
        them, by identifier; or of a coefficient, named as in
        :func:`~nomogram.sensitivity.sensitivity`. Every value of a range is
        taken to be as likely, whatever the others: the indices depend on it.
    at : mapping of str to pint.Quantity, optional
        The values of the inputs that do not vary; they may be arrays, as may
        the ends of a range.
    levels : int, optional
        How many values of each to combine, from 4 to 16. By default, as many
        as 20 000 combinations allow; 4096 where an equation is solved for
        each, and 1296 of the coefficients.
    output : str or iterable of str, optional
        For a system, the variables wanted; all those it gives by default.
    outside, basis, scale
        As for :meth:`nomogram.model.Formulation.evaluate`. A combination
        without a result leaves the indices without a value.

    Returns
    -------
    SobolIndices
        The indices by output, and what was checked.

    Raises
    ------
    TypeError
        If an input is missing or unexpected, or a value is not a quantity.
    ValueError
        If fewer than two inputs vary, or more than six, a range does not
        rise, or the levels make too many combinations.

    Notes
    -----
    The names are those of SciPy (``scipy.stats.sobol_indices``), which
    estimates the indices from draws. Inputs tied to one another, as a dew
    point to a temperature, are not independent: give the ranges of a
    temperature and of a dew point depression.
    """
    run = _Run(target, output, outside, basis, scale)
    key = target.key
    if not 2 <= len(over) <= _MOST:
        msg = (
            f"{key}: two to {_MOST} inputs vary together, not {len(over)}; the "
            "derivatives or the effects of sensitivity say which ones matter"
        )
        raise ValueError(msg)
    given = dict(at or {})
    both = [name for name in over if name in given]
    if both:
        msg = f"{key}: {', '.join(both)} cannot both vary and have one value"
        raise ValueError(msg)
    ranges: Mapping[str, Any] = over
    for name, pair in ranges.items():
        if not isinstance(pair, (tuple, list)) or len(pair) != 2:
            msg = f"{key}: the range of {name} is its two ends, not {pair!r}"
            raise TypeError(msg)
        if name in run.inputs:
            given[name] = pair[0]
    values = run.checked_values(given)
    grids = run.checked_ranges(over, values, 2)
    ends = {
        name: (
            Q_(_end(one, 0, ranges[name]), one.units),
            Q_(_end(one, 1, ranges[name]), one.units),
        )
        for name, one in grids.items()
    }
    moving = [name for name in over if name in run.inputs]
    others = [name for name in over if name not in run.inputs]
    levels = _checked_levels(key, levels, len(moving), len(others), _solves(target))
    still = {name: one for name, one in values.items() if name not in over}
    shape = np.broadcast_shapes(
        *(np.shape(one.magnitude) for one in still.values()),
        *(np.shape(low.magnitude) for low, _ in ends.values()),
    )
    problem = _Problem(run, {**values, **still}, ends, moving, others, shape)
    marks: dict[str, set[RemarkKind]] = {name: set() for name in run.outputs}
    fine, coarse = (
        {
            name: _indices(one.value.magnitude, n, len(over), shape)
            for name, one in problem.grid(n, marks).items()
        }
        for n in (levels, levels - 1)
    )
    spread, weights = problem.spread(marks)
    outputs = {}
    for name in run.outputs:
        first, total, mean, variance = fine[name]
        result = spread[name].value
        with np.errstate(all="ignore"):
            change = np.abs(
                np.stack([first - coarse[name][0], total - coarse[name][1]])
            ).max(axis=(0, 1))
            others_found = np.asarray(result.magnitude, dtype=float)
            middle = np.tensordot(weights, others_found, axes=1)
            other = np.tensordot(weights, (others_found - middle) ** 2, axes=1)
            ratio = variance / other
            settled = (change <= _SETTLED) & (np.abs(ratio - 1) <= _SAME_VARIANCE)
            constant = np.sqrt(np.maximum(variance, other)) <= _ROUNDING * abs(mean)
            settled &= ~constant
            known = settled | constant
            mean = np.where(known, mean, np.nan)
            variance = np.where(known, np.where(constant, 0.0, variance), np.nan)
        shares = [
            {
                one: _scalar(np.where(settled, some[k], np.nan))
                for k, one in enumerate([*others, *moving])
            }
            for some in (first, total)
        ]
        outputs[name] = OutputIndices(
            name,
            MappingProxyType({n: shares[0][n] for n in over}),
            MappingProxyType({n: shares[1][n] for n in over}),
            Q_(_scalar(mean), result.units),
            Q_(_scalar(np.sqrt(variance)), _difference_unit(result.units)),
            _scalar(change),
            _scalar(ratio),
            _scalar(settled),
            tuple(
                Remark(kind, "range", True)
                for kind in RemarkKind
                if kind in marks[name]
            ),
        )
    return SobolIndices(
        key,
        MappingProxyType(ends),
        MappingProxyType(still),
        levels,
        MappingProxyType(outputs),
    )


@dataclass(frozen=True)
class _Problem:
    """One target over its ranges."""

    run: _Run
    values: Mapping[str, Any]
    ends: Mapping[str, tuple[Any, Any]]
    moving: list[str]
    others: list[str]
    shape: tuple[int, ...]

    def place(self, name: str, share: Any) -> Any:
        """Where a share of the range is, along a first axis."""
        low, high = self.ends[name]
        share = np.asarray(share).reshape(-1, *[1] * len(self.shape))
        return Q_(low.magnitude * (1 - share) + high.magnitude * share, low.units)

    def numbers(self, shares: Any) -> dict[str, float]:
        """The values of the coefficients at some shares of their ranges."""
        found = {}
        for name, share in zip(self.others, shares, strict=True):
            low, high = (float(one.magnitude) for one in self.ends[name])
            found[name] = low * (1 - share) + high * share
        return found

    def grid(
        self, levels: int, marks: dict[str, set[RemarkKind]]
    ) -> dict[str, _Result]:
        """Every combination of the levels: the coefficients first, then the
        inputs, in their order."""
        nodes = (1 + np.polynomial.legendre.leggauss(levels)[0]) / 2
        rows = _combined(nodes, len(self.moving))
        moved = {n: self.place(n, rows[:, k]) for k, n in enumerate(self.moving)}
        return self._joined(
            [
                (len(rows), moved, self.numbers(shares))
                for shares in _combined(nodes, len(self.others))
            ],
            marks,
        )

    def spread(
        self, marks: dict[str, set[RemarkKind]]
    ) -> tuple[dict[str, _Result], Any]:
        """Other points, as evenly spread as can be, each a fixed step from
        the one before, and their weights.

        The range is crossed up and down, and the first and last points weigh
        less: the sums of a smooth result then converge much faster.
        """
        count = len(self.moving) + len(self.others)
        ratio = 2.0
        for _ in range(60):  # the root of x ** (count + 1) = x + 1
            ratio = (1 + ratio) ** (1 / (count + 1))
        steps = ratio ** -np.arange(1.0, count + 1)
        runs = _CHECKED_COEFFICIENTS if self.others else 1
        each = _CHECKED // runs if self.moving else 1
        points = (0.5 + np.arange(1, runs * each + 1)[:, None] * steps) % 1
        points = 1 - np.abs(2 * points - 1)
        # One run holds one value of each coefficient, and the inputs at
        # every runs-th point.
        rows = np.arange(runs * each).reshape(each, runs).T
        blocks = []
        for some in rows:
            moved = {
                n: self.place(n, points[some, k]) for k, n in enumerate(self.moving)
            }
            numbers = self.numbers(points[some[0], len(self.moving) :])
            blocks.append((each, moved, numbers))
        weights = np.outer(_window(runs), _window(each)).ravel()
        return self._joined(blocks, marks), weights

    def _joined(
        self,
        blocks: list[tuple[int, dict[str, Any], dict[str, float]]],
        marks: dict[str, set[RemarkKind]],
    ) -> dict[str, _Result]:
        found = [
            (rows, self.run.rows(moved, self.values, self.shape, numbers))
            for rows, moved, numbers in blocks
        ]
        joined = {}
        for name in self.run.outputs:
            joined[name] = _end_to_end([(n, one[name]) for n, one in found], self.shape)
            marks[name] |= {
                kind for kind, where in joined[name].marks.items() if np.any(where)
            }
        return joined


def _window(count: int) -> Any:
    """Weights that rise, then fall, and add up to 1."""
    rising = 1 - np.abs((2 * np.arange(count) + 1) / count - 1)
    return rising / rising.sum()


def _combined(nodes: Any, count: int) -> Any:
    """Every combination of ``count`` of the nodes, the last one first to move."""
    if not count:
        return np.zeros((1, 0))
    return np.stack(np.meshgrid(*[nodes] * count, indexing="ij"), -1).reshape(-1, count)


def _indices(
    results: Any, levels: int, count: int, shape: tuple[int, ...]
) -> tuple[Any, Any, Any, Any]:
    """The first-order and total indices, in the order of the grid, the mean
    and the variance of its results."""
    table = np.asarray(results, dtype=float).reshape(*[levels] * count, *shape)
    weights = np.polynomial.legendre.leggauss(levels)[1] / 2

    def averaged(some: Any, axes: Iterable[int]) -> Any:
        for axis in sorted(axes, reverse=True):
            some = np.tensordot(weights, some, axes=(0, axis))
        return some

    every = range(count)
    with np.errstate(all="ignore"):
        mean = averaged(table, every)
        gaps = table - mean
        variance = averaged(gaps**2, every)
        first, total = [], []
        for k in every:
            alone = averaged(gaps, [j for j in every if j != k])
            without = averaged(gaps, [k])
            rest = averaged(without**2, range(count - 1))
            first.append(averaged(alone**2, [0]) / variance)
            total.append(1 - rest / variance)
    return np.stack(first), np.stack(total), mean, variance


def _checked_levels(
    key: str, levels: Any, inputs: int, coefficients: int, solves: bool
) -> int:
    most = _SOLVED if solves else _EXPLICIT
    least, largest = _LEVELS

    def fits(n: int) -> bool:
        together = int(n ** (inputs + coefficients))
        return together <= most and int(n**coefficients) <= _COEFFICIENTS

    if levels is not None and not isinstance(levels, int):
        msg = f"{key}: levels are a whole number, not {levels!r}"
        raise TypeError(msg)
    if levels is None:
        return max(n for n in range(least, largest + 1) if n == least or fits(n))
    if not least <= levels <= largest:
        msg = f"{key}: from {least} to {largest} levels, not {levels!r}"
        raise ValueError(msg)
    if levels > least and not fits(levels):
        msg = f"{key}: {levels} levels of each make too many combinations"
        raise ValueError(msg)
    return levels


def _end(grid: Any, which: int, pair: Any) -> Any:
    """One end of a range, without the axes added in front of its own."""
    depth = max(np.ndim(one.magnitude) for one in pair)
    shape = np.shape(grid.magnitude)
    return _scalar(grid.magnitude[which].reshape(shape[len(shape) - depth :]))


def _share(one: Any) -> str:
    valued = np.asarray(one, dtype=float)
    valued = valued[~np.isnan(valued)]
    return f"{100 * float(np.median(valued)):4.1f} %" if valued.size else "     -"
