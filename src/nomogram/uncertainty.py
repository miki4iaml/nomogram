# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The uncertainty of a result whose inputs carry one.

:func:`propagate` takes what :func:`nomogram.sensitivity.sensitivity` takes,
with an :class:`Uncertainty` for each input that has one, and gives the
uncertainty budget of the result (VIM, JCGM 200:2012, 2.33), in one of two
ways: the law of propagation of the GUM (JCGM 100:2008, 5.1.2 and 5.2.2), to
the first order, or the propagation of distributions by a Monte Carlo method
(JCGM 101:2008).

The first order takes the formula for a straight line. That is checked each
time: the formula is computed again one standard uncertainty away, for each
input alone and for all together, and compared with the line.

An uncertainty says what it is: "0.2 K" alone is refused, since it may be a
standard uncertainty, twice that, or a limit. The physical constants, the
coefficients and the formula itself are taken as exact, and the budget says so.
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from functools import lru_cache
from types import MappingProxyType
from typing import Any, Literal, get_args

import numpy as np
import pint

from nomogram.comparison import Evaluable
from nomogram.model import (
    Basis,
    Outside,
    PhysicalConstant,
    ScaleConversion,
    _unmasked,
)
from nomogram.sensitivity import (
    Change,
    Derivative,
    Remark,
    RemarkKind,
    _check_finite,
    _derivative,
    _difference_unit,
    _fixed,
    _fixed_array,
    _Result,
    _Run,
    _scalar,
    _shown,
    _solves,
    _step,
)
from nomogram.systems import System
from nomogram.units import Q_

__all__ = [
    "Contribution",
    "OutputUncertainty",
    "Uncertainty",
    "UncertaintyBudget",
    "propagate",
]

Method = Literal["first-order", "monte-carlo"]
Distribution = Literal["normal", "student", "rectangular", "triangular"]

#: The draws of one block (JCGM 101, 7.9.4 b): enough for 95 %.
_BLOCK = 10_000

#: The blocks that give the contribution of each input alone.
_ALONE = 2

#: The most results kept, over the values given and the outputs: 160 MB, and
#: several times that while they are sorted.
_MOST_KEPT = 20_000_000

#: The most draws by default: of a formula, and where each takes a search.
_DRAWS, _DRAWS_SOLVED = 2_000_000, 100_000


@dataclass(frozen=True)
class Uncertainty:
    """The uncertainty of an input, and what it means.

    Build it with one of its five class methods, by what the source of the
    value says.

    Attributes
    ----------
    standard_uncertainty : pint.Quantity
        The standard deviation that states it (VIM 2.30), as a difference.
    distribution : {"normal", "student", "rectangular", "triangular"}
        What the draws of a Monte Carlo method follow.
    degrees_of_freedom : float
        How well the standard uncertainty is known: infinite for one taken
        as known, n - 1 for that of the mean of n readings.
    stated : str
        What was given, in words.
    """

    standard_uncertainty: Any
    distribution: Distribution
    degrees_of_freedom: float = math.inf
    stated: str = ""

    def __post_init__(self) -> None:
        amount = _unmasked(self.standard_uncertainty)
        if not isinstance(amount, pint.Quantity):
            msg = f"an uncertainty is a quantity, not {self.standard_uncertainty!r}"
            raise TypeError(msg)
        _check_finite(amount.magnitude)
        if not np.all(np.asarray(amount.magnitude) >= 0):
            msg = f"an uncertainty is not negative: {self.standard_uncertainty!r}"
            raise ValueError(msg)
        if self.distribution not in get_args(Distribution):
            msg = f"a distribution is one of {', '.join(get_args(Distribution))}, not {self.distribution!r}"
            raise ValueError(msg)
        _check_freedom(self.degrees_of_freedom)
        if math.isfinite(self.degrees_of_freedom) != (self.distribution == "student"):
            msg = (
                "degrees of freedom are those of Student's distribution, and of "
                f"no other: not {self.degrees_of_freedom!r} for {self.distribution}"
            )
            raise ValueError(msg)
        amount = type(amount)(_fixed_array(amount.magnitude), amount.units)
        object.__setattr__(self, "standard_uncertainty", amount)

    @classmethod
    def standard(
        cls, amount: Any, *, degrees_of_freedom: float = math.inf
    ) -> Uncertainty:
        """A standard uncertainty: one standard deviation, k = 1."""
        return cls._normal(amount, 1.0, degrees_of_freedom, "standard")

    @classmethod
    def expanded(
        cls, amount: Any, *, k: float, degrees_of_freedom: float = math.inf
    ) -> Uncertainty:
        """An expanded uncertainty, with its coverage factor: 0.2 K, k = 2."""
        if not (k > 0 and math.isfinite(k)):
            msg = f"a coverage factor is positive, not {k!r}"
            raise ValueError(msg)
        return cls._normal(amount, k, degrees_of_freedom, f"k = {k:g}")

    @classmethod
    def interval(
        cls, amount: Any, *, probability: float, degrees_of_freedom: float = math.inf
    ) -> Uncertainty:
        """The half-width of an interval that holds the value with a
        probability: 0.2 K at 0.95."""
        _check_freedom(degrees_of_freedom)
        k = _coverage(_checked_probability(probability), degrees_of_freedom)
        stated = f"{100 * probability:g} %"
        return cls._normal(amount, k, degrees_of_freedom, stated)

    @classmethod
    def bounds(cls, amount: Any) -> Uncertainty:
        """Limits on each side, every value between them being as likely: the
        tolerance of an instrument, half the step of a display."""
        return cls(_over(amount, math.sqrt(3)), "rectangular", stated="bounds")

    @classmethod
    def triangular(cls, amount: Any) -> Uncertainty:
        """Limits on each side, the values near the middle being likelier."""
        return cls(_over(amount, math.sqrt(6)), "triangular", stated="triangular")

    @classmethod
    def _normal(
        cls, amount: Any, k: float, degrees_of_freedom: float, stated: str
    ) -> Uncertainty:
        known = math.isinf(degrees_of_freedom)
        if not known:
            stated += f", {degrees_of_freedom:g} degrees of freedom"
        return cls(
            _over(amount, k),
            "normal" if known else "student",
            degrees_of_freedom,
            stated,
        )


@dataclass(frozen=True)
class Contribution:
    """What the uncertainty of one input brings to a result.

    Attributes
    ----------
    name : str
        The input.
    uncertainty : Uncertainty
        As given.
    derivative : Derivative
        The sensitivity coefficient, at the values given.
    standard : pint.Quantity
        The standard uncertainty of the result if the other inputs were
        exact: the derivative times that of the input, to the first order;
        that of the results of draws of this input alone otherwise.
    share : float, numpy.ndarray or None
        Its square over the variance of the result; ``None`` with
        correlations, where the variance does not divide between inputs.
    """

    name: str
    uncertainty: Uncertainty
    derivative: Derivative
    standard: Any
    share: Any


@dataclass(frozen=True)
class OutputUncertainty:
    """The uncertainty of one output.

    Attributes
    ----------
    output : str
        Identifier of the output.
    value : pint.Quantity
        The result at the values given.
    standard : pint.Quantity
        Its combined standard uncertainty (VIM 2.31).
    low, high : pint.Quantity
        The ends of the coverage interval (VIM 2.36): around the value, to
        the first order; that leaves as many draws below as above otherwise.
        NaN where it is not known: see ``outside``, and ``remarks``.
    contributions : mapping of str to Contribution
        By input.
    linear : bool or numpy.ndarray of bool
        Whether the formula stays near the line of its derivatives one
        standard uncertainty away: what the first order supposes. It is a
        check, not a proof: a jump farther away is not seen.
    departure : pint.Quantity
        The farthest the formula was found from that line.
    tolerance : pint.Quantity
        The departure accepted: half a unit of the second significant digit
        of the standard uncertainty (JCGM 101, 7.9.2).
    degrees_of_freedom : float, numpy.ndarray or None
        The effective degrees of freedom, to the first order (GUM, G.4.1);
        ``None`` by a Monte Carlo method.
    mean : pint.Quantity or None
        The mean of the results of the draws, the estimate of JCGM 101
        (7.6): away from ``value`` where the formula bends.
    outside : float, numpy.ndarray or None
        The share of the draws that lie outside a validity domain.
    lost : float, numpy.ndarray or None
        The share of the draws without a result, for this reason or another:
        beyond half of what the interval leaves out, there is no interval.
    stable : bool, numpy.ndarray or None
        Whether more draws would leave the digits kept as they are; of what
        has a value, where too many draws are lost for an interval.
    remarks : tuple of Remark
        What to know about the value given, and about the others.
    """

    output: str
    value: Any
    standard: Any
    low: Any
    high: Any
    contributions: Mapping[str, Contribution]
    linear: Any
    departure: Any
    tolerance: Any
    degrees_of_freedom: Any = None
    mean: Any = None
    outside: Any = None
    lost: Any = None
    stable: Any = None
    remarks: tuple[Remark, ...] = ()

    def __getitem__(self, name: str) -> Contribution:
        """What one input brings."""
        return self.contributions[name]

    @property
    def remainder(self) -> Any:
        """The share of the variance no input brings alone: what the
        correlations, or the inputs together in a formula that is no sum,
        add to it or take away."""
        total = np.asarray(self.standard.magnitude, dtype=float) ** 2
        alone = sum(
            np.asarray(one.standard.magnitude, dtype=float) ** 2
            for one in self.contributions.values()
        )
        with np.errstate(all="ignore"):
            return _scalar(np.where(total > 0, 1 - alone / total, 0.0))

    def __str__(self) -> str:
        """The table of the budget; medians for arrays."""
        rows = [("", "given as", "distribution", "derivative", "contribution", "share")]
        for name, one in self.contributions.items():
            rows.append(
                (
                    name,
                    one.uncertainty.stated,
                    one.uncertainty.distribution,
                    _shown(one.derivative.value),
                    _shown(one.standard),
                    "" if one.share is None else _percent(one.share),
                )
            )
        widths = [max(map(len, column)) for column in zip(*rows, strict=True)]
        title = (
            f"{self.output} = {_shown(self.value)}, standard uncertainty "
            f"{_shown(self.standard)}, from {_shown(self.low)} to {_shown(self.high)}"
        )
        size = max(np.size(self.value.magnitude), np.size(self.standard.magnitude))
        if size > 1:
            title += f" (medians of {size} values)"
        lines = [
            title,
            *(
                "  ".join(
                    cell.ljust(width) for cell, width in zip(row, widths, strict=True)
                ).rstrip()
                for row in rows
            ),
        ]
        bent = ~np.asarray(self.linear)
        if self.mean is None and np.any(bent):
            lines.append(
                f"Not linear{_count(bent)}: a departure of {_shown(self.departure)} "
                f"for {_shown(self.tolerance)} accepted. Use method='monte-carlo'."
            )
        if self.mean is not None:
            lines.append(f"Mean of the draws: {_shown(self.mean)}.")
            if np.any(np.abs(np.asarray(self.remainder)) >= _SHOWN):
                lines.append(f"By no input alone: {_percent(self.remainder)}.")
            if np.any(np.asarray(self.lost) > 0):
                lines.append(
                    f"Draws without a result: {_percent(self.lost)}, outside a "
                    f"validity domain: {_percent(self.outside)}."
                )
            if not np.all(self.stable):
                moving = ~np.asarray(self.stable)
                lines.append(
                    f"Not stable yet{_count(moving)}: take more draws, or fewer values at once."
                )
        lines.extend(f"{remark}." for remark in self.remarks)
        return "\n".join(lines)


@dataclass(frozen=True)
class UncertaintyBudget:
    """What :func:`propagate` gives.

    Attributes
    ----------
    key : str
        Key of the formulation, composition, inverse or system.
    at : mapping of str to pint.Quantity
        The values of the inputs.
    outputs : mapping of str to OutputUncertainty
        By output: one for a formulation, several for a system.
    method : {"first-order", "monte-carlo"}
        How the uncertainties were propagated.
    probability : float
        The coverage probability of the intervals (VIM 2.37).
    correlation : mapping of (str, str) to float
        The correlation coefficients of the inputs, those given; any other
        two are taken as independent.
    exact : tuple of str
        The inputs without an uncertainty, taken as exact, as are the
        coefficients, the constants and the formulas themselves.
    coefficients, constants : tuple of str
        Those taken as exact.
    output_correlation : mapping of (str, str) to float or numpy.ndarray
        The correlation coefficients of the outputs of a system (GUM,
        7.2.5): without them, the uncertainty of their difference is unknown.
    first_order : UncertaintyBudget or None
        For a Monte Carlo method, what the first order gives.
    draws, seed : int or None
        How many draws were made, and from which seed.
    """

    key: str
    at: Mapping[str, Any]
    outputs: Mapping[str, OutputUncertainty]
    method: Method
    probability: float
    correlation: Mapping[tuple[str, str], float]
    exact: tuple[str, ...] = ()
    coefficients: tuple[str, ...] = field(default=(), repr=False)
    constants: tuple[str, ...] = field(default=(), repr=False)
    output_correlation: Mapping[tuple[str, str], Any] = field(default_factory=dict)
    first_order: UncertaintyBudget | None = field(default=None, repr=False)
    draws: int | None = None
    seed: int | None = None

    @property
    def _only(self) -> OutputUncertainty:
        if len(self.outputs) != 1:
            names = ", ".join(self.outputs)
            msg = f"{self.key} has several outputs: take one of outputs[...], {names}"
            raise ValueError(msg)
        return next(iter(self.outputs.values()))

    @property
    def value(self) -> Any:
        """The result, when there is one output."""
        return self._only.value

    @property
    def standard(self) -> Any:
        """Its standard uncertainty, when there is one output."""
        return self._only.standard

    @property
    def low(self) -> Any:
        """The low end of its coverage interval, when there is one output."""
        return self._only.low

    @property
    def high(self) -> Any:
        """The high end of its coverage interval, when there is one output."""
        return self._only.high

    def __getitem__(self, name: str) -> Contribution:
        """What one input brings, when there is one output."""
        return self._only[name]

    def validated(self, output: str | None = None) -> Any:
        """Whether the first order gives the interval of the Monte Carlo
        method, each end within the tolerance (JCGM 101, 8.1).

        That holds for this probability, these values and these
        uncertainties. False where either has no interval, or the draws are
        too few to tell.
        """
        if self.first_order is None:
            msg = f"{self.key}: only a Monte Carlo method validates the first order"
            raise ValueError(msg)
        here = self._only if output is None else self.outputs[output]
        there = self.first_order.outputs[here.output]
        gaps = [
            np.abs(np.asarray(one.magnitude) - np.asarray(other.magnitude))
            for one, other in ((here.low, there.low), (here.high, there.high))
        ]
        parts = np.stack(
            [np.asarray(one.standard.magnitude) for one in there.contributions.values()]
        )
        accepted = np.maximum(
            here.tolerance.magnitude, _rounding(here.value.magnitude, parts)
        )
        near = np.maximum(*gaps) <= accepted
        return _scalar(near & np.asarray(here.stable))

    def __str__(self) -> str:
        """One table by output, then how it was done and what is left out."""
        how = "first order of the GUM"
        if self.method == "monte-carlo":
            how = f"Monte Carlo, {self.draws} draws, seed {self.seed}"
        parts = [
            f"{self.key}: {how}, intervals at {100 * self.probability:g} %",
            *(str(one) for one in self.outputs.values()),
        ]
        said = [f"{a} and {b} {r:g}" for (a, b), r in self.correlation.items()]
        others = "the inputs are taken as independent"
        parts.append(
            f"Correlations: {', '.join(said)}; the other inputs as independent."
            if said
            else f"Without correlations: {others}."
        )
        exact = [f"inputs {', '.join(self.exact)}"] if self.exact else []
        for names, what in (
            (self.coefficients, "coefficient"),
            (self.constants, "constant"),
        ):
            if names:
                exact.append(f"{len(names)} {what}{'s' if len(names) > 1 else ''}")
        parts.append(f"Taken as exact: {'; '.join([*exact, 'the formula itself'])}.")
        return "\n".join(parts)


def propagate(
    target: Evaluable | System,
    at: Mapping[str, Any],
    uncertainty: Mapping[str, Uncertainty],
    *,
    correlation: Mapping[tuple[str, str], float] | None = None,
    probability: float = 0.95,
    method: Method = "first-order",
    draws: int | None = None,
    seed: int = 0,
    output: str | Iterable[str] | None = None,
    outside: Outside = "nan",
    basis: Basis = "all",
    scale: ScaleConversion = "convert",
) -> UncertaintyBudget:
    """Carry the uncertainties of the inputs to the result.

    Parameters
    ----------
    target : Formulation, Composition, Partial, NumericalInverse or System
        What to evaluate, or any other
        :class:`~nomogram.comparison.Evaluable`. Two parts of a composition
        that read one input share its error: give the whole composition,
        never the result of one part to the next.
    at : mapping of str to pint.Quantity
        The value of every input, by identifier.
    uncertainty : mapping of str to Uncertainty
        That of each input that has one; an input left out is taken as
        exact. A coefficient is refused: those of a formula were fitted
        together, and how they vary together is not known.
    correlation : mapping of (str, str) to float, optional
        The correlation coefficient of two inputs, between -1 and 1. Two
        inputs not named are taken as independent, which is a statement too.
    probability : float, optional
        The coverage probability of the interval.
    method : {"first-order", "monte-carlo"}, optional
        The law of propagation of the GUM, or draws of the inputs.
    draws : int, optional
        For a Monte Carlo method, the most draws: 2 000 000 by default, and
        100 000 where an equation is solved for each; fewer for long arrays,
        by the memory they take. They are made by blocks of 10 000, until two
        digits of the standard uncertainty hold.
    seed : int, optional
        What the draws start from: the same one gives the same result.
    output : str or iterable of str, optional
        For a system, the variables wanted; all those it gives by default.
    outside, basis, scale
        As for :meth:`nomogram.model.Formulation.evaluate`. By default, a
        draw outside a validity domain has no result: it is counted, never
        left aside in silence.

    Returns
    -------
    UncertaintyBudget
        The value, its standard uncertainty, a coverage interval and what
        each input brings, by output.

    Raises
    ------
    TypeError
        If an input is missing or unexpected, or an uncertainty does not say
        what it is.
    ValueError
        If ``uncertainty`` is empty or names what is no input, an uncertainty
        does not suit the unit of its input, correlations are impossible, or
        a Monte Carlo method does not know how to draw what is asked.
    OutOfDomainError
        With ``outside="raise"``, if a value lies outside a domain.

    Notes
    -----
    To the first order, the interval supposes that the result follows a
    normal distribution, or Student's with the effective degrees of freedom;
    with correlations and finite degrees of freedom there is no such rule,
    and no interval. One rectangular input that outweighs the others makes
    it too wide.

    A Monte Carlo method draws from the distribution each uncertainty names.
    Correlated inputs are drawn from a normal distribution, and others are
    refused. Every one of the values given meets the same draws.
    """
    run = _Run(target, output, outside, basis, scale)
    values = run.checked_values(at)
    steps = _checked_steps(run, values, uncertainty)
    related = _checked_correlation(target.key, correlation or {}, tuple(steps))
    probability = _checked_probability(probability)
    if method not in ("first-order", "monte-carlo"):
        msg = f"a method is first-order or monte-carlo, not {method!r}"
        raise ValueError(msg)
    problem = _Problem(
        run, values, dict(uncertainty), steps, related, probability, tuple(steps)
    )
    if draws is None:
        draws = _DRAWS_SOLVED if _solves(target) else _DRAWS
    if method == "monte-carlo":
        problem.check_draws(draws)
    budget = _first_order(problem, correlation or {})
    if method == "first-order":
        return budget
    return _monte_carlo(problem, budget, draws, seed)


@dataclass(frozen=True)
class _Problem:
    """One propagation: the values, the standard uncertainties as plain
    numbers, and a square root of the correlation matrix."""

    run: _Run
    values: Mapping[str, Any]
    given: Mapping[str, Uncertainty]
    steps: Mapping[str, Any]
    root: Any
    probability: float
    names: tuple[str, ...]

    @property
    def correlated(self) -> bool:
        return not np.array_equal(self.root, np.eye(len(self.names)))

    @property
    def shape(self) -> tuple[int, ...]:
        sizes = [np.shape(one.magnitude) for one in self.values.values()]
        return np.broadcast_shapes(*sizes, *map(np.shape, self.steps.values()))

    def results(self, moves: Any) -> dict[str, _Result]:
        """The results with the inputs moved, each row of ``moves`` giving by
        how many standard uncertainties, along a first axis."""
        depth = len(self.shape)
        moved = {}
        for name, column in zip(self.names, moves.T, strict=True):
            one = self.values[name]
            step = column.reshape(-1, *[1] * depth) * self.steps[name]
            moved[name] = Q_(one.magnitude + step, one.units)
        return self.run.rows(moved, self.values, self.shape)

    def check_draws(self, draws: Any) -> None:
        key = self.run.target.key
        if not isinstance(draws, int):
            msg = f"{key}: draws are a whole number, not {draws!r}"
            raise TypeError(msg)
        if draws < 2 * _BLOCK:
            msg = f"{key}: {2 * _BLOCK} draws or more, not {draws!r}"
            raise ValueError(msg)
        if _BLOCK * (1 - self.probability) < 100:
            # JCGM 101, 7.2.2: 100 draws beyond the interval, in each block.
            msg = (
                f"{key}: an interval at {self.probability:g} has too few draws "
                f"beyond it; 0.99 at most"
            )
            raise ValueError(msg)
        tied = np.count_nonzero(self.root @ self.root.T, axis=1) > 1
        for name, one, alone in zip(
            self.names, self.given.values(), ~tied, strict=True
        ):
            if one.degrees_of_freedom < 3:
                msg = f"{key}: {name} has fewer than 3 degrees of freedom: its draws have no standard deviation"
                raise ValueError(msg)
            if not alone and one.distribution != "normal":
                msg = (
                    f"{key}: {name} is {one.distribution} and correlated: how to "
                    "draw it is not known; only normal inputs are drawn together"
                )
                raise ValueError(msg)
        if 2 * _BLOCK * math.prod(self.shape) * len(self.run.outputs) > _MOST_KEPT:
            msg = (
                f"{key}: too many values for a Monte Carlo method at once: give "
                "them in several calls, or one output"
            )
            raise ValueError(msg)


def _first_order(
    problem: _Problem, correlation: Mapping[tuple[str, str], float]
) -> UncertaintyBudget:
    run, names, values = problem.run, problem.names, problem.values
    # Broadcast first: an uncertainty may be an array where the values are not.
    full = {
        n: Q_(np.broadcast_to(v.magnitude, problem.shape), v.units) if n in names else v
        for n, v in values.items()
    }
    base = run.results(full)
    flows = run.flows(full, names)
    # Correlated errors add up: none goes beyond one standard uncertainty.
    directions = problem.root @ _directions(len(names)).T
    directions = directions / np.maximum(np.abs(directions).max(axis=0), 1.0)
    around = problem.results(directions.T)
    outputs, brought = {}, {}
    for name in run.outputs:
        result = base[name]
        unit = _difference_unit(result.value.units)
        slopes = {n: _derivative(n, values[n], result, flows[name]) for n in names}
        parts = np.stack(
            [
                np.broadcast_to(
                    np.asarray(slopes[n].value.magnitude) * problem.steps[n],
                    problem.shape,
                )
                for n in names
            ]
        )
        # Rows of the square root of the covariance of the outputs.
        brought[name] = np.tensordot(problem.root.T, parts, axes=1)
        standard = np.sqrt((brought[name] ** 2).sum(axis=0))
        tolerance = _tolerance(standard)
        line = np.tensordot(directions.T, parts, axes=1)
        found = around[name]
        value = np.asarray(result.value.magnitude, dtype=float)
        with np.errstate(invalid="ignore"):
            gap = np.abs(np.asarray(found.value.magnitude) - value - line)
            departure = gap.max(axis=0)
            linear = departure <= np.maximum(tolerance, _rounding(value, parts))
        freedom = _effective_freedom(
            parts, standard, [one.degrees_of_freedom for one in problem.given.values()]
        )
        if problem.correlated:
            freedom = np.where(np.isinf(freedom), freedom, np.nan)
        wide = _coverage_of(problem.probability, freedom) * standard
        remarks = [*result.remarks("value"), *_somewhere(found)]
        remarks += [r for one in slopes.values() for r in one.remarks]
        outputs[name] = OutputUncertainty(
            name,
            Q_(_scalar(value), result.value.units),
            Q_(_scalar(standard), unit),
            Q_(_scalar(value - wide), result.value.units),
            Q_(_scalar(value + wide), result.value.units),
            _contributions(problem, slopes, np.abs(parts), standard, unit),
            _scalar(linear),
            Q_(_scalar(departure), unit),
            Q_(_scalar(tolerance), unit),
            _scalar(freedom),
            remarks=tuple(remarks),
        )
    between = {}
    for one, other in itertools.combinations(run.outputs, 2):
        size = outputs[one].standard.magnitude * outputs[other].standard.magnitude
        with np.errstate(all="ignore"):
            between[one, other] = _scalar(
                (brought[one] * brought[other]).sum(axis=0) / np.asarray(size)
            )
    target = run.target
    constants = [
        n for n, one in run.held.items() if isinstance(one.item, PhysicalConstant)
    ]
    return UncertaintyBudget(
        target.key,
        MappingProxyType(dict(values)),
        MappingProxyType(outputs),
        "first-order",
        problem.probability,
        MappingProxyType({(a, b): float(r) for (a, b), r in correlation.items()}),
        (*(n for n in run.inputs if n not in names), *dict.fromkeys(_fixed(target))),
        tuple(n for n in run.held if n not in constants),
        tuple(constants),
        MappingProxyType(between),
    )


def _monte_carlo(
    problem: _Problem, first: UncertaintyBudget, draws: int, seed: int
) -> UncertaintyBudget:
    run, names = problem.run, problem.names
    size = math.prod(problem.shape) * len(run.outputs)
    most = min(draws, _MOST_KEPT // max(1, size)) // _BLOCK
    generator = np.random.default_rng(seed)
    kept: dict[str, list[Any]] = {name: [] for name in run.outputs}
    marks: dict[str, list[dict[RemarkKind, Any]]] = {name: [] for name in run.outputs}
    parts: dict[str, list[Any]] = {name: [] for name in run.outputs}
    alone: dict[str, list[Any]] = {name: [] for name in names}
    for _ in range(most):
        drawn = np.stack(
            [_drawn(generator, one) for one in problem.given.values()], axis=1
        )
        if len(parts[run.outputs[0]]) < _ALONE:
            for k, name in enumerate(names):
                only = np.zeros_like(drawn)
                only[:, k] = drawn[:, k]
                alone[name].append(problem.results(only))
        for name, result in problem.results(drawn @ problem.root.T).items():
            results = np.asarray(result.value.magnitude, dtype=float)
            kept[name].append(results)
            marks[name].append({k: w.mean(axis=0) for k, w in result.marks.items()})
            parts[name].append(np.stack(_summary_of(results, problem.probability)))
        if len(marks[name]) > 1 and all(
            np.all(_stable(parts[n], problem.probability)) for n in run.outputs
        ):
            break
    outputs, centred = {}, {}
    for name in run.outputs:
        before = first.outputs[name]
        unit, points = before.standard.units, before.value.units
        results = np.concatenate(kept.pop(name))
        mean, standard, low, high, lost = _summary_of(results, problem.probability)
        apart = np.mean([m[RemarkKind.OUTSIDE_DOMAIN] for m in marks[name]], axis=0)
        shares = np.stack(
            [_standard([block[name] for block in alone[n]]) for n in names]
        )
        slopes = {n: before.contributions[n].derivative for n in names}
        with np.errstate(invalid="ignore"):
            centred[name] = results - mean
        outputs[name] = OutputUncertainty(
            name,
            before.value,
            Q_(_scalar(standard), unit),
            Q_(_scalar(low), points),
            Q_(_scalar(high), points),
            _contributions(problem, slopes, shares, standard, unit),
            before.linear,
            before.departure,
            Q_(_scalar(_tolerance(standard)), unit),
            None,
            Q_(_scalar(mean), points),
            _scalar(apart),
            _scalar(lost),
            _scalar(_stable(parts[name], problem.probability)),
            (*before.remarks, *_of_draws(marks[name])),
        )
    between = {}
    for one, other in itertools.combinations(run.outputs, 2):
        with np.errstate(all="ignore"):
            both = np.isfinite(centred[one] * centred[other])
            x, y = (np.where(both, centred[n], 0.0) for n in (one, other))
            between[one, other] = _scalar(
                (x * y).sum(axis=0) / np.sqrt((x**2).sum(axis=0) * (y**2).sum(axis=0))
            )
    return UncertaintyBudget(
        first.key,
        first.at,
        MappingProxyType(outputs),
        "monte-carlo",
        first.probability,
        first.correlation,
        first.exact,
        first.coefficients,
        first.constants,
        MappingProxyType(between),
        first,
        len(marks[run.outputs[0]]) * _BLOCK,
        seed,
    )


def _contributions(
    problem: _Problem,
    slopes: Mapping[str, Derivative],
    parts: Any,
    standard: Any,
    unit: Any,
) -> Mapping[str, Contribution]:
    found = {}
    for name, part in zip(problem.names, parts, strict=True):
        share = None
        if not problem.correlated:
            with np.errstate(all="ignore"):
                share = _scalar(np.where(standard > 0, (part / standard) ** 2, np.nan))
        found[name] = Contribution(
            name, problem.given[name], slopes[name], Q_(_scalar(part), unit), share
        )
    return MappingProxyType(found)


#: A departure below this share of the result is rounding.
_ROUNDING = 1e-12

#: The smallest remainder the table shows: below it, the draws are too few.
_SHOWN = 0.03


def _somewhere(found: _Result) -> tuple[Remark, ...]:
    """What some of the results along the first axis have to say."""
    return _Result(
        found.value,
        {kind: np.any(where, axis=0) for kind, where in found.marks.items()},
    ).remarks("range")


def _rounding(value: Any, parts: Any) -> Any:
    """What is rounding, by the size of a result and of its contributions."""
    return _ROUNDING * (np.abs(value) + np.abs(parts).sum(axis=0))


def _tolerance(standard: Any) -> Any:
    """Half a unit of the second significant digit (JCGM 101, 7.9.2)."""
    standard = np.asarray(standard, dtype=float)
    with np.errstate(all="ignore"):
        digit = np.floor(np.log10(standard)) - 1
        found = 0.5 * 10.0**digit
    return np.where(standard > 0, found, np.where(standard == 0, 0.0, np.nan))


@lru_cache(maxsize=64)
def _directions(count: int) -> Any:
    """Where the line is checked, in standard uncertainties: each input
    alone, down and up, then all of them together.

    Together, every combination of ends would double with each input. A
    fraction of them is enough, in which no three inputs say what a fourth
    does: two inputs that act together are then confused with no other pair
    (a two-level design of resolution V).
    """
    words: list[int] = []
    # Sums (exclusive or) of up to three of the words taken: a new one among
    # them would make four that depend on one another.
    sums = [{0}, set[int](), set[int](), set[int]()]
    candidate = 0
    while len(words) < count:
        candidate += 1
        if any(candidate in some for some in sums):
            continue
        for size in (3, 2, 1):
            sums[size] |= {one ^ candidate for one in sums[size - 1]}
        words.append(candidate)
    runs = np.arange(1 << max(words).bit_length())
    signs = np.stack(
        [
            1.0 - 2.0 * np.array([int(run & word).bit_count() % 2 for run in runs])
            for word in words
        ],
        axis=1,
    )
    single = np.eye(count)
    found = np.concatenate([single, -single, signs])
    found.flags.writeable = False
    return found


def _effective_freedom(parts: Any, standard: Any, freedoms: list[float]) -> Any:
    """The Welch-Satterthwaite formula (GUM, G.4.1)."""
    each = np.reshape(freedoms, (-1, *[1] * np.ndim(standard)))
    with np.errstate(all="ignore"):
        lost = (parts**4 / each).sum(axis=0)
        return np.where(lost > 0, standard**4 / lost, np.inf)


def _check_freedom(freedom: float) -> None:
    if not freedom >= 1:
        msg = f"degrees of freedom are 1 or more, not {freedom!r}"
        raise ValueError(msg)


def _checked_probability(probability: float) -> float:
    if not 0 < probability < 1:
        msg = f"a probability lies between 0 and 1, not {probability!r}"
        raise ValueError(msg)
    return float(probability)


@lru_cache(maxsize=1024)
def _coverage(probability: float, freedom: float) -> float:
    """The coverage factor of Student's distribution, or of the normal one."""
    import mpmath

    if math.isinf(freedom):
        return float(mpmath.sqrt(2) * mpmath.erfinv(probability))
    if freedom > 1000:
        # Abramowitz and Stegun, 26.7.5: the next term is below 1e-8.
        z = _coverage(probability, math.inf)
        return (
            z
            + (z**3 + z) / (4 * freedom)
            + (5 * z**5 + 16 * z**3 + 3 * z) / (96 * freedom**2)
        )
    with mpmath.workdps(40):
        return _student(mpmath, probability, freedom)


def _student(mpmath: Any, probability: float, freedom: float) -> float:
    half, other = mpmath.mpf(1) / 2, mpmath.mpf(freedom) / 2
    low, high = mpmath.mpf(0), mpmath.mpf(1)
    # The share x = t^2 / (freedom + t^2) that leaves the probability below it.
    for _ in range(110):
        middle = (low + high) / 2
        if mpmath.betainc(half, other, 0, middle, regularized=True) < probability:
            low = middle
        else:
            high = middle
    return float(mpmath.sqrt(freedom * low / (1 - low)))


@lru_cache(maxsize=32)
def _coverage_fit(probability: float) -> tuple[float, ...]:
    """The logarithm of the coverage factor as a polynomial in the inverse of
    the degrees of freedom, from 0 to 1."""
    inverse = (1 + np.cos(np.pi * (np.arange(_TERMS) + 0.5) / _TERMS)) / 2
    factors = [math.log(_coverage(probability, 1 / x)) for x in inverse]
    fit = np.polynomial.Chebyshev.fit(inverse, factors, _TERMS - 1, domain=[0, 1])
    return tuple(fit.coef)


_TERMS = 20


def _coverage_of(probability: float, freedom: Any) -> Any:
    """:func:`_coverage` of an array."""
    freedom = np.asarray(freedom, dtype=float)
    if freedom.size == 1:
        one = float(freedom.reshape(-1)[0])
        factor = math.nan if math.isnan(one) else _coverage(probability, max(one, 1.0))
        return np.full(freedom.shape, factor)
    if np.isinf(freedom).all():
        return np.full(freedom.shape, _coverage(probability, math.inf))
    fit = np.polynomial.Chebyshev(_coverage_fit(probability), domain=[0, 1])
    return np.exp(fit(1 / np.maximum(freedom, 1.0)))


def _over(amount: Any, factor: float) -> Any:
    amount = _unmasked(amount)
    if not isinstance(amount, pint.Quantity):
        msg = f"an uncertainty is a quantity, not {amount!r}"
        raise TypeError(msg)
    return type(amount)(
        np.asarray(amount.magnitude, dtype=float)[()] / factor, amount.units
    )


def _drawn(generator: np.random.Generator, one: Uncertainty) -> Any:
    """Draws with a standard uncertainty of 1. That of Student is a scale:
    its draws spread more (JCGM 101, 6.4.9)."""
    if one.distribution == "normal":
        return generator.standard_normal(_BLOCK)
    if one.distribution == "student":
        return generator.standard_t(one.degrees_of_freedom, _BLOCK)
    if one.distribution == "rectangular":
        return math.sqrt(3) * generator.uniform(-1, 1, _BLOCK)
    return math.sqrt(6) * generator.triangular(-1, 0, 1, _BLOCK)


def _summary_of(results: Any, probability: float) -> tuple[Any, Any, Any, Any, Any]:
    """The mean, the standard deviation, the interval and the share lost of
    results along a first axis.

    Draws without a result are counted below the low end, and above the high
    one: the widest interval they allow. Beyond what one side leaves out,
    there is none.
    """
    missing = np.isnan(results)
    lost = missing.mean(axis=0)
    count = np.maximum((~missing).sum(axis=0), 1)
    with np.errstate(all="ignore"):
        filled = np.where(missing, 0.0, results)
        mean = filled.sum(axis=0) / count
        gaps = np.where(missing, 0.0, results - mean)
        standard = np.sqrt((gaps**2).sum(axis=0) / np.maximum(count - 1, 1))
        mean, standard = (np.where(lost < 1, one, np.nan) for one in (mean, standard))
    aside = (1 - probability) / 2
    rank = aside * len(results)
    below = max(math.ceil(rank) - 1, 0)
    low = np.partition(np.where(missing, -np.inf, results), below, axis=0)[below]
    above = len(results) - 1 - below
    high = np.partition(np.where(missing, np.inf, results), above, axis=0)[above]
    none = lost * len(results) > below
    low, high = (np.where(none, np.nan, one) for one in (low, high))
    return mean, standard, low, high, lost


def _of_draws(marks: list[dict[RemarkKind, Any]]) -> tuple[Remark, ...]:
    """What some draws have to say, beside those outside a domain, counted."""
    kinds = (RemarkKind.NO_VALUE, RemarkKind.NOT_CONVERGED, RemarkKind.INFINITE)
    some = {kind: np.any([one[kind] for one in marks], axis=0) for kind in kinds}
    return tuple(
        Remark(kind, "range", _scalar(where))
        for kind, where in some.items()
        if np.any(where)
    )


def _standard(blocks: list[_Result]) -> Any:
    results = np.concatenate([np.asarray(one.value.magnitude) for one in blocks])
    return _summary_of(results, 0.95)[1]


def _stable(parts: list[Any], probability: float) -> Any:
    """Where the averages of the blocks are known within the tolerance
    (JCGM 101, 7.9.4)."""
    found = np.stack(parts)
    with np.errstate(all="ignore"):
        doubt = 2 * found.std(axis=0, ddof=1) / math.sqrt(len(parts))
        sure = doubt[:4] <= _tolerance(found[:, 1].mean(axis=0))
        lost = found[:, 4].mean(axis=0)
        # No number of draws will give an interval, nor a value.
        sure[2:] |= lost - 2 * doubt[4] > (1 - probability) / 2
        sure |= lost == 1
    return sure.all(axis=0)


def _checked_steps(
    run: _Run, values: Mapping[str, Any], uncertainty: Mapping[str, Any]
) -> dict[str, Any]:
    """The standard uncertainties, in the unit of the differences of each value."""
    key = run.target.key
    if not uncertainty:
        msg = f"{key}: give the uncertainty of at least one input: {', '.join(run.inputs)}"
        raise ValueError(msg)
    steps = {}
    for name, one in uncertainty.items():
        if name not in run.inputs:
            if name in run.held:
                why = (
                    "the coefficients of a formula were fitted together, and how "
                    "they vary together is not known; see sensitivity for the "
                    "effect of one"
                )
                if isinstance(run.held[name].item, PhysicalConstant):
                    why = "the physical constants are taken as exact"
                msg = f"{key}: {name} has no uncertainty here: {why}"
                raise ValueError(msg)
            msg = f"{key}: {name} is no input; its inputs are {', '.join(run.inputs)}"
            raise ValueError(msg)
        if not isinstance(one, Uncertainty):
            msg = (
                f"{key}: say what the uncertainty of {name} is: {one!r} may be a "
                "standard uncertainty (Uncertainty.standard), an expanded one "
                "(expanded, with its k), the half-width of an interval (interval, "
                "with its probability) or limits (bounds, triangular)"
            )
            raise TypeError(msg)
        run.checked_changes({name: Change.added(one.standard_uncertainty)})
        steps[name] = np.asarray(
            _step(f"{key}: {name}", values[name], one.standard_uncertainty),
            dtype=float,
        )
    return steps


def _checked_correlation(
    key: str, correlation: Mapping[Any, float], names: tuple[str, ...]
) -> Any:
    """A square root of the correlation matrix, symmetric: that of
    independent inputs is the identity."""
    matrix = np.eye(len(names))
    seen = set()
    for pair, r in correlation.items():
        if isinstance(pair, str) or len(pair) != 2 or pair[0] == pair[1]:
            msg = f"{key}: a correlation is that of two inputs, not {pair!r}"
            raise ValueError(msg)
        unknown = [name for name in pair if name not in names]
        if unknown:
            msg = f"{key}: no uncertainty given for {', '.join(unknown)}"
            raise ValueError(msg)
        if frozenset(pair) in seen:
            msg = f"{key}: {' and '.join(pair)} have two correlations"
            raise ValueError(msg)
        seen.add(frozenset(pair))
        if not -1 <= r <= 1:
            msg = f"{key}: a correlation lies between -1 and 1, not {r!r}"
            raise ValueError(msg)
        i, j = (names.index(name) for name in pair)
        matrix[i, j] = matrix[j, i] = r
    if not matrix[~np.eye(len(names), dtype=bool)].any():
        return np.eye(len(names))
    sizes, axes = np.linalg.eigh(matrix)
    if sizes.min() < -1e-9:
        msg = (
            f"{key}: these correlations cannot hold together: two inputs close to "
            "a third are close to one another"
        )
        raise ValueError(msg)
    return (axes * np.sqrt(np.maximum(sizes, 0.0))) @ axes.T


def _count(where: Any) -> str:
    return f" for {int(np.sum(where))} of {np.size(where)}" if np.ndim(where) else ""


def _percent(share: Any) -> str:
    share = np.asarray(share, dtype=float)
    valued = share[~np.isnan(share)]
    return f"{100 * float(np.median(valued)):.3g} %" if valued.size else "no value"
