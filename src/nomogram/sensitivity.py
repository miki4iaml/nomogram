# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""What a result becomes when its inputs change.

:func:`sensitivity` takes a formulation, a composition, a numerical inverse
or a system, the values of its inputs, and by how much each may change. It
computes the result again with each change, down and up, and gives the
effects: differences of two results, without any approximation. It gives the
derivatives too: what a very small change does, per unit, which needs no
change to be chosen; and, over ranges, the lowest and the highest results.

The changes are the caller's: none is guessed, and without them nothing is
ranked, since a ranking depends on them. A change is written in one of three
ways (:class:`Change`): a quantity is added (relative humidity from 50 % to
55 %), a proportion is relative to the value, a factor divides then
multiplies it.

Coefficients change too, when named (``"sonntag1990_magnus.A"``). Physical
constants stay fixed, but for the properties of matter, which their key names
(``"nu_ecmwf_ifs"``, a viscosity of air).

A change is a choice, not an uncertainty: the effects are not combined, and
have no probability.
"""

from __future__ import annotations

import itertools
import math
import operator
from collections.abc import Callable, Iterable, Iterator, Mapping
from dataclasses import dataclass, field
from enum import Enum
from types import MappingProxyType
from typing import Any, Literal

import numpy as np
import pint

from nomogram._coefficients import Held, changed, held
from nomogram._flows import Flow, flows
from nomogram.comparison import (
    TEMPERATURE_POINTS,
    Composition,
    Evaluable,
    Partial,
)
from nomogram.inversion import InversionError, NumericalInverse
from nomogram.model import (
    Basis,
    Formulation,
    Outside,
    PhysicalConstant,
    ScaleConversion,
    Variable,
    _check_given,
    _unmasked,
)
from nomogram.systems import NOT_CONVERGED, SINGULAR, System
from nomogram.units import Q_, convert, is_offset_unit

__all__ = [
    "NOT_LINEAR_BEYOND",
    "Change",
    "Derivative",
    "Effect",
    "OutputEffects",
    "Remark",
    "RemarkKind",
    "Sensitivity",
    "Span",
    "sensitivity",
]

Side = Literal["value", "minus", "plus", "both", "range"]

#: The logarithmic units a value may change in: a step of 1 is 1 dB.
_LEVELS = frozenset({"decibel", "dBz"})

#: Below this share of the results, two effects are rounding, and their signs
#: say nothing.
_NOISE = 1e-9

#: The share of an effect beyond which it is said far from the derivative
#: times the change.
NOT_LINEAR_BEYOND = 0.1

#: The most results computed at once along an axis that may be long.
_AT_ONCE = 50_000

#: The most ranges whose ends are combined: 1024 results.
_MOST_CORNERS = 10


@dataclass(frozen=True)
class Change:
    """By how much an input changes, down and up.

    Build it with one of its three class methods. A quantity given alone to
    :func:`sensitivity` is an added change.

    Attributes
    ----------
    way : {"added", "relative", "factor"}
        How the change applies.
    amount : pint.Quantity, float or numpy.ndarray
        The quantity added, the proportion, or the factor.
    """

    way: Literal["added", "relative", "factor"]
    amount: Any

    def __post_init__(self) -> None:
        amount = _unmasked(self.amount)
        if self.way == "added":
            if not isinstance(amount, pint.Quantity):
                msg = f"a change is added as a quantity, not {self.amount!r}"
                raise TypeError(msg)
            _check_finite(amount.magnitude)
            amount = type(amount)(_fixed_array(amount.magnitude), amount.units)
        elif self.way in ("relative", "factor"):
            amount = _number(amount)
            if self.way == "factor" and not np.all(np.asarray(amount) > 0):
                msg = f"a factor is positive, not {self.amount!r}"
                raise ValueError(msg)
        else:
            msg = f"a change is added, relative or factor, not {self.way!r}"
            raise ValueError(msg)
        object.__setattr__(self, "amount", amount)

    @classmethod
    def added(cls, amount: Any) -> Change:
        """Subtract, then add a quantity: 50 % by 5 % gives 45 % and 55 %.

        A change of temperature is a difference, in ``K`` or ``delta_degC``,
        never in ``degC``; of a level, in ``dB``. A negative amount swaps the
        two sides, so that an input goes down while the others of its group
        go up.
        """
        return cls("added", amount)

    @classmethod
    def relative(cls, proportion: Any) -> Change:
        """Change by a proportion of the value: 0.33 by 0.10 gives 0.297 and 0.363.

        The proportion is a number, or a dimensionless quantity
        (``Q_(10, "percent")``). Of a negative value, the two sides swap.
        """
        return cls("relative", proportion)

    @classmethod
    def factor(cls, factor: Any) -> Change:
        """Divide the value by a factor, then multiply it, for a positive factor."""
        return cls("factor", factor)

    def __str__(self) -> str:
        if np.ndim(getattr(self.amount, "magnitude", self.amount)):
            return f"{self.way}, an array"
        if self.way == "added":
            return f"{self.amount:~P}"
        if self.way == "relative":
            return f"{100 * self.amount:g} % of the value"
        return f"factor {self.amount:g}"


class RemarkKind(Enum):
    """What :func:`sensitivity` has seen about a result.

    Later versions may add members.
    """

    OUTSIDE_DOMAIN = "outside a validity domain, or at a division by zero"
    NO_VALUE = "no value"
    NOT_CONVERGED = "not converged"
    INFINITE = "infinite result"
    SEVERAL_SOLUTIONS = "several solutions, one of them given"
    SAME_SIDE = "both changes move the result the same way"
    OTHER_PIECE = "another piece of the formula"
    NOT_LINEAR = "far from the derivative times the change"
    TWO_SLOPES = "two derivatives, at the junction of two pieces"
    NO_DERIVATIVE = "no finite derivative"


@dataclass(frozen=True)
class Remark:
    """Something to know about a result or an effect.

    Attributes
    ----------
    kind : RemarkKind
        What it is.
    side : {"value", "minus", "plus", "both", "range"}
        What it is about: the result at the values given, the result after
        the change down or up, both effects together, or some result over a
        range.
    where : bool or numpy.ndarray of bool
        For which values given.
    """

    kind: RemarkKind
    side: Side
    where: Any

    def __str__(self) -> str:
        mark = {
            "minus": " (-)",
            "plus": " (+)",
            "range": " (in a part of the range)",
        }.get(self.side, "")
        count = ""
        if np.ndim(self.where):
            count = f", {int(np.sum(self.where))} of {np.size(self.where)}"
        return f"{self.kind.value}{mark}{count}"


@dataclass(frozen=True)
class Effect:
    """The effect of one change, of an input, a coefficient or a group, on one output.

    Attributes
    ----------
    name : str
        The input, the coefficient or the constant, or the group as named in
        ``together``.
    changes : mapping of str to Change
        The change of each thing moved, as given.
    applied : mapping of str to (pint.Quantity, pint.Quantity)
        For each thing moved, its value after the change down, and up; that
        of a coefficient whose unit is not declared has none.
    minus, plus : pint.Quantity
        The result after the change, less the result at the values given;
        NaN where one of them has no value. A difference of temperatures is
        in ``K`` or ``delta_degC``, a difference of levels in ``dB``.
    relative_minus, relative_plus : float, numpy.ndarray or None
        The effect over the result at the values given (0.01 for 1 %),
        infinite where that result is 0; ``None`` for a point of a scale whose zero is arbitrary (degrees
        Celsius, decibels).
    remarks : tuple of Remark
        What to know about them, and about the result at the values given.
    linear_minus, linear_plus : pint.Quantity or None
        What the derivatives times the changes give, added over a group;
        ``None`` when a derivative was not asked for.
    """

    name: str
    changes: Mapping[str, Change]
    applied: Mapping[str, tuple[Any, Any]]
    minus: Any
    plus: Any
    relative_minus: Any
    relative_plus: Any
    remarks: tuple[Remark, ...] = ()
    linear_minus: Any = None
    linear_plus: Any = None


@dataclass(frozen=True)
class Derivative:
    """The derivative of an output in an input, a coefficient or a constant.

    The sensitivity coefficient of the GUM (JCGM 100:2008, 5.1.3): the
    change of the result for a very small change, per unit of it.

    Attributes
    ----------
    name : str
        What it is taken in.
    value : pint.Quantity
        In the unit of the output per unit of the value given, both as
        differences (``delta_degC``, ``dB``); per unit of the coefficient as
        published where its unit is not declared. NaN where there is none.
    relative : float, numpy.ndarray or None
        The relative change of the result for a small relative change, x / f
        times the derivative: 2 where the result goes as the square.
        ``None`` where either zero is arbitrary.
    exact : bool
        Whether it comes from the derivatives of the formulas; finite
        differences otherwise, for an object of someone else's.
    remarks : tuple of Remark
        Where it has no value, or two.
    """

    name: str
    value: Any
    relative: Any
    exact: bool = True
    remarks: tuple[Remark, ...] = ()


@dataclass(frozen=True)
class Span:
    """What a result becomes while one input crosses a range.

    The others keep their values: another value of them, another span.

    Attributes
    ----------
    name : str
        What crosses its range; ``"all"`` for the combinations of the ends
        of every range (:attr:`OutputEffects.corners`).
    points : int
        How many results were computed: a peak narrower than the gap between
        two of them may be missed.
    minimum, maximum : pint.Quantity
        The lowest and the highest of these results, those without a value
        left aside.
    span : pint.Quantity
        The second less the first, as a difference (``delta_degC``, ``dB``).
    at_minimum, at_maximum : mapping of str to pint.Quantity
        Where they were found.
    remarks : tuple of Remark
        What to know about some of these results.
    """

    name: str
    points: int
    minimum: Any
    maximum: Any
    span: Any
    at_minimum: Mapping[str, Any]
    at_maximum: Mapping[str, Any]
    remarks: tuple[Remark, ...] = ()


@dataclass(frozen=True)
class OutputEffects:
    """The effects of every change on one output.

    Attributes
    ----------
    output : str
        Identifier of the output.
    value : pint.Quantity
        The result at the values given.
    effects : mapping of str to Effect
        In the order given, then by group.
    derivatives : mapping of str to Derivative
        In the order asked for.
    remarks : tuple of Remark
        About the result at the values given.
    spans : mapping of str to Span
        By what crosses a range, in the order of ``over``.
    corners : Span or None
        The results for every combination of the ends of the ranges, when
        there are two ranges or more, and no more than ten: what inputs do
        together, which no span shows.
    """

    output: str
    value: Any
    effects: Mapping[str, Effect]
    derivatives: Mapping[str, Derivative] = field(default_factory=dict)
    remarks: tuple[Remark, ...] = ()
    spans: Mapping[str, Span] = field(default_factory=dict)
    corners: Span | None = None

    def __getitem__(self, name: str) -> Effect:
        """The effect of what changed, or of a group, by name."""
        return self.effects[name]

    def __str__(self) -> str:
        """The table of the effects; their medians for arrays."""
        rows: list[tuple[str, ...]] = [
            (
                "",
                "change",
                "effect -",
                "effect +",
                "derivative",
                "minimum",
                "maximum",
                "span",
                "remarks",
            )
        ]
        for name in dict.fromkeys((*self.effects, *self.derivatives, *self.spans)):
            effect, slope = self.effects.get(name), self.derivatives.get(name)
            span = self.spans.get(name)
            remarks = [
                *(effect.remarks if effect else ()),
                *(slope.remarks if slope else ()),
                *(span.remarks if span else ()),
            ]
            changes = effect.changes.values() if effect else ()
            rows.append(
                (
                    name,
                    "; ".join(str(change) for change in changes),
                    _shown(effect.minus, "+") if effect else "",
                    _shown(effect.plus, "+") if effect else "",
                    _shown(slope.value) if slope else "",
                    *_shown_span(span),
                    "; ".join(
                        str(remark)
                        for remark in remarks
                        if remark.side != "value"  # said once, in the title
                    ),
                )
            )
        if self.corners:
            said = "; ".join(str(remark) for remark in self.corners.remarks)
            rows.append(
                ("all, at the ends", *[""] * 4, *_shown_span(self.corners), said)
            )
        # A column no row fills says nothing.
        filled = [
            k for k, column in enumerate(zip(*rows, strict=True)) if any(column[1:])
        ]
        shown = [[row[k] for k in filled] for row in rows]
        widths = [max(map(len, column)) for column in zip(*shown, strict=True)]
        title = f"{self.output} = {_shown(self.value)}"
        sizes = {np.size(self.value.magnitude)} | {
            np.size(e.minus.magnitude) for e in self.effects.values()
        }
        sizes |= {np.size(d.value.magnitude) for d in self.derivatives.values()}
        sizes |= {np.size(s.span.magnitude) for s in self.spans.values()}
        if sizes != {1}:
            title += f" (medians of {max(sizes)} values)"
        title += "".join(f"; {remark}" for remark in self.remarks)
        lines = [
            "  ".join(
                cell.ljust(width) for cell, width in zip(row, widths, strict=True)
            ).rstrip()
            for row in shown
        ]
        return "\n".join([title, *lines])


@dataclass(frozen=True)
class Sensitivity:
    """What :func:`sensitivity` gives: the effects, and what did not change.

    Attributes
    ----------
    key : str
        Key of the formulation, composition, inverse or system.
    at : mapping of str to pint.Quantity
        The values of the inputs.
    outputs : mapping of str to OutputEffects
        The effects by output: one for a formulation, several for a system.
    fixed : tuple of str
        The inputs without a change, and those a
        :class:`~nomogram.comparison.Partial` fixes, as
        ``"formulation.identifier"`` inside a composition.
    coefficients : tuple of str
        The coefficients held fixed, as ``"formulation.identifier"``, by the
        formulation that defines each.
    constants : tuple of str
        The physical constants held fixed, by key.
    notes : tuple of str
        Remarks on the whole question.
    """

    key: str
    at: Mapping[str, Any]
    outputs: Mapping[str, OutputEffects]
    fixed: tuple[str, ...] = ()
    coefficients: tuple[str, ...] = field(default=(), repr=False)
    constants: tuple[str, ...] = field(default=(), repr=False)
    notes: tuple[str, ...] = ()

    @property
    def _only(self) -> OutputEffects:
        if len(self.outputs) != 1:
            names = ", ".join(self.outputs)
            msg = f"{self.key} has several outputs: take one of outputs[...], {names}"
            raise ValueError(msg)
        return next(iter(self.outputs.values()))

    @property
    def value(self) -> Any:
        """The result at the values given, when there is one output."""
        return self._only.value

    def __getitem__(self, name: str) -> Effect:
        """The effect of what changed, or of a group, when there is one output."""
        return self._only[name]

    @property
    def derivatives(self) -> Mapping[str, Derivative]:
        """The derivatives by name, when there is one output."""
        return self._only.derivatives

    @property
    def spans(self) -> Mapping[str, Span]:
        """The spans by name, when there is one output."""
        return self._only.spans

    def __str__(self) -> str:
        """One table by output, then what was held fixed."""
        parts = [self.key, *(str(output) for output in self.outputs.values())]
        held = [f"inputs {', '.join(self.fixed)}"] if self.fixed else []
        for names, what in (
            (self.coefficients, "coefficient"),
            (self.constants, "constant"),
        ):
            if names:
                held.append(f"{len(names)} {what}{'s' if len(names) > 1 else ''}")
        if held and any(one.effects or one.spans for one in self.outputs.values()):
            parts.append(f"Held fixed: {'; '.join(held)}.")
        parts.extend(self.notes)
        return "\n".join(parts)


def sensitivity(
    target: Evaluable | System,
    at: Mapping[str, Any],
    by: Mapping[str, Any] | None = None,
    *,
    together: Mapping[str, Iterable[str]] | None = None,
    over: Mapping[str, Any] | None = None,
    points: int = 33,
    wrt: Iterable[str] | str | None = None,
    output: str | Iterable[str] | None = None,
    outside: Outside = "nan",
    basis: Basis = "all",
    scale: ScaleConversion = "convert",
) -> Sensitivity:
    """Compute a result again with each input changed, down and up.

    One input changes at a time, the others keeping their values, then each
    group of ``together``. Everything is vectorised: the values and the
    changes may be arrays, broadcast together.

    Parameters
    ----------
    target : Formulation, Composition, Partial, NumericalInverse or System
        What to evaluate, or any other
        :class:`~nomogram.comparison.Evaluable`.
    at : mapping of str to pint.Quantity
        The value of every input, by identifier.
    by : mapping of str to pint.Quantity or Change, optional
        By how much each input changes; an input left out stays fixed. A
        quantity is added in the unit of the value: ``Q_(5, "percent")``
        takes 50 % to 55 %. For a proportion of the value or a factor, see
        :class:`Change`.

        A coefficient is named by the formulation that defines it,
        ``"sonntag1990_magnus.A"`` (:attr:`Sensitivity.coefficients` lists
        them), and changes wherever the target uses that formulation, by
        one number, not an array. A change added to a coefficient without a
        declared unit is a number, ``Q_(0.1, "")``. A physical constant is
        named by its key; those of the SI and the conventions (gravity,
        molar masses, reference values) are refused.
    together : mapping of str to iterable of str, optional
        Groups of inputs that change at once, by name of the group, each by
        its own change of ``by``: an error common to two thermometers.
    over : mapping of str to (pint.Quantity, pint.Quantity) or pint.Quantity, optional
        The range each input crosses, the others keeping their values, by
        the names of ``by``: its two ends, or an array of the values to
        take, as for a range of several decades. No range is ever guessed,
        not even from a validity domain. The lowest and highest results are
        in :attr:`OutputEffects.spans`.
    points : int, optional
        How many evenly spaced values are taken between two ends; an odd
        number takes the middle.
    wrt : str or iterable of str, optional
        What to take the derivatives in ("with respect to"), by the names of
        ``by``; ``"all"`` for every input, coefficient and constant that may
        change. By default the names of ``by`` and ``over``, or without them
        the inputs; ``()`` for none.
    output : str or iterable of str, optional
        For a system, the variables wanted; all those it gives by default.
    outside, basis, scale
        As for :meth:`nomogram.model.Formulation.evaluate`. A result outside
        a validity domain carries a remark, whatever ``outside``.

    Returns
    -------
    Sensitivity
        The effects and the derivatives, by output, then by name.

    Raises
    ------
    TypeError
        If an input is missing or unexpected, or a value is not a quantity.
    ValueError
        If ``by`` is empty or names what cannot change, or ``wrt`` does, a change
        does not suit the unit of its input, a group is not two inputs or
        more of ``by``, a range does not rise or has fewer than two points,
        or an output is unknown.
    OutOfDomainError
        With ``outside="raise"``, if a value lies outside a domain, before
        or after a change.
    ScaleConversionError
        As for :meth:`nomogram.model.Formulation.evaluate`; with
        ``scale="ignore"``, for a change not written as the scale of its
        input writes its values.

    Notes
    -----
    The evaluations may warn: a system not solved after a change gives a
    :class:`~nomogram.systems.ConvergenceWarning`, and the effect a remark.
    Where a value is missing, or with ``outside`` ``"warn"`` or ``"ignore"``,
    a second evaluation tells a value left out from one that does not exist,
    and may warn too.
    """
    run = _Run(target, output, outside, basis, scale)
    values = run.checked_values(at)
    changes = {} if by is None else run.checked_changes(by)
    if over is not None and not over:
        msg = f"{target.key}: give the range of at least one input or coefficient"
        raise ValueError(msg)
    ranges = run.checked_ranges(over or {}, values, points)
    asked = run.checked_names(wrt, {**changes, **ranges}, by is None and over is None)
    groups = _checked_groups(target.key, together or {}, changes)
    named = {n: one for n, one in run.values_held.items() if n in changes}
    moved = {
        name: _ends(target.key, name, {**values, **named}[name], change)
        for name, change in changes.items()
    }
    base = run.results(values)
    slopes = run.flows(values, asked)
    derivatives = {
        name: {
            one: _derivative(
                one, {**values, **run.values_held}[one], base[name], slopes[name]
            )
            for one in asked
        }
        for name in run.outputs
    }
    effects: dict[str, dict[str, Effect]] = {name: {} for name in run.outputs}
    for label, names in {**{n: (n,) for n in changes}, **groups}.items():
        after, pieces = [], []
        for side in (0, 1):
            there = {**values, **{n: moved[n][side] for n in names if n in values}}
            others = {n: moved[n][side].magnitude for n in names if n in named}
            after.append(run.results(there, others))
            pieces.append(run.flows(there, (), others))
        for name in run.outputs:
            effects[name][label] = _effect(
                label,
                {n: {**values, **named}[n] for n in names},
                MappingProxyType({n: changes[n] for n in names}),
                MappingProxyType({n: moved[n] for n in names}),
                base[name],
                (after[0][name], after[1][name]),
                {n: derivatives[name].get(n) for n in names},
                [
                    _other_piece(slopes[name].pieces, there[name].pieces)
                    for there in pieces
                ],
            )
    spans = {
        name: run.spans(name, values, {name: grid}) for name, grid in ranges.items()
    }
    corners: dict[str, Span] = {}
    if 1 < len(ranges) <= _MOST_CORNERS:
        corners = run.spans("all", values, _corners(ranges))
    moving = {**changes, **ranges}
    still = {n: one.item for n, one in run.held.items() if n not in moving}
    constants = {n for n, one in still.items() if isinstance(one, PhysicalConstant)}
    return Sensitivity(
        target.key,
        MappingProxyType(values),
        MappingProxyType(
            {
                name: OutputEffects(
                    name,
                    base[name].value,
                    MappingProxyType(effects[name]),
                    MappingProxyType(derivatives[name]),
                    base[name].remarks("value"),
                    MappingProxyType({n: one[name] for n, one in spans.items()}),
                    corners.get(name),
                )
                for name in run.outputs
            }
        ),
        (
            *(n for n in run.inputs if n not in moving),
            *dict.fromkeys(_fixed(target)),
        ),
        tuple(n for n in still if n not in constants),
        tuple(n for n in still if n in constants),
        _two_temperatures(target, changes, groups),
    )


@dataclass(frozen=True)
class _Result:
    """One output at one set of values, and where it is to be remarked."""

    value: Any
    marks: Mapping[RemarkKind, Any]

    def mark(self, kind: RemarkKind) -> Any:
        """Where it is to be remarked for one reason."""
        return self.marks[kind]

    def remarks(self, side: Side) -> tuple[Remark, ...]:
        return tuple(
            Remark(kind, side, _scalar(where))
            for kind, where in self.marks.items()
            if np.any(where)
        )


class _Run:
    """The evaluations of one call."""

    def __init__(
        self,
        target: Evaluable | System,
        output: str | Iterable[str] | None,
        outside: Outside,
        basis: Basis,
        scale: ScaleConversion,
    ) -> None:
        self.target = target
        self.outside = outside
        self.options: dict[str, Any] = {"basis": basis, "scale": scale}
        if isinstance(target, System):
            self.inputs = target.inputs
            given = target.outputs
        else:
            self.inputs = tuple(v.identifier for v in target.inputs)
            given = (target.output.identifier,)
        if output is None:
            output = given
        wanted = (output,) if isinstance(output, str) else tuple(output)
        if not wanted:
            msg = f"{target.key}: no output asked; it gives {', '.join(given)}"
            raise ValueError(msg)
        unknown = [name for name in wanted if name not in given]
        if unknown:
            msg = (
                f"{target.key} does not give {', '.join(unknown)}; "
                f"it gives {', '.join(given)}"
            )
            raise ValueError(msg)
        self.outputs = tuple(dict.fromkeys(wanted))
        self.held: dict[str, Held] = held(target)
        self.values_held = {name: one.value for name, one in self.held.items()}
        self.solution: Any = None

    def checked_values(self, at: Mapping[str, Any]) -> dict[str, Any]:
        """The values, without masks, in nomogram's registry."""
        if set(at) != set(self.inputs):
            missing = ", ".join(n for n in self.inputs if n not in at) or "none"
            extra = ", ".join(sorted(set(at) - set(self.inputs))) or "none"
            msg = f"{self.target.key}: missing inputs: {missing}; unexpected: {extra}"
            raise TypeError(msg)
        values = {}
        for name in self.inputs:
            value = _unmasked(at[name])
            if not isinstance(value, pint.Quantity):
                msg = f"{self.target.key}: {name} is a quantity, not {at[name]!r}"
                raise TypeError(msg)
            value = convert(value, str(value.units))
            values[name] = Q_(_fixed_array(value.magnitude), value.units)
        return values

    def checked_changes(self, by: Mapping[str, Any]) -> dict[str, Change]:
        if not by:
            free = self.inputs or [n for n, one in self.held.items() if not one.refused]
            msg = (
                f"{self.target.key}: say by how much at least one input or "
                f"coefficient changes: {', '.join(free)}"
            )
            raise ValueError(msg)
        for name in by:
            self._check_name(name)
        changes = {
            name: change if isinstance(change, Change) else Change.added(change)
            for name, change in by.items()
        }
        for name, change in changes.items():
            amount = getattr(change.amount, "magnitude", change.amount)
            if name in self.held and np.ndim(amount):
                msg = f"{self.target.key}: {name} changes by one number, not an array"
                raise ValueError(msg)
        if self.options["scale"] == "ignore":
            # Written as the value itself: a salinity of 35 by 1, not by 1 g/kg.
            for name, change in changes.items():
                if change.way == "added" and name in self.inputs:
                    _check_given(self.target.key, self._variable(name), change.amount)
        return changes

    def checked_ranges(
        self, over: Mapping[str, Any], values: Mapping[str, Any], points: int
    ) -> dict[str, Any]:
        """The values each input takes over its range, in the unit of its
        value, along a first axis of their own."""
        key = self.target.key
        if over and (points < 2):
            msg = f"{key}: a range takes 2 points or more, not {points!r}"
            raise ValueError(msg)
        depth = max((np.ndim(one.magnitude) for one in values.values()), default=0)
        for given in over.values():
            if isinstance(given, Iterable) and not isinstance(given, pint.Quantity):
                depth = max(depth, *(np.ndim(_unmasked(one)) for one in given))
        found = {}
        for name, given in over.items():
            self._check_name(name)
            listed = isinstance(given, pint.Quantity)
            ends = [given] if listed or not isinstance(given, Iterable) else [*given]
            if not all(isinstance(one, pint.Quantity) for one in ends) or (
                not listed and len(ends) != 2
            ):
                msg = (
                    f"{key}: the range of {name} is two quantities, its ends, or "
                    f"an array of values, not {given!r}"
                )
                raise TypeError(msg)
            unit = {**values, **self.values_held}[name].units
            if self.options["scale"] == "ignore" and name in self.inputs:
                for one in ends:
                    _check_given(key, self._variable(name), one)
            try:
                taken = [
                    np.asarray(
                        convert(_unmasked(one), str(unit)).magnitude, dtype=float
                    )
                    for one in ends
                ]
            except pint.DimensionalityError as error:
                msg = f"{key}: {name} is in {unit:~P}, its range is not: {error}"
                raise ValueError(msg) from None
            if name in self.held and not listed and any(one.ndim for one in taken):
                msg = f"{key}: {name} ranges between two numbers, not arrays"
                raise ValueError(msg)
            if listed:
                (grid,) = taken
                if grid.ndim != 1 or np.isfinite(grid).sum() < 2:
                    msg = f"{key}: the values of {name} are a list of two or more"
                    raise ValueError(msg)
                grid = grid.reshape(-1, *[1] * depth)
            else:
                low, high = taken
                if not np.all(low < high):
                    msg = f"{key}: the range of {name} goes from its lowest end to its highest"
                    raise ValueError(msg)
                share = np.linspace(0.0, 1.0, points).reshape(-1, *[1] * depth)
                grid = low * (1 - share) + high * share
            found[name] = Q_(grid, unit)
        return found

    def spans(
        self, label: str, values: Mapping[str, Any], grids: Mapping[str, Any]
    ) -> dict[str, Span]:
        """The lowest and highest of the results along the first axis of the
        values some inputs take together."""
        size = len(next(iter(grids.values())).magnitude)
        inputs = {**values, **{n: g for n, g in grids.items() if n in values}}
        numbers = {
            n: np.ravel(g.magnitude) for n, g in grids.items() if n not in values
        }
        if numbers:
            # A coefficient takes one number at a time.
            moved = {n: g for n, g in grids.items() if n in values}
            rows = [
                self.results(
                    {
                        **values,
                        **{n: Q_(g.magnitude[k], g.units) for n, g in moved.items()},
                    },
                    {n: float(x[k]) for n, x in numbers.items()},
                )
                for k in range(size)
            ]
            results = {
                name: _stacked([row[name] for row in rows]) for name in self.outputs
            }
        else:
            results = self.results(inputs)
        return {name: _span(label, size, one, grids) for name, one in results.items()}

    def checked_names(
        self, wrt: Iterable[str] | str | None, changes: Mapping[str, Any], alone: bool
    ) -> tuple[str, ...]:
        """What to take the derivatives in."""
        free = [name for name, one in self.held.items() if not one.refused]
        if wrt is None:
            wrt = self.inputs if alone else changes
        elif wrt == "all":
            wrt = (*self.inputs, *free)
        names = (wrt,) if isinstance(wrt, str) else tuple(dict.fromkeys(wrt))
        for name in names:
            self._check_name(name)
        return names

    def flows(
        self,
        values: Mapping[str, Any],
        wrt: tuple[str, ...],
        others: Mapping[str, float] | None = None,
    ) -> dict[str, Flow]:
        """The slopes, and the pieces used, at the result just evaluated."""
        found = self.solution
        one = next(iter(found.values.values())) if hasattr(found, "values") else found
        return flows(
            changed(self.target, others or {}),
            values,
            wrt,
            shape=np.shape(one.magnitude),
            solution=found,
            outputs=self.outputs,
            outside=self.outside,
            **self.options,
        )

    def _check_name(self, name: str) -> None:
        """Refuse what is neither an input nor a coefficient that may change."""
        if name in self.inputs:
            return
        key = self.target.key
        if name in self.held:
            if why := self.held[name].refused:
                msg = f"{key}: {name} is held fixed: {why}"
                raise ValueError(msg)
            return
        # A coefficient under its identifier alone, or a constant.
        same = [one.name for one in self.held.values() if one.item.identifier == name]
        if same:
            msg = f"{key}: {name} is no input; write {' or '.join(same)}"
            raise ValueError(msg)
        msg = (
            f"{key}: {name} is not an input, a coefficient nor a constant of it; "
            f"its inputs are {', '.join(self.inputs)}, and a coefficient is "
            "named by its formulation, 'sonntag1990_magnus.A'"
        )
        raise ValueError(msg)

    def _variable(self, name: str) -> Variable:
        if isinstance(self.target, System):
            return self.target.variable(name)
        return next(v for v in self.target.inputs if v.identifier == name)

    def results(
        self, values: Mapping[str, Any], others: Mapping[str, float] | None = None
    ) -> dict[str, _Result]:
        """Every output wanted, with where it is outside a domain or missing;
        with other values of some coefficients, by name."""
        target = changed(self.target, others or {})

        def evaluate(outside: Outside) -> Any:
            return target.evaluate(outside=outside, **self.options, **values)

        found = evaluate(self.outside)
        self.solution = found
        given = {name: self._taken(found, name) for name in self.outputs}
        kept = self.outside in ("warn", "ignore")
        # With the values left out, and without: what tells them from those
        # that do not exist. A value "ignore" gives and "nan" does not lies
        # outside a domain, or is reached through a division by zero.
        other = None
        if kept:
            other = evaluate("nan")
        elif self.outside == "nan" and any(
            np.isnan(value.magnitude).any() for value in given.values()
        ):
            other = evaluate("ignore")
        unsolved: Any = np.False_
        if isinstance(self.target, System):
            unsolved = np.isin(found.status, (NOT_CONVERGED, SINGULAR))
        several = self._several(target, values)
        results = {}
        for name, value in given.items():
            inside = anyway = np.asarray(value.magnitude, dtype=float)
            if other is not None:
                taken = np.asarray(self._taken(other, name).magnitude, dtype=float)
                inside, anyway = (taken, anyway) if kept else (inside, taken)
            left_out = np.isnan(inside) & np.isfinite(anyway)
            missing = np.isnan(inside) & ~left_out
            magnitude = np.asarray(value.magnitude, dtype=float)
            results[name] = _Result(
                Q_(_scalar(magnitude), value.units),
                {
                    RemarkKind.OUTSIDE_DOMAIN: left_out,
                    RemarkKind.NOT_CONVERGED: missing & unsolved,
                    RemarkKind.NO_VALUE: missing & ~unsolved,
                    RemarkKind.INFINITE: np.isinf(magnitude),
                    RemarkKind.SEVERAL_SOLUTIONS: several,
                },
            )
        return results

    def rows(
        self,
        moved: Mapping[str, Any],
        values: Mapping[str, Any],
        shape: tuple[int, ...],
        others: Mapping[str, float] | None = None,
    ) -> dict[str, _Result]:
        """The results along a first axis, by which some inputs move, those
        at each of them having ``shape``; computed block after block."""
        size = len(next(iter(moved.values())).magnitude) if moved else 1
        step = max(1, _AT_ONCE // max(1, math.prod(shape)))
        found = []
        for start in range(0, size, step):
            some = {
                name: Q_(one.magnitude[start : start + step], one.units)
                for name, one in moved.items()
            }
            count = min(step, size - start)
            found.append((count, self.results({**values, **some}, others)))
        return {
            name: _end_to_end([(n, one[name]) for n, one in found], shape)
            for name in self.outputs
        }

    def _taken(self, found: Any, name: str) -> Any:
        return found[name] if isinstance(self.target, System) else found

    def _several(self, inverse: Any, values: Mapping[str, Any]) -> Any:
        """Where a numerical inverse has more solutions than the one it gives."""
        if not isinstance(inverse, NumericalInverse):
            return np.False_
        # Two solutions are found only within a step back, or on a plateau.
        verdict = inverse._verdict
        if not verdict.steps and not verdict.plateaus:
            return np.False_
        name, value = next(iter(values.items()))

        def states(some: Any) -> Any:
            targets: dict[str, Any] = {name: Q_(some, value.units)}
            return inverse.solutions(outside="ignore", **self.options, **targets).state

        def several(one: Any) -> bool:
            try:
                return states(one) in ("pair", "interval")
            except InversionError:  # more of them than a set represents
                return True

        try:
            return np.isin(states(value.magnitude), ("pair", "interval"))
        except InversionError:
            found = [several(one) for one in np.ravel(value.magnitude)]
            return np.reshape(found, np.shape(value.magnitude))


def _end_to_end(blocks: list[tuple[int, _Result]], shape: tuple[int, ...]) -> _Result:
    """Blocks of results along a first axis, as one."""
    first = blocks[0][1]

    def joined(taken: Callable[[_Result], Any]) -> Any:
        return np.concatenate(
            [np.broadcast_to(taken(one), (rows, *shape)) for rows, one in blocks]
        )

    return _Result(
        Q_(joined(lambda one: one.value.magnitude), first.value.units),
        {kind: joined(operator.methodcaller("mark", kind)) for kind in first.marks},
    )


def _solves(target: Any) -> bool:
    """Whether each result takes a search."""
    if isinstance(target, Formulation):
        return bool(target.implicit)
    if isinstance(target, Partial):
        return _solves(target.formulation)
    if isinstance(target, Composition):
        return any(map(_solves, (target.outer, *target.inner.values())))
    return isinstance(target, (NumericalInverse, System))


def _stacked(results: list[_Result]) -> _Result:
    """Several results as one, along a first axis."""
    shape = np.broadcast_shapes(*(np.shape(r.value.magnitude) for r in results))

    def stack(some: Iterable[Any]) -> Any:
        return np.stack([np.broadcast_to(one, shape) for one in some])

    first = results[0]
    return _Result(
        Q_(stack(r.value.magnitude for r in results), first.value.units),
        {kind: stack(r.marks[kind] for r in results) for kind in first.marks},
    )


def _span(label: str, size: int, result: _Result, grids: Mapping[str, Any]) -> Span:
    magnitude = np.asarray(result.value.magnitude, dtype=float)
    unit = result.value.units
    if magnitude.ndim == 0:  # an input nothing reads
        magnitude = np.broadcast_to(magnitude, (size,))
    missing = np.isnan(magnitude)
    nothing = missing.all(axis=0)

    def end(filled: float, where: Callable[..., Any]) -> tuple[Any, Mapping[str, Any]]:
        index = where(np.where(missing, filled, magnitude), axis=0)
        # An infinite result ties with what fills for those missing.
        tied = np.take_along_axis(missing, index[None], axis=0)[0]
        index = np.where(tied, (~missing).argmax(axis=0), index)[None]
        value = np.take_along_axis(magnitude, index, axis=0)[0]
        places = {}
        for name, grid in grids.items():
            along = np.broadcast_to(grid.magnitude, magnitude.shape)
            place = np.take_along_axis(along, index, axis=0)[0]
            place = np.where(nothing, np.nan, place)
            places[name] = Q_(_scalar(place), grid.units)
        return Q_(_scalar(value), unit), MappingProxyType(places)

    minimum, at_minimum = end(np.inf, np.argmin)
    maximum, at_maximum = end(-np.inf, np.argmax)
    remarks = []
    for kind, where in result.marks.items():
        some = np.broadcast_to(where, magnitude.shape).any(axis=0)
        if some.any():
            remarks.append(Remark(kind, "range", _scalar(some)))
    return Span(
        label,
        size,
        minimum,
        maximum,
        _difference(maximum, minimum),
        at_minimum,
        at_maximum,
        tuple(remarks),
    )


def _corners(ranges: Mapping[str, Any]) -> dict[str, Any]:
    """Every combination of the ends of the ranges, along the first axis."""
    picks = np.array(list(itertools.product((0, 1), repeat=len(ranges))))
    found = {}
    for (name, grid), pick in zip(ranges.items(), picks.T, strict=True):
        ends = np.stack(
            [np.nanmin(grid.magnitude, axis=0), np.nanmax(grid.magnitude, axis=0)]
        )
        found[name] = Q_(ends[pick], grid.units)
    return found


def _effect(
    label: str,
    start: Mapping[str, Any],
    changes: Mapping[str, Change],
    applied: Mapping[str, tuple[Any, Any]],
    base: _Result,
    after: tuple[_Result, _Result],
    derivatives: Mapping[str, Derivative | None],
    other_piece: list[Any],
) -> Effect:
    minus, plus = (_difference(result.value, base.value) for result in after)
    remarks = [
        *base.remarks("value"),
        *after[0].remarks("minus"),
        *after[1].remarks("plus"),
    ]
    size = np.maximum(
        *(np.abs(_absolute(result.value)) for result in after),
    )
    low, high = (np.asarray(e.magnitude, dtype=float) for e in (minus, plus))
    with np.errstate(invalid="ignore"):
        same = (low * high > 0) & (np.minimum(abs(low), abs(high)) > _NOISE * size)
    same &= np.isfinite(low) & np.isfinite(high)
    if np.any(same):
        remarks.append(Remark(RemarkKind.SAME_SIDE, "both", _scalar(same)))
    linear = _linear(start, applied, derivatives, minus.units)
    sides: tuple[Side, Side] = ("minus", "plus")
    for side, effect, other, line in zip(
        sides, (low, high), other_piece, linear, strict=True
    ):
        crossed = np.asarray(other) & np.isfinite(effect)
        if np.any(crossed):
            remarks.append(Remark(RemarkKind.OTHER_PIECE, side, _scalar(crossed)))
        if line is not None:
            far = _far(effect, np.asarray(line.magnitude), size)
            if np.any(far):
                remarks.append(Remark(RemarkKind.NOT_LINEAR, side, _scalar(far)))
    relative: list[Any] = [None, None]
    if not is_offset_unit(base.value.units):
        value = np.asarray(base.value.magnitude, dtype=float)
        with np.errstate(invalid="ignore", divide="ignore"):
            relative = [_scalar(effect / value) for effect in (low, high)]
    return Effect(
        label,
        changes,
        applied,
        minus,
        plus,
        relative[0],
        relative[1],
        tuple(remarks),
        *linear,
    )


def _far(effect: Any, line: Any, size: Any) -> Any:
    """Where an effect is far from linear, both being more than rounding."""
    with np.errstate(invalid="ignore"):
        largest = np.maximum(np.abs(effect), np.abs(line))
        far = np.abs(effect - line) > NOT_LINEAR_BEYOND * largest
        return far & (largest > _NOISE * size)


def _linear(
    start: Mapping[str, Any],
    applied: Mapping[str, tuple[Any, Any]],
    derivatives: Mapping[str, Derivative | None],
    unit: Any,
) -> tuple[Any, Any]:
    """What the derivatives foresee for the changes made, down and up."""
    totals: list[Any] = [0.0, 0.0]
    for name, one in derivatives.items():
        if one is None:
            return None, None
        for side in (0, 1):
            moved = applied[name][side].magnitude - start[name].magnitude
            totals[side] = totals[side] + one.value.magnitude * moved
    low, high = (Q_(_scalar(np.asarray(total)), unit) for total in totals)
    return low, high


def _other_piece(before: tuple[Any, ...], after: tuple[Any, ...]) -> Any:
    """Where a piecewise definition has changed of piece."""
    found: Any = np.False_
    for one, other in zip(before, after, strict=True):
        found = found | (one != other)
    return found


def _derivative(name: str, value: Any, result: _Result, flow: Flow) -> Derivative:
    magnitude = np.asarray(result.value.magnitude, dtype=float)
    shape = magnitude.shape
    valued = np.isfinite(magnitude)
    slope = np.broadcast_to(
        np.asarray(flow.slopes.get(name, 0.0), dtype=float), (magnitude.size,)
    ).reshape(shape)
    bent = np.broadcast_to(flow.kinks.get(name, np.False_), (magnitude.size,)).reshape(
        shape
    )
    bent = bent & valued
    slope = np.where(valued & ~bent, slope, np.nan)
    none = valued & ~bent & ~np.isfinite(slope)
    slope = np.where(none, np.nan, slope)
    relative = None
    if not is_offset_unit(result.value.units) and not is_offset_unit(value.units):
        with np.errstate(all="ignore"):
            relative = _scalar(slope * np.asarray(value.magnitude) / magnitude)
    per = f"({_difference_unit(result.value.units)}) / ({_difference_unit(value.units) or 1})"
    remarks = tuple(
        Remark(kind, "both", _scalar(where))
        for kind, where in (
            (RemarkKind.TWO_SLOPES, bent),
            (RemarkKind.NO_DERIVATIVE, none),
        )
        if np.any(where)
    )
    return Derivative(name, Q_(_scalar(slope), per), relative, flow.exact, remarks)


def _difference(after: Any, before: Any) -> Any:
    """A result less another, in the unit of a difference; NaN for two
    infinities of one sign."""
    unit = before.units
    with np.errstate(invalid="ignore"):
        gap = np.asarray(after.to(unit).magnitude, dtype=float) - before.magnitude
    return Q_(_scalar(gap), _difference_unit(unit))


def _absolute(value: Any) -> Any:
    """Magnitudes whose size compares with a rounding error."""
    return value.to("K").magnitude if _is_temperature_point(value) else value.magnitude


def _is_angle(unit: Any) -> bool:
    if unit.dimensionality or is_offset_unit(unit):
        return False
    return str(Q_(1, unit).to_base_units().units) == "radian"


def _is_temperature_point(value: Any) -> bool:
    return is_offset_unit(value.units) and bool(value.check("[temperature]"))


def _difference_unit(unit: Any) -> str:
    """The unit of a difference of two values of a unit."""
    if not is_offset_unit(unit):
        return str(unit)
    if Q_(1, unit).check("[temperature]"):
        return f"delta_{unit}"
    return "decibel" if str(unit) in _LEVELS else str(unit)


def _ends(key: str, name: str, value: Any, change: Change) -> tuple[Any, Any]:
    """An input after its change, down and up, in the unit of its value."""
    magnitude = np.asarray(value.magnitude, dtype=float)
    where = f"{key}: {name}"
    if change.way == "added":
        step = _step(where, value, change.amount)
        ends = magnitude - step, magnitude + step
    elif is_offset_unit(value.units):
        msg = (
            f"{where} is given in {value.units:~P}, whose zero is arbitrary: a "
            f"proportion or a factor of it means nothing; add a change in "
            f"{Q_(1, _difference_unit(value.units)).units:~P}"
        )
        raise ValueError(msg)
    elif change.way == "relative":
        ends = magnitude * (1 - change.amount), magnitude * (1 + change.amount)
    else:
        ends = magnitude / change.amount, magnitude * change.amount
    return Q_(_scalar(ends[0]), value.units), Q_(_scalar(ends[1]), value.units)


def _step(where: str, value: Any, amount: Any) -> Any:
    """The magnitude of an added change, in the unit of the value's differences."""
    amount = convert(amount, str(amount.units))
    unit = _difference_unit(value.units)
    levels = is_offset_unit(value.units) and not _is_temperature_point(value)
    if levels and str(value.units) not in _LEVELS:
        msg = f"{where} is given in {value.units:~P}: give it in dB to change it in dB"
        raise ValueError(msg)
    if str(amount.units) == unit:
        return amount.magnitude
    if is_offset_unit(amount.units) or levels:
        # pint would read 0.5 degC as 273.65 K, 1 dB as a ratio of 1.26, and
        # a bare 1 as 0 dB.
        if amount.check("[temperature]"):
            advice = "give the change in K or delta_degC"
        elif levels:
            advice = f"give the change in {unit}"
        else:
            advice = "a change in decibels is a factor: see Change.factor"
        msg = f"{where} changes by {amount:~P}, which is no difference of its values: {advice}"
        raise ValueError(msg)
    if _is_angle(value.units) != _is_angle(amount.units) and not (
        value.units.dimensionality or amount.units.dimensionality
    ):
        # pint would read 5 % as 0.05 rad.
        msg = (
            f"{where}, given in {value.units:~P}, changes by {amount:~P}: give "
            "both as angles, or neither"
        )
        raise ValueError(msg)
    try:
        return convert(amount, unit).magnitude
    except pint.DimensionalityError as error:
        hint = (
            ""
            if amount.units.dimensionality
            else "; for a proportion of the value, see Change.relative"
        )
        msg = f"{where}, given in {value.units:~P}, cannot change by {amount:~P}{hint}"
        raise ValueError(msg) from error


def _checked_groups(
    key: str, together: Mapping[str, Iterable[str]], changes: Mapping[str, Change]
) -> dict[str, tuple[str, ...]]:
    groups = {}
    for label, members in together.items():
        names = (members,) if isinstance(members, str) else tuple(members)
        unknown = [name for name in names if name not in changes]
        if unknown:
            msg = f"{key}: {label}: no change given in by for {', '.join(unknown)}"
            raise ValueError(msg)
        if len(names) < 2 or len(set(names)) != len(names):
            msg = f"{key}: {label}: a group is two different names or more"
            raise ValueError(msg)
        if label in changes:
            msg = f"{key}: the group {label} has the name of an input"
            raise ValueError(msg)
        groups[label] = names
    return groups


def _fixed(target: Any) -> Iterator[str]:
    """The inputs fixed by ``partial``; with the key of their formulation in a
    composition, where another may bear the same name."""
    if isinstance(target, Partial):
        yield from target.values
        yield from _fixed(target.formulation)
    elif isinstance(target, Composition):
        for part in (target.outer, *target.inner.values()):
            inner = part
            while isinstance(inner, Partial):
                yield from (f"{inner.formulation.key}.{name}" for name in inner.values)
                inner = inner.formulation
            yield from _fixed(inner)


def _two_temperatures(
    target: Any,
    changes: Mapping[str, Change],
    groups: Mapping[str, tuple[str, ...]],
) -> tuple[str, ...]:
    """A note when a composition takes two temperatures that may be one."""
    if isinstance(target, System):
        return ()
    asked = {v.identifier for v in target.inputs}
    notes = []
    for first, second in dict.fromkeys(_pairs_of_temperatures(target)):
        pair = {first, second}
        joined = any(pair <= set(names) for names in groups.values())
        if pair <= asked and pair & set(changes) and not joined:
            notes.append(
                f"{first} and {second} are two temperatures, changed apart; if "
                "they are one, give bind to compose, or together here."
            )
    return tuple(notes)


def _pairs_of_temperatures(target: Any) -> Iterator[tuple[str, str]]:
    """The temperatures a composition takes from two of its formulations."""
    if isinstance(target, Partial):
        yield from _pairs_of_temperatures(target.formulation)
    if not isinstance(target, Composition):
        return

    def temperatures(variables: Iterable[Variable]) -> set[str]:
        return {v.identifier for v in variables if v.kind in TEMPERATURE_POINTS}

    own = temperatures(target.outer.inputs) - set(target.inner)
    others = temperatures(target.inputs) - own
    yield from ((first, second) for first in sorted(own) for second in sorted(others))
    for part in (target.outer, *target.inner.values()):
        yield from _pairs_of_temperatures(part)


def _number(amount: Any) -> Any:
    """A proportion or a factor, as a number."""
    if isinstance(amount, pint.Quantity):
        if (
            is_offset_unit(amount.units)
            or amount.units.dimensionality
            or _is_angle(amount.units)
        ):
            msg = f"a proportion or a factor has no unit, unlike {amount:~P}"
            raise ValueError(msg)
        amount = amount.to("").magnitude
    number = np.asarray(amount, dtype=float)
    _check_finite(number)
    return _scalar(number)


def _check_finite(amount: Any) -> None:
    if not np.all(np.isfinite(np.asarray(amount, dtype=float))):
        msg = "a change is finite, without masked values"
        raise ValueError(msg)


def _scalar(values: Any) -> Any:
    """A Python scalar for an array without dimension, else a copy that cannot
    be modified."""
    values = np.array(values)
    if values.ndim == 0:
        return values.item()
    values.flags.writeable = False
    return values


def _fixed_array(magnitude: Any) -> Any:
    """A number as it is, an array as a copy that cannot be modified."""
    return _scalar(magnitude) if np.ndim(magnitude) else magnitude


def _shown_span(span: Span | None) -> tuple[str, str, str]:
    if span is None:
        return "", "", ""
    return _shown(span.minimum), _shown(span.maximum), _shown(span.span)


def _shown(value: Any, sign: str = "") -> str:
    """A quantity in a table, to four digits; the median of an array."""
    magnitude = np.asarray(value.magnitude, dtype=float)
    valued = magnitude[~np.isnan(magnitude)]
    if not valued.size:
        return "no value"
    unit = f"{value.units:~P}"
    return f"{float(np.median(valued)):{sign}.4g} {unit}".strip()
