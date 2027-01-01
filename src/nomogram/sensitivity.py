# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""What a result becomes when its inputs change.

:func:`sensitivity` takes a formulation, a composition, a numerical inverse
or a system, the values of its inputs, and by how much each may change. It
computes the result again with each change, down and up, and gives the
effects: differences of two results, without any approximation.

The changes are the caller's: none is guessed, and without them nothing is
ranked, since a ranking depends on them. A change is written in one of three
ways (:class:`Change`): a quantity is added (relative humidity from 50 % to
55 %), a proportion is relative to the value, a factor divides then
multiplies it.

A change is a choice, not an uncertainty: the effects are not combined, and
have no probability.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass, field
from enum import Enum
from types import MappingProxyType
from typing import Any, Literal

import numpy as np
import pint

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
    ScaleConversion,
    Variable,
    _unmasked,
)
from nomogram.systems import NOT_CONVERGED, SINGULAR, System
from nomogram.units import Q_, convert, is_offset_unit

__all__ = [
    "Change",
    "Effect",
    "OutputEffects",
    "Remark",
    "RemarkKind",
    "Sensitivity",
    "sensitivity",
]

Side = Literal["value", "minus", "plus", "both"]

#: Below this share of the results, two effects are rounding, and their signs
#: say nothing.
_NOISE = 1e-9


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

    @classmethod
    def added(cls, amount: Any) -> Change:
        """Subtract, then add a quantity: 50 % by 5 % gives 45 % and 55 %.

        A change of temperature is a difference, in ``K`` or ``delta_degC``,
        never in ``degC``. A negative amount swaps the two sides, so that an
        input goes down while the others of its group go up.
        """
        if not isinstance(amount, pint.Quantity):
            msg = f"a change is added as a quantity, not {amount!r}"
            raise TypeError(msg)
        _check_finite(amount.magnitude)
        return cls("added", amount)

    @classmethod
    def relative(cls, proportion: Any) -> Change:
        """Change by a proportion of the value: 0.33 by 0.10 gives 0.297 and 0.363.

        The proportion is a number, or a dimensionless quantity
        (``Q_(10, "percent")``).
        """
        return cls("relative", _number(proportion))

    @classmethod
    def factor(cls, factor: Any) -> Change:
        """Divide the value by a factor, then multiply it, for a positive factor."""
        number = _number(factor)
        if not np.all(np.asarray(number) > 0):
            msg = f"a factor is positive, not {factor!r}"
            raise ValueError(msg)
        return cls("factor", number)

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

    OUTSIDE_DOMAIN = "outside a validity domain"
    NO_VALUE = "no value"
    NOT_CONVERGED = "not converged"
    SEVERAL_SOLUTIONS = "several solutions, one of them given"
    SAME_SIDE = "both changes move the result the same way"


@dataclass(frozen=True)
class Remark:
    """Something to know about a result or an effect.

    Attributes
    ----------
    kind : RemarkKind
        What it is.
    side : {"value", "minus", "plus", "both"}
        What it is about: the result at the values given, the result after
        the change down or up, or both effects together.
    where : bool or numpy.ndarray of bool
        For which values given.
    """

    kind: RemarkKind
    side: Side
    where: Any

    def __str__(self) -> str:
        mark = {"minus": " (−)", "plus": " (+)"}.get(self.side, "")
        count = ""
        if np.ndim(self.where):
            count = f", {int(np.sum(self.where))} of {np.size(self.where)}"
        return f"{self.kind.value}{mark}{count}"


@dataclass(frozen=True)
class Effect:
    """The effect of one change, of an input or of a group, on one output.

    Attributes
    ----------
    name : str
        The input, or the group as named in ``together``.
    changes : mapping of str to Change
        The change of each input moved, as given.
    applied : mapping of str to (pint.Quantity, pint.Quantity)
        For each input moved, its value after the change down, and up.
    minus, plus : pint.Quantity
        The result after the change, less the result at the values given;
        NaN where one of them has no value. A difference of temperatures is
        in ``K`` or ``delta_degC``, a difference of levels in ``dB``.
    relative_minus, relative_plus : float, numpy.ndarray or None
        The effect over the result at the values given (0.01 for 1 %);
        ``None`` for a point of a scale whose zero is arbitrary (degrees
        Celsius, decibels).
    remarks : tuple of Remark
        What to know about them.
    """

    name: str
    changes: Mapping[str, Change]
    applied: Mapping[str, tuple[Any, Any]]
    minus: Any
    plus: Any
    relative_minus: Any
    relative_plus: Any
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
        By input, then by group, in the order given.
    remarks : tuple of Remark
        About the result at the values given.
    """

    output: str
    value: Any
    effects: Mapping[str, Effect]
    remarks: tuple[Remark, ...] = ()

    def __getitem__(self, name: str) -> Effect:
        """The effect of an input or of a group, by name."""
        return self.effects[name]

    def __str__(self) -> str:
        """The table of the effects; their medians for arrays."""
        rows = [("", "change", "effect −", "effect +", "remarks")]
        for effect in self.effects.values():
            rows.append(
                (
                    effect.name,
                    "; ".join(str(change) for change in effect.changes.values()),
                    _shown(effect.minus, "+"),
                    _shown(effect.plus, "+"),
                    "; ".join(str(remark) for remark in effect.remarks),
                )
            )
        widths = [max(map(len, column)) for column in zip(*rows, strict=True)]
        title = f"{self.output} = {_shown(self.value)}"
        sizes = {np.size(self.value.magnitude)} | {
            np.size(e.minus.magnitude) for e in self.effects.values()
        }
        if sizes != {1}:
            title += f" (medians of {max(sizes)} values)"
        title += "".join(f"; {remark}" for remark in self.remarks)
        lines = [
            "  ".join(
                cell.ljust(width) for cell, width in zip(row, widths, strict=True)
            ).rstrip()
            for row in rows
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
        :class:`~nomogram.comparison.Partial` fixes.
    coefficients, constants : tuple of str
        The coefficients and the physical constants of the formulations
        evaluated, all held fixed, as ``"formulation.identifier"``.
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
        """The effect of an input or of a group, when there is one output."""
        return self._only[name]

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
        if held:
            parts.append(f"Held fixed: {'; '.join(held)}.")
        parts.extend(self.notes)
        return "\n".join(parts)


def sensitivity(
    target: Evaluable | System,
    at: Mapping[str, Any],
    by: Mapping[str, Any],
    *,
    together: Mapping[str, Iterable[str]] | None = None,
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
    by : mapping of str to pint.Quantity or Change
        By how much each input changes; an input left out stays fixed. A
        quantity is added in the unit of the value: ``Q_(5, "percent")``
        takes 50 % to 55 %. For a proportion of the value or a factor, see
        :class:`Change`.
    together : mapping of str to iterable of str, optional
        Groups of inputs that change at once, by name of the group, each by
        its own change of ``by``: an error common to two thermometers.
    output : str or iterable of str, optional
        For a system, the variables wanted; all those it gives by default.
    outside, basis, scale
        As for :meth:`nomogram.model.Formulation.evaluate`. A result outside
        a validity domain carries a remark, whatever ``outside``.

    Returns
    -------
    Sensitivity
        The effects by output and by input.

    Raises
    ------
    TypeError
        If an input is missing or unexpected, or a value is not a quantity.
    ValueError
        If ``by`` is empty or names something else than an input, a change
        does not suit the unit of its input, a group is not two inputs or
        more of ``by``, or an output is unknown.
    OutOfDomainError
        With ``outside="raise"``, if a value lies outside a domain, before
        or after a change.

    Notes
    -----
    The evaluations warn as they do alone: a system not solved after a
    change gives a :class:`~nomogram.systems.ConvergenceWarning`, and the
    effect a remark.
    """
    run = _Run(target, output, outside, basis, scale)
    values = run.checked_values(at)
    changes = run.checked_changes(by)
    groups = _checked_groups(target.key, together or {}, changes)
    moved = {
        name: _ends(target.key, name, values[name], change)
        for name, change in changes.items()
    }
    base = run.results(values)
    effects: dict[str, dict[str, Effect]] = {name: {} for name in run.outputs}
    for label, names in {**{n: (n,) for n in changes}, **groups}.items():
        after = [
            run.results({**values, **{n: moved[n][side] for n in names}})
            for side in (0, 1)
        ]
        for name in run.outputs:
            effects[name][label] = _effect(
                label,
                MappingProxyType({n: changes[n] for n in names}),
                MappingProxyType({n: moved[n] for n in names}),
                base[name],
                (after[0][name], after[1][name]),
            )
    fixed, coefficients, constants = _held(target)
    return Sensitivity(
        target.key,
        MappingProxyType(values),
        MappingProxyType(
            {
                name: OutputEffects(
                    name,
                    base[name].value,
                    MappingProxyType(effects[name]),
                    base[name].remarks("value"),
                )
                for name in run.outputs
            }
        ),
        (*(n for n in run.inputs if n not in changes), *fixed),
        coefficients,
        constants,
        _two_temperatures(target, changes, groups),
    )


@dataclass(frozen=True)
class _Result:
    """One output at one set of values, and where it is to be remarked."""

    value: Any
    marks: Mapping[RemarkKind, Any]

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
        wanted = (output,) if isinstance(output, str) else tuple(output or given)
        unknown = [name for name in wanted if name not in given]
        if unknown:
            msg = (
                f"{target.key} does not give {', '.join(unknown)}; "
                f"it gives {', '.join(given)}"
            )
            raise ValueError(msg)
        self.outputs = tuple(dict.fromkeys(wanted))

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
            values[name] = convert(value, str(value.units))
        return values

    def checked_changes(self, by: Mapping[str, Any]) -> dict[str, Change]:
        if not by:
            msg = (
                f"{self.target.key}: say by how much at least one input changes: "
                f"{', '.join(self.inputs)}"
            )
            raise ValueError(msg)
        unknown = [name for name in by if name not in self.inputs]
        if unknown:
            msg = (
                f"{self.target.key}: {', '.join(unknown)} is not an input; "
                f"its inputs are {', '.join(self.inputs)}. Coefficients and "
                "physical constants are held fixed"
            )
            raise ValueError(msg)
        return {
            name: change if isinstance(change, Change) else Change.added(change)
            for name, change in by.items()
        }

    def _evaluate(self, values: Mapping[str, Any], outside: Outside) -> Any:
        return self.target.evaluate(outside=outside, **self.options, **values)

    def results(self, values: Mapping[str, Any]) -> dict[str, _Result]:
        """Every output wanted, with where it is outside a domain or missing."""
        found = self._evaluate(values, self.outside)
        given = {name: self._taken(found, name) for name in self.outputs}
        kept = self.outside in ("warn", "ignore")
        # Within the domains, and beyond them: what tells a value left out
        # from one that does not exist.
        other = None
        if kept:
            other = self._evaluate(values, "nan")
        elif self.outside == "nan" and any(
            np.isnan(value.magnitude).any() for value in given.values()
        ):
            other = self._evaluate(values, "ignore")
        unsolved: Any = np.False_
        if isinstance(self.target, System):
            unsolved = np.isin(found.status, (NOT_CONVERGED, SINGULAR))
        several = self._several(values)
        results = {}
        for name, value in given.items():
            inside = anyway = np.asarray(value.magnitude, dtype=float)
            if other is not None:
                taken = np.asarray(self._taken(other, name).magnitude, dtype=float)
                inside, anyway = (taken, anyway) if kept else (inside, taken)
            left_out = np.isnan(inside) & np.isfinite(anyway)
            missing = np.isnan(inside) & ~left_out
            results[name] = _Result(
                value,
                {
                    RemarkKind.OUTSIDE_DOMAIN: left_out,
                    RemarkKind.NOT_CONVERGED: missing & unsolved,
                    RemarkKind.NO_VALUE: missing & ~unsolved,
                    RemarkKind.SEVERAL_SOLUTIONS: several,
                },
            )
        return results

    def _taken(self, found: Any, name: str) -> Any:
        return found[name] if isinstance(self.target, System) else found

    def _several(self, values: Mapping[str, Any]) -> Any:
        """Where a numerical inverse has more solutions than the one it gives."""
        if not isinstance(self.target, NumericalInverse):
            return np.False_
        # Two solutions are found only within a step back, or on a plateau.
        verdict = self.target._verdict
        if not verdict.steps and not verdict.plateaus:
            return np.False_
        name, value = next(iter(values.items()))
        flat = np.ravel(value.magnitude)

        def several(one: Any) -> bool:
            try:
                sets = self.target.solutions(  # type: ignore[union-attr]
                    outside="ignore", **self.options, **{name: Q_(one, value.units)}
                )
            except InversionError:  # more of them than a set represents
                return True
            return str(sets.state) in ("pair", "interval")

        return np.reshape([several(one) for one in flat], np.shape(value.magnitude))


def _effect(
    label: str,
    changes: Mapping[str, Change],
    applied: Mapping[str, tuple[Any, Any]],
    base: _Result,
    after: tuple[_Result, _Result],
) -> Effect:
    minus, plus = (_difference(result.value, base.value) for result in after)
    remarks = [*after[0].remarks("minus"), *after[1].remarks("plus")]
    size = np.maximum(
        *(np.abs(_absolute(result.value)) for result in after),
    )
    low, high = (np.asarray(e.magnitude, dtype=float) for e in (minus, plus))
    with np.errstate(invalid="ignore"):
        same = (low * high > 0) & (np.minimum(abs(low), abs(high)) > _NOISE * size)
    if np.any(same):
        remarks.append(Remark(RemarkKind.SAME_SIDE, "both", _scalar(same)))
    relative: list[Any] = [None, None]
    if not is_offset_unit(base.value.units):
        value = np.asarray(base.value.magnitude, dtype=float)
        with np.errstate(invalid="ignore", divide="ignore"):
            relative = [_scalar(effect / value) for effect in (low, high)]
    return Effect(
        label, changes, applied, minus, plus, relative[0], relative[1], tuple(remarks)
    )


def _difference(after: Any, before: Any) -> Any:
    """A result less another, in the unit of a difference."""
    unit = before.units
    with np.errstate(invalid="ignore"):
        gap = np.asarray(after.to(unit).magnitude, dtype=float) - before.magnitude
    return Q_(_scalar(gap), _difference_unit(unit))


def _absolute(value: Any) -> Any:
    """Magnitudes whose size compares with a rounding error."""
    return value.to("K").magnitude if _is_temperature_point(value) else value.magnitude


def _is_temperature_point(value: Any) -> bool:
    return is_offset_unit(value.units) and bool(value.check("[temperature]"))


def _difference_unit(unit: Any) -> str:
    """The unit of a difference of two values of a unit."""
    if not is_offset_unit(unit):
        return str(unit)
    if Q_(1, unit).check("[temperature]"):
        return f"delta_{unit}"
    return "decibel"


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
    if str(amount.units) == unit:
        return amount.magnitude
    levels = is_offset_unit(value.units) and not _is_temperature_point(value)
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
    try:
        return convert(amount, unit).magnitude
    except pint.DimensionalityError as error:
        hint = (
            "; for a proportion of the value, see Change.relative"
            if amount.dimensionless
            else ""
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
            msg = f"{key}: {label}: a group is two different inputs or more"
            raise ValueError(msg)
        if label in changes:
            msg = f"{key}: the group {label} has the name of an input"
            raise ValueError(msg)
        groups[label] = names
    return groups


def _formulations(target: Any) -> Iterator[Formulation]:
    """The formulations of the catalog a target evaluates."""
    if isinstance(target, Formulation):
        yield target
    elif isinstance(target, Partial):
        yield from _formulations(target.formulation)
    elif isinstance(target, Composition):
        for part in (target.outer, *target.inner.values()):
            yield from _formulations(part)
    elif isinstance(target, NumericalInverse):
        yield target.source
    elif isinstance(target, System):
        for equation in target.equations:
            yield equation.formulation


def _fixed(target: Any) -> Iterator[str]:
    """The inputs fixed by ``partial``, in a composition too."""
    if isinstance(target, Partial):
        yield from target.values
        yield from _fixed(target.formulation)
    elif isinstance(target, Composition):
        for part in (target.outer, *target.inner.values()):
            yield from _fixed(part)


def _held(target: Any) -> tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]]:
    """The inputs fixed by ``partial``, the coefficients and the constants."""
    fixed = tuple(dict.fromkeys(_fixed(target)))
    found = list(_formulations(target))
    names = [
        tuple(
            dict.fromkeys(
                f"{f.key}.{held.identifier}" for f in found for held in getattr(f, what)
            )
        )
        for what in ("coefficients", "constants")
    ]
    return fixed, names[0], names[1]


def _two_temperatures(
    target: Any,
    changes: Mapping[str, Change],
    groups: Mapping[str, tuple[str, ...]],
) -> tuple[str, ...]:
    """A note when a composition takes two temperatures that may be one."""
    if not isinstance(target, Composition):
        return ()

    def temperatures(variables: Iterable[Variable]) -> set[str]:
        return {v.identifier for v in variables if v.kind in TEMPERATURE_POINTS}

    own = temperatures(target.outer.inputs) - set(target.inner)
    others = temperatures(target.inputs) - own
    notes = []
    for first in sorted(own):
        for second in sorted(others):
            joined = any({first, second} <= set(names) for names in groups.values())
            if {first, second} & set(changes) and not joined:
                notes.append(
                    f"{first} and {second} are two temperatures, changed apart; if "
                    "they are one, give bind to compose, or together here."
                )
    return tuple(notes)


def _number(amount: Any) -> Any:
    """A proportion or a factor, as a number."""
    if isinstance(amount, pint.Quantity):
        if is_offset_unit(amount.units) or not amount.dimensionless:
            msg = f"a proportion or a factor has no unit, unlike {amount:~P}"
            raise ValueError(msg)
        amount = amount.to("").magnitude
    number = np.asarray(amount, dtype=float)
    _check_finite(number)
    return _scalar(number)


def _check_finite(amount: Any) -> None:
    if not np.all(np.isfinite(np.asarray(amount, dtype=float))):
        msg = "a change is finite"
        raise ValueError(msg)


def _scalar(values: Any) -> Any:
    """A Python scalar for an array without dimension."""
    values = np.asarray(values)
    return values.item() if values.ndim == 0 else values


def _shown(value: Any, sign: str = "") -> str:
    """A quantity in a table, to four digits; the median of an array."""
    magnitude = np.asarray(value.magnitude, dtype=float)
    valued = magnitude[~np.isnan(magnitude)]
    if not valued.size:
        return "—"
    unit = f"{value.units:~P}"
    return f"{float(np.median(valued)):{sign}.4g} {unit}".strip()
