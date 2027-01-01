# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The derivatives of a result in what it is computed from.

Each formulation gives its own, exactly (:mod:`nomogram._gradients`), and the
chain rule carries them through a composition, an inverse or a system: a
value travels with its slopes, one for each input or coefficient asked for
(:class:`Flow`). In a system, every equation gives its variable from the
others, and one linear system gives the slopes of all of them at the
solution, without solving the equations again.

Only an object of someone else's, which says nothing of how it computes, is
differentiated by finite differences (:attr:`Flow.exact`).
"""

from __future__ import annotations

import warnings
from collections.abc import Callable, Hashable, Iterable, Mapping
from dataclasses import dataclass, field
from functools import lru_cache
from functools import partial as partial_function
from typing import Any

import numpy as np
import sympy

from nomogram._coefficients import coefficient_name
from nomogram._gradients import (
    _back,
    _held_out,
    _slope,
    arguments_of,
    explicit_partials,
    member_partials,
    taken_from,
)
from nomogram.comparison import Composition, Evaluable, Partial
from nomogram.expression import compile_numeric
from nomogram.inversion import NumericalInverse
from nomogram.model import Basis, Formulation, Outside, ScaleConversion
from nomogram.semantics import semantic_catalog
from nomogram.systems import System, _condition
from nomogram.units import Q_, convert

#: How far a value is moved, in units of its last digit, to see the two sides
#: of a junction it lies on, through the rounding of a conversion of units.
_BESIDE = 8

#: The slopes, or the values, of the two sides of a junction that differ by
#: more, relative, are two.
_SAME_SLOPE = 1e-6
_SAME_VALUE = 1e-9

#: The condition number beyond which the slopes of a system have no digit
#: left: two solutions meet there.
_SINGULAR = 1e13

#: How far from a root, relatively, another one is the same to a solver.
_NEXT = 1e-9


@dataclass(frozen=True)
class Flow:
    """A value on its way through a computation, with its slopes.

    Attributes
    ----------
    value : numpy.ndarray
        Its magnitudes, flat.
    unit : str
        Their unit, as pint writes it.
    slopes : mapping of hashable to numpy.ndarray
        Its derivatives, by what they are taken in.
    kinks : mapping of hashable to numpy.ndarray of bool
        Where a derivative has two values, at a junction of a piecewise
        definition.
    pieces : tuple of numpy.ndarray of int
        The pieces used, one array for each piecewise definition met.
    exact : bool
        Whether no finite difference was taken.
    """

    value: Any
    unit: str
    slopes: Mapping[Hashable, Any] = field(default_factory=dict)
    kinks: Mapping[Hashable, Any] = field(default_factory=dict)
    pieces: tuple[Any, ...] = ()
    exact: bool = True


def flows(
    target: Evaluable | System,
    values: Mapping[str, Any],
    wrt: Iterable[str],
    *,
    shape: tuple[int, ...],
    outside: Outside,
    basis: Basis,
    scale: ScaleConversion,
    solution: Any = None,
) -> dict[str, Flow]:
    """The outputs of a target with their slopes in some of its inputs and
    coefficients, by name; ``shape`` is that of its results, ``solution`` the
    one of a system already solved for these values."""
    chain = _Chain(frozenset(wrt), shape, outside, basis, scale)
    given = {
        name: chain.leaf(value, {name} & chain.wrt) for name, value in values.items()
    }
    with warnings.catch_warnings():
        # Said by the evaluation of the target.
        warnings.simplefilter("ignore")
        if isinstance(target, System):
            return chain.system(target, values, given, solution)
        return {target.output.identifier: chain.evaluable(target, given)}


class _Chain:
    """One differentiation: what every step of it needs."""

    def __init__(
        self,
        wrt: frozenset[str],
        shape: tuple[int, ...],
        outside: Outside,
        basis: Basis,
        scale: ScaleConversion,
    ) -> None:
        self.wrt = wrt
        self.shape = shape
        self.size = int(np.prod(shape, dtype=int))
        self.scale = scale
        self.options: dict[str, Any] = {
            "outside": outside,
            "basis": basis,
            "scale": scale,
        }

    def flat(self, values: Any) -> Any:
        array = np.asarray(values, dtype=float)
        if array.shape == (self.size,) and self.shape != (self.size,):
            return array
        return np.broadcast_to(array, self.shape).reshape(-1)

    def leaf(self, quantity: Any, names: Iterable[str] = ()) -> Flow:
        """A value given, with a slope of 1 in itself."""
        quantity = convert(quantity, str(quantity.units))
        ones = np.ones(self.size)
        return Flow(
            self.flat(quantity.magnitude),
            str(quantity.units),
            dict.fromkeys(names, ones),
        )

    def evaluable(self, target: Any, given: Mapping[str, Flow]) -> Flow:
        if isinstance(target, Formulation):
            return self.formulation(target, given)
        if isinstance(target, Partial):
            fixed = {name: self.leaf(value) for name, value in target.values.items()}
            return self.evaluable(target.formulation, {**given, **fixed})
        if isinstance(target, Composition):
            computed = dict(given)
            for identifier, inner in target.inner.items():
                computed[identifier] = self.evaluable(
                    inner,
                    {
                        v.identifier: given[target.bind.get(v.identifier, v.identifier)]
                        for v in inner.inputs
                    },
                )
            return self.evaluable(
                target.outer,
                {v.identifier: computed[v.identifier] for v in target.outer.inputs},
            )
        if isinstance(target, NumericalInverse):
            return self.inverse(target, given)
        return self.differences(target, given)

    def formulation(
        self,
        formulation: Formulation,
        given: Mapping[str, Flow],
        solved: Any = None,
    ) -> Flow:
        """A formulation; an implicit one at its root, ``solved`` if known."""
        taken: dict[str, Any] = {}
        converted: dict[str, Any] = {}
        for v in formulation.inputs:
            flow = given[v.identifier]
            taken[v.identifier], converted[v.identifier] = taken_from(
                flow.unit, v, self.scale
            )(flow.value)
        output = formulation.output
        unit = semantic_catalog().units[output.unit].pint
        if solved is None:
            raw = formulation._raw(taken, quiet=True)
        else:
            raw = taken_from(unit, output, self.scale)(solved)[0]
        raw = np.broadcast_to(np.asarray(raw, dtype=float), (self.size,))
        at = {**taken, output.identifier: raw}
        moving = [
            v.identifier for v in formulation.inputs if given[v.identifier].slopes
        ]
        own = {
            c.identifier: known
            for c in formulation.coefficients
            if (known := coefficient_name(formulation, c.identifier)) in self.wrt
        }
        own |= {k.identifier: k.key for k in formulation.constants if k.key in self.wrt}
        partial = _partials(formulation, (*moving, *own), at)
        bent = _bent(formulation, (*moving, *own), at)
        slopes: dict[Hashable, Any] = {}
        kinks: dict[Hashable, Any] = {}

        def add(name: Hashable, slope: Any, kink: Any) -> None:
            slopes[name] = slopes.get(name, 0.0) + slope
            kinks[name] = kinks.get(name, np.False_) | kink

        for identifier in moving:
            read = partial_function(formulation._reads, identifier, at)
            for name, slope in given[identifier].slopes.items():
                with np.errstate(all="ignore"):
                    carried = converted[identifier] * slope
                kink = bent.get(identifier, np.False_) & (slope != 0)
                before = given[identifier].kinks.get(name, np.False_)
                add(
                    name,
                    _held_out(partial[identifier], carried, read),
                    kink | (before & (partial[identifier] != 0)),
                )
        for identifier, key in own.items():
            add(key, partial[identifier], bent.get(identifier, np.False_))
        result, back = _back(output, self.scale)(raw)
        with np.errstate(all="ignore"):
            slopes = {
                name: np.broadcast_to(one * back, (self.size,))
                for name, one in slopes.items()
            }
        pieces = tuple(
            p for v in formulation.inputs for p in given[v.identifier].pieces
        )
        return Flow(
            result,
            unit,
            slopes,
            {n: np.broadcast_to(k, (self.size,)) for n, k in kinks.items()},
            pieces + _pieces_used(formulation, at),
            all(given[v.identifier].exact for v in formulation.inputs),
        )

    def inverse(self, inverse: NumericalInverse, given: Mapping[str, Flow]) -> Flow:
        """F(x, c) = y, solved for x: dx = (dy - dF/dc dc) / (dF/dx)."""
        (target,) = (given[v.identifier] for v in inverse.inputs)
        found = inverse.evaluate(
            **self.options, **{inverse.input.identifier: self._quantity(target)}
        )
        x = self.flat(found.magnitude)
        unit = str(found.units)
        (v,) = inverse.source.inputs

        def source_at(value: Any) -> Flow:
            solved = Flow(value, unit, {_SOLVED: np.ones(self.size)})
            return self.formulation(inverse.source, {v.identifier: solved})

        source = source_at(x)

        def to_source(value: Any) -> Any:
            return convert(Q_(value, target.unit), source.unit).magnitude

        per_unit = _slope(to_source, target.value, to_source(target.value))
        slope = _unless_double(
            source.slopes[_SOLVED], x, lambda near: source_at(near).slopes[_SOLVED]
        )
        slopes: dict[Hashable, Any] = {}
        kinks: dict[Hashable, Any] = {}
        with np.errstate(all="ignore"):
            for name in {**target.slopes, **source.slopes}:
                if name is _SOLVED:
                    continue
                total = per_unit * target.slopes.get(name, 0.0)
                slopes[name] = (total - source.slopes.get(name, 0.0)) / slope
                kinks[name] = (
                    source.kinks.get(_SOLVED, np.False_)
                    | source.kinks.get(name, np.False_)
                    | target.kinks.get(name, np.False_)
                )
        return Flow(x, unit, slopes, kinks, target.pieces + source.pieces, target.exact)

    def differences(self, target: Any, given: Mapping[str, Flow]) -> Flow:
        """An object that says nothing of how it computes."""

        def evaluate(moved: Mapping[str, Any]) -> Any:
            quantities = {
                v.identifier: self._quantity(
                    given[v.identifier], moved.get(v.identifier)
                )
                for v in target.inputs
            }
            return target.evaluate(**self.options, **quantities)

        found = evaluate({})
        unit = found.units
        slopes: dict[Hashable, Any] = {}
        kinks: dict[Hashable, Any] = {}
        for v in target.inputs:
            flow = given[v.identifier]
            if not flow.slopes:
                continue
            size = np.where(flow.value != 0, np.abs(flow.value), 1.0)
            step = np.cbrt(np.finfo(float).eps) * size
            above, below = flow.value + step, flow.value - step
            values = [
                self.flat(evaluate({v.identifier: x}).to(unit).magnitude)
                for x in (above, below)
            ]
            with np.errstate(all="ignore"):
                slope = (values[0] - values[1]) / (above - below)
                for name, one in flow.slopes.items():
                    slopes[name] = slopes.get(name, 0.0) + slope * one
                    kinks[name] = kinks.get(name, np.False_) | flow.kinks.get(
                        name, np.False_
                    )
        pieces = tuple(p for v in target.inputs for p in given[v.identifier].pieces)
        return Flow(
            self.flat(found.magnitude), str(unit), slopes, kinks, pieces, exact=False
        )

    def _quantity(self, flow: Flow, value: Any = None) -> Any:
        magnitude = flow.value if value is None else value
        return Q_(np.reshape(magnitude, self.shape), flow.unit)

    def system(
        self,
        system: System,
        values: Mapping[str, Any],
        given: Mapping[str, Flow],
        solution: Any = None,
    ) -> dict[str, Flow]:
        """(I - A) S = B at the solution: A holds the slopes of each equation
        in the variables of the others, B those in what is asked for."""
        if solution is None:
            solution = system.evaluate(**self.options, **values)
        units = semantic_catalog().units
        names = system.outputs
        unit = {name: units[system.variable(name).unit].pint for name in names}
        known = {name: self.flat(solution[name].magnitude) for name in names}
        ones = np.ones(self.size)
        variables = {n: Flow(known[n], unit[n], {(n,): ones}) for n in names}
        local = {
            equation.output: self.formulation(
                equation.formulation,
                {
                    v.identifier: {**given, **variables}[equation.name(v.identifier)]
                    for v in equation.formulation.inputs
                },
                known[equation.output],
            )
            for equation in system.equations
        }
        asked = tuple(
            dict.fromkeys(
                name
                for one in local.values()
                for name in one.slopes
                if not isinstance(name, tuple)
            )
        )
        pieces = tuple(p for one in local.values() for p in one.pieces)
        matrix = np.zeros((self.size, len(names), len(names)))
        right = np.zeros((self.size, len(names), len(asked)))
        for i, name in enumerate(names):
            slopes = local[name].slopes
            for j, other in enumerate(names):
                matrix[:, i, j] = (i == j) - slopes.get((other,), 0.0)
            for k, one in enumerate(asked):
                right[:, i, k] = slopes.get(one, 0.0)
        values_ = np.stack([known[name] for name in names], axis=1)
        # A variable without a value, which the others leave aside: out of
        # the system. Beside an infinite one, no slope has a value.
        lost = np.isnan(values_)
        matrix[lost] = np.eye(len(names))[np.nonzero(lost)[1]]
        right[lost] = 0.0
        solved = np.full(right.shape, np.nan)
        rows = np.isfinite(matrix).all(axis=(1, 2)) & ~np.isinf(values_).any(axis=1)
        rows[rows] = _condition(matrix[rows]) < _SINGULAR
        if rows.any() and asked:
            size = np.where(lost | (values_ == 0), 1.0, np.abs(values_))[rows]
            scaled = matrix[rows] * size[:, None, :] / size[:, :, None]
            solved[rows] = (
                np.linalg.solve(scaled, right[rows] / size[:, :, None])
                * size[:, :, None]
            )
        solved[lost] = np.nan
        kinks: dict[Hashable, Any] = {}
        for k, one in enumerate(asked):
            kink: Any = np.False_
            for flow in local.values():
                kink = kink | flow.kinks.get(one, np.False_)
                for j, other in enumerate(names):
                    kink = kink | (
                        flow.kinks.get((other,), np.False_) & (solved[:, j, k] != 0)
                    )
            kinks[one] = np.broadcast_to(kink, (self.size,))
        return {
            name: Flow(
                known[name],
                unit[name],
                {one: solved[:, i, k] for k, one in enumerate(asked)},
                kinks,
                pieces,
            )
            for i, name in enumerate(names)
        }


#: What the slope of the source of a numerical inverse is taken in.
_SOLVED = ("the variable solved for", "")


def _unless_double(slope: Any, root: Any, at: Callable[[Any], Any]) -> Any:
    """The slope of a function at one of its roots, 0 where it changes sign
    within the rounding of the root: two roots meet there, and what is left
    of the slope is only rounding."""
    near = _NEXT * np.where(np.asarray(root) != 0, np.abs(root), 1.0)
    with np.errstate(all="ignore"):
        double = (at(root + near) * slope < 0) | (at(root - near) * slope < 0)
    return np.where(double, 0.0, slope)


def _partials(
    formulation: Formulation, identifiers: tuple[str, ...], at: Mapping[str, Any]
) -> dict[str, Any]:
    """The partial derivatives of a result, in the units of its formulation;
    for the root of an implicit equation, -h_x / h_y."""
    if not identifiers:
        return {}
    if not formulation.implicit:
        return explicit_partials(formulation, identifiers, at)
    y = at[formulation.output.identifier]
    h_y, h_x = member_partials(formulation, identifiers, y, at)
    h_y = _unless_double(
        h_y, y, lambda near: member_partials(formulation, (), near, at)[0]
    )
    with np.errstate(all="ignore"):
        return {name: -value / h_y for name, value in h_x.items()}


def _members(formulation: Formulation) -> tuple[Any, ...]:
    if formulation.implicit:
        return formulation.equation_members
    return (formulation.sympy_expression,)


@lru_cache(maxsize=4096)
def _choices(expression: Any) -> tuple[Any, ...]:
    """Which piece each piecewise definition uses, each maximum its largest
    value, each absolute value its sign: numbers, 0 where it is not read."""
    found = []
    if isinstance(expression, sympy.Piecewise):
        found.append(
            sympy.Piecewise(
                *((sympy.Integer(k + 1), c) for k, (_, c) in enumerate(expression.args))
            )
        )
        for active, (piece, _) in enumerate(expression.args):
            found += [
                sympy.Piecewise(
                    *(
                        (choice if k == active else sympy.S.Zero, c)
                        for k, (_, c) in enumerate(expression.args)
                    )
                )
                for choice in _choices(piece)
            ]
        return tuple(found)
    if isinstance(expression, sympy.Max):
        found.append(
            sympy.Piecewise(
                *(
                    (
                        sympy.Integer(k + 1),
                        sympy.And(*(a >= b for b in expression.args if b is not a)),
                    )
                    for k, a in enumerate(expression.args)
                ),
                (sympy.S.Zero, True),
            )
        )
    if isinstance(expression, sympy.Abs):
        found.append(
            sympy.Piecewise(
                (sympy.S.One, expression.args[0] >= 0), (sympy.Integer(2), True)
            )
        )
    for argument in expression.args:
        found += _choices(argument)
    return tuple(dict.fromkeys(found))


def _pieces_used(formulation: Formulation, at: Mapping[str, Any]) -> tuple[Any, ...]:
    """The value of each choice, at the values taken and the result."""
    choices = [c for member in _members(formulation) for c in _choices(member)]
    if not choices:
        return ()
    output = formulation.output.identifier
    names = (output, *formulation.names)
    arguments = [at[output], *arguments_of(formulation, at)]
    shape = np.shape(at[output])
    with np.errstate(all="ignore"):
        return tuple(
            np.broadcast_to(
                np.nan_to_num(np.asarray(compile_numeric(c, names)(*arguments))), shape
            )
            for c in choices
        )


def _bent(
    formulation: Formulation, identifiers: tuple[str, ...], at: Mapping[str, Any]
) -> dict[str, Any]:
    """Where the derivative in each identifier has two values, a value lying
    on a junction where the slopes, or the results, of the two sides differ."""
    choices = [c for member in _members(formulation) for c in _choices(member)]
    read = {s.name for c in choices for s in c.free_symbols}
    output = formulation.output.identifier
    held = {c.identifier: c.value for c in formulation.coefficients}
    held |= {k.identifier: k.value for k in formulation.constants}
    found: dict[str, Any] = {}
    everywhere: Any = np.False_
    for name in (*identifiers, *((output,) if formulation.implicit else ())):
        if name not in read:
            continue
        value = np.asarray(at[name] if name in at else held[name], dtype=float)
        step = _BESIDE * np.where(value == 0, 1e-300, np.spacing(np.abs(value)))
        sides: list[tuple[Formulation, Mapping[str, Any]]] = []
        for moved in (value - step, value + step):
            if name in at:
                sides.append((formulation, {**at, name: moved}))
            else:
                sides.append((_with(formulation, name, float(moved)), at))
        below, above = (_pieces_used(f, where) for f, where in sides)
        differ: Any = np.False_
        for one, other in zip(below, above, strict=True):
            differ = differ | (one != other)
        if not np.any(differ):
            continue
        asked = identifiers if name == output else (name,)
        bent: Any = np.False_
        slopes = [_partials(f, asked, where) for f, where in sides]
        for one in asked:
            bent = bent | ~np.isclose(
                slopes[0][one], slopes[1][one], rtol=_SAME_SLOPE, atol=0
            )
        values, sizes = zip(*(_side(f, where) for f, where in sides), strict=True)
        with np.errstate(all="ignore"):
            size = np.maximum(*sizes)
            bent = bent | ~(np.abs(values[0] - values[1]) <= _SAME_VALUE * size)
        if name == output:
            everywhere = differ & bent
        else:
            found[name] = differ & bent
    if np.any(everywhere):
        found = {n: found.get(n, np.False_) | everywhere for n in identifiers}
    return found


def _with(formulation: Formulation, identifier: str, value: float) -> Formulation:
    from dataclasses import replace

    def moved(items: tuple[Any, ...]) -> tuple[Any, ...]:
        return tuple(
            replace(one, value=value) if one.identifier == identifier else one
            for one in items
        )

    return replace(
        formulation,
        coefficients=moved(formulation.coefficients),
        constants=moved(formulation.constants),
    )


def _side(formulation: Formulation, at: Mapping[str, Any]) -> tuple[Any, Any]:
    """The result of an explicit formulation, the residual of an implicit
    one, on a side of a junction, and the size of its terms."""
    arguments = arguments_of(formulation, at)
    with np.errstate(all="ignore"):
        if not formulation.implicit:
            value = np.asarray(formulation._function(*arguments), dtype=float)
            return value, np.abs(value)
        left, right = (
            np.asarray(member(at[formulation.output.identifier], *arguments))
            for member in formulation._members_functions
        )
        right = formulation._member_factor * right
        return left - right, np.maximum(np.abs(left), np.abs(right))
