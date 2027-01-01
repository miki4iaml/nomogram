# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The derivatives of one formulation, and of the conversions around it.

SymPy derives the expression of a formulation, exactly; each derivative is
compiled once. The solver of :mod:`nomogram.systems` and the chain of
:mod:`nomogram._flows` both build on these.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from functools import lru_cache
from typing import Any

import numpy as np
import sympy

from nomogram.expression import compile_numeric
from nomogram.model import (
    Formulation,
    ScaleConversion,
    Variable,
    _on_scale,
    _to_reference,
)
from nomogram.semantics import semantic_catalog
from nomogram.units import Q_


def arguments_of(formulation: Formulation, taken: Mapping[str, Any]) -> list[Any]:
    """The arguments of the numeric function of a formulation, in order."""
    arguments = [taken[v.identifier] for v in formulation.inputs]
    arguments += [c.value for c in formulation.coefficients]
    arguments += [k.value for k in formulation.constants]
    return arguments


def explicit_partials(
    formulation: Formulation, identifiers: tuple[str, ...], taken: Mapping[str, Any]
) -> dict[str, Any]:
    """The partial derivatives of an explicit formulation, in its units, in
    some of its inputs, coefficients and constants."""
    functions = _derivatives(
        formulation.sympy_expression, formulation.names, identifiers
    )
    arguments = arguments_of(formulation, taken)
    with np.errstate(all="ignore"):
        return {
            name: np.asarray(function(*arguments), dtype=float)
            * formulation.output_factor
            for name, function in zip(identifiers, functions, strict=True)
        }


def member_partials(
    formulation: Formulation,
    identifiers: tuple[str, ...],
    y: Any,
    taken: Mapping[str, Any],
) -> tuple[Any, dict[str, Any]]:
    """The derivatives of the residual h of an implicit formulation, left
    less right, at its output y: in that output, then in some of its inputs,
    coefficients and constants."""
    left, right = formulation.equation_members
    residual = left - formulation._member_factor * right
    output = formulation.output.identifier
    functions = _derivatives(
        residual, (output, *formulation.names), (output, *identifiers)
    )
    arguments = [y, *arguments_of(formulation, taken)]
    with np.errstate(all="ignore"):
        values = [np.asarray(f(*arguments), dtype=float) for f in functions]
    return values[0], dict(zip(identifiers, values[1:], strict=True))


@lru_cache(maxsize=1024)
def _derivatives(
    expression: Any, names: tuple[str, ...], identifiers: tuple[str, ...]
) -> tuple[Callable[..., Any], ...]:
    """The partial derivatives of an expression, compiled, one per identifier."""
    variants = _without_maxima(expression)
    found = []
    for identifier in identifiers:
        symbol = sympy.Symbol(identifier, real=True)
        pieces = [(_diff(one, symbol), condition) for one, condition in variants]
        derived = pieces[0][0] if len(pieces) == 1 else sympy.Piecewise(*pieces)
        found.append(compile_numeric(derived, names))
    return tuple(found)


def _diff(expression: Any, symbol: Any) -> Any:
    """The derivative, that of ``u ** v`` in its exponent being 0 where u is.

    SymPy writes it ``u ** v * log(u)``, 0 times an infinite number there.
    """
    powers = [p for p in expression.atoms(sympy.Pow) if symbol in p.exp.free_symbols]
    zero = {
        p: sympy.Piecewise((sympy.S.Zero, p.exp > 0), (p, True))
        for p in powers
        if p.base.is_zero
    }
    derived = sympy.diff(expression.xreplace(zero), symbol)
    logarithms = {sympy.log(p.base) for p in powers if p not in zero}
    return derived.xreplace(
        {
            one: sympy.Piecewise((sympy.S.Zero, sympy.Eq(one.args[0], 0)), (one, True))
            for one in logarithms - expression.atoms(sympy.log)
            if isinstance(one, sympy.log)
        }
    )


def _without_maxima(expression: Any) -> list[tuple[Any, Any]]:
    """An expression for each choice of its maxima, and where it holds.

    The derivative of ``max(0, u) ** n`` is that of 0 where u < 0, without
    a trace of u: derived as it is, it takes the logarithm of 0, or a power
    of a negative number.
    """
    maxima = expression.atoms(sympy.Max)
    if not maxima:
        return [(expression, sympy.true)]
    inner = min(maxima, key=lambda one: (one.count(sympy.Max), str(one)))
    found = []
    for k, chosen in enumerate(inner.args):
        # The last holds wherever the others do not.
        here = sympy.And(*(chosen >= a for a in inner.args if a is not chosen))
        if k == len(inner.args) - 1:
            here = sympy.true
        for one, condition in _without_maxima(expression.xreplace({inner: chosen})):
            found.append((one, sympy.And(here, condition)))
    return found


def _held_out(slope: Any, value: Any, read: Callable[[], Any]) -> Any:
    """``slope * value``, 0 where an inactive piece leaves the variable
    aside (``read`` tells where it is read): it has no effect on the
    Jacobian, whatever its own derivative. A slope of 0 of a variable read
    is no such sign: that of r**2 at r = 0, with r = sqrt(x), takes an
    infinite derivative."""
    with np.errstate(all="ignore"):
        product = np.asarray(slope * value)
        lost = (slope == 0) & np.isnan(product)
        if lost.any():
            used = np.asarray(read())
            if product.ndim > used.ndim > 0:
                used = used[:, None]
            product = np.where(lost & ~used, 0.0, product)
    return product


def _slope(function: Callable[[Any], Any], value: Any, converted: Any) -> Any:
    """The slope of a conversion: a central difference, one-sided where the
    other side leaves the bounds of the conversion."""
    step = 1e-6 * np.maximum(np.abs(value), 1.0)
    above, below = function(value + step), function(value - step)
    central = (above - below) / (2.0 * step)
    forward = (above - converted) / step
    backward = (converted - below) / step
    return np.where(
        np.isfinite(central), central, np.where(np.isfinite(forward), forward, backward)
    )


def _link(
    source: Variable, target: Variable, scale: ScaleConversion
) -> Callable[[Any], Any]:
    """From a value held in the unit of ``source``, on the reference scale,
    to the value ``target`` takes, in its unit and on its scale, with the
    slope of the conversion."""
    return taken_from(semantic_catalog().units[source.unit].pint, target, scale)


def taken_from(
    unit: str, target: Variable, scale: ScaleConversion
) -> Callable[[Any], Any]:
    """:func:`_link`, from a value in a unit given as pint writes it."""

    def convert_to(value: Any) -> Any:
        return _on_scale(target, Q_(value, unit), scale)[0]

    def on_scale(value: Any) -> Any:
        converted = convert_to(value)
        return converted, _slope(convert_to, value, converted)

    if scale != "convert" or target.scale is None or target.scale.is_reference:
        # A unit conversion is affine, except to or from a logarithmic unit
        # (dBZ), whose slope depends on the value.
        one, two, three = (convert_to(np.array(v)) for v in (1.0, 2.0, 3.0))
        slope = float(two - one)
        if not math.isclose(float(three - two), slope, rel_tol=1e-6):
            return on_scale

        def affine(value: Any) -> Any:
            converted = convert_to(value)
            return converted, np.full(np.shape(converted), slope)

        return affine

    return on_scale


def _back(output: Variable, scale: ScaleConversion) -> Callable[[Any], Any]:
    """From a result on the scale of a formulation to the reference scale,
    with the slope of the conversion."""
    if scale != "convert" or output.scale is None or output.scale.is_reference:
        return lambda value: (value, np.ones(np.shape(value)))

    def convert_back(value: Any) -> Any:
        return _to_reference(output, value, scale)[0]

    def to_reference(value: Any) -> Any:
        converted = convert_back(value)
        return converted, _slope(convert_back, value, converted)

    return to_reference
