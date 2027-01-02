# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Monotonicity of a formulation in one input, proven by interval arithmetic.

:func:`monotonicity` tells whether the output of a formulation varies in
one direction with one of its inputs over a box of input values the
caller chooses. The derivative is bounded with the interval arithmetic of
mpmath (``mpmath.iv``), whose bounds are rigorous, rounded outwards to
floats: on each sub-box where the bounds of the derivative do not reach
the other sign (a bound of 0 counts with its side), and those of the
function are finite and real (no pole), the sign is proven, in the wide
sense; where those of the derivative are not finite, only if every part of
the function is finite there, inside the box (a function bounded across a
pole of its argument, as atan(1/x) at 0, jumps). A part infinite at an end
of the box, as 1/T at 0 K in exp(a/T), takes the function to its limit
there; its value in floats at that end, which may not be that limit
(atan(1/x) at 0 of [-1, 0]), is not checked here, but by
:func:`~nomogram.inversion.invert`. The box is halved where the bounds are
too wide (geometrically where an interval spans decades), up to
:data:`BOX_BUDGET` sub-boxes. A point where the derivative has the
opposite sign refutes the claim. The monotonicity is strict for one input
when no branch is constant (an analytic function whose derivative, of one
sign, vanishes at isolated points only); for several inputs, or an
implicit equation, when the bounds of the derivative exclude zero on every
sub-box. The constant branches (plateaus) and the jumps forward at
junctions are listed.

The result is a property computed by nomogram, with its method and its
box: never a validity domain, which only a source or the physics states.
:func:`nomogram.inversion.invert` uses it to check that a formulation it
inverts numerically is monotonic over the interval searched.

A piecewise definition is split at the ends of its branches: each branch
is proven on its part of the box, and at each junction on the input the
value must not step back by more than :data:`JUNCTION_TOLERANCE` (the
rounding of its evaluation: a continuous junction evaluates equal only to
it); a larger step back refutes, and is measured, the largest over the
other inputs. An end of the box where a branch ends belongs to the branch
whose condition holds there: a junction too, on the input, and a face
whose branch is proven, on another input. For an implicit
equation h(y, x) = 0, the derivative of the output is -h_x / h_y,
bounded over the whole box of the unknown and the inputs, and h_y must
keep its sign there too, without which the root could pass from one
branch of the solutions to another: that box holds more than the
solutions, so a change of sign there does not refute, and the result is
then unproven; a piecewise implicit equation is not tried,
nor one that gives the root of a crossing, whose equation has several
roots: h_y takes both signs over the box.
"""

from __future__ import annotations

import heapq
import math
import sys
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import pairwise, product
from types import MappingProxyType
from typing import TYPE_CHECKING, Any, Literal

if TYPE_CHECKING:
    from nomogram.model import Formulation

__all__ = [
    "BOX_BUDGET",
    "JUNCTION_TOLERANCE",
    "Monotonicity",
    "Plateau",
    "monotonicity",
]

#: Sub-boxes examined before the proof is given up (unproven).
BOX_BUDGET = 2000

#: Relative step back allowed at a junction of a piecewise definition: the
#: rounding of its evaluation, by which a continuous junction differs.
JUNCTION_TOLERANCE = 1e-12

#: Relative width below which a sub-box is not halved again.
_RESOLUTION = 1e-9

#: Fraction of the width of a box searched, where it holds 0, below which the
#: magnitude of a sub-box no longer scales its width: the resolution near 0.
#: Smaller, another input starting at 0 is halved there over decades, each
#: sub-box halved again in the input examined (Weiss and Price 1980,
#: salinity from 0, ran out of sub-boxes at 1e-6).
_FLOOR = 1e-3

#: Relative precision of the largest step back at a junction over other inputs.
_PRECISION = 1e-3

#: How the proof is made, as :attr:`Monotonicity.method` says it.
_METHOD = "interval arithmetic (mpmath.iv) on the derivative"

#: What :func:`_search` says with a sign that a sub-box bounded by 0 shares:
#: the monotonicity is proven in the wide sense only.
_WIDE = "a bound of the derivative at 0"

Status = Literal["proven", "refuted", "unproven"]
Direction = Literal["increasing", "decreasing"]
Box = tuple[tuple[float, float], ...]
#: Coefficients and constants with their values, by symbol.
Constants = tuple[tuple[Any, float], ...]


@dataclass(frozen=True)
class Plateau:
    """A branch of a piecewise definition on which the output is constant.

    Attributes
    ----------
    low, high : float
        The interval of the input where the branch holds, within the box,
        in the input's unit.
    low_closed, high_closed : bool
        Whether the branch holds at each end, as its condition says, or
        another branch of the same expression, an end of the box included.
        Where neither does, another branch holds, whose value may be the
        same.
    value : (float, float)
        The constant value, in the unit of the output: its bounds over the
        intervals of the other inputs in ``over``, equal when it does not
        depend on them.
    over : mapping of str to (float, float)
        The intervals of the other inputs over which the branch holds, by
        identifier; empty for a formulation of one input.
    """

    low: float
    high: float
    low_closed: bool
    high_closed: bool
    value: tuple[float, float]
    over: Mapping[str, tuple[float, float]] = field(
        default_factory=lambda: MappingProxyType({})
    )


@dataclass(frozen=True)
class Monotonicity:
    """Whether a formulation's output varies in one direction with an input.

    Computed by nomogram over a box the caller chose: a mathematical
    property of the expression there, not a validity domain.

    Attributes
    ----------
    status : {"proven", "refuted", "unproven"}
        ``"proven"`` when the output is monotonic in the input over the
        whole box, in the wide sense (never decreasing, or never
        increasing), in one direction for every value of the other inputs;
        ``"refuted"`` when the derivative has both signs, or a junction of
        a piecewise definition steps back; ``"unproven"`` otherwise (bounds
        too wide within :data:`BOX_BUDGET` sub-boxes, a pole, a function
        the method cannot bound). An output constant over the whole box is
        proven, without a direction.
    direction : {"increasing", "decreasing"} or None
        The direction proven, or that of every branch when the only
        refutation is a step back at junctions; for a definition whose
        branches are all constant, that of its first jump; ``None``
        otherwise.
    strict : bool
        Whether the monotonicity proven is strict, for every value of the
        other inputs. For one input, no branch is constant: a branch that
        varies is an analytic function, whose derivative, proven of one
        sign, vanishes at isolated points only. For several inputs, or an
        implicit equation, whose derivative may vanish over a whole value
        of another input, the bounds of the derivative also exclude zero
        on every sub-box: ``False`` then says that strictness is not
        proven, not that the function is constant anywhere (p * t**3 over
        a t that holds 0). ``False`` too unless the status is
        ``"proven"``.
    input : str
        The input in which monotonicity is examined.
    over : mapping of str to (float, float)
        The box, by identifier, in the units of the formulation; for an
        implicit equation it includes the interval of the unknown.
    method : str
        How the proof was made, and why it failed when it did.
    at : mapping of str to float
        Where a counterexample was found when refuted, by identifier.
    steps : mapping of float to float
        The junctions of a piecewise definition on the input where the
        value steps back against the direction of its branches by more
        than :data:`JUNCTION_TOLERANCE`: the largest step, relative to the
        value, by the input's value at the junction. The published
        coefficients of a standard atmosphere join its branches so, to
        about 1e-5. For a numerical inverse whose source is not proven
        monotonic, those found by comparing the values either side of
        each junction, with an infinite width.
    widths : mapping of float to float
        For each junction of ``steps``, the width of the interval of the
        input within which a value of the step is reached twice: the step
        divided by the smaller slope of the two branches there, in the
        input's unit, infinite where a branch may be flat. ITU-R P.835
        steps back by 8.9e-6 of its pressure at 11 km and 1.6e-5 at 71 km,
        for a nearly equal relative slope: 5.6 and 10.3 cm of altitude.
    plateaus : tuple of Plateau
        The branches on which the output is constant, by interval of the
        other inputs, then in the order of the input; adjacent ones joined
        where their values agree within :data:`JUNCTION_TOLERANCE`. Listed
        as soon as the branches are known, even when the proof does not
        conclude.
    jumps : mapping of float to float
        The junctions on the input where the value jumps forward, in the
        direction of the branches, by more than :data:`JUNCTION_TOLERANCE`
        of the value: the largest jump, in the unit of the output, by the
        input's value at the junction. Listed even when the proof does not
        conclude, in the direction of the branches proven; none where no
        direction is known.
    """

    status: Status
    direction: Direction | None
    input: str
    over: Mapping[str, tuple[float, float]]
    method: str
    at: Mapping[str, float] = field(default_factory=lambda: MappingProxyType({}))
    steps: Mapping[float, float] = field(default_factory=lambda: MappingProxyType({}))
    widths: Mapping[float, float] = field(default_factory=lambda: MappingProxyType({}))
    strict: bool = False
    plateaus: tuple[Plateau, ...] = ()
    jumps: Mapping[float, float] = field(default_factory=lambda: MappingProxyType({}))


def monotonicity(
    formulation: Formulation,
    input: str,
    over: Mapping[str, tuple[float, float]] | tuple[float, float],
    *,
    budget: int = BOX_BUDGET,
) -> Monotonicity:
    """Prove or refute that a formulation is monotonic in one input over a box.

    The function examined is the formulation's expression with its
    coefficients and constants, in its own units and scales, as
    :meth:`~nomogram.model.Formulation.evaluate` computes it before any
    conversion.

    Parameters
    ----------
    formulation : Formulation
        The formulation, explicit or implicit.
    input : str
        Identifier of the input.
    over : mapping of str to (float, float), or (float, float)
        The box: a finite interval for every input, in its unit; a pair
        alone for a formulation of one input. For an implicit equation,
        the interval of the output may be given too; it defaults to where
        the root is sought, within its relative bounds over the box of
        their inputs, which must then be finite (a low end of 0, where an
        expression such as exp(a0/T) is not defined, becomes the smallest
        positive normal float).
    budget : int, optional
        Sub-boxes examined before giving up, for each branch.

    Returns
    -------
    Monotonicity
        The verdict, with its box and method.

    Raises
    ------
    ValueError
        If ``input`` is not an input of the formulation, an interval is
        missing, not finite or empty, or ``budget`` is not positive.
    """
    identifiers = [v.identifier for v in formulation.inputs]
    if input not in identifiers:
        msg = f"{formulation.key} has no input {input!r}"
        raise ValueError(msg)
    if budget < 1:
        msg = "budget must be positive"
        raise ValueError(msg)
    if not isinstance(over, Mapping):
        if len(identifiers) != 1:
            msg = f"{formulation.key} has several inputs: give an interval for each"
            raise ValueError(msg)
        over = {input: over}
    names = list(identifiers)
    output = formulation.output.identifier
    if formulation.implicit:
        names.insert(0, output)
        if output not in over:
            over = {**over, output: _unknown_interval(formulation, over)}
    unknown = sorted(set(over) - set(names))
    if unknown:
        msg = f"{formulation.key} has no variable {', '.join(unknown)}"
        raise ValueError(msg)
    box = []
    for name in names:
        if name not in over:
            msg = f"{formulation.key}: give an interval for {name}"
            raise ValueError(msg)
        low, high = (float(v) for v in over[name])
        if not (math.isfinite(low) and math.isfinite(high) and low < high):
            msg = f"{formulation.key}: the interval of {name} must be finite and not empty"
            if name == output:
                msg += " (give the interval of the unknown in over)"
            raise ValueError(msg)
        box.append((low, high))
    found = _prove(formulation, tuple(names), input, tuple(box), budget)
    sign = found.sign
    return Monotonicity(
        status=found.status,
        direction=None if not sign else "increasing" if sign > 0 else "decreasing",
        input=input,
        over=MappingProxyType(dict(zip(names, box, strict=True))),
        method=found.method,
        at=MappingProxyType(
            dict(zip(names, found.at, strict=True)) if found.at else {}
        ),
        steps=MappingProxyType(found.steps),
        widths=MappingProxyType(found.widths),
        strict=found.strict,
        plateaus=found.plateaus,
        jumps=MappingProxyType(found.jumps),
    )


@dataclass
class _Found:
    """What :func:`_prove` finds: the status, the sign of the branches, the
    method, a counterexample, the steps back at junctions with their widths
    on the input, the plateaus, the jumps forward, and whether strictly."""

    status: Status
    sign: int = 0
    method: str = _METHOD
    at: tuple[float, ...] | None = None
    steps: dict[float, float] = field(default_factory=dict)
    widths: dict[float, float] = field(default_factory=dict)
    plateaus: tuple[Plateau, ...] = ()
    jumps: dict[float, float] = field(default_factory=dict)
    strict: bool = False


def _unproven(
    reason: str,
    plateaus: tuple[Plateau, ...] = (),
    jumps: dict[float, float] | None = None,
) -> _Found:
    """An unproven verdict, with why."""
    return _Found(
        "unproven",
        method=f"{_METHOD}: {reason}",
        plateaus=plateaus,
        jumps=jumps or {},
    )


def _prove(
    formulation: Formulation,
    names: tuple[str, ...],
    input: str,
    box: Box,
    budget: int,
) -> _Found:
    """The verdict over the box, as :class:`_Found` holds it."""
    import sympy

    from nomogram.expression import ExpressionError, _pieces

    pairs = [(c.identifier, c.value) for c in formulation.coefficients]
    pairs += [(k.identifier, k.value) for k in formulation.constants]
    values = {sympy.Symbol(name, real=True): value for name, value in pairs}
    # Values bound to the coefficients as points, never substituted: SymPy
    # would distribute them (2 (T - T_ice) / 23 becoming 0.087 T - 21.75),
    # and a slope nil at the end of a branch would no longer be.
    constants = tuple(sorted(values.items(), key=lambda pair: pair[0].name))
    symbols = tuple(sympy.Symbol(name, real=True) for name in names)
    variable = symbols[names.index(input)]
    if formulation.implicit:
        left, right = formulation.equation_members
        residual = _numeric_exponents(left - formulation._member_factor * right, values)
        if residual.has(sympy.Piecewise):
            return _unproven("a piecewise implicit equation is not tried")
        if formulation.root_crossing is not None:
            return _unproven(
                "an equation with several roots, of which it gives that of a "
                "crossing, is not tried"
            )
        sign, _, reason = _sign_of(
            residual, symbols, variable, symbols[0], box, budget, constants
        )
        if sign == 1 or sign == -1:
            # The sign of -h_x / h_y alone does not hold the root to one
            # branch: the root of cos(y - x) = 0.5 may leave the interval of
            # the unknown by one end while another enters by the other. With
            # h_y of one sign too, and h continuous, there is one root at most
            # (or a stretch of them where h_y is nil), and h at each end of
            # that interval is monotonic in x: a root that leaves by an end
            # does not come back by the other.
            slope, _, why = _sign_of(
                residual,
                symbols,
                symbols[0],
                None,
                box,
                budget,
                constants,
                continuous=True,
            )
            if slope != 1 and slope != -1:
                return _unproven(
                    "h_y takes both signs, the root may pass from one branch to another"
                    if slope == 0
                    else f"the sign of h_y, {why}"
                )
            method = f"{_METHOD} (-h_x / h_y and h_y, over the unknown too)"
            # -h_x / h_y may vanish over the whole curve of the solutions
            # for a value of another input: strict only where its bounds
            # exclude zero everywhere.
            return _Found("proven", sign, method, strict=reason != _WIDE)
        # Over the unknown, the box holds more than the solutions: no refutation.
        return _unproven(
            reason or "a change of sign over a box wider than the solutions"
        )
    expression = _numeric_exponents(
        formulation.sympy_expression * formulation.output_factor, values
    )
    nodes = sorted(
        {
            n
            for n in sympy.preorder_traversal(expression)
            if isinstance(n, sympy.Piecewise)
        },
        key=sympy.default_sort_key,
    )
    try:
        pieces = [_pieces(node, names) for node in nodes]
    except ExpressionError:
        return _unproven("a piecewise condition it cannot split")

    def branch_of(cell: Box) -> Any:
        """The expression over a cell, each piecewise definition replaced by
        its branch there, outer definition first: one nested in a branch
        that does not hold needs none. None where a definition left has no
        branch that holds."""
        chosen: dict[Any, Any] = {}
        for node, branches in zip(nodes, pieces, strict=True):
            one = _branches([node], [branches], symbols, cell, values)
            if one is not None:
                chosen.update(one)
        branch = expression
        # A definition nested in a branch is replaced once its parent is.
        for _ in range(len(nodes)):
            branch = branch.xreplace(chosen)
        return None if branch.has(sympy.Piecewise) else branch

    # The ends of the branches by variable: inside the box, where the branch
    # changes; at an end of the box, where the end may belong to a branch
    # other than that of the cell next to it.
    cuts: dict[Any, set[float]] = {s: set() for s in symbols}
    edges: dict[Any, set[float]] = {s: set() for s in symbols}
    for branches in pieces:
        for piece in branches:
            k = symbols.index(piece.variable)
            for end in (piece.low, piece.high):
                end = float(end.xreplace(values))
                if box[k][0] < end < box[k][1]:
                    cuts[piece.variable].add(end)
                elif end in box[k]:
                    edges[piece.variable].add(end)
    spans: list[list[tuple[float, float]]] = []
    for j, s in enumerate(symbols):
        low, high = box[j]
        here = list(pairwise([low, *sorted(cuts[s]), high]))
        # An end of the box that ends a branch: a cell of its own, a point.
        spans.append(
            [(low, low)] * (low in edges[s])
            + here
            + [(high, high)] * (high in edges[s])
        )
    smooth: dict[Box, Any] = {}
    for cell in product(*spans):
        branch = branch_of(cell)
        if branch is None:
            if any(lo == hi for lo, hi in cell):
                # An end of the box where no branch holds: no value there.
                continue
            return _unproven("no branch holds in part of the box")
        smooth[cell] = branch
    k = symbols.index(variable)
    numbers = dict(constants)
    varying: list[Box] = []
    flat: list[Box] = []
    for cell, branch in smooth.items():
        if cell[k][0] == cell[k][1]:
            # A point of the input: only its step to the next cell counts.
            continue
        inner = _inner(cell, spans)
        if inner != cell and smooth.get(inner) == branch:
            # A face at an end of the box, of the branch of the cell inside.
            continue
        # Flat or not with the values of the coefficients: a slope written
        # with a coefficient of 0 is nil.
        slope = _derivative(branch.xreplace(numbers), variable, None)
        (flat if slope == 0 else varying).append(cell)
    try:
        plateaus = _plateaus(flat, smooth, branch_of, symbols, names, k, constants)
    except ValueError as error:
        return _unproven(str(error))
    junctions = _junctions(spans[k], smooth, branch_of, k)
    signs: dict[int, tuple[float, ...]] = {}
    reasons = []
    wide = False
    for cell in varying:
        sign, at, reason = _sign_of(
            smooth[cell],
            symbols,
            variable,
            None,
            cell,
            budget,
            constants,
            # atan(sin(x) / cos(x)) has a slope of 1 and a jump at pi / 2.
            continuous=True,
        )
        if sign == 0:
            method = f"{_METHOD}: the derivative changes sign"
            return _Found("refuted", 0, method, at, plateaus=plateaus)
        if sign is None:
            reasons.append(reason)
            continue
        wide = wide or reason == _WIDE
        signs.setdefault(sign, _middle(cell))
        if len(signs) == 2:
            method = f"{_METHOD}: the derivative changes sign between branches"
            return _Found("refuted", 0, method, signs[-sign], plateaus=plateaus)
    if reasons:
        # The jumps forward in the direction of the branches proven, if any.
        jumps: dict[float, float] = {}
        for sign in signs:
            for cell, before, after, cut in junctions:
                jump = _jump(
                    before, after, cell, k, cut, sign, symbols, budget, constants
                )
                if jump is not None and jump > jumps.get(cut, 0.0):
                    jumps[cut] = jump
        return _unproven(reasons[0], plateaus, jumps)
    if signs:
        (sign,) = signs
    else:
        # Every branch constant: the direction of the first junction that moves.
        moves = _first_move(junctions, k, symbols, budget, constants)
        if moves is None:
            return _unproven("the junctions cannot be bounded", plateaus)
        if moves == 0:
            method = f"{_METHOD}: the value is constant over the box"
            if junctions:
                method += ", its junctions within JUNCTION_TOLERANCE"
            return _Found("proven", 0, method, plateaus=plateaus)
        sign = moves
    steps: dict[float, float] = {}
    widths: dict[float, float] = {}
    jumps = {}
    first: tuple[float, ...] | None = None
    for cell, before, after, cut in junctions:
        found = _junction(before, after, cell, k, cut, sign, symbols, budget, constants)
        jump = _jump(before, after, cell, k, cut, sign, symbols, budget, constants)
        if found is None or jump is None:
            reason = f"the junction {input} = {cut!r} cannot be bounded"
            return _unproven(reason, plateaus)
        step, at, width = found
        if step > steps.get(cut, 0.0):
            steps[cut], widths[cut] = step, width
            first = first or at
        if jump > jumps.get(cut, 0.0):
            jumps[cut] = jump
    if steps:
        method = (
            f"{_METHOD}: every branch is proven "
            f"{'increasing' if sign > 0 else 'decreasing'}, but the value steps "
            f"back at {len(steps)} junction(s)"
        )
        return _Found("refuted", sign, method, first, steps, widths, plateaus, jumps)
    # For one input, a branch that varies is analytic: its derivative,
    # proven of one sign, vanishes at isolated points only. Not so through
    # max, constant wherever a constant is the largest.
    analytic = len(symbols) == 1 and not expression.has(sympy.Max)
    strict = not plateaus and (analytic or not wide)
    return _Found(
        "proven", sign, _METHOD, plateaus=plateaus, jumps=jumps, strict=strict
    )


def _junctions(
    spans: list[tuple[float, float]],
    smooth: Mapping[Box, Any],
    branch_of: Callable[[Box], Any],
    k: int,
) -> list[tuple[Box, Any, Any, float]]:
    """The junctions on the input: for each cell, its branch and that of the
    next cell, with the input's value there. A branch that holds only at
    the junction itself (1 <= t <= 1) stands between them, from each side."""
    junctions = []
    for before_span, after_span in pairwise(spans):
        cut = before_span[1]
        inside = before_span[0] < cut < after_span[1]
        for cell, before in smooth.items():
            if cell[k] != before_span:
                continue
            after = smooth.get((*cell[:k], after_span, *cell[k + 1 :]))
            if after is None:
                continue
            at = branch_of((*cell[:k], (cut, cut), *cell[k + 1 :])) if inside else None
            if at is not None and at != before and at != after:
                junctions += [(cell, before, at, cut), (cell, at, after, cut)]
            elif after != before:
                junctions.append((cell, before, after, cut))
    return junctions


def _numeric_exponents(expression: Any, values: Mapping[Any, float]) -> Any:
    """The expression with its coefficients replaced by their values in the
    exponents only: mpmath bounds a power to a number tightly (0 ** 2.5 is
    0), not a power to an interval, which it takes as exp(b ln x)."""
    import sympy

    names = set(values)
    return expression.replace(
        lambda e: e.is_Pow and bool(e.exp.free_symbols & names),
        lambda e: sympy.Pow(e.base, e.exp.xreplace(values)),
    )


def _plateaus(
    flat: list[Box],
    smooth: Mapping[Box, Any],
    branch_of: Callable[[Box], Any],
    symbols: tuple[Any, ...],
    names: tuple[str, ...],
    k: int,
    constants: Constants,
) -> tuple[Plateau, ...]:
    """The plateaus of the cells whose branch is constant in the input, by
    cell of the other inputs, then in the order of the input. Adjacent cells
    are joined where their branch is the same, or, for one input, where
    their values agree within :data:`JUNCTION_TOLERANCE`; never two
    branches of several inputs whose bounds alone agree.

    Raises
    ------
    ValueError
        If the value of a constant branch is not a finite real number.
    """
    import sympy

    numbers = dict(constants)
    found = []
    for cell in flat:
        branch = smooth[cell]
        ends = []
        for end in cell[k]:
            # Closed where the branch holds at the end itself.
            ends.append(branch_of((*cell[:k], (end, end), *cell[k + 1 :])) == branch)
        # The value at a point of the cell: the input may remain in a branch
        # constant in it ((t + 1)**2 - t**2 - 2 t), and widen the bounds.
        here = branch.xreplace({symbols[k]: sympy.Float(_centre(*cell[k]))})
        if here.free_symbols - set(numbers):
            function = _interval_function(symbols, (here, here), constants)
            value = _enclosure(function, cell)
        else:
            try:
                exact = float(here.xreplace(numbers))
            except (TypeError, ValueError, ArithmeticError):
                exact = math.nan
            if not math.isfinite(exact):
                msg = "a constant branch whose value is not a finite real number"
                raise ValueError(msg)
            value = (exact, exact)
        others = {names[j]: cell[j] for j in range(len(names)) if j != k}
        low, high = cell[k]
        plateau = Plateau(low, high, ends[0], ends[1], value, MappingProxyType(others))
        found.append((plateau, branch))
    found.sort(key=lambda pair: (sorted(pair[0].over.items()), pair[0].low))
    joined: list[tuple[Plateau, Any]] = []
    for plateau, branch in found:
        if joined and _joins(joined[-1], (plateau, branch)):
            last = joined[-1][0]
            merged = Plateau(
                last.low,
                plateau.high,
                last.low_closed,
                plateau.high_closed,
                last.value,
                last.over,
            )
            joined[-1] = (merged, joined[-1][1])
        else:
            joined.append((plateau, branch))
    return tuple(plateau for plateau, _ in joined)


def _joins(first: tuple[Plateau, Any], second: tuple[Plateau, Any]) -> bool:
    """Whether two plateaus, each with its branch, make one: adjacent, the
    junction held by one of them, and the same branch, or, for one input,
    values that agree within :data:`JUNCTION_TOLERANCE`."""
    (a, before), (b, after) = first, second
    if a.over != b.over or a.high != b.low or not (a.high_closed or b.low_closed):
        return False
    if before == after:
        return True
    if b.over:
        return False
    size = max(abs(a.value[0]), abs(b.value[0]))
    return abs(a.value[0] - b.value[0]) <= JUNCTION_TOLERANCE * size


def _first_move(
    junctions: list[tuple[Box, Any, Any, float]],
    k: int,
    symbols: tuple[Any, ...],
    budget: int,
    constants: Constants,
) -> int | None:
    """The sign of the first junction whose value moves, by more than
    :data:`JUNCTION_TOLERANCE`, over every value of the other inputs; 0 when
    none moves, None when that cannot be bounded."""
    for cell, before, after, cut in junctions:
        for sign in (1, -1):
            found = _jump(before, after, cell, k, cut, sign, symbols, budget, constants)
            if found is None:
                return None
            if found > 0:
                return sign
    return 0


def _jump(
    before: Any,
    after: Any,
    cell: Box,
    k: int,
    cut: float,
    sign: int,
    symbols: tuple[Any, ...],
    budget: int,
    constants: Constants = (),
) -> float | None:
    """The largest jump forward, in the direction ``sign``, from a branch to
    the next at a junction on the input, over the other inputs of the cell,
    in the unit of the output; 0 within :data:`JUNCTION_TOLERANCE` of the
    value; None when it cannot be bounded."""
    import sympy

    point = {symbols[k]: sympy.Float(cut)}
    step = (sign * (after - before)).xreplace(point)
    size = abs(before.xreplace(point))
    if _without_value(step, size):
        return None
    others = tuple(c for j, c in enumerate(cell) if j != k)
    rest = tuple(s for j, s in enumerate(symbols) if j != k)
    if not others:
        numbers = dict(constants)
        try:
            moved = float(step.xreplace(numbers))
            limit = JUNCTION_TOLERANCE * float(size.xreplace(numbers))
        except TypeError:
            return None
        if not math.isfinite(moved):
            return None
        return moved if moved > limit else 0.0
    largest = _largest(
        _interval_function(rest, (size, step - JUNCTION_TOLERANCE * size), constants),
        others,
        budget,
    )
    if largest is None:
        return None
    excess, here = largest
    if not excess > 0:
        return 0.0
    exact = tuple((v, v) for v in here)
    return _enclosure(_interval_function(rest, (size, step), constants), exact)[1]


def _centre(low: float, high: float) -> float:
    """The middle of an interval, also where its ends add up beyond the
    largest float."""
    middle = (low + high) / 2
    return middle if math.isfinite(middle) else low / 2 + high / 2


def _middle(cell: Box) -> tuple[float, ...]:
    """The centre of a box."""
    return tuple(_centre(low, high) for low, high in cell)


def _branches(
    nodes: list[Any],
    pieces: list[Any],
    symbols: tuple[Any, ...],
    cell: Box,
    values: Mapping[Any, float],
) -> dict[Any, Any] | None:
    """Each piecewise definition replaced by its branch over a cell, or None:
    the branch holding its centre, or, on a variable where the cell is a
    point, the branch whose condition holds at that point."""
    chosen = {}
    for node, branches in zip(nodes, pieces, strict=True):
        for piece in branches:
            start, end = cell[symbols.index(piece.variable)]
            low = float(piece.low.xreplace(values))
            high = float(piece.high.xreplace(values))
            if start == end:
                holds = (low < start or (piece.low_closed and low == start)) and (
                    start < high or (piece.high_closed and start == high)
                )
            else:
                holds = low < _centre(start, end) < high
            if holds:
                chosen[node] = piece.expression
                break
        else:
            return None
    return chosen


def _inner(cell: Box, spans: list[list[tuple[float, float]]]) -> Box:
    """The cell next to a cell, inside the box, on each variable where the
    cell is a point at an end of the box."""
    inner = []
    for j, span in enumerate(cell):
        if span[0] == span[1]:
            span = spans[j][1] if span == spans[j][0] else spans[j][-2]
        inner.append(span)
    return tuple(inner)


def _without_value(*expressions: Any) -> bool:
    """Whether an expression at a junction has no value to bound: a range
    of values, as atan(1/x) at 0 for SymPy, an infinity of no sign or an
    undefined value."""
    import sympy

    return any(e.has(sympy.AccumBounds, sympy.zoo, sympy.nan) for e in expressions)


def _junction(
    before: Any,
    after: Any,
    cell: Box,
    k: int,
    cut: float,
    sign: int,
    symbols: tuple[Any, ...],
    budget: int,
    constants: Constants = (),
) -> tuple[float, tuple[float, ...], float] | None:
    """The largest relative step back from a branch to the next at a
    junction on the input, over the other inputs of the cell, 0 for none,
    with where it is and its width on the input; None when it cannot be
    bounded.

    A step back within :data:`JUNCTION_TOLERANCE` of the value counts as
    none: a continuous junction evaluates equal only to the rounding.
    """
    import sympy

    point = {symbols[k]: sympy.Float(cut)}
    # Positive where the value goes the way of the branches.
    step = (sign * (after - before)).xreplace(point)
    size = abs(before.xreplace(point))
    if _without_value(step, size):
        return None
    if step.xreplace(dict(constants)) == 0:
        return 0.0, (), 0.0
    margin = step + JUNCTION_TOLERANCE * size
    others = tuple(c for j, c in enumerate(cell) if j != k)
    rest = tuple(s for j, s in enumerate(symbols) if j != k)
    if others:
        found, _, _ = _search(
            _interval_function(rest, (size, margin), constants), others, budget
        )
        if found == 1:
            return 0.0, (), 0.0
        if found is None or size.xreplace(dict(constants)) == 0:
            # No bound, or a step back from 0, which has no relative size.
            return None
        largest = _largest(
            _interval_function(rest, (size, -step / size), constants), others, budget
        )
        if largest is None:
            return None
        relative, here = largest
    else:
        # One input: the step at the point itself, with tight bounds.
        high = _enclosure(_interval_function(rest, (size, margin), constants), ())[1]
        if not math.isfinite(high):
            return None
        if not high < 0:
            return 0.0, (), 0.0
        here = ()
        scale = _enclosure(_interval_function(rest, (size, size), constants), ())[1]
        low = _enclosure(_interval_function(rest, (size, step), constants), ())[0]
        relative = -low / scale if scale > 0 else math.inf
    where = (*here[:k], cut, *here[k:])
    # The step itself where it is largest, for its width on the input.
    exact = tuple((v, v) for v in here)
    low = _enclosure(_interval_function(rest, (size, step), constants), exact)[0]
    slope = _slope((before, after), symbols, k, where, constants)
    return relative, where, -low / slope if slope > 0 else math.inf


def _slope(
    sides: tuple[Any, Any],
    symbols: tuple[Any, ...],
    k: int,
    point: tuple[float, ...],
    constants: Constants = (),
) -> float:
    """The smaller lower bound of the slopes of two branches at a point, in
    absolute value; 0 where one may be flat, or cannot be bounded."""
    exact = tuple((v, v) for v in point)
    smallest = math.inf
    for side in sides:
        derivative = _derivative(side, symbols[k], None)
        if derivative is None:
            return 0.0
        function = _interval_function(symbols, (side, derivative), constants)
        low, high = _enclosure(function, exact)
        smallest = min(smallest, low if low > 0 else -high if high < 0 else 0.0)
    return smallest


def _sign_of(
    expression: Any,
    symbols: tuple[Any, ...],
    variable: Any,
    unknown: Any,
    box: Box,
    budget: int,
    constants: Constants = (),
    *,
    continuous: bool = False,
) -> tuple[int | None, tuple[float, ...] | None, str]:
    """The sign of the derivative over the box: +1, -1, 0 (both, at a point),
    None; only where the expression is ``continuous`` too, if asked.

    With ``unknown``, ``expression`` is the residual h of an implicit
    equation in that unknown, and the derivative of the solution is
    -h_x / h_y.
    """
    derivative = _derivative(expression, variable, unknown)
    if derivative is None:
        return None, None, "a function it cannot differentiate"
    if derivative == 0:
        return None, None, "a derivative identically zero"
    try:
        function = _interval_function(symbols, (expression, derivative), constants)
    except (TypeError, ValueError, NameError, SyntaxError):
        return None, None, "a function it cannot bound"
    return _search(
        function,
        box,
        budget,
        _parts_function(symbols, expression, constants),
        continuous=continuous,
    )


@lru_cache(maxsize=512)
def _parts_function(
    symbols: tuple[Any, ...], expression: Any, constants: Constants = ()
) -> Callable[..., Any] | None:
    """Every part of the expression, the expression included, as one
    function of intervals; None where they cannot be bounded.

    Each function of the expression syntax is continuous where its argument
    is finite and real: the function is continuous over a box where every
    part is finite there, which a bounded call can hide otherwise (atan(1/x)
    jumps at 0, its value bounded).
    """
    import sympy

    parts = tuple(
        sorted(
            {
                part
                for part in sympy.preorder_traversal(expression)
                if isinstance(part, sympy.Expr) and not part.is_Atom
            },
            key=sympy.default_sort_key,
        )
    )
    try:
        return _interval_function(symbols, parts, constants)
    except (TypeError, ValueError, NameError, SyntaxError):
        return None


def _continuous(parts: Callable[..., Any] | None, box: Box, outer: Box) -> bool:
    """Whether every part of the function is finite and real over the box,
    each end it shares with the ``outer`` box moved one float inside: the
    function is then continuous inside the outer box (a part infinite at
    an end of it, as 1/T at 0 K in exp(a/T), only bounds the function
    there by its limit)."""
    import mpmath
    from mpmath import iv

    if parts is None:
        return False
    inner = []
    for (low, high), (first, last) in zip(box, outer, strict=True):
        if low == first and low < high:
            low = math.nextafter(low, math.inf)
        if high == last and low < high:
            high = math.nextafter(high, -math.inf)
        inner.append((low, high))
    try:
        values = parts(*[iv.mpf([low, high]) for low, high in inner])
        for value in values:
            real = _real(value)
            if real is None or not all(
                mpmath.isfinite(mpmath.mp.make_mpf(end)) for end in real._mpi_
            ):
                return False
    except (ValueError, ZeroDivisionError, OverflowError, TypeError, ArithmeticError):
        return False
    return True


@lru_cache(maxsize=512)
def _derivative(expression: Any, variable: Any, unknown: Any) -> Any:
    """The derivative in ``variable``, -h_x / h_y with an ``unknown``, or None."""
    import sympy
    from sympy.core.function import AppliedUndef

    try:
        derivative = sympy.diff(expression, variable)
        if unknown is not None:
            derivative = -derivative / sympy.diff(expression, unknown)
    except (TypeError, ValueError, NotImplementedError):
        return None
    if derivative.has(sympy.Derivative) or derivative.atoms(AppliedUndef):
        return None
    return derivative


#: Name of the step function in the code computed on intervals.
_STEP = "_step"


@lru_cache(maxsize=512)
def _interval_function(
    symbols: tuple[Any, ...], expressions: tuple[Any, ...], constants: Constants = ()
) -> Callable[..., Any]:
    """The expressions as one function of intervals of ``symbols``,
    returning a list, each symbol of ``constants`` bound to its value as a
    point interval.

    The first expression is the function, whose bounds must be finite; the
    last is the one whose sign is sought.
    """
    import sympy
    from mpmath import iv

    arguments = (*symbols, *(symbol for symbol, _ in constants))
    # Arguments renamed as nomogram.expression does, so that no identifier
    # (e, pi) can shadow a name of the generated code.
    renamed = [sympy.Symbol(f"_v_{s.name}", **s.assumptions0) for s in arguments]
    body = [e.xreplace(dict(zip(arguments, renamed, strict=True))) for e in expressions]
    # The derivative of max() is a step, which SymPy writes as a comparison:
    # an interval that holds 0 would answer neither yes nor no.
    step = sympy.Function(_STEP)
    body = [
        e.replace(lambda n: isinstance(n, sympy.Heaviside), lambda n: step(n.args[0]))
        for e in body
    ]
    function = sympy.lambdify(renamed, body, modules=[_interval_namespace(), "mpmath"])
    if not constants:
        return function  # type: ignore[no-any-return]
    points = [iv.mpf([value, value]) for _, value in constants]
    return lambda *intervals: function(*intervals, *points)


@lru_cache(maxsize=1)
def _interval_namespace() -> dict[str, Any]:
    """The functions of the expression syntax, on intervals."""
    import mpmath
    from mpmath import iv

    # A context of nomogram's own, never changed once made: mpmath.workprec
    # would change the precision of mpmath's global context for every
    # thread at once.
    precise = mpmath.MPContext()
    precise.prec = 80

    def increasing(function: Callable[[Any], Any]) -> Callable[[Any], Any]:
        """An increasing function on intervals, its ends rounded outwards
        (as :func:`_outward` rounds them)."""

        def bounded(value: Any) -> Any:
            value = iv.mpf(value)
            if isinstance(value, iv.mpc):
                msg = "a complex argument"
                raise TypeError(msg)
            start, end = _outward(value)
            low = function(precise.mpf(start))
            high = function(precise.mpf(end))
            # 2**-50 is eight units in the last place of a double.
            return iv.mpf(
                [
                    _float(low - abs(low) * 2**-50, -1),
                    _float(high + abs(high) * 2**-50, 1),
                ]
            )

        return bounded

    def ends(value: Any) -> tuple[float, float]:
        value = iv.mpf(value)
        if isinstance(value, iv.mpc):
            msg = "a complex argument"
            raise TypeError(msg)
        low, high = _outward(value)
        return low, high

    def largest(*values: Any) -> Any:
        """The largest of several intervals: that of their ends."""
        lows, highs = zip(*map(ends, values), strict=True)
        if any(math.isnan(end) for end in (*lows, *highs)):
            msg = "an undetermined argument"
            raise ValueError(msg)
        return iv.mpf([max(lows), max(highs)])

    def step(value: Any) -> Any:
        """0 below 0, 1 above it, and all between where the interval holds 0."""
        low, high = ends(value)
        return iv.mpf([1.0 if low > 0 else 0.0, 0.0 if high < 0 else 1.0])

    return {
        "mpf": lambda v: iv.mpf(mpmath.mpf(v)),
        "max": largest,
        _STEP: step,
        "exp": iv.exp,
        "log": iv.log,
        "log10": iv.log10,
        "sqrt": iv.sqrt,
        "sin": iv.sin,
        "cos": iv.cos,
        "atan": increasing(precise.atan),
        "tanh": increasing(precise.tanh),
        "pi": iv.pi,
        "e": iv.e,
    }


def _unknown_interval(
    formulation: Formulation, over: Mapping[str, tuple[float, float]]
) -> tuple[float, float]:
    """The default interval of the unknown of an implicit equation: where
    its root is sought, within its relative bounds over the box of their
    inputs (T_LC <= T_LM, the box of T_LM); a low end of 0 becomes the
    smallest positive normal float where the residual is undefined at 0
    (no root there), so that the bounds of the box stay finite. Where it is
    defined there, 0 stays, a root perhaps: the proof may then not
    conclude, or not to strictness (an infinite slope at 0, sqrt(y)).

    Raises
    ------
    ValueError
        If the relative bounds leave no interval over the box (no root
        there).
    """
    low, high = formulation._search_interval(None)
    bounding = []
    for index, side in formulation._relative_ends:
        name = formulation.inputs[index].identifier
        try:
            first, last = (float(v) for v in over[name])
        except (KeyError, TypeError, ValueError):
            continue  # its interval is missing or not one, said below
        bounding.append(name)
        if side == "most":
            high = min(high, last)
        else:
            low = max(low, first)
    if bounding and not low < high:
        output = formulation.output.identifier
        msg = (
            f"{formulation.key}: over the interval of {', '.join(bounding)}, "
            f"no value of {output} lies where its root is sought (give the "
            f"interval of the unknown in over)"
        )
        raise ValueError(msg)
    if low == 0.0 < high and _undefined_at_zero(formulation):
        low = sys.float_info.min
    return low, high


def _undefined_at_zero(formulation: Formulation) -> bool:
    """Whether the residual of an implicit equation is undefined where its
    unknown is 0, whatever the other values: infinite or undetermined
    (exp(a/T) at T = 0), without a limit (atan(1/T), a range of values for
    SymPy) or not real (sqrt(T - 1))."""
    import sympy

    left, right = formulation.equation_members
    output = formulation.output.identifier
    symbols = [s for s in (left - right).free_symbols if s.name == output]
    at_zero = (left - right).subs(dict.fromkeys(symbols, 0))
    return bool(
        at_zero.has(
            sympy.zoo, sympy.nan, sympy.oo, -sympy.oo, sympy.AccumBounds, sympy.I
        )
    )


def _enclosure(function: Callable[..., Any], box: Box) -> tuple[float, float]:
    """Bounds of the last value of the function over the box, rounded
    outwards to floats (below the smallest float, an end keeps the sign
    mpmath proves: :func:`_float`); (-inf, inf) where they cannot be computed, the
    bounds of the first are not finite, or a value may not be real (a
    power of a negative interval is complex in mpmath)."""
    from mpmath import iv

    try:
        values = function(*[iv.mpf([low, high]) for low, high in box])
        first, last = _real(values[0]), _real(values[-1])
        if first is None or last is None:
            return -math.inf, math.inf
        ends = [*_outward(first), *_outward(last)]
    except (ValueError, ZeroDivisionError, OverflowError, TypeError, ArithmeticError):
        return -math.inf, math.inf
    if not all(math.isfinite(v) for v in ends[:2]) or any(math.isnan(v) for v in ends):
        return -math.inf, math.inf
    return ends[2], ends[3]


def _real(value: Any) -> Any:
    """A value of mpmath as a real interval; None where it may not be real."""
    import mpmath
    from mpmath import iv

    value = iv.mpf(value)
    if isinstance(value, iv.mpc):
        if any(mpmath.mp.make_mpf(end) != 0 for end in value.imag._mpi_):
            return None
        value = value.real
    return value


def _outward(value: Any) -> tuple[float, float]:
    """The ends of a real interval of mpmath as floats, rounded outwards,
    except below the smallest float, where an end keeps the sign mpmath
    proves, inside by less than that float (:func:`_float`)."""
    import mpmath

    low, high = (mpmath.mp.make_mpf(end) for end in value._mpi_)
    return _float(low, -1), _float(high, 1)


def _float(value: Any, direction: int) -> float:
    """A number of mpmath as a float, rounded down (-1) or up (1): never to
    0 from either side, below the smallest float. A number of one sign
    keeps it there: below the smallest float, a lower end above 0 gives
    the smallest float, and an upper end below 0 its opposite, inside by
    less than that float, so that the sign mpmath proves is kept (the
    saturation vapour pressure near 0 K, exp(a0/T), far below 1e-308)."""
    rounded = float(value)
    if direction < 0 and rounded > value:
        rounded = math.nextafter(rounded, -math.inf)
    elif direction > 0 and rounded < value:
        rounded = math.nextafter(rounded, math.inf)
    # Rounded to 0 from a number of one sign, by float() or by the step
    # outwards: a lower end above 0, or an upper end below 0.
    if rounded == 0 and value != 0 and (value > 0) == (direction < 0):
        return math.copysign(math.ulp(0.0), value)
    return rounded


def _search(
    function: Callable[..., Any],
    box: Box,
    budget: int,
    parts: Callable[..., Any] | None = None,
    *,
    continuous: bool = False,
) -> tuple[int | None, tuple[float, ...] | None, str]:
    """+1 or -1 when the last value keeps that sign over the box in the
    wide sense (a bound may be 0, and why is then :data:`_WIDE`), 0 when it
    takes both strictly (with a point of the sign found second), None when
    undecided, with why.

    With ``parts`` (:func:`_parts_function`), a sub-box whose bounds are
    not both finite counts with a sign only where the function is
    continuous over it, inside the box (:func:`_continuous`): an infinite
    slope may come from a jump of the function, as across a pole of its
    argument. With ``continuous``, every sub-box is checked so: SymPy may
    simplify the slope of a jump (that of atan(sin(y)/cos(y)) is 1).
    """
    pending = [box]
    seen: dict[int, tuple[float, ...]] = {}
    weak: set[int] = set()
    examined, stuck = 0, ""
    while pending:
        current = pending.pop()
        examined += 1
        if examined > budget:
            return None, None, f"bounds too wide within {budget} sub-boxes"
        low, high = _enclosure(function, current)
        middle = _middle(current)
        if (
            parts is not None
            and (continuous or not (math.isfinite(low) and math.isfinite(high)))
            and (low >= 0 or high <= 0)
            and not _continuous(parts, current, box)
        ):
            low, high = -math.inf, math.inf
        if low > 0 or high < 0:
            seen.setdefault(1 if low > 0 else -1, middle)
            if len(seen) == 2:
                return 0, list(seen.values())[1], ""
            continue
        if low == high == 0:
            # Nil over the sub-box: a point, which has no sign.
            continue
        # The centre alone may show a sign the whole box does not: examined
        # before a bound of 0 lets the box count with its side, so that a
        # derivative that vanishes at a cut and changes sign still refutes.
        point_low, point_high = _enclosure(function, tuple((m, m) for m in middle))
        if point_low > 0 or point_high < 0:
            seen.setdefault(1 if point_low > 0 else -1, middle)
            if len(seen) == 2:
                return 0, list(seen.values())[1], ""
        if low == 0 or high == 0:
            sign = 1 if low == 0 else -1
            if -sign not in seen and -sign not in weak:
                weak.add(sign)
                continue
        k = _widest(current, box)
        if k is not None:
            pending.extend(_halves(current, k))
        else:
            where = ", ".join(f"{m:.6g}" for m in middle)
            stuck = f"bounds too wide, or a pole, near {where}"
    signs = set(seen) | weak
    if stuck or not signs:
        return None, None, stuck or "no sign"
    if len(signs) == 2:
        return None, None, "bounds of both signs at the ends of sub-boxes"
    (sign,) = signs
    return sign, None, _WIDE if weak else ""


def _largest(
    function: Callable[..., Any], box: Box, budget: int
) -> tuple[float, tuple[float, ...]] | None:
    """The largest of the last value of the function over the box, with
    where it is reached: a value reached, which an upper bound exceeds by
    :data:`_PRECISION` at most; that upper bound where the budget runs out
    first; None when no finite bound is found.

    Branch and bound: the sub-box of the largest upper bound is halved
    until that bound comes within the precision of a value reached.
    """
    best, where = -math.inf, _middle(box)
    pending = [(-_enclosure(function, box)[1], 0, box)]
    unsplit, count = -math.inf, 0
    while pending:
        upper = -pending[0][0]
        if upper <= max(best + _PRECISION * abs(best), unsplit) or count >= budget:
            break
        _, _, current = heapq.heappop(pending)
        middle = _middle(current)
        value = _enclosure(function, tuple((m, m) for m in middle))[0]
        if value > best:
            best, where = value, middle
        k = _widest(current, box)
        if k is None:
            unsplit = max(unsplit, upper)
            continue
        for half in _halves(current, k):
            count += 1
            heapq.heappush(pending, (-_enclosure(function, half)[1], count, half))
    bound = max(-pending[0][0] if pending else -math.inf, unsplit)
    if bound <= best + _PRECISION * abs(best):
        return best, where
    return (bound, where) if math.isfinite(bound) else None


def _widest(box: Box, initial: Box) -> int | None:
    """The variable along which a box is widest, each width relative to its
    magnitude (:func:`_relative_width`), so that the proof does not depend
    on the unit; None when every relative width is below
    :data:`_RESOLUTION`, or for a point."""
    widths = [
        _relative_width(span, start) for span, start in zip(box, initial, strict=True)
    ]
    if not widths or max(widths) < _RESOLUTION:
        return None
    return max(range(len(box)), key=widths.__getitem__)


def _relative_width(span: tuple[float, float], start: tuple[float, float]) -> float:
    """The width of an interval relative to the larger magnitude of its
    ends: a ratio of lengths, independent of the unit; 0 for a point. Where
    the interval the search started from (``start``) holds 0, near which
    magnitudes vanish, the magnitude is taken no smaller than
    :data:`_FLOOR` of its width."""
    low, high = span
    first, last = start
    if not last > first:
        return 0.0
    magnitude = max(abs(low), abs(high))
    if first <= 0 <= last:
        # Each end scaled first: the width of a box may exceed the largest float.
        magnitude = max(magnitude, _FLOOR * last - _FLOOR * first)
    return (high - low) / magnitude


def _halves(box: Box, k: int) -> tuple[Box, Box]:
    """Halve dimension k: geometrically where the interval spans decades of one sign."""
    low, high = box[k]
    # Square roots taken apart: their product neither overflows nor
    # underflows where that of the ends would.
    if low > 0 and high / low > 10:
        middle = math.sqrt(low) * math.sqrt(high)
    elif high < 0 and low / high > 10:
        middle = -(math.sqrt(-low) * math.sqrt(-high))
    else:
        middle = _centre(low, high)
    left, right = list(box), list(box)
    left[k], right[k] = (low, middle), (middle, high)
    return tuple(left), tuple(right)
