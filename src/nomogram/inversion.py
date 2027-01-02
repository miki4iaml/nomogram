# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Inverting formulations: closed form by symbolic computation, or numerically.

A formulation y = f(x) of one input can be inverted into x = g(y). For
the dew point, the saturation vapour pressure e_s = f(t) becomes
t_d = g(e): the temperature at which a vapour pressure e saturates.

:func:`invert` first looks for a closed form with SymPy, after taking the
logarithm of both sides (which turns the usual exponential forms into
rational equations). The closed form becomes an ordinary
:class:`~nomogram.model.Formulation`, with an expression in the catalog
syntax, LaTeX in any notation, validity domains carried through the
function, and a :class:`~nomogram.model.Derivation` recording its
origin. When there is none, or none is sought (the unknown appears more
than :data:`SYMBOLIC_MAX_OCCURRENCES` times, or both under a function or
in an exponent and outside of any, unless its logarithm alone is left
once those of both sides are taken, or solves a quartic other than a
biquadratic one: SymPy could search without end), the result is a
:class:`NumericalInverse`, solved by vectorised bisection over a search
interval, once the formulation is proven monotonic there
(:func:`nomogram.monotonicity.monotonicity`), or found so on samples when
no proof concludes; it is refused where the formulation is not. Its
:meth:`~NumericalInverse.solutions` gives the set of solutions of each
target (a :class:`SolutionSet`): one point, the interval where a
piecewise definition is constant (a plateau), two points within a step
back at a junction, or none; :meth:`~NumericalInverse.evaluate` gives a
value where the set is one point, and one of the two within a step back.

A closed form is kept only if the formulation is **strictly monotonic**
over the smallest interval holding the values its validity domains admit
on the unknown (the domains its citations state, those of one citation
together, within its physical domains). An open end is checked as far
as ordinary values (5 to 35 in the unit of the input, 278.15 to 308.15
in K) and at least as far beyond the other end as they are wide, and
further where the search interval reaches; without a domain, over those
values and the search interval. nomogram proves it by interval
arithmetic; when no proof concludes, a proof over the parts next to the
ends of that interval, which the samples leave out, and over the part
between them may still refute it, and otherwise it is checked on
samples: strictly monotonic on them, and never stepping back in the
parts next to the ends, sampled as many times, the ends included where
the formulation is finite (equal values pass there, which a slope
vanishing at an end may round alike). A turn whose values all exceed
the largest float, or that lies between two samples, escapes the check.
nomogram picks the solution on samples taken there. Otherwise a
single solution would stand for several, and the inverse is numerical.
Where the domains admit no value, or a single one, there is no closed
form, and ``"auto"`` without a search interval gives no numerical
inverse either. A closed form whose domains leave an end open, or bound
the output alone, is checked over those values only, though it is not
bounded there. A piecewise definition is inverted branch
by branch, **provided each branch is strictly monotonic on its
interval** (a constant branch is not), checked as above, all in one
direction: each branch then needs a closed form, and the images of the
intervals, which become the conditions of the inverse, must follow one
another in the order of the intervals without overlapping, so that the
formulation is strictly monotonic as a whole. Otherwise the inverse is
numerical.

Values stay on the reference scales of their kinds at both ends (ITS-90
for temperatures, Reference Salinity for salinities): the inverse takes
its input on the scale of the source's output, and converts its result
back from the scale of the source's input.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field, replace
from functools import cached_property, partial
from itertools import pairwise
from types import MappingProxyType
from typing import Any, Literal

import numpy as np

from nomogram._roots import COLLAPSE, _midpoint, grid
from nomogram.expression import (
    PIECEWISE,
    ExpressionError,
    _pieces,
    compile_numeric,
    parse_expression,
)
from nomogram.model import (
    _DOMAIN,
    BOUND_TOLERANCE,
    Basis,
    Coefficient,
    Derivation,
    ExcludedEnd,
    Formulation,
    OutOfDomainError,
    Outside,
    RootWarning,
    ScaleConversion,
    UnitBasis,
    ValidityDomain,
    ValidityWarning,
    Variable,
    _beyond_kind,
    _check_given,
    _check_options,
    _converted_bounds,
    _flag_beyond,
    _kind_bounds_on_scale,
    _unmasked,
)
from nomogram.monotonicity import JUNCTION_TOLERANCE, Monotonicity, monotonicity
from nomogram.semantics import semantic_catalog
from nomogram.units import Q_, convert

__all__ = [
    "DEW_POINT_SEARCH_CELSIUS",
    "PLATEAU_TOLERANCE",
    "STEP_BACK_TOLERANCE",
    "SYMBOLIC_MAX_OCCURRENCES",
    "InversionError",
    "NumericalInverse",
    "SolutionSet",
    "dew_point",
    "invert",
]

#: Above this many occurrences of the unknown (after taking logarithms),
#: no closed form is sought: SymPy would search for long and find none.
SYMBOLIC_MAX_OCCURRENCES = 3

#: Interval searched by :func:`dew_point` when the formulation states no
#: validity domain, in degC: a search interval, not a validity domain.
DEW_POINT_SEARCH_CELSIUS = (-100.0, 100.0)

#: Largest step back at a junction of a piecewise definition, relative to
#: the value, that a numerical inverse accepts unless ``step_back`` says
#: otherwise: a target within the step has two solutions, either side of
#: the junction, and the one found is either. The published coefficients
#: of the standard atmospheres join their branches to about 1e-5.
STEP_BACK_TOLERANCE = 1e-4

#: Relative tolerance within which a target equals the value of a constant
#: branch of the source of a numerical inverse (a plateau,
#: ``monotonicity.plateaus``): its solutions are then the whole interval of
#: the branch (:meth:`NumericalInverse.solutions`). The tolerance of the
#: junctions of :func:`~nomogram.monotonicity.monotonicity`, and that within
#: which a numerical inverse takes a target as reached at the end of an
#: interval between junctions that step back, at a junction that holds a
#: value of its own, or on a jump forward of the source; and
#: that of the side of a junction the conditions do not decide.
PLATEAU_TOLERANCE = 1e-12

#: Points of the linear grid on which a numerical inverse is checked when
#: no proof of its monotonicity concludes, besides the grid of the solver
#: of implicit equations (geometric near each end and around 0).
_SAMPLES = 2001

#: Ordinary values of an input, on which a closed form is checked where the
#: validity domains leave both ends open; beyond an end they bound, an open
#: end reaches these values and at least as far as they are wide (the
#: search interval only widens the check): 5 to 35 in the input's unit
#: (degC for a temperature), 278.15 to 308.15 in K, those degrees in rad.
_ORDINARY = (5.0, 35.0)

#: Name of the offset coefficient, 273.15 K, added when the result changes
#: from K to degC or back (t = T - T0, SI Brochure, section 2.3.1).
_OFFSET = "T_celsius_zero"

Method = Literal["auto", "symbolic", "numerical"]


class InversionError(ValueError):
    """The formulation cannot be inverted as asked."""


def _source(expr: Any) -> str:
    """The catalog-syntax source of a SymPy expression (``ln`` for ``log``)."""
    from sympy.printing.str import StrPrinter

    class Printer(StrPrinter):  # type: ignore[misc]
        def _print_log(self, node: Any) -> str:
            return f"ln({self._print(node.args[0])})"

        def _print_Exp1(self, _node: Any) -> str:
            # Euler's number, printed E by SymPy, a name the syntax lacks.
            return "exp(1)"

    return str(Printer().doprint(expr))


def _check(
    formulation: Formulation, solve_for: str, output: Variable, input: Variable
) -> None:
    import sympy

    if formulation.implicit:
        msg = (
            f"{formulation.key}: an implicit equation is solved for its output, "
            "not inverted"
        )
        raise InversionError(msg)
    if len(formulation.inputs) != 1:
        msg = f"{formulation.key}: only formulations of one input can be inverted"
        raise InversionError(msg)
    if formulation.sympy_expression.has(sympy.Max):
        msg = f"{formulation.key}: an expression that holds max() is not inverted"
        raise InversionError(msg)
    if formulation.inputs[0].identifier != solve_for:
        msg = f"{formulation.key} has no input {solve_for!r}"
        raise InversionError(msg)
    if input.unit != formulation.output.unit:
        msg = (
            f"the new input must keep the unit of {formulation.key}'s output "
            f"({formulation.output.unit}), the unit its coefficients hold in"
        )
        raise InversionError(msg)
    from nomogram.catalog import catalog

    kinds = catalog().kinds
    for variable in (output, input):
        kind = kinds.get(variable.kind)
        if kind is None or variable.unit not in kind.applicable_units:
            msg = f"{variable.identifier}: {variable.unit} does not apply to {variable.kind}"
            raise InversionError(msg)
    if (
        formulation.inputs[0].kind == "TemperatureDifference"
        or output.kind == "TemperatureDifference"
    ):
        msg = "inverting temperature differences is not supported"
        raise InversionError(msg)


def _forward(formulation: Formulation, expr: Any = None) -> Any:
    """The formulation's numeric function of its single input, in its units.

    ``expr`` replaces the formulation's expression (a branch of it).
    """
    source = formulation.sympy_expression if expr is None else expr
    function = compile_numeric(source, formulation.names)
    fixed = [c.value for c in formulation.coefficients] + [
        k.value for k in formulation.constants
    ]
    factor = formulation.output_factor

    def forward(x: Any) -> Any:
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            result = np.asarray(function(x, *fixed), dtype=float) * factor
        # A constant (a branch of a piecewise definition) gives one number
        # whatever the shape of x.
        return np.broadcast_to(result, np.shape(x))

    return forward


def _offset(source_unit: str, target_unit: str) -> float:
    """What to add to the solved value to express it in the target unit."""
    if source_unit == target_unit:
        return 0.0
    if (source_unit, target_unit) == ("K", "DEG_C"):
        return -273.15
    if (source_unit, target_unit) == ("DEG_C", "K"):
        return 273.15
    msg = f"cannot express a result solved in {source_unit} in {target_unit}"
    raise InversionError(msg)


def _mixes(expr: Any, x: Any) -> bool:
    """Whether ``x`` stands both under a function or in an exponent, and
    outside of any: T**(3/2) / (T + b * 10**(-c / T)).

    Such an equation has, but for exceptions, no solution in the functions
    of the catalog syntax (x * exp(x) = y needs Lambert's W), and SymPy may
    search for one without end.
    """
    import sympy

    inside = outside = False
    nodes = [expr]
    while nodes:
        node = nodes.pop()
        if node == x:
            outside = True
        elif not node.has(x):
            continue
        elif isinstance(node, sympy.Function) or (node.is_Pow and node.exp.has(x)):
            inside = True
        else:
            nodes.extend(node.args)
    return inside and outside


def _closed_form(
    formulation: Formulation,
    expr: Any,
    solve_for: str,
    output: Variable,
    input: Variable,
    samples: Any,
    window: tuple[float, float],
) -> tuple[str, list[Coefficient]] | None:
    """A closed-form inverse of ``expr``, as source text, checked on samples,
    then over the whole window they come from (:func:`_returns`).

    Returns the source and the coefficients it uses (those of the
    formulation, plus the offset when the result changes from K to degC
    or back).
    """
    import sympy

    x = sympy.Symbol(solve_for, real=True)
    y = sympy.Symbol(input.identifier, positive=True)
    z = sympy.Dummy("z", real=True)
    try:
        lhs = sympy.expand_log(sympy.log(expr), force=True)
        # An unknown left under logarithms alone is solved for its logarithm:
        # x * exp(-b * ln(x)**2), a log-normal density, is a quadratic in it.
        u = sympy.Dummy("u", real=True)
        in_log = lhs.xreplace({sympy.log(x): u})
        if _mixes(expr, x) if in_log.has(x) else _mixes(in_log, u):
            return None
        if lhs.count(x) > SYMBOLIC_MAX_OCCURRENCES:
            return None
        # A sum of sines of x (an equation of time) becomes a polynomial of
        # exponentials, which SymPy had not finished factoring after a minute.
        waves = lhs.atoms(sympy.sin, sympy.cos)
        if sum(wave.has(x) for wave in waves) > 1:
            return None
        # ln f(x) = k + g(x): solve g(x) = z, then z = ln(y) - k, combined
        # into one logarithm (ln(e/C) for the Magnus form).
        constant, varying = lhs.as_independent(x, as_Add=True)
        # Each solution is checked numerically below: SymPy's own check,
        # which simplifies every candidate, took up to 20 s for nothing.
        # Nor are the radicals of a quartic sought, but for a biquadratic
        # one: SymPy had not finished simplifying them after 40 s for a
        # gradient function.
        solutions = sympy.solve(varying - z, x, check=False, quartics=False)
        rhs = sympy.logcombine(sympy.log(y) - constant, force=True)
        solutions = [s.xreplace({z: rhs}) for s in solutions]
    except (NotImplementedError, RecursionError):
        # No algorithm, or one that recurses without end (the dew point of
        # metpy171_dew_point, after 7 s): the numerical inverse takes over.
        return None
    shift = _offset(formulation.inputs[0].unit, output.unit)
    coefficients = list(formulation.coefficients)
    # The offset's name must not be one of the formulation's.
    offset_name = _OFFSET
    while offset_name in formulation.names:
        offset_name += "_"
    if shift:
        coefficients.append(
            Coefficient(
                offset_name,
                abs(shift),
                "K",
                "t = T - T0 (SI Brochure, section 2.3.1)",
                UnitBasis.ADDED,
            )
        )
    names = (
        [input.identifier]
        + [c.identifier for c in coefficients]
        + [k.identifier for k in formulation.constants]
    )
    targets = _forward(formulation, expr)(samples)
    values = [c.value for c in coefficients] + [k.value for k in formulation.constants]
    for solution in solutions:
        found = solution
        if shift:
            # t = T - T0 from K to degC, T = t + T0 from degC to K.
            offset = sympy.Symbol(offset_name, real=True)
            found = found + offset if shift > 0 else found - offset
        source = _source(found)
        try:
            parsed = parse_expression(source, names)
        except ValueError:
            continue
        with np.errstate(invalid="ignore", divide="ignore"):
            back = np.asarray(
                compile_numeric(parsed, tuple(names))(targets, *values), dtype=float
            )
        if np.allclose(back, samples + shift, rtol=1e-9, atol=1e-9) and _returns(
            _forward(formulation, expr),
            partial(_solved, compile_numeric(parsed, tuple(names)), values),
            window,
            shift,
        ):
            return source, coefficients
    return None


def _solved(solution: Callable[..., Any], values: list[float], target: Any) -> Any:
    """A closed form evaluated, its coefficients and constants last."""
    return solution(target, *values)


def _returns(
    forward: Callable[[Any], Any],
    inverse: Callable[[Any], Any],
    window: tuple[float, float],
    shift: float,
) -> bool:
    """Whether a closed form has a value wherever the source has one.

    On a fine grid of the window, with 0 and points close to it: the cube
    root y**(1/3) has none for y < 0, where x**3 goes. The value is judged by
    what the source gives for it, which rounding leaves alone where the
    source is flat, and within 1e-3, as a difference of two near numbers
    may cost a closed form most of its digits.
    """
    low, high = window
    grid = np.linspace(low, high, 131)[1:-1]
    near = np.array([0.0, *(s * 10.0**-k for k in (1, 3) for s in (-1, 1))])
    points = np.concatenate([grid, near[(near > low) & (near < high)]])
    with np.errstate(all="ignore"):
        targets = np.asarray(forward(points), dtype=float)
        # A value rounded to 0 (exp(-a) next to a pole) has no way back.
        kept = np.isfinite(targets) & (targets != 0)
        back = np.asarray(inverse(targets[kept]), dtype=float) - shift
        again = np.asarray(forward(back), dtype=float)
    scale = float(np.max(np.abs(targets[kept]), initial=0.0))
    return not np.isnan(back).any() and np.allclose(
        again, targets[kept], rtol=1e-3, atol=1e-9 * scale
    )


def _branch_span(
    low: float,
    high: float,
    window: tuple[float, float],
    admitted: tuple[float, float],
) -> tuple[float, float]:
    """The interval over which a branch on ``[low, high]`` is checked.

    A finite end is the branch's own. An infinite end is taken as far
    beyond the other end as ``window`` is wide, or to the end of the window
    beyond it, whichever is further, but no further than the values the
    validity domains admit
    (``admitted``, :func:`_admitted`) where the branch holds an interval of
    them; where it holds none, as far as the window is wide.
    """
    first, last = window
    width = last - first
    start = low if np.isfinite(low) else min(first, high - width)
    stop = high if np.isfinite(high) else max(last, low + width)
    bounded = (
        start if np.isfinite(low) else max(start, admitted[0]),
        stop if np.isfinite(high) else min(stop, admitted[1]),
    )
    if bounded[0] < bounded[1]:
        start, stop = bounded
    return start, stop


def _inside(start: float, stop: float) -> Any:
    """Points inside an interval, its ends excluded (a branch may be
    undefined at the end of its interval)."""
    return np.linspace(start, stop, 51)[1:-1]


def _branch_direction(
    formulation: Formulation,
    solve_for: str,
    low: float,
    high: float,
    inside: Any,
    forward: Any,
) -> tuple[int | None, str]:
    """+1 or -1 when a branch is strictly monotonic, None otherwise, with
    why it is not.

    Proven by interval arithmetic over ``[low, high]``, or over the span
    of the samples where an end is infinite (``strict``: monotonic,
    constant nowhere). Where no proof concludes, a proof over the parts
    next to the ends, which the samples leave out, and over the part
    between them may still refute, or find a part constant: a corner
    whose bounds are not finite (values beyond the largest float) can
    spend the budget of the whole proof. Otherwise the samples decide:
    strictly monotonic on them, and, in the parts next to the ends of a
    finite interval, sampled as many times, its ends included, never
    stepping back where the branch is finite; equal values pass there,
    which a slope vanishing at an end may round alike. A turn whose
    values all exceed the largest float, or that lies between two
    samples, escapes.
    """
    start = low if np.isfinite(low) else float(inside[0])
    stop = high if np.isfinite(high) else float(inside[-1])
    unproven = ""
    if start < stop:
        verdict = monotonicity(formulation, solve_for, (start, stop))
        if verdict.status == "proven" and verdict.strict:
            return (1 if verdict.direction == "increasing" else -1), ""
        parts = [(start, stop)]
        if verdict.status == "unproven":
            unproven = f", and unproven over [{start!r}, {stop!r}] ({verdict.method})"
            first, last = float(inside[0]), float(inside[-1])
            parts = [(start, first), (first, last), (last, stop)]
        for part in parts:
            if not part[0] < part[1]:
                continue
            if part != (start, stop):
                verdict = monotonicity(formulation, solve_for, part)
            if verdict.status == "proven" and not verdict.strict:
                return None, (
                    f"not strictly monotonic in {solve_for} over "
                    f"[{part[0]!r}, {part[1]!r}] "
                    f"(constant on {len(verdict.plateaus)} interval(s))"
                )
            if verdict.status == "refuted":
                at = ", ".join(f"{k} = {v!r}" for k, v in verdict.at.items())
                return None, (
                    f"not monotonic in {solve_for} over [{part[0]!r}, {part[1]!r}] "
                    f"(refuted: {verdict.method}, at {at})"
                )
    # The parts next to the ends of a finite interval, which the samples
    # leave out and a proof that does not conclude leaves unchecked: a top
    # or a pole there lies beyond the samples.
    edges = []
    if np.isfinite(low) and low < inside[0]:
        edges.append(np.concatenate([[low], _inside(low, inside[0]), inside[:1]]))
    if np.isfinite(high) and high > inside[-1]:
        edges.append(np.concatenate([inside[-1:], _inside(inside[-1], high), [high]]))
    steps = np.diff(forward(inside))
    edge_steps = [np.diff(v[np.isfinite(v)]) for v in map(forward, edges)]
    for direction in (1, -1):
        if np.all(direction * steps > 0) and not any(
            np.any(direction * s < 0) for s in edge_steps
        ):
            return direction, ""
    checked = len(inside) + sum(len(edge) - 1 for edge in edges)
    first = low if np.isfinite(low) and low < inside[0] else inside[0]
    last = high if np.isfinite(high) and high > inside[-1] else inside[-1]
    return None, (
        f"not strictly monotonic in {solve_for} on {checked} samples over "
        f"[{float(first)!r}, {float(last)!r}]{unproven}"
    )


def _stated_and_physical(
    formulation: Formulation, identifier: str
) -> tuple[float, float]:
    """The smallest interval of a variable holding every value the validity
    domains admit, an end possibly infinite: the union of the domains the
    citations state, each citation's applying together and widened by its
    tolerance, within the physical domains, and, unless the domains stated
    replace theirs (:func:`_replacing`), within the same interval of each
    formulation called or composed that takes the variable as it is;
    ``(-inf, inf)`` without any; empty (``low > high``) where they admit no
    value."""
    low, high = -np.inf, np.inf
    stated = []
    stating = False
    for citation in formulation.citations:
        bounds = [
            (d.bounds[identifier], d.tolerance.get(identifier, (0.0, 0.0)))
            for d in citation.domains
            if d.basis.value == "stated" and identifier in d.bounds
        ]
        if bounds:
            stating = True
            start = max(float(b[0]) - tolerance[0] for b, tolerance in bounds)
            stop = min(float(b[1]) + tolerance[1] for b, tolerance in bounds)
            # Domains of one citation that do not meet admit no value.
            if start <= stop:
                stated.append((start, stop))
    if stating:
        low = min((start for start, _ in stated), default=np.inf)
        high = max((stop for _, stop in stated), default=-np.inf)
    for d in formulation.domains:
        if d.basis.value == "physical" and identifier in d.bounds:
            low = max(low, float(d.bounds[identifier][0]))
            high = min(high, float(d.bounds[identifier][1]))
    if _replacing(formulation):
        return low, high
    computed = {part.computes for part in formulation.parts}
    for part in formulation.parts:
        for variable in part.formulation.inputs:
            own = variable.identifier
            if (
                part.rename.get(own, own) == identifier
                and own not in part.arguments
                and not (part.computes is None and own in computed)
            ):
                start, stop = _stated_and_physical(part.formulation, own)
                low, high = max(low, start), min(high, stop)
    return low, high


def _replacing(formulation: Formulation) -> bool:
    """Whether the domains a composed formulation, or one defined by
    branches, states on its inputs replace those its parts state
    (:meth:`Formulation.outside_mask`)."""
    output = formulation.output.identifier
    return not formulation.calls and any(
        {*d.bounds, *d.at_most, *d.at_least} - {output}
        for citation in formulation.citations
        for d in citation.domains
    )


def _holding_over(branch: Formulation, piece: Any) -> bool:
    """Whether the domains of a branch, on its input alone, hold over the
    whole interval of the condition it is used on."""
    ends = piece.low, piece.high
    if not all(end.is_number for end in ends):
        return False
    low, high = (float(end) for end in ends)
    return not _with_domains(branch) and all(
        set(d.bounds) == {piece.variable.name}
        and not d.at_most
        and not d.at_least
        and d.bounds[piece.variable.name][0] <= low
        and high <= d.bounds[piece.variable.name][1]
        for d in branch.domains
    )


def _with_domains(formulation: Formulation) -> tuple[Formulation, ...]:
    """The formulations a source is made of (called, composed, its
    branches) that have domains of their own which apply to it; a branch
    whose domains hold wherever its condition does adds none (the regime it
    is written for, z/L <= 0 below 0)."""
    from nomogram.expression import _pieces

    replaced = _replacing(formulation)
    used = [p.formulation for p in formulation.parts]
    if formulation.branches:
        names = [v.identifier for v in formulation.inputs]
        pieces = _pieces(formulation.sympy_expression, names)
        used += [
            branch.formulation
            for branch, piece in zip(formulation.branches, pieces, strict=True)
            if not _holding_over(branch.formulation, piece)
        ]
    return tuple(
        f
        for f in used
        if (f.physical_domains if replaced else f.domains) or _with_domains(f)
    )


def _kind_interval(variable: Variable) -> tuple[float, float]:
    """The bounds of a variable's kind in its unit, open without any, and on
    a conventional scale, onto which a bound may not be carried (100 % of
    salt has no Practical Salinity)."""
    scale = variable.scale
    bounds = _kind_bounds_on_scale(variable)
    if bounds is None or not (scale is None or scale.is_reference):
        return -math.inf, math.inf
    return bounds


def _within_kinds(
    interval: tuple[float, float], variables: Iterable[Variable]
) -> tuple[float, float]:
    """An interval cut by the bounds of the kinds of variables that are
    bounded on both sides (a mass fraction, 0 to 1). One bound alone (0 K, no
    negative pressure) says nothing of the values met, and is left to
    :func:`_check_window`."""
    low, high = interval
    for variable in variables:
        bounds = _kind_interval(variable)
        if np.isfinite(bounds).all():
            low, high = max(low, bounds[0]), min(high, bounds[1])
    return low, high


def _admitted(
    formulation: Formulation,
    solve_for: str,
    output: Variable | None = None,
    input: Variable | None = None,
) -> tuple[float, float]:
    """The smallest interval of the input holding every value admitted by
    the validity domains (:func:`_stated_and_physical`) and by the bounds of
    the kinds bounded on both sides, an end possibly infinite; empty
    (``low > high``) where they admit no value.

    Where the domains leave an end open, that of the values whose image the
    domains on the source's output admit (:func:`_reaching`). ``output``
    and ``input`` are the variables of the inverse, whose kinds may be
    narrower than those of the source's.
    """
    (x,) = formulation.inputs
    y = formulation.output
    solved = [x] if output is None else [x, replace(output, unit=x.unit)]
    low, high = _stated_and_physical(formulation, solve_for)
    low, high = _within_kinds((low, high), solved)
    if low > high or (np.isfinite(low) and np.isfinite(high)):
        return low, high
    image = _within_kinds(
        _stated_and_physical(formulation, y.identifier),
        [y] if input is None else [y, input],
    )
    if image[0] > image[1] or not np.isfinite(image).any():
        return low, high
    # No further than the kinds allow (no negative kelvins), an end still
    # inside there staying open.
    sweep = (low, high)
    for variable in solved:
        bounds = _kind_interval(variable)
        sweep = max(sweep[0], bounds[0]), min(sweep[1], bounds[1])
    if not sweep[0] < sweep[1]:
        return low, high
    first, last = _reaching(_forward(formulation), sweep, image)
    return (
        low if np.isfinite(low) else first,
        high if np.isfinite(high) else last,
    )


def _reaching(
    forward: Any, interval: tuple[float, float], image: tuple[float, float]
) -> tuple[float, float]:
    """The smallest interval of an input holding the values whose image lies
    in ``image``, as the grid of the solver of implicit equations sees them:
    an end is open where the image is still inside at the end of the
    interval, and both are where the grid sees no such value (a narrow top
    between two samples escapes)."""
    points = grid(*interval)

    def side(x: Any) -> Any:
        """-1 below ``image``, 1 above, 0 inside, NaN without a value."""
        y = np.asarray(forward(x), dtype=float)
        where = np.where(y < image[0], -1.0, np.where(y > image[1], 1.0, 0.0))
        return np.where(np.isfinite(y), where, np.nan)

    def end(samples: Any) -> float | None:
        """The first value inside, from the first of the samples; NaN where
        that is the first sample, None without any."""
        sides = side(samples)
        if sides[0] == 0:
            return math.nan
        # Where a sample is inside, or the image passes over the interval
        # between two samples.
        reached = (sides[1:] == 0) | (sides[:-1] * sides[1:] == -1)
        for k in np.flatnonzero(reached):
            out, within = float(samples[k]), float(samples[k + 1])
            inside = sides[k + 1] == 0
            for _ in range(200):
                middle = 0.5 * (out + within)
                if middle in (out, within):
                    break
                here = float(side(np.array(middle)))
                if here == 0:
                    within, inside = middle, True
                elif inside or here == sides[k]:
                    out = middle
                else:
                    within = middle
            # Nowhere inside: a jump, or a pole, not a crossing.
            if inside:
                return within
        return None

    first, last = end(points), end(points[::-1])
    if first is None or last is None:
        return -math.inf, math.inf
    return (
        -math.inf if math.isnan(first) else first,
        math.inf if math.isnan(last) else last,
    )


def _check_window(
    admitted: tuple[float, float],
    search: tuple[float, float] | None,
    variable: Variable,
) -> tuple[float, float]:
    """The finite interval of the input on which a closed form is checked:
    where values are admitted (:func:`_admitted`), an
    infinite end checked as far as ordinary values (:data:`_ORDINARY`) and
    at least as far beyond the other end as they are wide, and further
    where ``search``
    reaches: the search interval widens the check, never narrows it, so
    that an infinite end is checked only that far, and no further than the
    bounds of the kind of ``variable``, the input. Empty (``low > high``)
    where no value is admitted, a single point where one is."""
    low, high = admitted
    if low > high:
        return low, high
    first, last = _ORDINARY
    if variable.unit == "K":
        first, last = first + 273.15, last + 273.15
    elif variable.unit == "RAD":
        first, last = math.radians(first), math.radians(last)
    if np.isfinite(low) and np.isfinite(high):
        start, stop = low, high
    elif np.isfinite(low):
        start, stop = low, max(last, low + last - first)
    elif np.isfinite(high):
        start, stop = min(first, high - last + first), high
    else:
        start, stop = first, last
    if search is not None:
        if not np.isfinite(low) and np.isfinite(search[0]):
            start = min(start, float(search[0]))
        if not np.isfinite(high) and np.isfinite(search[1]):
            stop = max(stop, float(search[1]))
    bounds = _kind_interval(variable)
    if max(start, bounds[0]) < min(stop, bounds[1]):
        start, stop = max(start, bounds[0]), min(stop, bounds[1])
    return start, stop


def _check_samples(window: tuple[float, float]) -> Any:
    """The values of the input a closed form is checked on, inside the
    window of :func:`_check_window`, to pick the right branch of a
    solution."""
    return np.linspace(window[0], window[1], 7)[1:-1]


def _not_monotonic(
    formulation: Formulation, solve_for: str, window: tuple[float, float]
) -> str:
    """Why a source without a piecewise definition is not strictly monotonic
    over the window of :func:`_check_window`, where its closed-form inverse
    would hold, or an empty string (:func:`_branch_direction`)."""
    low, high = window
    inside = _inside(low, high)
    direction, why = _branch_direction(
        formulation, solve_for, low, high, inside, _forward(formulation)
    )
    return "" if direction is not None else why


def _end_stepping_back(
    formulation: Formulation,
    interval: tuple[float, float],
    direction: str,
    junctions: Iterable[float] = (),
) -> float | None:
    """The end of the search interval where the value of the source steps
    back from its value at the float next to it inside, against the
    direction of the verdict, by more than :data:`STEP_BACK_TOLERANCE` of
    those two values, or of the range of the values at the ends and
    beside them where it is smaller, and the rounding, 1e-9 of the largest
    of those values, as on samples (a value rounded to 0 at the end
    passes); None for none. An end among ``junctions``, whose step back
    the verdict measured, is left to it.

    The proof of monotonicity takes a part infinite at an end of the
    interval to its limit there, but the value of the source in floats at
    that end may not be that limit: atan(1/x) is pi/2 at 0, its limit -pi/2
    from below. Where it is (exp(a/T) at 0 K), the values agree.
    """
    low, high = interval
    points = np.array([low, np.nextafter(low, high), np.nextafter(high, low), high])
    values = np.asarray(_forward(formulation)(points), dtype=float)
    finite = values[np.isfinite(values)]
    if not finite.size:
        return None
    noise = 1e-9 * float(np.max(np.abs(finite)))
    spread = float(np.ptp(finite))
    sign = 1.0 if direction == "increasing" else -1.0
    skip = set(junctions)
    for end, outer, inner in (
        (low, values[0], values[1]),
        (high, values[3], values[2]),
    ):
        if end in skip or not (np.isfinite(outer) and np.isfinite(inner)):
            continue
        # Positive where the value goes the way of the verdict.
        step = sign * (inner - outer) if end == low else sign * (outer - inner)
        reference = min(max(abs(outer), abs(inner)), spread)
        if step < -(STEP_BACK_TOLERANCE * reference + noise):
            return end
    return None


def _split(source: Formulation) -> tuple[Any, ...] | None:
    """The piecewise definitions of a source of one input, outer first,
    with their branches, the values of the coefficients and constants by
    symbol, and the input's symbol; None where a condition cannot be
    split."""
    import sympy

    nodes = [
        n
        for n in sympy.preorder_traversal(source.sympy_expression)
        if isinstance(n, sympy.Piecewise)
    ]
    identifier = source.inputs[0].identifier
    try:
        pieces = [_pieces(node, [identifier]) for node in nodes]
    except ExpressionError:
        return None
    pairs = [(c.identifier, c.value) for c in source.coefficients]
    pairs += [(k.identifier, k.value) for k in source.constants]
    values = {sympy.Symbol(name, real=True): value for name, value in pairs}
    return nodes, pieces, values, sympy.Symbol(identifier, real=True)


def _junction_points(definitions: tuple[Any, ...] | None) -> Any:
    """The finite ends of the conditions of the branches :func:`_split`
    gives, sorted; None for None."""
    if definitions is None:
        return None
    _, pieces, values, _ = definitions
    ends = {
        float(end.xreplace(values))
        for branches in pieces
        for piece in branches
        for end in (piece.low, piece.high)
    }
    return np.array(sorted(e for e in ends if math.isfinite(e)))


def _checked_on_samples(
    formulation: Formulation,
    solve_for: str,
    interval: tuple[float, float],
    verdict: Monotonicity,
) -> Monotonicity:
    """An unproven verdict checked on samples, or an error.

    Between junctions, no sample may go against the direction of the ends
    beyond the rounding. At a junction, which samples alone may miss next
    to a steep branch, the values either side are compared: a step back
    beyond :data:`STEP_BACK_TOLERANCE` of the value is refused, a smaller
    one listed in ``steps``, its width not measured (infinite), a jump
    forward in ``jumps``.
    """
    low, high = interval
    where = f"over [{low!r}, {high!r}]"
    known = None if formulation.implicit else _junction_points(_split(formulation))
    cuts = [float(c) for c in (() if known is None else known) if low < c < high]
    points = np.union1d(grid(low, high, cuts), np.linspace(low, high, _SAMPLES))
    values = _forward(formulation)(points)
    # A junction that no branch holds has no value: its sides are judged.
    held = np.isfinite(values) | ~np.isin(points, cuts)
    points, values = points[held], values[held]
    undefined = int(np.sum(~np.isfinite(values)))
    if undefined:
        msg = (
            f"{formulation.key} is undefined at {undefined} of {points.size} "
            f"samples {where}: give a search interval where it is defined"
        )
        raise InversionError(msg)
    overall = float(np.sign(values[-1] - values[0]))
    noise = 1e-9 * float(np.max(np.abs(values)))
    moves = overall * np.diff(values)
    steps, jumps = {}, dict(verdict.jumps)
    for cut in cuts:
        before = int(np.searchsorted(points, cut, side="left")) - 1
        after = int(np.searchsorted(points, cut, side="right"))
        # Between the sides, the junction's own value: judged here.
        moves[before:after] = 0.0
        size = max(abs(float(values[before])), abs(float(values[after])))
        across = values[before : after + 1]
        moved = overall * float(across[-1] - across[0])
        back = -min(0.0, moved, float(np.min(overall * np.diff(across))))
        if back > JUNCTION_TOLERANCE * size:
            share = back / size
            if share > STEP_BACK_TOLERANCE:
                msg = (
                    f"{formulation.key} is not monotonic in {solve_for} {where}: "
                    f"it steps back by {share:.3g} of its value at {solve_for} = "
                    f"{cut!r}, beyond STEP_BACK_TOLERANCE ({verdict.method}, so "
                    "that step_back does not apply): give a search interval "
                    "where it is"
                )
                raise InversionError(msg)
            steps[cut] = share
        elif moved > JUNCTION_TOLERANCE * size:
            jumps.setdefault(cut, moved)
    if overall == 0 or np.any(moves < -noise):
        msg = (
            f"{formulation.key} is not monotonic in {solve_for} {where} on "
            f"{points.size} samples: give a search interval where it is"
        )
        raise InversionError(msg)
    return replace(
        verdict,
        method=f"{verdict.method}; monotonic on {points.size} samples",
        steps=MappingProxyType(steps),
        widths=MappingProxyType(dict.fromkeys(steps, math.inf)),
        jumps=MappingProxyType(jumps),
    )


def _checked_monotonicity(
    formulation: Formulation,
    solve_for: str,
    interval: tuple[float, float],
    step_back: float | None,
) -> Monotonicity:
    """The monotonicity of the source over the search interval, or an error.

    Proven, or refuted by steps back at junctions only, none beyond
    :data:`STEP_BACK_TOLERANCE` of the value, or none wider than
    ``step_back`` on the input, and at each end of the interval that is no
    such junction a value that does not step back, beyond
    :data:`STEP_BACK_TOLERANCE`, from that at the float next to it inside;
    otherwise checked on samples and at its junctions
    (:func:`_checked_on_samples`).

    Raises
    ------
    InversionError
        If the source is not monotonic over the interval, or undefined at
        one of its ends or of the samples.
    """
    low, high = interval
    where = f"over [{low!r}, {high!r}]"
    ends = _forward(formulation)(np.array(interval, dtype=float))
    if not np.isfinite(ends).all():
        msg = (
            f"{formulation.key} is undefined at an end of the search interval "
            f"{where}: give a search interval where it is defined"
        )
        raise InversionError(msg)
    verdict = monotonicity(formulation, solve_for, interval)
    if verdict.direction is not None:
        limit = STEP_BACK_TOLERANCE if step_back is None else step_back
        measure = verdict.steps if step_back is None else verdict.widths
        beyond = {cut: value for cut, value in measure.items() if value > limit}
        if not beyond:
            end = _end_stepping_back(
                formulation, interval, verdict.direction, verdict.steps
            )
            if end is None:
                return verdict
            msg = (
                f"{formulation.key} steps back at {solve_for} = {end!r}, an end "
                f"of the search interval [{low!r}, {high!r}], from its value "
                "at the float next to it, inside, beyond STEP_BACK_TOLERANCE "
                "(as where a part infinite there takes it to a limit that its "
                "value there is not): give a search interval that stops short "
                "of it"
            )
            raise InversionError(msg)
        junction = max(beyond, key=beyond.__getitem__)
        # The width step_back must reach to accept every step back.
        needed = max(verdict.widths.values())
        flat = (
            "only step_back=math.inf accepts them, a branch next to a junction "
            "being possibly flat, where a target may have an interval of "
            "solutions and a point"
        )
        if step_back is None:
            accepts = (
                flat
                if math.isinf(needed)
                else f"step_back accepts it by its width on {solve_for}, {needed:.3g}"
            )
            msg = (
                f"{formulation.key} steps back by {beyond[junction]:.3g} of its "
                f"value at {solve_for} = {junction!r}, beyond STEP_BACK_TOLERANCE; "
                f"{accepts}"
            )
        elif math.isinf(beyond[junction]):
            msg = (
                f"{formulation.key} steps back at {solve_for} = {junction!r} "
                f"beyond step_back = {step_back!r}: {flat}"
            )
        else:
            msg = (
                f"{formulation.key} steps back at {solve_for} = {junction!r}: a "
                f"target within the step has two solutions about "
                f"{beyond[junction]:.3g} apart, beyond step_back = {step_back!r}"
            )
        raise InversionError(msg)
    if verdict.status == "proven":
        msg = f"{formulation.key} is constant in {solve_for} {where}: no inverse"
        raise InversionError(msg)
    if verdict.status == "refuted":
        at = ", ".join(f"{k} = {v!r}" for k, v in verdict.at.items())
        msg = (
            f"{formulation.key} is not monotonic in {solve_for} {where} "
            f"({verdict.method}, at {at}): give a search interval where it is"
        )
        raise InversionError(msg)
    return _checked_on_samples(formulation, solve_for, interval, verdict)


def _image_condition(
    variable: str,
    lower: tuple[float, bool] | None,
    upper: tuple[float, bool] | None,
) -> str:
    """The condition of an inverse branch: the image of the interval."""
    if lower and upper:
        return (
            f"{lower[0]!r} {'<=' if lower[1] else '<'} {variable} "
            f"{'<=' if upper[1] else '<'} {upper[0]!r}"
        )
    if lower:
        return f"{variable} {'>=' if lower[1] else '>'} {lower[0]!r}"
    assert upper is not None
    return f"{variable} {'<=' if upper[1] else '<'} {upper[0]!r}"


def _closed_form_of_pieces(
    formulation: Formulation,
    solve_for: str,
    output: Variable,
    input: Variable,
    window: tuple[float, float],
    admitted: tuple[float, float],
) -> tuple[str, list[Coefficient]] | None:
    """A closed-form inverse of a piecewise definition, branch by branch.

    Each branch must be strictly monotonic on its interval (proven, or
    checked on samples, see :func:`_branch_direction`) over the span
    :func:`_branch_span` gives, all in one direction, and have a
    closed-form inverse; the inverse takes the image of each interval as
    its condition, and the images must follow one another in the order
    of the intervals without overlapping, but for the rounding by which
    the two sides of a continuous junction differ
    (:data:`~nomogram.monotonicity.JUNCTION_TOLERANCE`). The source is
    then strictly monotonic as a whole, as the domains carried onto the
    inverse assume (:func:`_carried_domains`). One piecewise definition
    only: with several, ``None``.
    """
    import sympy

    expr = formulation.sympy_expression
    nodes = [
        n for n in sympy.preorder_traversal(expr) if isinstance(n, sympy.Piecewise)
    ]
    if len(nodes) != 1:
        return None
    # The catalog checked that every condition bounds an input alone, but
    # a formulation called may bound an expression passed to it.
    try:
        pieces = _pieces(nodes[0], [solve_for])
    except ExpressionError:
        return None
    pairs = [(c.identifier, c.value) for c in formulation.coefficients]
    pairs += [(k.identifier, k.value) for k in formulation.constants]
    values = {sympy.Symbol(name, real=True): value for name, value in pairs}
    texts, spans = [], []
    coefficients: list[Coefficient] = []
    sign = 0
    for piece in pieces:
        branch = expr.xreplace({nodes[0]: piece.expression})
        low = float(piece.low.xreplace(values))
        high = float(piece.high.xreplace(values))
        # Checked over the whole span, so up to the values the domains admit.
        start, stop = _branch_span(low, high, window, admitted)
        inside = _inside(start, stop)
        forward = _forward(formulation, branch)
        direction, _ = _branch_direction(
            formulation, solve_for, start, stop, inside, forward
        )
        if direction is None or direction == -sign:
            return None
        sign = direction
        found = _closed_form(
            formulation, branch, solve_for, output, input, inside, (start, stop)
        )
        if found is None:
            return None
        source, coefficients = found
        ends: list[tuple[float, bool] | None] = []
        for end, closed in ((low, piece.low_closed), (high, piece.high_closed)):
            image = float(forward(np.array(end))) if np.isfinite(end) else np.inf
            ends.append((image, closed) if np.isfinite(image) else None)
        lower, upper = ends if direction > 0 else ends[::-1]
        if lower is None and upper is None:
            return None
        texts.append(f"({source}, {_image_condition(input.identifier, lower, upper)})")
        below, above = (low, high) if direction > 0 else (high, low)
        spans.append(
            (
                lower[0] if lower else -np.inf,
                not (lower and lower[1]),
                upper[0] if upper else np.inf,
                bool(upper and upper[1]),
                below,
                above,
            )
        )
    spans.sort()
    for first, second in pairwise(spans):
        top, top_closed, top_at = first[2], first[3], first[5]
        bottom, bottom_open, bottom_at = second[0], second[1], second[4]
        if sign * (bottom_at - first[4]) <= 0:
            # The images out of the order of the intervals: not monotonic.
            return None
        size = max(abs(top), abs(bottom))
        # The two sides of a continuous junction differ by a rounding.
        joined = (
            top_at == bottom_at
            and np.isfinite(size)
            and abs(top - bottom) <= JUNCTION_TOLERANCE * size
        )
        if not joined and (
            top > bottom or (top == bottom and top_closed and not bottom_open)
        ):
            return None
    # Each branch is monotonic, in one direction, and the images follow
    # one another without overlapping.
    return f"{PIECEWISE}({', '.join(texts)})", coefficients


def _nowhere(formulation: Formulation, interval: tuple[float, float]) -> str:
    """What the domains admit, where that is no interval of values."""
    solve_for = formulation.inputs[0].identifier
    which = (
        "no value of it"
        if interval[0] > interval[1]
        else f"only {solve_for} = {float(interval[0])!r}"
    )
    return f"the validity domains of {formulation.key} admit {which}"


def _left_open(solve_for: str, admitted: tuple[float, float]) -> str:
    """Where a refused closed form was checked, where no domain says it."""
    if np.isfinite(admitted).all():
        return ""
    return (
        f"; without a validity domain that bounds {solve_for} on both sides, "
        "it is checked on ordinary values: a domain that keeps the source "
        "monotonic gives the closed form"
    )


def _symbolic(
    formulation: Formulation,
    solve_for: str,
    output: Variable,
    input: Variable,
    key: str,
    label: str,
    window: tuple[float, float],
    admitted: tuple[float, float],
) -> Formulation | str:
    """The closed-form inverse, or why there is none.

    No closed form where no interval of values is ``admitted``
    (:func:`_admitted`). Without a piecewise definition, the solution
    is picked on samples inside ``window``, and a closed form found is kept
    only if the source is strictly monotonic over the window
    (:func:`_not_monotonic`); otherwise a single solution of
    ``sympy.solve`` would stand for all of them. Each branch of a piecewise
    definition must be so on its interval, where its solution is picked
    (:func:`_closed_form_of_pieces`).
    """
    import sympy

    none = f"no closed form found for {solve_for}"
    if not window[0] < window[1]:
        return f"no closed form for {solve_for}: {_nowhere(formulation, window)}"
    called = _with_domains(formulation)
    if called:
        # The numerical inverse applies them, through the source itself.
        return (
            f"no closed form for {solve_for}: it would leave out the domains of "
            f"{', '.join(dict.fromkeys(f.key for f in called))}, which "
            f"{formulation.key} is made of"
        )
    samples = _check_samples(window)
    if formulation.sympy_expression.has(sympy.Piecewise):
        found = _closed_form_of_pieces(
            formulation,
            solve_for,
            output,
            input,
            window,
            admitted,
        )
    else:
        found = _closed_form(
            formulation,
            formulation.sympy_expression,
            solve_for,
            output,
            input,
            samples,
            window,
        )
        why = "" if found is None else _not_monotonic(formulation, solve_for, window)
        if why:
            return (
                f"the closed form found for {solve_for} is refused, "
                f"{formulation.key} being {why}{_left_open(solve_for, admitted)}"
            )
    if found is None:
        return none
    source, coefficients = found
    forward = _forward(formulation)
    source_input = formulation.inputs[0]
    # Where the kinds bound the solved input, on both sides as for the check
    # of the closed form, or on one.
    kinds = _kind_interval(source_input)
    solved = _kind_interval(replace(output, unit=source_input.unit))
    kinds = max(kinds[0], solved[0]), min(kinds[1], solved[1])
    shift = _offset(source_input.unit, output.unit)
    if shift and any(
        d.at_most or d.at_least
        for d in (
            *formulation.physical_domains,
            *(d for c in formulation.citations for d in c.domains),
        )
    ):
        # A relative bound compares numbers in one unit: it does not carry
        # a change from K to degC; the numerical inverse keeps it.
        return none

    def carried(
        domains: tuple[ValidityDomain, ...], imaged: bool = True
    ) -> tuple[ValidityDomain, ...]:
        return _carried_domains(
            domains,
            formulation,
            input.identifier,
            output.identifier,
            forward,
            shift,
            kinds,
            imaged,
        )

    stated = _carried_citations(
        formulation,
        input.identifier,
        carried,
        lambda: _image(formulation, forward, samples, kinds),
    )
    if stated is None:
        # The numerical inverse applies the domains of the source itself.
        return (
            f"no closed form for {solve_for}: one of several citations bounds "
            f"{formulation.output.identifier} relative to {solve_for}, which the "
            "domains of an inverse do not express"
        )

    return Formulation(
        key=key,
        label=label,
        output=output,
        inputs=(input,),
        coefficients=tuple(coefficients),
        constants=formulation.constants,
        expression=source,
        fixed_units=formulation.fixed_units,
        physical_domains=carried(formulation.physical_domains),
        citations=tuple(
            replace(
                citation,
                domains=domains,
                # The output carries the scale of the solved variable.
                scales=MappingProxyType({}),
            )
            for citation, domains in zip(formulation.citations, stated, strict=True)
        ),
        note=f"Derived by symbolic inversion of {formulation.key}.",
        matches=(),
        derivation=Derivation(formulation.key, "symbolic inversion", solve_for),
        noted_assumptions=formulation.assumptions,
        special_case_of=formulation.special_case_of,
    )


def _carried_citations(
    source: Formulation,
    input_identifier: str,
    carried: Callable[..., tuple[ValidityDomain, ...]],
    image: Callable[[], tuple[float, float]],
) -> list[tuple[ValidityDomain, ...]] | None:
    """The domains of each citation, carried onto the inverse so that it
    admits the values the source admits; None where no such domains exist.

    Citations combine by union on the source's input, and apart from it on
    its output. The image of a bound on the input, on the source's output,
    is carried with it where one citation alone states domains, or where
    each has an image and none bounds the output. Elsewhere it would join
    the bounds other citations state on the output, or stand for citations
    that leave it open: ``image`` then gives that of all the values the
    citations admit together, which applies with each bound on the output,
    as a closed form may have a value beyond the range of the source
    (y**2 at -1, for sqrt(x)). A relative bound on the source's output,
    written on the inverse's, would join the bounds on the input the same
    way: it is not carried among several citations.
    """
    solve_for, output = source.inputs[0].identifier, source.output.identifier
    stating = [c.domains for c in source.citations if c.domains]
    every = [d for domains in stating for d in domains]
    several = len(stating) > 1
    if several and any(output in d.at_most or output in d.at_least for d in every):
        return None
    bounding = any(output in d.bounds for d in every)
    if (not several or not bounding) and all(
        any(
            solve_for in d.bounds
            and np.isfinite(d.bounds[solve_for]).all()
            and any(input_identifier in c.bounds for c in carried((d,)))
            for d in domains
        )
        for domains in stating
    ):
        return [carried(c.domains) for c in source.citations]
    reached = (
        image() if any(solve_for in d.bounds for d in every) else (-math.inf, math.inf)
    )
    result = []
    for citation in source.citations:
        domains = carried(citation.domains, False)
        if (
            domains
            and np.isfinite(reached).any()
            and (not bounding or any(output in d.bounds for d in citation.domains))
        ):
            range_ = ValidityDomain(
                citation.domains[0].basis,
                MappingProxyType({input_identifier: reached}),
                f"Carried by inversion from {source.key}: the values it takes "
                "over its domains",
                citation.domains[0].reference,
            )
            domains = (*domains, range_)
        result.append(domains)
    return result


def _image(
    formulation: Formulation, forward: Any, samples: Any, kinds: tuple[float, float]
) -> tuple[float, float]:
    """The interval of the values of a source, strictly monotonic, over the
    values of its input the domains admit (:func:`_stated_and_physical`), an
    end infinite where it is not known. ``samples`` are values admitted."""
    (x,) = formulation.inputs
    low, high = np.clip(_stated_and_physical(formulation, x.identifier), *kinds)
    values = forward(samples)
    valued = np.flatnonzero(np.isfinite(values))
    if valued.size < 2:
        return -math.inf, math.inf
    first, last = valued[0], valued[-1]
    increasing = values[last] > values[first]
    ends = []
    for end, inner, up in ((low, first, not increasing), (high, last, increasing)):
        value = float(forward(np.array([end]))[0])
        if math.isnan(value) and math.isfinite(end):
            end = _toward_a_value(forward, float(end), float(samples[inner]))
            value = float(forward(np.array([end]))[0])
        # Beyond the values inside: unknown, or the other side of a pole.
        if math.isnan(value) or (
            value < values[inner] if up else value > values[inner]
        ):
            value = math.inf if up else -math.inf
        ends.append(value)
    return min(ends), max(ends)


def _carried_domains(
    domains: tuple[ValidityDomain, ...],
    source: Formulation,
    input_identifier: str,
    output_identifier: str,
    forward: Any,
    shift: float,
    kinds: tuple[float, float],
    imaged: bool = True,
) -> tuple[ValidityDomain, ...]:
    """The domains of the source, carried onto its inverse.

    The interval of the solved input becomes that of the inverse's output
    (shifted from K to degC or back when its unit changes); its image
    through the function, when both its ends are finite and unless
    ``imaged`` is false (:func:`_carried_citations`), and a bound on the
    source's output become an interval of the inverse's input. A tolerance
    goes with the bound of its variable (a difference, unchanged by the
    shift), and its image with the image of the interval. A relative bound between
    the source's input and output keeps its meaning under the new names,
    written on the inverse's output.
    """
    solve_for = source.inputs[0].identifier
    names = {solve_for: output_identifier, source.output.identifier: input_identifier}
    carried = []
    for domain in domains:
        relative: dict[str, dict[str, str]] = {"most": {}, "least": {}}
        for side, other_side, table in (
            ("most", "least", domain.at_most),
            ("least", "most", domain.at_least),
        ):
            for bounded, bounding in table.items():
                new_bounded, new_bounding = names[bounded], names[bounding]
                if new_bounding == output_identifier:
                    relative[other_side][new_bounding] = new_bounded
                else:
                    relative[side][new_bounded] = new_bounding
        bounds: dict[str, tuple[float, float]] = {}
        tolerance: dict[str, tuple[float, float]] = {}
        image_tolerance = (0.0, 0.0)
        if solve_for in domain.bounds:
            low, high = domain.bounds[solve_for]
            bounds[output_identifier] = (low + shift, high + shift)
            if solve_for in domain.tolerance:
                tolerance[output_identifier] = domain.tolerance[solve_for]
            if imaged and np.isfinite(low) and np.isfinite(high):
                # The image of what the kinds admit of it: a pole may lie
                # beyond (m / (1 - m) at a mass fraction of 1).
                below, above = domain.tolerance.get(solve_for, (0.0, 0.0))
                inner = np.clip([low, high], *kinds)
                outer = np.clip([low - below, high + above], *kinds)
                at_ends = np.asarray(forward(inner), dtype=float)
                if np.isfinite(at_ends).all():
                    beyond = np.asarray(forward(outer), dtype=float)
                    # An end without a value beyond it is not widened.
                    beyond = np.where(np.isfinite(beyond), beyond, at_ends)
                    ends, wider = sorted(at_ends.tolist()), sorted(beyond.tolist())
                    bounds[input_identifier] = (ends[0], ends[1])
                    image_tolerance = (
                        max(ends[0] - wider[0], 0.0),
                        max(wider[1] - ends[1], 0.0),
                    )
                    if any(image_tolerance):
                        tolerance[input_identifier] = image_tolerance
        if source.output.identifier in domain.bounds:
            low, high = domain.bounds[source.output.identifier]
            ends_tolerance = domain.tolerance.get(source.output.identifier, (0.0, 0.0))
            if input_identifier in bounds:
                image = bounds[input_identifier]
                # Both bounds hold, each widened by its own tolerance.
                start = max(low - ends_tolerance[0], image[0] - image_tolerance[0])
                stop = min(high + ends_tolerance[1], image[1] + image_tolerance[1])
                low, high = max(low, image[0]), min(high, image[1])
                ends_tolerance = (
                    low - start if np.isfinite(low) else 0.0,
                    stop - high if np.isfinite(high) else 0.0,
                )
            bounds[input_identifier] = (low, high)
            tolerance.pop(input_identifier, None)
            if any(ends_tolerance):
                tolerance[input_identifier] = ends_tolerance
        if not bounds and not relative["most"] and not relative["least"]:
            continue
        # The end of the solved input excluded, its image needs no mark: the
        # inverse gives that end there, outside.
        excluded: dict[str, ExcludedEnd] = {
            names[k]: end for k, end in domain.excluded.items() if k == solve_for
        }
        end = domain.excluded.get(source.output.identifier)
        if end is not None:
            own = domain.bounds[source.output.identifier]
            image = bounds[input_identifier]
            low_kept = end in ("low", "both") and own[0] == image[0]
            high_kept = end in ("high", "both") and own[1] == image[1]
            if low_kept or high_kept:
                excluded[input_identifier] = (
                    "both"
                    if low_kept and high_kept
                    else ("low" if low_kept else "high")
                )
        criterion = (
            f"Carried by inversion from {source.key}: "
            f"{domain.criterion or 'no criterion'}"
        )
        carried.append(
            ValidityDomain(
                domain.basis,
                MappingProxyType(bounds),
                criterion,
                domain.reference,
                MappingProxyType(tolerance),
                at_most=MappingProxyType(relative["most"]),
                at_least=MappingProxyType(relative["least"]),
                excluded=MappingProxyType(excluded),
            )
        )
    return tuple(carried)


@dataclass(frozen=True, eq=False)
class SolutionSet:
    """The solutions of a numerical inverse, target by target.

    :meth:`NumericalInverse.solutions` builds it. Each attribute has the
    shape of the targets given, a scalar for a scalar target; the ends are
    in the output's unit, on the reference scale of its kind, as
    :meth:`NumericalInverse.evaluate` gives its results.

    Attributes
    ----------
    state : str or numpy.ndarray of str
        For each target:

        - ``"point"``: one solution, ``low`` equal to ``high``;
        - ``"interval"``: every value from ``low`` to ``high``, where the
          source is constant (a plateau): a constant branch of a piecewise
          definition, the only plateau seen (one hidden in a function, as
          x + sqrt(x**2) below 0, gives a point, at one of its ends);
        - ``"pair"``: two solutions, ``low`` and ``high``, across a
          junction where the source steps back (one of them the junction
          itself where it holds a value of its own), and none between
          them;
        - ``"empty"``: no solution, the target lying beyond the image of
          the search interval, or within a gap where the source jumps
          forward at a junction;
        - ``"outside"``: solutions, all outside the validity domains
          retained (``outside="nan"``);
        - ``"undefined"``: the target is NaN, or beyond a scale conversion.

        Later versions may add states, for sets these do not represent (more
        than two solutions): code that reads them treats one it does not
        know as a set it cannot represent.
    low, high : pint.Quantity
        The ends of the set, in the output's unit; NaN unless the state is
        ``"point"``, ``"interval"`` or ``"pair"``.
    low_closed, high_closed : bool or numpy.ndarray of bool
        Whether each end belongs to the set: always for a point and a pair;
        for an interval, as the conditions of the branches say, an end the
        constant branch leaves out being closed when the neighbouring
        branch takes the same value there.
    low_searched, high_searched : bool or numpy.ndarray of bool
        Whether the end is that of the search interval and the source
        keeps its value beyond it, the branch that holds there being
        constant: the solutions go on beyond the interval searched.
    """

    state: Any
    low: Any
    high: Any
    low_closed: Any
    high_closed: Any
    low_searched: Any
    high_searched: Any


class _Sets:
    """The solutions of a numerical inverse, target by target, flattened.

    In the unit and on the scale of the source's input; built by
    :class:`NumericalInverse` for one call.
    """

    def __init__(self, size: int) -> None:
        self.state = np.full(size, "empty", dtype="<U9")
        self.low = np.full(size, np.nan)
        self.high = np.full(size, np.nan)
        self.low_closed = np.zeros(size, dtype=bool)
        self.high_closed = np.zeros(size, dtype=bool)
        self.low_searched = np.zeros(size, dtype=bool)
        self.high_searched = np.zeros(size, dtype=bool)
        # The one point evaluate gives: either solution within a step back.
        self.solved = np.full(size, np.nan)
        # Targets within a gap where the source jumps forward.
        self.gap = np.zeros(size, dtype=bool)
        # Why the set of a target is not represented, by row.
        self.why: dict[int, str] = {}

    def copy(self) -> _Sets:
        """An independent copy."""
        other = _Sets(0)
        for name, value in vars(self).items():
            setattr(other, name, value.copy())
        return other

    def put(
        self,
        rows: Any,
        state: str,
        low: Any,
        high: Any,
        closed: tuple[Any, Any] = (True, True),
        searched: tuple[Any, Any] = (False, False),
    ) -> None:
        """Give the rows a set."""
        self.state[rows] = state
        self.low[rows] = low
        self.high[rows] = high
        self.low_closed[rows], self.high_closed[rows] = closed
        self.low_searched[rows], self.high_searched[rows] = searched


def _bisect(
    forward: Callable[[Any], Any],
    target: Any,
    low: float,
    high: float,
    increasing: bool,
) -> tuple[Any, Any, Any]:
    """Vectorised bisection of the source over ``[low, high]``, halving in
    the order of floats down to adjacent floats (:func:`_roots._midpoint
    <nomogram._roots._midpoint>`, 64 halvings at most, whatever the
    scale): a solution of 1e-30 in [1e-300, 1] is reached as one of 1.

    Returns the solution and the last bracket; a target that is not
    bracketed gives the end it lies beyond.
    """
    lows = np.full(target.shape, low, dtype=float)
    highs = np.full(target.shape, high, dtype=float)
    for _ in range(66):  # pragma: no branch
        middle = _midpoint(lows, highs)
        open_ = (middle != lows) & (middle != highs)
        if not open_.any():
            break
        value = forward(middle)
        # A junction that no branch holds has no value: the next float has.
        missing = np.isnan(value)
        if missing.any():
            value = np.where(missing, forward(np.nextafter(middle, np.inf)), value)
        below = value < target
        go_up = below if increasing else ~below
        lows = np.where(open_ & go_up, middle, lows)
        highs = np.where(open_ & ~go_up, middle, highs)
    # Halved before the sum, which near the largest float overflows.
    return 0.5 * lows + 0.5 * highs, lows, highs


def _bounds_on(formulation: Formulation, identifier: str) -> set[float]:
    """The finite fixed bounds on an input in every domain, branches included."""
    found = {
        float(end)
        for domain in formulation.domains
        for end in domain.bounds.get(identifier, ())
        if math.isfinite(end)
    }
    for branch in formulation.branches:
        found |= _bounds_on(branch.formulation, identifier)
    return found


def _margin(tolerance: float, values: Any) -> float:
    """``tolerance`` relative to the largest finite magnitude of ``values``;
    0 where none is finite."""
    sizes = np.abs(np.asarray(values, dtype=float))
    sizes = sizes[np.isfinite(sizes)]
    return tolerance * float(sizes.max()) if sizes.size else 0.0


#: Samples of the search interval where a source has a value at neither
#: end, in ``NumericalInverse._valued``.
_VALUED_SAMPLES = 1025


def _toward_a_value(forward: Callable[[Any], Any], none: float, some: float) -> float:
    """The float next to the values missing from ``none`` (where the source
    has no value) toward ``some`` (where it has one), by bisection."""
    while True:
        middle = none / 2 + some / 2
        if middle in (none, some):
            return some
        if np.isnan(forward(np.array([middle]))[0]):
            none = middle
        else:
            some = middle


@dataclass(frozen=True)
class NumericalInverse:
    """The inverse of a formulation, solved numerically.

    Evaluable like a formulation (see :func:`nomogram.comparison.compare`
    and :func:`~nomogram.comparison.compose`). :func:`invert` builds it
    only for a source monotonic over the search interval: proven, or
    found so on samples when no proof concludes (``monotonicity``).

    :meth:`solutions` gives the set of solutions of each target over the
    search interval (a :class:`SolutionSet`): one point; the interval of a
    constant branch of a piecewise definition (a plateau,
    ``monotonicity.plateaus``), when the target equals its value within
    :data:`PLATEAU_TOLERANCE`; two points, within a step back at a
    junction (``monotonicity.steps``, as far as :func:`invert` accepts
    it), one of them the junction itself where it holds a value of its
    own, about ``monotonicity.widths`` apart (the step over the smaller
    slope at the junction, which the slopes further away may widen); or
    none, beyond the images
    of the ends of the search interval and within a gap where the source
    jumps forward. The validity domains then cut the set, as
    the ``outside`` option says.

    :meth:`evaluate` gives the solution where it is one point. Where the
    solutions form an interval, it gives NaN, with a
    :class:`~nomogram.model.RootWarning` pointing to :meth:`solutions`,
    whatever the ``outside`` option, unless the domains cut the interval
    down to one point; within a step back, one of the two solutions,
    which the bisection finds by following the direction proven; NaN
    beyond the image, and, with a :class:`~nomogram.model.RootWarning`,
    within a gap.

    Attributes
    ----------
    key, label : str
        Identification.
    output, input : Variable
        The solved variable and the new input.
    source : Formulation
        The formulation inverted.
    search : tuple of float
        Finite interval of the source's input searched, in its unit. An end
        where the source has no value is moved, by bisection toward the
        other end (toward the outermost of samples between them where it
        has a value, when it has none at either end), to a value where it
        has one. A stretch inside without a value is not crossed: a target
        beyond it may be taken for one within a gap.
    derivation : Derivation
        Origin, with ``method="numerical inversion"``.
    references : tuple of str
        The references of the source.
    monotonicity : Monotonicity or None
        The monotonicity of the source over the search interval, as
        :func:`invert` checked it; ``None`` for an inverse built directly,
        whose monotonicity nobody checked: it is then examined at the first
        evaluation, for its plateaus and steps back, when the source has a
        piecewise definition (some seconds for the longest of the
        catalog), and again when the search interval is not the one it
        was examined over.
    """

    key: str
    label: str
    output: Variable
    input: Variable
    source: Formulation
    search: tuple[float, float]
    derivation: Derivation
    references: tuple[str, ...] = field(default=())
    monotonicity: Monotonicity | None = None

    @property
    def inputs(self) -> tuple[Variable, ...]:
        """The single input, as for a formulation."""
        return (self.input,)

    @cached_property
    def _verdict(self) -> Monotonicity:
        """The monotonicity of the source over the search interval: as
        :func:`invert` checked it, or examined now (an inverse built
        directly, or whose search interval was replaced)."""
        import sympy

        x = self.source.inputs[0].identifier
        given = self.monotonicity
        if given is not None and tuple(given.over.get(x, ())) == tuple(self.search):
            return given
        if not self.source.sympy_expression.has(sympy.Piecewise):
            # No plateau nor step back is seen without a piecewise
            # definition (one hidden in a function, such as Abs, is not).
            reason = "not examined: no piecewise definition"
        else:
            try:
                return monotonicity(self.source, x, self.search)
            except ValueError as error:
                reason = f"not examined: {error}"
        return Monotonicity(
            "unproven", None, x, MappingProxyType({x: self.search}), reason
        )

    @cached_property
    def _valued(self) -> tuple[float, float]:
        """The search interval where the source has a value: an end where
        it has none (an interval wider than its domain) moved, by bisection
        toward the other end, to a float where it has one, the nearest where
        the values missing are next to that end. Where the source has a
        value at neither end, each end is moved toward the outermost of
        ``_VALUED_SAMPLES`` evenly spaced samples where it has one; with
        none, an :class:`InversionError`. Left as it is where the interval
        is not finite."""
        forward = _forward(self.source)
        ends = list(self.search)
        missing = np.isnan(forward(np.array(ends)))
        if not missing.any() or not np.isfinite(ends).all():
            return self.search
        if missing.all():
            samples = np.linspace(ends[0], ends[1], _VALUED_SAMPLES)
            valued = np.flatnonzero(~np.isnan(forward(samples)))
            if not valued.size:
                msg = (
                    f"{self.key}: the source has no value at the ends of the "
                    f"search interval {self.search}, nor at "
                    f"{_VALUED_SAMPLES} points between them: give a search "
                    "interval where it has one"
                )
                raise InversionError(msg)
            lowest, highest = samples[valued[0]], samples[valued[-1]]
            return (
                _toward_a_value(forward, ends[0], float(lowest)),
                _toward_a_value(forward, ends[1], float(highest)),
            )
        k = int(np.flatnonzero(missing)[0])
        ends[k] = _toward_a_value(forward, ends[k], ends[1 - k])
        return ends[0], ends[1]

    def _target(
        self,
        inputs: Mapping[str, Any],
        outside: Outside,
        basis: Basis,
        scale: ScaleConversion,
    ) -> Any:
        """The targets, in the unit and on the scale of the source's output."""
        _check_options(outside, basis, scale)
        if set(inputs) != {self.input.identifier}:
            msg = f"{self.key}: expected the input {self.input.identifier}"
            raise TypeError(msg)
        units = semantic_catalog().units
        given = _unmasked(inputs[self.input.identifier])
        if scale == "ignore":
            _check_given(self.key, self.input, given)
        target_scale = self.input.scale
        if (
            scale == "convert"
            and target_scale is not None
            and not target_scale.is_reference
        ):
            # The target is given on the reference scale: the source computes
            # on its own.
            target_scale.check_convertible()
            table = units[str(target_scale.unit)].pint
            on_scale, failed = target_scale.from_reference(
                convert(given, table).magnitude
            )
            _flag_beyond(
                self.key, [(self.input.identifier, target_scale, failed)], outside
            )
            given = Q_(on_scale, table)
        return np.asarray(
            convert(given, units[self.input.unit].pint).magnitude, dtype=float
        )

    def _from_source(
        self, values: Any, outside: Outside, scale: ScaleConversion
    ) -> tuple[Any, Any]:
        """Values of the source's input, in the output's unit, on the reference scale.

        Returns them, NaN beyond a scale conversion, and where they are so.
        """
        units = semantic_catalog().units
        source_input = self.source.inputs[0]
        quantity = Q_(values, units[source_input.unit].pint)
        failed = np.zeros(np.shape(values), dtype=bool)
        scale_of_source = source_input.scale
        if (
            scale == "convert"
            and scale_of_source is not None
            and not scale_of_source.is_reference
        ):
            scale_of_source.check_convertible()
            table = units[str(scale_of_source.unit)].pint
            on_scale = convert(quantity, table).magnitude
            on_reference = scale_of_source.to_reference(on_scale)
            failed = np.isnan(on_reference) & ~np.isnan(on_scale)
            _flag_beyond(
                self.key, [(self.output.identifier, scale_of_source, failed)], outside
            )
            quantity = Q_(on_reference, table)
        result = np.asarray(
            convert(quantity, units[self.output.unit].pint).magnitude, dtype=float
        )
        return result, failed

    def _sets(self, target: Any) -> _Sets:
        """The solutions of each target over the search interval, before the domains."""
        forward = _forward(self.source)
        verdict = self._verdict
        x = self.source.inputs[0].identifier
        sets = _Sets(target.size)
        start, stop = self.search
        ends = forward(np.array(self._valued))
        # The direction proven, which steps back at junctions may hide from
        # the ends alone.
        increasing = (
            verdict.direction == "increasing"
            if verdict.direction is not None
            else bool(ends[1] > ends[0])
        )
        known = ~np.isnan(target)
        sets.state[~known] = "undefined"
        solved, found, gap = self._segment(forward, target, self._valued, increasing)
        point = known & found
        sets.gap = known & gap
        sets.put(point, "point", solved[point], solved[point])
        sets.solved = np.where(point, solved, np.nan)
        # Within a step back, the solutions interval by interval between the
        # junctions that step back, over each of which the source is monotonic.
        cuts = sorted(verdict.steps)
        segments = list(pairwise([self._valued[0], *cuts, self._valued[1]]))
        # A column by interval between junctions, then by junction, for a
        # junction that holds a value of its own.
        points = np.full((target.size, len(segments) + len(cuts)), np.nan)
        within = np.zeros(target.size, dtype=bool)
        for cut in cuts:
            near = forward(
                np.array([np.nextafter(cut, -np.inf), cut, np.nextafter(cut, np.inf)])
            )
            margin = _margin(PLATEAU_TOLERANCE, near)
            within |= (target >= np.nanmin(near) - margin) & (
                target <= np.nanmax(near) + margin
            )
        rows = np.flatnonzero(known & within)
        if rows.size:
            self._across_steps(forward, target, rows, cuts, increasing, sets, points)
        # On a plateau, the interval of its branch.
        reached = ~np.isnan(points)
        beyond = forward(
            np.array([np.nextafter(start, -np.inf), np.nextafter(stop, np.inf)])
        )
        for plateau in verdict.plateaus:
            lowest, highest = plateau.value
            margin = PLATEAU_TOLERANCE * max(abs(lowest), abs(highest))
            rows = known & (target >= lowest - margin) & (target <= highest + margin)
            if not rows.any():
                continue
            value = lowest if lowest == highest else plateau.value
            at_ends = forward(np.array([plateau.low, plateau.high]))
            joined = (at_ends >= lowest - margin) & (at_ends <= highest + margin)
            closed = (
                plateau.low_closed or bool(joined[0]),
                plateau.high_closed or bool(joined[1]),
            )
            where = (
                f"{float(target[np.flatnonzero(rows)[0]])!r} is the value of "
                f"{self.source.key} on {'[' if closed[0] else '('}{plateau.low!r}, "
                f"{plateau.high!r}{']' if closed[1] else ')'}, {value!r}"
            )
            # The interval between junctions that holds the plateau, and the
            # solutions in the others.
            own = int(np.searchsorted(cuts, plateau.low, side="right"))
            others = np.delete(reached, own, axis=1).any(axis=1)
            for row in np.flatnonzero(rows & others):
                other = int(np.flatnonzero(np.delete(reached[row], own))[0])
                other += other >= own
                at = float(points[row, other])
                span = (plateau.high, at) if at > plateau.high else (at, plateau.low)
                crossed = [repr(c) for c in cuts if span[0] <= c <= span[1]]
                steps = "step back" if len(crossed) == 1 else "steps back"
                sets.why[int(row)] = (
                    f"{where}, and is reached across the {steps} at {x} = "
                    f"{', '.join(crossed)}, at {x} = {at!r}: an interval and a "
                    "point, not represented"
                )
            for row in np.flatnonzero(rows & (sets.state == "interval")):
                sets.why[int(row)] = f"{where}, and on another plateau: not represented"
            # An end of the search interval is searched where the source keeps
            # the value of the plateau beyond it.
            keeps = (beyond >= lowest - margin) & (beyond <= highest + margin)
            searched = (
                plateau.low == start
                and closed[0]
                and bool(keeps[0])
                and self._constant_beyond(start, -np.inf),
                plateau.high == stop
                and closed[1]
                and bool(keeps[1])
                and self._constant_beyond(stop, np.inf),
            )
            sets.put(rows, "interval", plateau.low, plateau.high, closed, searched)
            sets.solved[rows] = np.nan
        return sets

    def _across_steps(
        self,
        forward: Callable[[Any], Any],
        target: Any,
        rows: Any,
        cuts: list[float],
        increasing: bool,
        sets: _Sets,
        points: Any,
    ) -> None:
        """The sets of the rows within the amplitude of a step back: the
        solution in each interval between junctions that step back, two at
        most, in ``points`` by interval."""
        x = self.source.inputs[0].identifier
        values = target[rows]
        bounds = [self._valued[0], *cuts, self._valued[1]]
        sides = [self._junction_side(forward, cut) for cut in cuts]
        for j, (low, high) in enumerate(pairwise(bounds)):
            # Each junction belongs to the branch that holds it: the side
            # whose value it takes, or neither.
            if j > 0 and sides[j - 1] != "after":
                low = float(np.nextafter(low, np.inf))
            if j < len(cuts) and sides[j] != "before":
                high = float(np.nextafter(high, -np.inf))
            solved, found, _ = self._segment(
                forward, values, (low, high), increasing, PLATEAU_TOLERANCE
            )
            points[rows, j] = np.where(found, solved, np.nan)
        # A junction whose value is its own: a solution where it is the target.
        for i, (cut, side) in enumerate(zip(cuts, sides, strict=True)):
            if side is None:
                at = float(forward(np.array([cut]))[0])
                hit = np.abs(values - at) <= PLATEAU_TOLERANCE * np.abs(values)
                points[rows, len(cuts) + 1 + i] = np.where(hit, cut, np.nan)
        here = ~np.isnan(points[rows])
        count = here.sum(axis=1)
        lowest = np.where(here, points[rows], np.inf).min(axis=1)
        highest = np.where(here, points[rows], -np.inf).max(axis=1)
        # One solution: the bisection over the whole interval found it, and
        # a solution it found stays one.
        main = sets.solved[rows]
        count = np.where((count == 0) & np.isfinite(main), 1, count)
        some = count > 0
        lowest = np.where((count == 1) & np.isfinite(main), main, lowest)
        highest = np.where((count == 1) & np.isfinite(main), main, highest)
        sets.state[rows] = np.where(
            count >= 2, "pair", np.where(some, "point", "empty")
        )
        sets.low[rows] = np.where(some, lowest, np.nan)
        sets.high[rows] = np.where(some, highest, np.nan)
        sets.low_closed[rows] = sets.high_closed[rows] = some
        sets.low_searched[rows] = sets.high_searched[rows] = False
        sets.gap[rows] &= ~some
        # What evaluate gives: the solution of the whole bisection if it found
        # one, either side.
        sets.solved[rows] = np.where(
            np.isfinite(main) & some, main, np.where(some, lowest, np.nan)
        )
        for many in np.flatnonzero(count > 2):
            between = ", ".join(
                repr(c) for c in cuts if lowest[many] <= c <= highest[many]
            )
            sets.why[int(rows[many])] = (
                f"{float(values[many])!r} has more than two solutions, across the "
                f"steps back at {x} = {between}"
            )

    @cached_property
    def _definitions(self) -> tuple[Any, ...] | None:
        """The piecewise definitions of the source, as :func:`_split` gives them."""
        return _split(self.source)

    @cached_property
    def _junctions(self) -> Any:
        """The finite ends of the conditions of the branches, sorted; None
        where a condition cannot be split."""
        return _junction_points(self._definitions)

    @cached_property
    def _jumps(self) -> tuple[Any, Any]:
        """The junctions where the source jumps forward by more than
        ``COLLAPSE`` of its value there, sorted, and that share of the
        value: a jump small beside the range over the search interval is
        one all the same. Next to a zero of the source, where the rounding
        of terms that cancel is a large share of the value, a jump no
        larger than the change over a relative step of
        ``JUNCTION_TOLERANCE`` on the input is that rounding."""
        forward = _forward(self.source)
        cuts, scales = [], []
        for cut, jump in sorted(self._verdict.jumps.items()):
            near = np.array([np.nextafter(cut, -np.inf), np.nextafter(cut, np.inf)])
            at_near = forward(near)
            aside = near + JUNCTION_TOLERANCE * abs(cut) * np.array([-1.0, 1.0])
            rounding = float(np.max(np.abs(forward(aside) - at_near)))
            scale = COLLAPSE * float(np.max(np.abs(at_near)))
            if jump > scale and not jump <= rounding:
                cuts.append(cut)
                scales.append(scale)
        return np.array(cuts), np.array(scales)

    def _branch_at(self, point: float) -> Any:
        """The source's expression at a value of its input, each piecewise
        definition replaced by the branch whose condition holds there, by
        the conditions as :func:`~nomogram.monotonicity.monotonicity` reads
        them, outer definition first: one nested in a branch that does not
        hold needs none. None where a definition left has no branch that
        holds, or where a condition cannot be split."""
        import sympy

        from nomogram.monotonicity import _branches

        if self._definitions is None:
            return None
        nodes, pieces, values, symbol = self._definitions
        chosen = {}
        for node, branches in zip(nodes, pieces, strict=True):
            one = _branches([node], [branches], (symbol,), ((point, point),), values)
            if one is not None:
                chosen.update(one)
        branch = self.source.sympy_expression
        # A definition nested in a branch is replaced once its parent is.
        for _ in range(len(nodes)):
            branch = branch.xreplace(chosen)
        return None if branch.has(sympy.Piecewise) else branch

    def _junction_side(self, forward: Callable[[Any], Any], cut: float) -> str | None:
        """The side of a junction that steps back that holds it:
        ``"before"`` or ``"after"``, by the conditions of the branches; None
        where neither does, the junction holding a value of its own (a
        branch that holds only there, or definitions that change there, one
        holding it before and another after) or none (no branch holds
        there). A
        branch that holds only there, of the value of a side within
        :data:`PLATEAU_TOLERANCE` and the change over a float either side,
        belongs to that side."""
        points = [np.nextafter(cut, -np.inf), cut, np.nextafter(cut, np.inf)]
        before, at, after = (self._branch_at(float(p)) for p in points)
        if at is None:
            return None
        if at == before and at != after:
            return "before"
        if at == after and at != before:
            return "after"
        near = forward(
            np.array(
                [
                    np.nextafter(points[0], -np.inf),
                    *points,
                    np.nextafter(points[2], np.inf),
                ]
            )
        )
        margin = max(
            _margin(PLATEAU_TOLERANCE, near[1:4]),
            4 * abs(float(near[1] - near[0])),
            4 * abs(float(near[4] - near[3])),
        )
        gaps = abs(float(near[2] - near[1])), abs(float(near[2] - near[3]))
        if not (gaps[0] <= margin or gaps[1] <= margin):
            return None
        return "after" if gaps[1] < gaps[0] else "before"

    def _constant_beyond(self, end: float, outward: float) -> bool:
        """Whether the branch that holds just beyond an end of the search
        interval, by its condition, is constant in the input: the value of
        a plateau goes on beyond the end only then, though a side reaching
        it continuously takes it at the end."""
        import sympy

        branch = self._branch_at(float(np.nextafter(end, outward)))
        if branch is None:
            return False
        symbol = sympy.Symbol(self.source.inputs[0].identifier, real=True)
        return bool(sympy.diff(branch, symbol) == 0)

    def _segment(
        self,
        forward: Callable[[Any], Any],
        target: Any,
        ends: tuple[float, float],
        increasing: bool,
        tolerance: float = 0.0,
    ) -> tuple[Any, Any, Any]:
        """The solution of each target over an interval where the source is
        monotonic, where it is one, and where the target lies in a gap.

        A target is reached between the images of the ends, within
        ``tolerance`` of them, relative. Within a gap where the source jumps
        forward, the bisection ends on the jump: the source changes over the
        last bracket more than ``COLLAPSE`` times the range of its finite
        values over the search interval (of its value there, at a junction
        where it is known to jump), and the bracket holds an end of
        the conditions of its branches, or a side without value, or the
        change is more than four times that over either bracket of the same
        width at least a float away, as a source steep but continuous does
        not, but for the bracket next to an end without a finite image. A
        solution there only where the source takes the target at a side,
        within :data:`PLATEAU_TOLERANCE`.
        """
        low, high = ends
        solved, below, above = _bisect(forward, target, low, high, increasing)
        images = forward(np.array(ends))
        first, last = images if increasing else images[::-1]
        margin = _margin(tolerance, images)
        reached = (target >= first - margin) & (target <= last + margin)
        whole = forward(np.array(self._valued))
        if not np.isfinite(whole).all():
            grid = forward(np.linspace(*self._valued, 101))
            grid = grid[np.isfinite(grid)]
            whole = np.array([grid.min(), grid.max()] if grid.size else [0.0, 0.0])
        scale: Any = COLLAPSE * abs(float(whole[1] - whole[0]))
        cuts, shares = self._jumps
        if cuts.size:
            first = np.searchsorted(cuts, below)
            held = first < np.searchsorted(cuts, above, side="right")
            own = shares[np.minimum(first, cuts.size - 1)]
            scale = np.where(held, np.minimum(own, scale), scale)
        with np.errstate(invalid="ignore"):
            at_below, at_above = forward(below), forward(above)
            width = above - below
            change = np.abs(at_above - at_below)
            # Either side, over a bracket of the same width a width away, at
            # least a float (past a junction that holds a value of its own,
            # the floats twice as close below a power of two): a source steep
            # but continuous (1/x next to 0) changes within a factor four as
            # much there. A side without value is left out; two, a jump.
            left = np.minimum(below - width, np.nextafter(below, -np.inf))
            further_left = np.minimum(below - 2 * width, np.nextafter(left, -np.inf))
            right = np.maximum(above + width, np.nextafter(above, np.inf))
            further_right = np.maximum(above + 2 * width, np.nextafter(right, np.inf))
            beside = np.fmax(
                np.abs(forward(left) - forward(further_left)),
                np.abs(forward(further_right) - forward(right)),
            )
            jump = ~(change <= 4 * beside)
            # An end of the conditions in the bracket, a float either side: a
            # jump there, though another jump or a pole may be as close.
            if self._junctions is not None:
                lows = np.searchsorted(self._junctions, np.nextafter(below, -np.inf))
                highs = np.searchsorted(
                    self._junctions, np.nextafter(above, np.inf), side="right"
                )
                jump |= highs > lows
            # Collapsed too where a side has no value (a junction that no
            # branch holds): a solution only where the other side is the target.
            collapsed = ~(change <= scale) & jump
            close = PLATEAU_TOLERANCE * np.abs(target)
            on_above = collapsed & (np.abs(at_above - target) <= close)
            on_below = collapsed & ~on_above & (np.abs(at_below - target) <= close)
        solved = np.where(on_above, above, np.where(on_below, below, solved))
        found = reached & (~collapsed | on_above | on_below)
        return solved, found, reached & collapsed & ~found

    def _outside_at(self, values: Any, target: Any, basis: Basis) -> Any:
        """Where values of the solved variable, with their targets, are outside."""
        source_input = self.source.inputs[0]
        given = {source_input.identifier: values, self.source.output.identifier: target}
        # The bounds of the kinds of its own variables, which may be
        # narrower than those of the source's: as a closed form would apply.
        return (
            self.source.outside_mask(given, basis)
            | _beyond_kind(self.input, target)
            | _beyond_kind(self.output, values, source_input.unit)
        )

    def _cut(
        self,
        ends: tuple[float, float],
        closed: tuple[bool, bool],
        target: float,
        basis: Basis,
    ) -> tuple[str, float, float, bool, bool]:
        """The part of an interval of solutions the domains admit, for one target.

        Returns its state (``"interval"``, ``"point"``, ``"outside"``, or
        ``"split"`` when it falls in several parts), its ends and whether
        they are closed. The admitted values change at a bound: of a
        domain on the solved variable, the target for a relative bound, a
        bound of a kind; elsewhere (a bound widened by its tolerance, a
        domain of a part, a bound on another scale), where samples show it,
        from just beyond the rounding of each bound, found by bisection. Two
        changes between adjacent samples are not seen.
        """
        source_input = self.source.inputs[0]
        low, high = ends
        candidates = {
            low,
            high,
            target,
            *_bounds_on(self.source, source_input.identifier),
        }
        for variable in (source_input, self.output):
            bounds = variable.kind_bounds
            if bounds is not None:
                candidates.update(
                    _converted_bounds(
                        bounds.low, bounds.high, bounds.unit, source_input.unit
                    )
                )
        points = np.array(
            sorted(c for c in candidates if math.isfinite(c) and low <= c <= high)
        )

        def beyond(values: Any) -> Any:
            return self._outside_at(values, np.full(np.shape(values), target), basis)

        if points.size > 1:
            # Between two points, samples from just beyond the rounding of a
            # bound (BOUND_TOLERANCE) next to each: a change next to a point (a
            # bound widened by its tolerance, that of a part) is seen, the
            # rounding of a bound at the point itself is not.
            offset = 10 * BOUND_TOLERANCE * max(float(np.max(np.abs(points))), 1.0)
            samples = np.linspace(points[:-1], points[1:], 11)
            samples[0] = np.minimum(points[:-1] + offset, samples[1])
            samples[-1] = np.maximum(points[1:] - offset, samples[-2])
            flags = beyond(samples)
            changes = flags[1:] != flags[:-1]
            if changes.any():
                below, above = samples[:-1][changes], samples[1:][changes]
                side = flags[:-1][changes]
                for _ in range(64):
                    middle = (below + above) / 2
                    same = beyond(middle) == side
                    below = np.where(same, middle, below)
                    above = np.where(same, above, middle)
                points = np.union1d(points, np.concatenate([below, above]))
        # Each point, and each open interval between two that holds a float.
        parts: list[tuple[float, float]] = []
        for here, after in zip(points, [*points[1:], np.nan], strict=True):
            parts.append((float(here), float(here)))
            if np.nextafter(here, np.inf) < after:
                parts.append((float(here), float(after)))
        admitted = ~beyond(np.array([(a + b) / 2 for a, b in parts]))
        admitted[0] &= closed[0]
        admitted[-1] &= closed[1]
        kept = np.flatnonzero(admitted)
        if kept.size == 0:
            return "outside", math.nan, math.nan, False, False
        if kept[-1] - kept[0] + 1 != kept.size:
            return "split", low, high, closed[0], closed[1]
        (start, first_end), (last_start, stop) = parts[kept[0]], parts[kept[-1]]
        state = "point" if start == stop else "interval"
        return state, start, stop, start == first_end, last_start == stop

    def _domains(self, sets: _Sets, target: Any, basis: Basis) -> tuple[_Sets, Any]:
        """The sets cut by the domains of ``basis`` and the bounds of kinds.

        Returns them, and where a part of a set was cut away.
        """
        cut = sets.copy()
        point = sets.state == "point"
        pair = sets.state == "pair"
        some = point | pair
        low_out = np.zeros(target.size, dtype=bool)
        high_out = np.zeros(target.size, dtype=bool)
        low_out[some] = self._outside_at(sets.low[some], target[some], basis)
        high_out[pair] = self._outside_at(sets.high[pair], target[pair], basis)
        gone = (point & low_out) | (pair & low_out & high_out)
        cut.put(gone, "outside", np.nan, np.nan, (False, False))
        for kept, out in (
            (sets.high, low_out & ~high_out),
            (sets.low, high_out & ~low_out),
        ):
            rows = pair & out
            cut.put(rows, "point", kept[rows], kept[rows])
            cut.solved[rows] = kept[rows]
        leaving = low_out | high_out
        interval = sets.state == "interval"
        interval[list(sets.why)] = False
        for value in np.unique(target[interval]):
            rows = interval & (target == value)
            row = int(np.flatnonzero(rows)[0])
            ends = (float(sets.low[row]), float(sets.high[row]))
            closed = (bool(sets.low_closed[row]), bool(sets.high_closed[row]))
            state, low, high, low_closed, high_closed = self._cut(
                ends, closed, float(value), basis
            )
            if state == "split":
                for each in np.flatnonzero(rows):
                    cut.why[int(each)] = (
                        f"the solutions of {float(value)!r}, on [{ends[0]!r}, "
                        f"{ends[1]!r}], fall in several parts of the "
                        f"{_DOMAIN[basis]} domains of {self.source.key}: not represented"
                    )
                leaving |= rows
                continue
            searched = (
                bool(sets.low_searched[row]) and low == ends[0],
                bool(sets.high_searched[row]) and high == ends[1],
            )
            cut.put(rows, state, low, high, (low_closed, high_closed), searched)
            if (state, low, high, low_closed, high_closed) != (
                "interval",
                *ends,
                *closed,
            ):
                leaving |= rows
        return cut, leaving

    def solutions(
        self,
        *,
        outside: Outside = "nan",
        basis: Basis = "all",
        scale: ScaleConversion = "convert",
        **inputs: Any,
    ) -> SolutionSet:
        """The set of solutions of each target, over the search interval.

        Parameters
        ----------
        outside : {"nan", "warn", "raise", "ignore"}
            What the validity domains of the source, and the bounds of the
            kinds, do to a set: with ``"nan"`` (default), they cut it, by
            their fixed and relative bounds, a set wholly outside becoming
            ``"outside"``; with ``"warn"``, a
            :class:`~nomogram.model.ValidityWarning` when a part of a set
            is outside, the sets left whole; with ``"raise"``, an
            :class:`~nomogram.model.OutOfDomainError` then; with
            ``"ignore"``, neither cut nor message.
        basis : {"all", "physical"}
            Which domains of the source apply.
        scale : {"convert", "ignore"}
            As for :meth:`evaluate`.
        **inputs : pint.Quantity
            The one input, by identifier.

        Returns
        -------
        SolutionSet
            The sets, of the shape of the input.

        Raises
        ------
        TypeError
            If the input is missing or unexpected.
        ValueError
            If ``outside``, ``basis`` or ``scale`` is not one of its values.
        OutOfDomainError
            With ``outside="raise"``, if a part of a set is outside a
            domain, or a value beyond a scale conversion.
        InversionError
            If the solutions of a target are none of the sets represented:
            the interval of a plateau with a point across a step back, more
            than two points across steps back, or, with ``outside="nan"``,
            an interval the domains split in several parts. If the source
            has a value at neither end of the search interval nor at any of
            the samples between them, as for :meth:`evaluate`.
        ScaleConversionError
            As for :meth:`evaluate`.
        """
        target = self._target(inputs, outside, basis, scale)
        flat = target.ravel()
        sets = self._sets(flat)
        if outside != "ignore":
            cut, leaving = self._domains(sets, flat, basis)
            if outside == "nan":
                sets = cut
            elif leaving.any():
                message = (
                    f"{self.key}: {int(leaving.sum())} set(s) of solutions partly "
                    f"or wholly outside the {_DOMAIN[basis]} domain of {self.source.key}"
                )
                if outside == "raise":
                    raise OutOfDomainError(message)
                warnings.warn(message, ValidityWarning, stacklevel=2)
        if sets.why:
            msg = f"{self.key}: {sets.why[min(sets.why)]}"
            raise InversionError(msg)
        ends, failed = self._from_source(
            np.concatenate([sets.low, sets.high]), outside, scale
        )
        low, high = ends[: flat.size], ends[flat.size :]
        failed_low, failed_high = failed[: flat.size], failed[flat.size :]
        # An interval partly beyond the conversion keeps its part within,
        # each end cut there closed and not searched.
        for row in np.flatnonzero(
            (sets.state == "interval") & (failed_low ^ failed_high)
        ):
            carried = self._carried(float(sets.low[row]), float(sets.high[row]))
            if carried is None:
                continue
            for cut, side, flags in (
                (failed_low[row], 0, (sets.low_closed, sets.low_searched)),
                (failed_high[row], 1, (sets.high_closed, sets.high_searched)),
            ):
                if cut:
                    (low, high)[side][row] = carried[side]
                    flags[0][row], flags[1][row] = True, False
            failed_low[row] = failed_high[row] = False
        undefined = failed_low | failed_high
        state = np.where(undefined, "undefined", sets.state)
        low = np.where(undefined, np.nan, low)
        high = np.where(undefined, np.nan, high)
        unit = semantic_catalog().units[self.output.unit].pint

        def shaped(values: Any) -> Any:
            values = np.array(values).reshape(target.shape)
            if values.ndim == 0:
                return values.item()
            values.flags.writeable = False
            return values

        return SolutionSet(
            state=shaped(state),
            low=Q_(shaped(low), unit),
            high=Q_(shaped(high), unit),
            low_closed=shaped(sets.low_closed & ~undefined),
            high_closed=shaped(sets.high_closed & ~undefined),
            low_searched=shaped(sets.low_searched & ~undefined),
            high_searched=shaped(sets.high_searched & ~undefined),
        )

    def _carried(self, low: float, high: float) -> tuple[float, float] | None:
        """An interval of the source's input carried to the reference scale,
        in the output's unit, without its part beyond the conversion; None
        when no value of it converts."""
        units = semantic_catalog().units
        source_input = self.source.inputs[0]
        definition = source_input.scale
        if definition is None:
            return None
        table = units[str(definition.unit)].pint
        on_scale = convert(
            Q_(np.array([low, high]), units[source_input.unit].pint), table
        ).magnitude
        carried = definition.interval_to_reference(*(float(v) for v in on_scale))
        if carried is None:
            return None
        result = convert(Q_(np.array(carried), table), units[self.output.unit].pint)
        return float(result.magnitude[0]), float(result.magnitude[1])

    def evaluate(
        self,
        *,
        outside: Outside = "nan",
        basis: Basis = "all",
        scale: ScaleConversion = "convert",
        **inputs: Any,
    ) -> Any:
        """Solve for the output, by vectorised bisection.

        Parameters
        ----------
        outside : {"nan", "warn", "raise", "ignore"}
            Behaviour outside the validity domains of the source, and
            beyond a scale conversion (NaN whatever the option), as for
            :meth:`~nomogram.model.Formulation.evaluate`. With ``"nan"``,
            the domains cut the set of solutions before it is looked at, so
            that an interval they cut down to one point gives that point.
        basis : {"all", "physical"}
            Which domains of the source apply.
        scale : {"convert", "ignore"}
            With ``"convert"`` (default), the input is taken on the
            reference scale of its kind and converted to the scale of the
            source's output, and the result converted from the scale of
            the source's input to the reference scale; ``"ignore"`` uses
            values as they are.
        **inputs : pint.Quantity
            The one input, by identifier.

        Returns
        -------
        pint.Quantity
            The result, in the output unit; NaN where the input is beyond
            the image of the search interval, and where its solutions form
            an interval, are none, or are none of the sets
            :meth:`solutions` represents; within a step back, one of its
            two solutions.

        Raises
        ------
        TypeError
            If the input is missing or unexpected.
        ValueError
            If ``outside``, ``basis`` or ``scale`` is not one of its values.
        OutOfDomainError
            With ``outside="raise"``, if a result is outside a domain, or
            a value beyond a scale conversion; never for a target whose
            solutions form an interval, which gives NaN.
        InversionError
            If the source has a value at neither end of the search interval
            nor at any of the samples between them.
        ScaleConversionError
            With ``scale="convert"``, if a scale cannot be converted; with
            ``scale="ignore"``, if the input is not written as its scale
            writes it: with a unit on a scale of numbers (Practical
            Salinity), bare on a scale in per mille (Knudsen salinity).

        Warns
        -----
        RootWarning
            Where the solutions of a target form an interval (a plateau of
            the source), or are none of the sets :meth:`solutions`
            represents; and within a gap of the image where the source
            jumps forward.
        """
        target = self._target(inputs, outside, basis, scale)
        flat = target.ravel()
        sets = self._sets(flat)
        if outside == "nan":
            sets = self._domains(sets, flat, basis)[0]
        source_input = self.source.inputs[0]
        gap = sets.gap & (sets.state == "empty")
        if gap.any():
            message = (
                f"{self.key}: NaN for {int(gap.sum())} within a gap of the "
                f"image of {self.source.key}, which jumps forward there: no "
                f"value of {source_input.identifier} gives them"
            )
            warnings.warn(message, RootWarning, stacklevel=2)
        unrepresented = np.zeros(flat.size, dtype=bool)
        unrepresented[list(sets.why)] = True
        several = (sets.state == "interval") & ~unrepresented
        if several.any():
            message = (
                f"{self.key}: NaN for {int(several.sum())} target(s) whose "
                f"solutions are not one point (a plateau of {self.source.key}): "
                "solutions() gives them"
            )
            warnings.warn(message, RootWarning, stacklevel=2)
        if unrepresented.any():
            message = (
                f"{self.key}: NaN for {int(unrepresented.sum())} target(s) whose "
                f"solutions are none of the sets solutions() represents: "
                f"{sets.why[min(sets.why)]}"
            )
            warnings.warn(message, RootWarning, stacklevel=2)
        several |= unrepresented
        solved = np.where(
            sets.state == "point",
            sets.low,
            np.where(sets.state == "pair", sets.solved, np.nan),
        )
        solved[unrepresented] = np.nan
        if outside in ("warn", "raise"):
            mask = self._outside_at(solved, flat, basis) & ~several
            if mask.any():
                message = f"{self.key}: {int(mask.sum())} value(s) outside the {_DOMAIN[basis]} domain of {self.source.key}"
                if outside == "raise":
                    raise OutOfDomainError(message)
                warnings.warn(message, ValidityWarning, stacklevel=2)
        result = self._from_source(solved, outside, scale)[0].reshape(target.shape)
        magnitude = result.item() if result.ndim == 0 else result
        return Q_(magnitude, semantic_catalog().units[self.output.unit].pint)


def invert(
    formulation: Formulation,
    solve_for: str,
    *,
    output: Variable,
    input: Variable,
    key: str | None = None,
    label: str | None = None,
    method: Method = "auto",
    search: tuple[float, float] | None = None,
    step_back: float | None = None,
) -> Formulation | NumericalInverse:
    """Invert a formulation of one input.

    Parameters
    ----------
    formulation : Formulation
        The formulation y = f(x).
    solve_for : str
        Identifier of its input x, which becomes the output.
    output : Variable
        The new output (x's identifier, kind and unit; K and degC are
        interchangeable for the temperature of a numerical value
        equation, while a quantity equation keeps the unit of x).
    input : Variable
        The new input, in the unit of the formulation's output.
    key, label : str, optional
        Identification of the result; derived from the source otherwise.
    method : {"auto", "symbolic", "numerical"}
        ``"auto"`` tries a closed form, then falls back to numerical
        inversion; the others force one method. A closed form is kept
        only if the source is strictly monotonic (proven, or checked on
        samples when no proof concludes and none refutes over the parts
        of the interval: strictly monotonic on them, and never stepping
        back next to the ends, sampled as many times, the ends included
        where it is finite) over the smallest interval
        holding the values its validity domains admit on x: the domains
        its citations state (those of one citation apply together, widened
        by their tolerance),
        within its physical domains and the bounds of its kind where they
        bound it on both sides; where these leave an end open, the values
        of x whose image the domains on y admit, as a grid finds them. An
        infinite end is checked as far
        as ordinary values (5 to 35 in the unit of the input, 278.15 to
        308.15 in K, those degrees in rad) and at least as far beyond the other end as they
        are wide, and further where ``search`` reaches; without a domain,
        over those values and ``search``. Where the domains admit no
        value of x, or a single one, there is none, and every method
        raises an error without ``search``. The solution is picked on
        samples inside that interval. A piecewise definition has a
        closed form only if each branch is strictly monotonic on its
        interval (an infinite end checked at least as far beyond the
        other end as that interval is wide, or to its end, and no
        further than the values the domains admit where the branch holds
        an interval of them), all in one direction, has a closed form
        itself, and the images of the intervals follow one another in
        their order without overlapping, but for the rounding by which
        the two sides of a continuous junction differ
        (:data:`~nomogram.monotonicity.JUNCTION_TOLERANCE`).
    search : (float, float), optional
        Interval of x searched by numerical inversion, in x's unit;
        defaults to the interval described above, that of every value
        admitted, where validity domains bound x on both sides. It must be
        increasing, and the source monotonic over it, in the wide sense,
        and not constant: :meth:`NumericalInverse.solutions` gives the
        interval of a constant branch.
    step_back : float, optional
        For a numerical inverse of a piecewise definition that steps back
        at a junction: the largest width accepted, in x's unit, of the
        interval of x within which a target in the step has two solutions
        (``monotonicity.widths``), the step divided by the slope there.
        By default, a step back is accepted up to
        :data:`STEP_BACK_TOLERANCE` of the value, as it is whatever this
        option where the source is not proven monotonic between its
        junctions: the width is then not measured.

    Returns
    -------
    Formulation or NumericalInverse
        A formulation when a closed form was found; its ``derivation``
        records the source and the method.

    Raises
    ------
    InversionError
        If the formulation cannot be inverted as asked, or, numerically,
        is not monotonic over the search interval (a derivative that
        changes sign there, proven or found on samples, or a piecewise
        definition that steps back at a junction beyond what is accepted,
        or a value at an end of the interval that steps back from that at
        the float next to it, beyond :data:`STEP_BACK_TOLERANCE`), or is
        constant over it (no inverse), or if ``step_back`` is negative.
    """
    _check(formulation, solve_for, output, input)
    if search is not None and not float(search[0]) < float(search[1]):
        msg = f"the search interval must be increasing, not {search}"
        raise InversionError(msg)
    if step_back is not None and not step_back >= 0:
        msg = f"step_back must be positive or zero, not {step_back!r}"
        raise InversionError(msg)
    from nomogram.catalog import catalog

    # The bounds of their kinds, as the catalog gives them to its variables,
    # unless the caller gives some.
    output = replace(
        output, kind_bounds=output.kind_bounds or catalog().bounds_of(output.kind)
    )
    input = replace(
        input, kind_bounds=input.kind_bounds or catalog().bounds_of(input.kind)
    )
    source_input = formulation.inputs[0]
    output = replace(
        output,
        # A quantity equation gives x in its own unit, which pint converts.
        unit=output.unit if formulation.fixed_units else source_input.unit,
        scale=source_input.scale,
        scale_basis=source_input.scale_basis,
    )
    # The new input is on the scale of the source's output, if any.
    input = replace(
        input,
        scale=formulation.output.scale,
        scale_basis=formulation.output.scale_basis,
    )
    key = key or f"{formulation.key}_inverse"
    label = label or f"Inverse of: {formulation.label}"
    admitted = _admitted(formulation, solve_for, output, input)
    # Bounds of kinds or a domain on y alone reach far beyond the values met:
    # the caller says where to search.
    bounded = np.isfinite(_stated_and_physical(formulation, solve_for)).all()
    interval = search or (admitted if bounded else None)
    refused = ""
    if search is None and not admitted[0] < admitted[1]:
        subject = "no closed form" if method == "symbolic" else "no inverse"
        msg = (
            f"{formulation.key}: {subject} for {solve_for}: "
            f"{_nowhere(formulation, admitted)}"
        )
        raise InversionError(msg)
    if method != "numerical":
        window = _check_window(admitted, search, source_input)
        closed = _symbolic(
            formulation, solve_for, output, input, key, label, window, admitted
        )
        if isinstance(closed, Formulation):
            return closed
        if method == "symbolic":
            msg = f"{formulation.key}: {closed}"
            if window[0] < window[1] and f"{PIECEWISE}(" in formulation.expression:
                msg += (
                    " (a piecewise definition needs each branch strictly "
                    "monotonic on its interval, all in one direction, with a "
                    "closed form, and images in the order of the intervals "
                    "that do not overlap)"
                )
            raise InversionError(msg)
        refused = f" ({closed})"
    if interval is None:
        msg = (
            f"{formulation.key} states no finite validity domain on {solve_for}: "
            f"give a search interval for numerical inversion{refused}"
        )
        raise InversionError(msg)
    low, high = float(interval[0]), float(interval[1])
    if not (np.isfinite(low) and np.isfinite(high) and low < high):
        msg = f"the search interval must be finite and increasing, not {interval}"
        raise InversionError(msg)
    return NumericalInverse(
        key=key,
        label=label,
        output=output,
        input=input,
        source=formulation,
        search=(low, high),
        derivation=Derivation(formulation.key, "numerical inversion", solve_for),
        references=formulation.references,
        monotonicity=_checked_monotonicity(
            formulation, solve_for, (low, high), step_back
        ),
    )


def dew_point(
    formulation: Formulation,
    *,
    method: Method = "auto",
    search: tuple[float, float] | None = None,
    step_back: float | None = None,
) -> Formulation | NumericalInverse:
    """The dew point formulation obtained by inverting a saturation vapour pressure.

    Parameters
    ----------
    formulation : Formulation
        A saturation vapour pressure formulation e_s = f(T).
    method, search, step_back
        As for :func:`invert`. Without a stated validity domain, numerical
        inversion searches :data:`DEW_POINT_SEARCH_CELSIUS`.

    Returns
    -------
    Formulation or NumericalInverse
        t_d = g(e), with e a vapour pressure (in the unit of e_s) and t_d
        a dew point temperature in degC, or in the unit of the
        temperature for a quantity equation.
    """
    temperature = formulation.inputs[0]
    output = Variable("t_d", "DewPointTemperature", "DEG_C", "Dew point temperature")
    domains = _stated_and_physical(formulation, temperature.identifier)
    if search is None and not np.isfinite(domains).all():
        # A search interval only, not a validity domain.
        search = DEW_POINT_SEARCH_CELSIUS
        if temperature.unit == "K":
            search = (search[0] + 273.15, search[1] + 273.15)
    return invert(
        formulation,
        temperature.identifier,
        output=output,
        input=Variable(
            "e", "VapourPressure", formulation.output.unit, "Vapour pressure"
        ),
        key=f"{formulation.key}_dew_point",
        label=f"Dew point, inverse of: {formulation.label}",
        method=method,
        search=search,
        step_back=step_back,
    )
