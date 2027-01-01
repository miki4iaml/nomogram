# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""General equations: relations written with derivatives, which formulas come from.

The hydrostatic equation, the Clausius-Clapeyron equation or the gradients
of the surface layer are not formulations: they give no value from inputs,
and holding under further conditions (a constant temperature, a neutral
layer) is what turns them into the formulas of the catalog. A
:class:`GeneralEquation` records one, once: its two members, its variables
with their quantity kind, its sources. It is displayed, searched and
referred to, never evaluated, solved nor plotted.

Its members are written as those of an implicit equation
(:mod:`nomogram.expression`), with two operators more, which exist only
here:

- ``derivative(f, x)``, the ordinary derivative of f with respect to x;
- ``partial_derivative(f, x)``, the partial derivative.

Both stay as written: nothing is differentiated. ``x`` is one variable of
the equation, ``f`` a variable or an expression. An equation without any
of them is a formulation, and is refused here.

A formulation states which equation it comes from, and under which
conditions, with ``special_case_of`` (:class:`SpecialCase`).
"""

from __future__ import annotations

import ast
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING, Any

import sympy
from sympy.printing.precedence import PRECEDENCE

from nomogram.dimensions import _check, _Constraint, _constraints, _Context
from nomogram.expression import (
    MAX_SOURCE_LENGTH,
    ExpressionError,
    _split_equation,
    parse_expression,
)
from nomogram.semantics import ExternalMatch
from nomogram.units import ScaleType, ureg

if TYPE_CHECKING:
    from nomogram.model import AssumptionStatus, Citation, Notation
    from nomogram.semantics import QuantityKind

__all__ = [
    "OPERATORS",
    "EquationVariable",
    "GeneralEquation",
    "SpecialCase",
]


class _Differential(sympy.Expr):  # type: ignore[misc]
    """A derivative kept as written: its arguments, the function and the variable.

    Not ``sympy.Derivative``, which gives 0 for a symbol that does not
    hold the variable: the pressure here depends on the height without
    saying how.
    """

    #: Name of the operator in an equation, and the sign of its LaTeX.
    operator = ""
    sign = ""
    is_commutative = True
    precedence = PRECEDENCE["Mul"]

    def __new__(cls, function: Any, variable: Any) -> Any:
        return super().__new__(cls, function, variable)

    def _latex(self, printer: Any, exp: str | None = None) -> str:
        function, variable = self.args
        below = f"{self.sign} {printer._print(variable)}"
        above = printer._print(function)
        if function.is_Symbol:
            tex = rf"\frac{{{self.sign} {above}}}{{{below}}}"
        else:
            tex = rf"\frac{{{self.sign}}}{{{below}}} \left({above}\right)"
        return tex if exp is None else rf"\left({tex}\right)^{{{exp}}}"

    def _sympystr(self, printer: Any) -> str:
        return f"{self.operator}({', '.join(printer._print(a) for a in self.args)})"


class _Derivative(_Differential):
    operator = "derivative"
    sign = r"\mathrm{d}"


class _PartialDerivative(_Differential):
    operator = "partial_derivative"
    sign = r"\partial"


#: The operators of a general equation, and what each denotes. The list is
#: closed: a divergence or a curl would need vectors.
OPERATORS: Mapping[str, str] = {
    "derivative": "the ordinary derivative of its first argument with respect to its second",
    "partial_derivative": "the partial derivative of its first argument with respect to its second",
}
_NODES = {c.operator: c for c in (_Derivative, _PartialDerivative)}


def _members(source: str, names: Iterable[str]) -> tuple[Any, Any]:
    """The two members of a general equation, its derivatives kept as written.

    Raises
    ------
    ExpressionError
        If ``source`` is not ``left == right``, holds no derivative, or is
        refused by :func:`nomogram.expression.parse_expression`.
    """
    known = frozenset(names)
    reserved = sorted(n for n in known if n in _NODES or n.startswith("_"))
    if reserved:
        msg = f"invalid or reserved name: {reserved[0]!r}"
        raise ExpressionError(msg)
    try:
        members = _split_equation(source)
        read = None if members is None else [_read(m, known) for m in members]
    except RecursionError:
        msg = "an equation nested too deep to be read"
        raise ExpressionError(msg) from None
    if read is None:
        msg = "expected an equation, left == right, "
        msg += f"in valid syntax and at most {MAX_SOURCE_LENGTH} characters"
        raise ExpressionError(msg)
    left, right = read
    if not (left.atoms(_Differential) or right.atoms(_Differential)):
        msg = (
            f"an equation without {' or '.join(f'{n}()' for n in _NODES)} is a "
            "formulation, not a general equation"
        )
        raise ExpressionError(msg)
    return left, right


def _read(source: str, names: frozenset[str]) -> Any:
    """An expression whose derivatives are read as opaque nodes."""
    nodes: dict[str, Any] = {}

    class Replace(ast.NodeTransformer):
        def visit_Call(self, node: ast.Call) -> ast.AST:
            if not isinstance(node.func, ast.Name) or node.func.id not in _NODES:
                self.generic_visit(node)
                return node
            operator = node.func.id
            starred = any(isinstance(a, ast.Starred) for a in node.args)
            if node.keywords or starred or len(node.args) != 2:
                msg = f"{operator}() takes two arguments, a function and a variable"
                raise ExpressionError(msg)
            function, variable = node.args
            if not isinstance(variable, ast.Name) or variable.id not in names:
                msg = (
                    f"{operator}(): expected a variable of the equation as its second "
                    f"argument, not {ast.unparse(variable)!r}"
                )
                raise ExpressionError(msg)
            x = sympy.Symbol(variable.id, real=True)
            f = _read(ast.unparse(function), names)
            if not f.free_symbols - {x}:
                msg = (
                    f"{operator}({ast.unparse(function)}, {x}) has a value: write it "
                    "instead of the derivative"
                )
                raise ExpressionError(msg)
            name = f"_operator_{len(nodes)}"
            nodes[name] = _NODES[operator](f, x)
            return ast.copy_location(ast.Name(name, ast.Load()), node)

    text = ast.unparse(Replace().visit(ast.parse(source, mode="eval")))
    parsed = parse_expression(text, names | set(nodes))
    return parsed.xreplace({sympy.Symbol(n, real=True): d for n, d in nodes.items()})


#: The coherent SI unit of each base dimension of QUDT.
_BASE = {
    "amount_of_substance": "mol",
    "electric_current": "A",
    "length": "m",
    "luminous_intensity": "cd",
    "mass": "kg",
    "temperature": "K",
    "time": "s",
}


def _outermost(expr: Any) -> Iterator[Any]:
    """The derivatives of an expression, without those inside another one."""
    if isinstance(expr, _Differential):
        yield expr
        return
    for argument in expr.args:
        yield from _outermost(argument)


def _check_dimensions(
    members: tuple[Any, Any], kinds: Mapping[str, QuantityKind]
) -> None:
    """Check that an equation is homogeneous, from the kinds of its variables.

    A derivative has the dimension of its function over that of its
    variable. A quantity on an interval scale (an altitude, a Celsius
    temperature) has no zero of its own: only its differences enter a
    relation of this kind, hence only its derivative, or the derivative
    with respect to it.

    Raises
    ------
    DimensionError
        If two terms, or the two members, differ in dimension.
    ExpressionError
        If a variable on another scale than a ratio one stands outside a
        derivative.
    """
    units: dict[str, Any] = {}
    for name, kind in kinds.items():
        unit = ureg.dimensionless
        for dimension, exponent in kind.dimensions.items():
            unit = unit * ureg.Unit(_BASE[dimension]) ** exponent
        units[name] = unit
    context = _Context(False, units, frozenset(), frozenset(), {})

    def ratio(expr: Any) -> None:
        for symbol in expr.free_symbols:
            kind = kinds.get(symbol.name)
            if kind is not None and kind.scale_type is not ScaleType.RATIO:
                msg = (
                    f"{symbol.name}: {kind.name} is on {kind.scale_type.value} scale, "
                    "which a general equation takes only alone, as the function or "
                    "the variable of a derivative"
                )
                raise ExpressionError(msg)

    def checked(expr: Any, *, operand: bool = False) -> Any:
        """The expression with each derivative as a symbol of known unit."""
        inner = {}
        for node in _outermost(expr):
            function, variable = node.args
            f = checked(function, operand=True)
            symbol = sympy.Symbol(f"_operator_{len(units)}", real=True)
            units[symbol.name] = context.unit(f) / units[variable.name]
            inner[node] = symbol
        plain = expr.xreplace(inner)
        if not (operand and plain.is_Symbol):
            ratio(plain)
        _check(context, list(_constraints(plain)))
        return plain

    left, right = (checked(m) for m in members)
    if left != 0 and right != 0:  # 0 has every dimension
        _check(context, [_Constraint("equal", (left, right), (left, right))])


@dataclass(frozen=True)
class EquationVariable:
    """A variable of a general equation: a quantity, in no particular unit.

    Attributes
    ----------
    identifier : str
        Its name in the equation.
    kind : str
        Name of its quantity kind.
    description : str
        What it denotes.
    """

    identifier: str
    kind: str
    description: str


@dataclass(frozen=True)
class SpecialCase:
    """What an entry is a special case of, and under which conditions.

    Attributes
    ----------
    equation : GeneralEquation
        The general equation.
    exact : bool
        Whether the entry follows from the equation exactly under the
        conditions; otherwise it is an approximation of what follows (a
        truncated series, rounded or fitted coefficients).
    conditions : str
        What the entry supposes beyond the equation.
    reference : str or None
        Key of the source that derives the one from the other; ``None`` when
        nomogram deduced it.
    """

    equation: GeneralEquation
    exact: bool
    conditions: str
    reference: str | None = None

    @property
    def status(self) -> AssumptionStatus:
        """Stated by a source, or deduced by nomogram."""
        from nomogram.model import AssumptionStatus

        if self.reference is not None:
            return AssumptionStatus.STATED
        return AssumptionStatus.DEDUCED


@dataclass(frozen=True)
class GeneralEquation:
    """A relation written with derivatives, which formulations come from.

    Attributes
    ----------
    key : str
        Catalog key, for example ``"hydrostatic"``.
    label : str
        Its name.
    equation : str
        The equation, ``left == right``, in restricted Python syntax with
        the operators of :data:`OPERATORS`.
    variables : tuple of EquationVariable
        Its variables, in the order written.
    citations : tuple of Citation
        The sources that give it: reference, equation number, symbols,
        remark and the assumptions stated.
    note : str or None
        Remark.
    keywords : tuple of str
        Other names it goes by.
    matches : tuple of ExternalMatch
        Links to external vocabularies.
    special_case_of : tuple of SpecialCase
        The more general equations it comes from.
    family : str or None
        Name of the catalog family it belongs to.
    """

    key: str
    label: str
    equation: str
    variables: tuple[EquationVariable, ...]
    citations: tuple[Citation, ...]
    note: str | None = None
    keywords: tuple[str, ...] = ()
    matches: tuple[ExternalMatch, ...] = ()
    special_case_of: tuple[SpecialCase, ...] = ()
    family: str | None = None

    @property
    def references(self) -> tuple[str, ...]:
        """Keys of the cited sources, in order, without repetition."""
        return tuple(dict.fromkeys(c.reference for c in self.citations))

    @property
    def generalizations(self) -> tuple[GeneralEquation, ...]:
        """The equations it comes from, directly or through others, each once."""
        found: dict[str, GeneralEquation] = {}
        for case in self.special_case_of:
            found.setdefault(case.equation.key, case.equation)
            for further in case.equation.generalizations:
                found.setdefault(further.key, further)
        return tuple(found.values())

    @cached_property
    def members(self) -> tuple[Any, Any]:
        """The two members as SymPy expressions, their derivatives unevaluated."""
        return _members(self.equation, [v.identifier for v in self.variables])

    def latex(self, notation: Notation | None = None, **options: Any) -> str:
        """The equation in LaTeX, without dollar signs, in a given notation.

        ``options`` override the display options in force, as for
        :meth:`nomogram.model.Formulation.latex`.
        """
        from nomogram.display import _resolve, _tex

        symbols = notation.symbols if notation is not None else {}
        typography = _resolve(None, options)
        left, right = (_tex(m, symbols, typography) for m in self.members)
        return f"{left} = {right}"

    def markdown(self, notation: Notation | None = None, **options: Any) -> str:
        """Its name, the equation and the meaning of each symbol, in Markdown."""
        from nomogram.display import _identifier, _resolve, _special_cases

        symbols = notation.symbols if notation is not None else {}
        typography = _resolve(None, options)
        lines = [f"**{self.label}**", "", "$$", self.latex(notation, **options), "$$"]
        lines += ["", "where", ""]
        lines += [
            f"- ${_identifier(v.identifier, symbols, typography)}$: {v.description}"
            for v in self.variables
        ]
        lines += _special_cases(self.special_case_of)
        if self.note:
            lines += ["", self.note]
        return "\n".join(lines) + "\n"

    def _repr_latex_(self) -> str:
        """The equation, for notebooks."""
        return f"$${self.latex()}$$"

    def _repr_markdown_(self) -> str:
        return self.markdown()
