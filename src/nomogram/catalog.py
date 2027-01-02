# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The formula catalog: hand-written TOML, validated when loaded.

The bundled catalog lives in ``src/nomogram/data/catalog/*.toml`` and is
read with :mod:`tomllib`. Loading checks everything a reader could get
wrong: every identifier of an expression is declared and used, units and
quantity kinds exist, each unit applies to its kind, cited references and
constants exist, domains name real inputs, and quantity equations are
dimensionally homogeneous. Unknown keys are refused, so that a typo never
goes unnoticed.

Quantity kinds come from the bundled QUDT subset
(:func:`nomogram.semantics.semantic_catalog`); the catalog may define
further kinds, each specializing a QUDT kind (see
:class:`nomogram.semantics.QuantityKind`).
"""

from __future__ import annotations

import argparse
import ast
import copy
import dataclasses
import datetime
import hashlib
import math
import os
import sys
import tomllib
from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from functools import cached_property, lru_cache
from importlib.resources import files
from itertools import pairwise
from pathlib import Path
from types import MappingProxyType
from typing import TYPE_CHECKING, Any, TypeGuard, cast, get_args

import pint
import sympy

from nomogram.dimensions import DimensionError
from nomogram.expression import (
    CONSTANTS,
    FUNCTIONS,
    LATEX_COMMANDS,
    MAXIMUM,
    PIECEWISE,
    ExpressionError,
    _call_sites,
    _compares_inputs,
    _pieces,
    _split_equation,
    _variants,
    compile_numeric,
    latex_commands,
    parse_expression,
)
from nomogram.general import (
    EquationVariable,
    GeneralEquation,
    SpecialCase,
    _check_dimensions,
)
from nomogram.model import (
    Assumption,
    AssumptionCategory,
    AssumptionSource,
    AssumptionStatus,
    Branch,
    Call,
    CheckCase,
    Citation,
    Coefficient,
    ConstantNature,
    ConventionalScale,
    CrossCheck,
    Crossing,
    Derivation,
    DomainBasis,
    ExcludedEnd,
    Formulation,
    FormulationNature,
    NamedAssumption,
    Notation,
    Part,
    PhysicalConstant,
    Reference,
    ReferenceStatus,
    Relation,
    RelationKind,
    ScaleBasis,
    ScaleConversion,
    TradeMeaning,
    TradeTerm,
    UnitBasis,
    ValidityDomain,
    Variable,
    _check_conditions,
    _check_function_arguments,
    _check_maxima,
    _check_sums,
    _origin,
    _qualify,
)
from nomogram.relations import (
    _alike,
    _head,
    _shape,
    _unit_factor,
    match_inputs,
    record,
    replay,
    report,
    signature,
    verdict,
)
from nomogram.semantics import (
    CF_NAMESPACE,
    SPECTRAL_BANDS,
    ExternalMatch,
    KindBounds,
    MatchRelation,
    QuantityKind,
    semantic_catalog,
)
from nomogram.units import Q_, ScaleType, is_offset_unit, ureg

if TYPE_CHECKING:
    from collections.abc import Callable

    from nomogram.search import Entry, Selection
    from nomogram.systems import System

__all__ = [
    "FORMAT",
    "Catalog",
    "CatalogError",
    "Family",
    "catalog",
    "check",
    "describe",
    "load_catalog",
    "stats",
]

_SECTIONS = (
    "kinds",
    "references",
    "assumptions",
    "general_equations",
    "constants",
    "notations",
    "trade_terms",
    "scales",
    "formulations",
    "relations",
    "cross_checks",
    "systems",
)


#: Version of the catalog format, declared by every named family.
FORMAT = 2


class CatalogError(ValueError):
    """The catalog is invalid; the message names the faulty entry."""


@dataclass(frozen=True)
class Family:
    """A family of the catalog: one TOML file, and what it requires.

    A family is pure when it holds entries, and an aggregate when it only
    requires other families. Entries belong to the family of their file;
    nothing is written in the entries themselves.

    Attributes
    ----------
    name : str
        Name of the family, for example ``"water-vapour"``.
    label : str
        Its title.
    requires : tuple of str
        Families it depends on.
    matches : tuple of ExternalMatch
        Links to external vocabularies (GCMD, PhySH, IEV, Wikidata...).
    keywords : tuple of str
        Keywords for discovery.
    contents : mapping of str to tuple of str
        Keys of the entries it defines, by section.
    """

    name: str
    label: str
    requires: tuple[str, ...]
    matches: tuple[ExternalMatch, ...]
    keywords: tuple[str, ...]
    contents: Mapping[str, tuple[str, ...]]

    @property
    def formulations(self) -> tuple[str, ...]:
        """Keys of the formulations of the family."""
        return self.contents.get("formulations", ())

    @property
    def is_aggregate(self) -> bool:
        """Whether the family holds no entry and only requires others."""
        return not any(self.contents.values())


@dataclass(frozen=True)
class Catalog:
    """Formulations and everything they refer to, read-only.

    Attributes
    ----------
    kinds : mapping of str to QuantityKind
        QUDT kinds and the kinds defined by the catalog, by name.
    formulations : mapping of str to Formulation
        By key.
    references : mapping of str to Reference
        By key.
    constants : mapping of str to PhysicalConstant
        By key.
    notations : mapping of str to Notation
        By key.
    trade_terms : mapping of str to TradeTerm
        By key.
    scales : mapping of str to ConventionalScale
        By key.
    relations : mapping of str to Relation
        Relations between formulations stated by sources, by key.
    families : mapping of str to Family
        By key.
    cross_checks : mapping of str to CrossCheck
        Values of formulations computed by other implementations, by key.
    assumptions : mapping of str to NamedAssumption
        Assumptions that formulations share, under one name, by key.
    systems : mapping of str to System
        Equations given by formulations, solved together, by key.
    links : mapping of str to tuple of str
        For each entry (``section.key``), the entries it refers to: kinds
        of its variables (those a composition takes from its parts
        included), cited references, named assumptions, notations, constants, scales,
        units (of its variables, constants and declared coefficients; of
        a constant, of a scale), the formulations a composition, a
        relation, a cross-check or a system uses, the kinds a system
        gives, the general equations an entry comes from, the families a
        family requires.
    general_equations : mapping of str to GeneralEquation
        Relations written with derivatives, which formulations come from,
        by key.
    """

    kinds: Mapping[str, QuantityKind]
    formulations: Mapping[str, Formulation]
    references: Mapping[str, Reference]
    constants: Mapping[str, PhysicalConstant]
    notations: Mapping[str, Notation]
    trade_terms: Mapping[str, TradeTerm]
    scales: Mapping[str, ConventionalScale]
    relations: Mapping[str, Relation] = dataclasses.field(
        default_factory=lambda: MappingProxyType({})
    )
    families: Mapping[str, Family] = dataclasses.field(
        default_factory=lambda: MappingProxyType({})
    )
    cross_checks: Mapping[str, CrossCheck] = dataclasses.field(
        default_factory=lambda: MappingProxyType({})
    )
    systems: Mapping[str, System] = dataclasses.field(
        default_factory=lambda: MappingProxyType({})
    )
    assumptions: Mapping[str, NamedAssumption] = dataclasses.field(
        default_factory=lambda: MappingProxyType({})
    )
    links: Mapping[str, tuple[str, ...]] = dataclasses.field(
        default_factory=lambda: MappingProxyType({})
    )
    general_equations: Mapping[str, GeneralEquation] = dataclasses.field(
        default_factory=lambda: MappingProxyType({})
    )

    def formulations_of(self, kind: str) -> tuple[Formulation, ...]:
        """The alternative formulations computing a quantity kind."""
        return tuple(f for f in self.formulations.values() if f.output.kind == kind)

    def special_cases_of(self, equation: str) -> tuple[Formulation, ...]:
        """The formulations that come from a general equation, by its key.

        Those whose ``special_case_of`` names it, or names an equation
        that comes from it. Those that only suppose it are given by
        :meth:`formulations_supposing`.
        """
        self._known_equation(equation)
        return tuple(
            f
            for f in self.formulations.values()
            if any(
                equation in (e.key for e in (c.equation, *c.equation.generalizations))
                for c in f.special_case_of
            )
        )

    def formulations_supposing(self, equation: str) -> tuple[Formulation, ...]:
        """The formulations that suppose a general equation, by its key.

        Those one of whose named assumptions states the equation, whether
        or not they come from it: a formula may hold in hydrostatic
        equilibrium without integrating it. An assumption that states a
        special case of the equation counts too.
        """
        self._known_equation(equation)
        states = {
            key
            for key, e in self.general_equations.items()
            if equation in (key, *(g.key for g in e.generalizations))
        }
        return tuple(
            f
            for f in self.formulations.values()
            if any(
                n.equation in states
                for a in f.assumptions
                for named in a.names
                for n in (named, *named.implied)
            )
        )

    def _known_equation(self, key: str) -> None:
        if key not in self.general_equations:
            msg = f"no general equation {key!r}"
            raise KeyError(msg)

    def systems_of(self, kind: str) -> tuple[System, ...]:
        """The systems giving a quantity kind among their variables."""
        return tuple(
            s
            for s in self.systems.values()
            if any(s.variable(name).kind == kind for name in s.outputs)
        )

    def bounds_of(self, kind: str) -> KindBounds | None:
        """The values a quantity kind admits by its definition.

        Its own bounds, or those of the nearest kind it specializes that
        has some; ``None`` for a kind of differences, or one without
        bounds (a signed quantity).
        """
        return _kind_bounds(self.kinds, kind)

    @cached_property
    def _search_index(self) -> Any:
        from nomogram.search import index

        return index(self)

    def search(
        self,
        *terms: str,
        section: str | None = None,
        specializations: bool = True,
        **fields: str | bool,
    ) -> Selection:
        """Find entries of the catalog by words, wildcards and fields.

        Parameters
        ----------
        *terms : str
            Shell-style patterns (``*``, ``?``, ``[...]``), each matched
            against the words of an entry, without case or accents; all
            must match. ``"buck*"``, ``"absolute humidity"``.
        section : str, optional
            Only entries of this section (a pattern too):
            ``"formulations"``, ``"kinds"``, ``"references"``...
        specializations : bool
            With ``kind=``, also the kinds that specialize the matched ones,
            and those QUDT organizes under them (``organizedUnder``)
            (default).
        **fields : str or bool
            Field filters, patterns as well (:data:`nomogram.search.FIELDS`):
            ``kind``, ``unit``, ``output``, ``input``, ``variable``,
            ``symbol`` with ``notation``, ``source`` with ``equation``,
            ``family``, ``keyword``, ``key``...; a flag, such as
            ``implicit``, takes ``True`` or ``False``.

        Returns
        -------
        Selection
            The entries found, in catalog order; search it again, or
            combine it with ``&``, ``|`` and ``-``.

        Raises
        ------
        TypeError
            For an unknown field.

        Examples
        --------
        >>> c = catalog()
        >>> "formulations.buck1981_magnus" in c.search("buck*", section="formulations")
        True
        >>> "formulations.mass_concentration_ideal_gas" in c.search(variable="rho*")
        True
        """
        from nomogram.search import search

        return search(
            self,
            terms,
            section=section,
            specializations=specializations,
            filters=fields,
        )

    @cached_property
    def _positions(self) -> Mapping[str, int]:
        """Position of each entry (``section.key``) in catalog order."""
        records = self._search_index.records
        return MappingProxyType({r.entry.ref: i for i, r in enumerate(records)})

    def _in_order(self, selection: Selection) -> Selection:
        """The same entries, in catalog order."""
        from nomogram.search import Selection

        positions = self._positions
        entries = sorted(selection.entries, key=lambda e: positions[e.ref])
        return Selection(tuple(entries), self)

    def uses(self, entry: str | Entry | Formulation) -> Selection:
        """The entries an entry refers to (see :attr:`links`), in catalog order.

        ``catalog().uses("formulations.itu_r_p453_es_water")`` gives its
        parts, its kinds and its reference. The entry is a reference
        ``section.key``, an entry a search found, or a formulation of the
        catalog.
        """
        from nomogram.search import uses

        return self._in_order(uses(self, entry))

    def used_by(self, entry: str | Entry | Formulation) -> Selection:
        """The entries that refer to an entry, in catalog order.

        ``catalog().used_by("references.itu_r_p453_14")`` gives everything
        citing ITU-R P.453. The entry is given as for :meth:`uses`.
        """
        from nomogram.search import used_by

        return self._in_order(used_by(self, entry))


def _root_crossing(where: str, table: Any) -> Crossing | None:
    """The crossing of the root an implicit equation gives,
    ``root = { crossing = "rising" }``
    (:attr:`~nomogram.model.Formulation.root_crossing`)."""
    if table is None:
        return None
    crossing = _fields(where, table, ("crossing",))["crossing"]
    if crossing not in get_args(Crossing):
        msg = f"{where}.crossing: expected 'rising' or 'falling', not {crossing!r}"
        raise CatalogError(msg)
    return cast("Crossing", crossing)


def _fields(
    where: str, table: Any, required: Iterable[str], optional: Iterable[str] = ()
) -> dict[str, Any]:
    if not isinstance(table, dict):
        msg = f"{where}: expected a table"
        raise CatalogError(msg)
    required, optional = tuple(required), tuple(optional)
    unknown = sorted(set(table) - set(required) - set(optional))
    if unknown:
        msg = f"{where}: unknown keys: {', '.join(unknown)}"
        raise CatalogError(msg)
    missing = sorted(set(required) - set(table))
    if missing:
        msg = f"{where}: missing keys: {', '.join(missing)}"
        raise CatalogError(msg)
    return {k: table.get(k) for k in required + optional}


def _enum(where: str, enum: Any, value: Any) -> Any:
    try:
        return enum(value)
    except ValueError:
        allowed = ", ".join(e.value for e in enum)
        msg = f"{where}: {value!r} is not one of {allowed}"
        raise CatalogError(msg) from None


def _number(where: str, value: Any) -> float:
    """A finite number of the catalog (TOML allows nan and inf)."""
    if (
        isinstance(value, bool)
        or not isinstance(value, int | float)
        or not math.isfinite(value)
    ):
        msg = f"{where}: expected a finite number, not {value!r}"
        raise CatalogError(msg)
    return float(value)


def _boolean(where: str, value: Any) -> bool:
    """true or false of TOML: the text "false" would count as true."""
    if not isinstance(value, bool):
        msg = f"{where}: expected true or false, not {value!r}"
        raise CatalogError(msg)
    return value


def _dimensionality(expression: str) -> Any:
    """The dimension of a unit expression; an offset unit (degC) has that of
    its scale, without the arithmetic pint refuses on it."""
    return ureg.get_dimensionality(expression)


def _printed_number(where: str, value: Any) -> tuple[float, str | None]:
    """A finite number, written as a number or as decimal text.

    Text keeps the digits as printed, significant trailing zeros included
    (``"287.0500"``), which a TOML float loses whatever its notation; the
    text is returned with the number, ``None`` for a plain number.
    """
    if not isinstance(value, str):
        return _number(where, value), None
    try:
        number = Decimal(value.strip())
    except InvalidOperation:
        number = None
    # Decimal("1e400") is finite, its float is not.
    found = float(number) if number is not None and number.is_finite() else math.inf
    if not math.isfinite(found) or value != value.strip():
        msg = f"{where}: expected a finite decimal number, not {value!r}"
        raise CatalogError(msg)
    return found, value


def _written_names(formulation: Formulation) -> set[str]:
    """The names an expression uses as written, its calls kept opaque."""
    if formulation.implicit:
        left, right = formulation.written_members
        return {s.name for s in left.free_symbols | right.free_symbols}
    return {s.name for s in formulation.written_expression.free_symbols}


def _check_passed(where: str, expr: Any, names: list[str], values: list[Any]) -> None:
    """The sums and functions of an expression passed to a call: the numeric
    function computes on the numbers, so that 10 hPa + 500 Pa would be 510."""

    def unit_of(part: Any) -> Any:
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            return Q_(compile_numeric(part, tuple(names))(*values)).units

    import numpy as np

    _check_maxima(where, expr, unit_of)
    _check_conditions(where, expr, unit_of)
    for variant in _variants(expr):
        _check_sums(where, variant, unit_of)
        _check_function_arguments(where, variant, unit_of)


def _check_passed_units(where: str, formulation: Formulation) -> None:
    """An expression passed to a call has the unit of the input it feeds.

    Exactly: the same dimension, a factor of 1 and the same scale (a
    kelvin is no degree Celsius, a kilometre no metre), in fixed units as
    in a quantity equation, since the value of the expression is passed as
    a number. The unit of a coefficient the expression uses is declared,
    or inferred from the expressions passed.
    """
    parts = [p for p in formulation.parts if p.arguments]
    if not parts:
        return
    import numpy as np

    units = semantic_catalog().units
    known = {v.identifier: units[v.unit].pint for v in formulation.inputs}
    known |= {k.identifier: units[k.unit].pint for k in formulation.constants}
    known |= {
        c.identifier: units[c.unit].pint for c in formulation.coefficients if c.unit
    }
    if formulation.implicit:
        known[formulation.output.identifier] = units[formulation.output.unit].pint
    for part in parts:
        called = part.formulation
        for v in called.inputs:
            text = part.arguments.get(v.identifier)
            if text is None:
                continue
            expr = parse_expression(text, formulation._argument_names)
            names = sorted(s.name for s in expr.free_symbols)
            if any(name not in known for name in names):
                try:
                    inferred = formulation.coefficient_units
                except DimensionError:
                    return  # the check of the formulation reports it
                for name in names:
                    if name not in known and name in inferred:
                        known[name] = inferred[name].unit
            expected = ureg.Unit(units[v.unit].pint)
            w = f"{where}.expression: the argument {v.identifier}={text} of {called.key}"
            values = [
                Q_(1.05 ** (i + 1), known.get(n, "dimensionless"))
                for i, n in enumerate(names)
            ]
            try:
                with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                    unit = Q_(compile_numeric(expr, tuple(names))(*values)).units
            except pint.errors.OffsetUnitCalculusError:
                msg = (
                    f"{w} computes with temperatures on an interval scale: "
                    "pass an input, or write it in kelvins"
                )
                raise CatalogError(msg) from None
            except pint.errors.DimensionalityError:
                msg = f"{w} adds or compares quantities of different dimensions"
                raise CatalogError(msg) from None
            try:
                _check_passed(f"{where}.expression", expr, names, values)
            except (DimensionError, ExpressionError) as exc:
                raise CatalogError(str(exc)) from None
            try:
                same = Q_(1.0, unit).to(expected).magnitude == 1.0
            except pint.errors.DimensionalityError:
                same = False
            same = same and is_offset_unit(unit) == is_offset_unit(expected)
            if not same:
                msg = f"{w} is in {unit:~P}, but {called.key} takes it in {v.unit}"
                raise CatalogError(msg)


def _check_pieces(where: str, formulation: Formulation) -> None:
    """A piecewise definition cuts the range of one input into intervals.

    Every condition is an interval of the same input, bounded by numbers,
    coefficients or constants, and the intervals do not overlap; where none
    holds, the formulation gives NaN. An explicit expression may compare
    several inputs instead (``tau <= m - s``): nothing is proven of its
    conditions then, and the first that holds gives the value. The pieces of a
    formulation called are checked on it, before it is taken into the caller,
    where a condition may bound an expression passed to its input (``z_s / L <
    0``); likewise, a formulation defined by branches is checked on the
    conditions of its branches only.
    """
    pairs = [(c.identifier, c.value) for c in formulation.coefficients]
    pairs += [(k.identifier, k.value) for k in formulation.constants]
    values = {sympy.Symbol(name, real=True): value for name, value in pairs}
    inputs = [v.identifier for v in formulation.inputs]
    expressions = []
    if not formulation.implicit:
        expressions = [formulation.written_expression]
    else:
        # The unknown of an implicit equation may be bounded as an input.
        expressions = list(formulation.written_members)
        inputs.append(formulation.output.identifier)
    nodes = [n for e in expressions for n in sympy.preorder_traversal(e)]
    if formulation.branches:
        nodes = [formulation.sympy_expression]
    for node in nodes:
        if not isinstance(node, sympy.Piecewise):
            continue
        explicit = not formulation.implicit and not formulation.branches
        try:
            if explicit and _compares_inputs(node, inputs):
                continue
            pieces = _pieces(node, inputs)
        except ExpressionError as exc:
            msg = f"{where}.expression: {exc}"
            raise CatalogError(msg) from None
        variable = pieces[0].variable
        spans = sorted(
            (
                float(p.low.xreplace(values)),
                not p.low_closed,
                float(p.high.xreplace(values)),
                p.high_closed,
            )
            for p in pieces
        )
        for low, low_open, high, high_closed in spans:
            if low > high or (low == high and (low_open or not high_closed)):
                msg = f"{where}.expression: an empty interval of {variable}"
                raise CatalogError(msg)
        for (_, _, high, high_closed), (low, low_open, _, _) in pairwise(spans):
            if high > low or (high == low and high_closed and not low_open):
                msg = f"{where}.expression: the intervals of {variable} overlap"
                raise CatalogError(msg)


#: Identifiers a variable cannot take: options of ``Formulation.evaluate``.
_RESERVED_IDENTIFIERS = ("basis", "outside", "scale", "search", "self")


def _check_implicit(where: str, formulation: Formulation) -> set[str]:
    """The checks of an implicit equation; the names its members use.

    Its members parse, the unknown remains in their difference, and the
    equation is not an explicit one written with ==, which would escape
    the detection of duplicates and inversion.
    """
    try:
        left, right = formulation.equation_members
    except ExpressionError as exc:
        msg = f"{where}.expression: {exc}"
        raise CatalogError(msg) from None
    unknown = sympy.Symbol(formulation.output.identifier, real=True)
    if unknown not in (left - right).free_symbols:
        msg = (
            f"{where}.expression: the output {unknown} vanishes from the "
            "equation; it is the unknown the equation is solved for"
        )
        raise CatalogError(msg)
    for alone, other in ((left, right), (right, left)):
        if alone == unknown and unknown not in other.free_symbols:
            msg = (
                f"{where}.expression: {unknown} is alone on one side: write "
                f"the explicit expression of {unknown}"
            )
            raise CatalogError(msg)
    names = left.free_symbols | right.free_symbols
    return {s.name for s in names} - {formulation.output.identifier}


def _exact(constant: PhysicalConstant) -> Any:
    """The value of a constant as an exact rational, as it is printed."""
    text = constant.printed or repr(constant.value)
    return _rational(text)


def _rational(text: str) -> Any:
    """A decimal text as an exact SymPy rational (``6.02214076e+23`` too)."""
    fraction = Fraction(Decimal(text))
    return sympy.Rational(fraction.numerator, fraction.denominator)


def _bound(where: str, value: Any) -> float:
    """An end of a validity domain: a finite number, or inf for an open end."""
    if (
        isinstance(value, bool)
        or not isinstance(value, int | float)
        or math.isnan(value)
    ):
        msg = f"{where}: expected a finite number or inf, not {value!r}"
        raise CatalogError(msg)
    return float(value)


def _kind_bounds(kinds: Mapping[str, QuantityKind], name: str) -> KindBounds | None:
    """The bounds of a kind: its own, or the nearest it inherits.

    None for a kind of differences (``delta``): the temperature difference
    specializes the temperature in QUDT, and takes none of its bounds.
    """
    kind = kinds.get(name)
    while kind is not None:
        # Nor for a kind under one of differences, whatever its own typing.
        if kind.delta:
            return None
        if kind.bounds is not None:
            return kind.bounds
        parent = kind.specialization_of
        kind = kinds.get(parent) if parent is not None else None
    return None


def _is_difference(kinds: Mapping[str, QuantityKind], name: str) -> bool:
    """Whether a kind is one of differences, or specializes one."""
    kind = kinds.get(name)
    while kind is not None:
        if kind.delta:
            return True
        kind = kinds.get(kind.specialization_of or "")
    return False


def _pair(where: str, value: Any, expected: str) -> tuple[float, float]:
    """Two finite numbers, as a TOML array of two."""
    if not isinstance(value, list) or len(value) != 2:
        msg = f"{where}: expected {expected}, not {value!r}"
        raise CatalogError(msg)
    first, second = (_number(f"{where}[{i}]", v) for i, v in enumerate(value))
    return first, second


def _matches(where: str, items: Any) -> tuple[ExternalMatch, ...]:
    if items is not None and not isinstance(items, list):
        msg = f"{where}.matches: expected a list of tables"
        raise CatalogError(msg)
    result = []
    for i, item in enumerate(items or ()):
        f = _fields(f"{where}.matches[{i}]", item, ("target", "relation", "verified"))
        _texts(f"{where}.matches[{i}].target", [f["target"]])
        if not isinstance(f["verified"], datetime.date):
            msg = f"{where}.matches[{i}].verified: expected a date (YYYY-MM-DD)"
            raise CatalogError(msg)
        relation = _enum(f"{where}.matches[{i}].relation", MatchRelation, f["relation"])
        result.append(ExternalMatch(f["target"], relation, f["verified"]))
    return tuple(result)


def _stated_units(
    where: str,
    coefficients: tuple[Coefficient, ...],
    citations: tuple[Citation, ...],
    inherited: Mapping[str, str] | None = None,
) -> tuple[Coefficient, ...]:
    """Coefficients with the units their citations state.

    ``inherited`` gives, for a composed formulation, the part each
    coefficient comes from: a citation may restate the unit it has there,
    not contradict it.
    """
    result = []
    for coefficient in coefficients:
        stated = {
            c.units[coefficient.identifier]
            for c in citations
            if coefficient.identifier in c.units
        }
        if len(stated) > 1:
            msg = (
                f"{where}: citations state different units for {coefficient.identifier}"
            )
            raise CatalogError(msg)
        part = (inherited or {}).get(coefficient.identifier)
        if stated and coefficient.unit is not None and part is not None:
            if stated != {coefficient.unit}:
                basis = getattr(coefficient.unit_basis, "value", None)
                msg = (
                    f"{where}: states the unit {next(iter(stated))} for "
                    f"{coefficient.identifier}, but {part} gives "
                    f"{coefficient.unit} ({basis})"
                )
                raise CatalogError(msg)
        elif stated and coefficient.unit is not None:
            msg = f"{where}: the unit of {coefficient.identifier} is both added and stated"
            raise CatalogError(msg)
        if stated:
            coefficient = dataclasses.replace(
                coefficient, unit=stated.pop(), unit_basis=UnitBasis.STATED
            )
        result.append(coefficient)
    return tuple(result)


def _stated_scales(
    where: str,
    inputs: tuple[Variable, ...],
    citations: tuple[Citation, ...],
    inherited: Mapping[str, str] | None = None,
) -> tuple[Variable, ...]:
    """Variables with the conventional scales their citations state.

    ``inherited`` gives, for a composed formulation, the part each
    variable comes from: a citation may restate the scale it has there,
    not contradict it.
    """
    result = []
    for variable in inputs:
        stated = {
            c.scales[variable.identifier].key: c.scales[variable.identifier]
            for c in citations
            if variable.identifier in c.scales
        }
        if len(stated) > 1:
            msg = f"{where}: citations state different scales for {variable.identifier}"
            raise CatalogError(msg)
        part = (inherited or {}).get(variable.identifier)
        if stated and variable.scale is not None and part is not None:
            if set(stated) != {variable.scale.key}:
                basis = getattr(variable.scale_basis, "value", None)
                msg = (
                    f"{where}: states the scale {next(iter(stated))} for "
                    f"{variable.identifier}, but {part} gives "
                    f"{variable.scale.key} ({basis})"
                )
                raise CatalogError(msg)
        elif stated and variable.scale is not None:
            msg = f"{where}: the scale of {variable.identifier} is both inferred and stated"
            raise CatalogError(msg)
        if stated:
            (scale,) = stated.values()
            variable = dataclasses.replace(
                variable, scale=scale, scale_basis=ScaleBasis.STATED
            )
        result.append(variable)
    return tuple(result)


def _keywords(where: str, value: Any) -> tuple[str, ...]:
    if value is None:
        return ()
    if not isinstance(value, list) or not all(isinstance(k, str) and k for k in value):
        msg = f"{where}: expected a list of non-empty strings"
        raise CatalogError(msg)
    return tuple(value)


def _check_relative_bounds(where: str, formulation: Formulation) -> None:
    """Relative bounds compare two variables as numbers.

    The same unit, and the same scale, checked on the formulation built,
    where its citations have put theirs. A variable on none (the output of
    an equation) compares with one on the reference scale, where nothing is
    converted, as a part on none feeds an input on it.
    """
    variables = {v.identifier: v for v in (*formulation.inputs, formulation.output)}
    domains = [*formulation.physical_domains]
    domains += [d for c in formulation.citations for d in c.domains]
    for domain in domains:
        for side, table in (("at_most", domain.at_most), ("at_least", domain.at_least)):
            for identifier, other in table.items():
                w = f"{where}: {side} {identifier} = {other}"
                if (
                    identifier not in variables or other not in variables
                ):  # pragma: no cover - the parser checks the names first
                    msg = f"{w}: not two variables of the formulation"
                    raise CatalogError(msg)
                bounded, bounding = variables[identifier], variables[other]
                if bounded.unit != bounding.unit:
                    msg = (
                        f"{w}: {identifier} and {other} compare as numbers: the "
                        f"same unit, not {bounded.unit} and {bounding.unit}"
                    )
                    raise CatalogError(msg)
                scales = {bounded.scale, bounding.scale}
                if len(scales) > 1 and not (
                    None in scales and all(s is None or s.is_reference for s in scales)
                ):
                    names = ", ".join(sorted(getattr(s, "key", "none") for s in scales))
                    msg = f"{w}: {identifier} and {other} are on different scales: {names}"
                    raise CatalogError(msg)


def _renamed_relative(
    table: Mapping[str, str],
    rename: Mapping[str, str],
    dropped: frozenset[str] = frozenset(),
) -> Mapping[str, str]:
    """Relative bounds under new names, those naming a dropped variable left out."""
    return MappingProxyType(
        {
            rename.get(k, k): rename.get(v, v)
            for k, v in table.items()
            if k not in dropped and v not in dropped
        }
    )


def _check_symbols(where: str, symbols: Any) -> None:
    for identifier, tex in symbols.items():
        unknown = latex_commands(tex) - LATEX_COMMANDS
        if unknown:
            msg = (
                f"{where}.{identifier}: LaTeX commands outside the "
                f"subset common to MathJax, KaTeX and mathtext: "
                f"{', '.join(sorted(unknown))}"
            )
            raise CatalogError(msg)
        if _top_level_sum(tex):
            # A symbol is printed as given: in a product or under a power,
            # u-bar - u_s squared would read u-bar - u_s^2.
            msg = (
                f"{where}.{identifier}: {tex!r} writes a sum or a difference; "
                r"write it in parentheses, \left(...\right)"
            )
            raise CatalogError(msg)


def _top_level_sum(tex: str) -> bool:
    """Whether a LaTeX symbol adds or subtracts outside braces and parentheses.

    A leading sign is no difference (``-x``).
    """
    depth = 0
    text = tex.replace(r"\left(", "(").replace(r"\right)", ")")
    for i, char in enumerate(text):
        if char in "({[":
            depth += 1
        elif char in ")}]":
            depth -= 1
        elif char in "+-" and depth == 0 and text[:i].strip():
            return True
    return False


#: What a composed formulation takes from its parts, never written.
_DERIVED = (
    "expression",
    "fixed_units",
    "inputs",
    "coefficients",
    "constants",
    "domains",
)


def _substitute(
    outer: Formulation,
    inner: Mapping[str, Formulation],
    renames: Mapping[str, Mapping[str, str]],
    fixed: bool,
) -> str:
    """The expression of a composition: inner expressions put in the outer one.

    The substitution works on the source text (its syntax tree), so that
    the composed expression reads like the parts. In a fixed-units
    composition, a quantity equation keeps its value in its output unit
    through its factor (:attr:`~nomogram.model.Formulation.output_factor`).
    """

    def body(formulation: Formulation, rename: Mapping[str, str]) -> ast.expr:
        tree = ast.parse(formulation.expression, mode="eval").body
        for node in ast.walk(tree):
            if isinstance(node, ast.Name):
                node.id = rename.get(node.id, node.id)
        if fixed and not formulation.fixed_units and formulation.output_factor != 1.0:
            tree = ast.BinOp(ast.Constant(formulation.output_factor), ast.Mult(), tree)
        return tree

    parts = {i: body(p, renames[i]) for i, p in inner.items()}

    class Substitute(ast.NodeTransformer):
        def visit_Name(self, node: ast.Name) -> ast.expr:
            return parts.get(node.id, node)

    return ast.unparse(Substitute().visit(body(outer, {})))


#: Kinds whose values may be passed to an input of another kind, when a
#: formulation calls another: the temperature of a point at which the
#: called formulation is evaluated (a saturation vapour pressure at the
#: dew or frost point, at the wet- or ice-bulb temperature, or at a
#: threshold temperature of contrail formation). Never a difference.
_TEMPERATURES = frozenset({"CelsiusTemperature", "ThermodynamicTemperature"})
_EVALUATION_POINTS: Mapping[str, frozenset[str]] = MappingProxyType(
    {
        "DewPointTemperature": _TEMPERATURES,
        "FrostPointTemperature": _TEMPERATURES,
        "WetBulbTemperature": _TEMPERATURES,
        "IceBulbTemperature": _TEMPERATURES,
        "PsychrometerWetBulbTemperature": _TEMPERATURES,
        "PsychrometerIceBulbTemperature": _TEMPERATURES,
        "ContrailThresholdTemperature": _TEMPERATURES,
        "ContrailMaximumThresholdTemperature": _TEMPERATURES,
        "ContrailThresholdTemperatureWithRespectToIce": _TEMPERATURES,
        "ContrailMaximumThresholdTemperatureWithRespectToIce": _TEMPERATURES,
    }
)


def _texts(where: str, items: Any) -> tuple[str, ...]:
    """A list of non-empty strings."""
    if items is None:
        return ()
    if not isinstance(items, list) or not all(
        isinstance(t, str) and t.strip() for t in items
    ):
        msg = f"{where}: expected a list of non-empty strings"
        raise CatalogError(msg)
    return tuple(items)


def _check_implied(where: str, names: tuple[NamedAssumption, ...]) -> None:
    """No assumption is named beside one that implies it."""
    keys = {named.key for named in names}
    for named in names:
        for implied in named.implied:
            if implied.key in keys:
                msg = (
                    f"{where}: {named.key} already implies {implied.key}; "
                    f"name {named.key} alone"
                )
                raise CatalogError(msg)


def _nature(where: str, value: Any) -> FormulationNature | None:
    """The nature of a formulation, if it is a definition or an identity."""
    if value is None:
        return None
    try:
        return FormulationNature(value)
    except ValueError:
        known = ", ".join(n.value for n in FormulationNature)
        msg = f"{where}: unknown nature {value!r} (known: {known})"
        raise CatalogError(msg) from None


def _named_call(node: ast.AST, names: Iterable[str]) -> TypeGuard[ast.Call]:
    """Whether a node calls one of the names."""
    return (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id in names
    )


def _qualified(formulation: Formulation, identifier: str) -> str:
    """A coefficient of a called formulation, under a name of its own.

    Its identifier as written, qualified by the formulation that defines it
    (``A__sonntag1990_magnus``): the coefficients of two formulations never
    meet, and those of one formulation are shared by its calls, however it
    is reached.
    """
    definer, written = _origin(formulation, identifier)
    return _qualify(written, definer)


class _Into(ast.NodeTransformer):
    """A called expression taken into the caller: names renamed, or replaced.

    An input passed an expression is replaced by a copy of its tree, which
    ``ast.unparse`` parenthesizes as needed; the copy is not renamed.
    """

    def __init__(self, rename: Mapping[str, str], passed: Mapping[str, str]) -> None:
        self.rename = rename
        self.subtrees = {
            name: ast.parse(argument, mode="eval").body
            for name, argument in passed.items()
        }

    def visit_Name(self, node: ast.Name) -> ast.expr:
        if node.id in self.subtrees:
            return copy.deepcopy(self.subtrees[node.id])
        node.id = self.rename.get(node.id, node.id)
        return node


def _developed(
    written: str,
    calls: Iterable[Call],
    renames: Iterable[Mapping[str, str]],
    expressions: Iterable[Mapping[str, str]],
    fixed: bool,
) -> str:
    """The expression with each call replaced by the expression it calls.

    Each called expression takes the arguments of its call, an input
    renamed or an expression substituted as a whole (its parentheses
    kept), and the renamed coefficients and constants; in a fixed-units
    formulation, a quantity equation keeps its value in its output unit
    through its factor.
    """
    triples = list(zip(calls, renames, expressions, strict=True))
    text, _ = _call_sites(written, {call.alias for call, _, _ in triples})
    bodies: dict[str, ast.expr] = {}
    for i, (call, rename, passed) in enumerate(triples):
        part = call.formulation
        into = _Into(rename, passed)
        tree = into.visit(ast.parse(part.expression, mode="eval").body)
        if fixed and not part.fixed_units and part.output_factor != 1.0:
            tree = ast.BinOp(ast.Constant(part.output_factor), ast.Mult(), tree)
        bodies[f"_call_{i}"] = tree

    class Substitute(ast.NodeTransformer):
        def visit_Name(self, node: ast.Name) -> ast.expr:
            return bodies.get(node.id, node)

    return ast.unparse(Substitute().visit(ast.parse(text, mode="eval").body))


class _Builder:
    def __init__(
        self,
        data: dict[str, dict[str, Any]],
        owners: Mapping[tuple[str, str], str | None] | None = None,
    ) -> None:
        self.data = data
        self.owners = owners or {}
        self.semantics = semantic_catalog()
        self.kinds: dict[str, QuantityKind] = dict(self.semantics.quantity_kinds)
        self.references: dict[str, Reference] = {}
        self.constants: dict[str, PhysicalConstant] = {}
        #: The definition of a constant, scaled to its unit.
        self.definitions: dict[str, Any] = {}
        self.scales: dict[str, ConventionalScale] = {}
        self.notations: dict[str, Notation] = {}
        self.named: dict[str, NamedAssumption] = {}
        self.equations: dict[str, GeneralEquation] = {}

    def reference(self, where: str, key: Any) -> str:
        if not isinstance(key, str) or key not in self.references:
            msg = f"{where}: unknown reference {key!r}"
            raise CatalogError(msg)
        return str(key)

    def optional_reference(self, where: str, key: Any) -> str | None:
        return None if key is None else self.reference(where, key)

    def unit(self, where: str, name: Any) -> str:
        if name not in self.semantics.units:
            msg = f"{where}: unknown unit {name!r}"
            raise CatalogError(msg)
        return str(name)

    def build_kinds(self) -> None:
        # A kind may specialize another kind of the catalog, whatever the
        # order of the families: each is built after its parent.
        pending = dict(self.data["kinds"])
        while pending:
            ready = [
                name
                for name, table in pending.items()
                if not isinstance(table, dict)
                or table.get("specialization_of") not in pending
            ]
            if not ready:
                msg = (
                    f"kinds: specializations form a cycle: {', '.join(sorted(pending))}"
                )
                raise CatalogError(msg)
            for name in ready:
                self.kind_entry(name, pending.pop(name))

    def kind_entry(self, name: str, table: Any) -> None:
        """A kind of the catalog, specializing a QUDT kind or another one."""
        where = f"kinds.{name}"
        f = _fields(
            where,
            table,
            ("label", "specialization_of"),
            (
                "description",
                "matches",
                "scale_type",
                "cf_standard_names",
                "units",
                "bounds",
            ),
        )
        if name in self.kinds:
            msg = f"{where}: already a QUDT kind"
            raise CatalogError(msg)
        parent = self.kinds.get(f["specialization_of"])
        if parent is None:
            msg = f"{where}.specialization_of: unknown kind {f['specialization_of']!r}"
            raise CatalogError(msg)
        # Units the parent does not take: a scale of the surface layer
        # (q_*), signed, under DimensionlessRatio, written in g/kg.
        added = []
        if f["units"] is not None and not isinstance(f["units"], list):
            msg = f"{where}.units: expected a list of unit names"
            raise CatalogError(msg)
        for i, unit_name in enumerate(f["units"] or ()):
            unit = self.unit(f"{where}.units[{i}]", unit_name)
            if self.semantics.units[unit].dimension_vector != parent.dimension_vector:
                msg = (
                    f"{where}.units[{i}]: {unit} is not of the dimension of "
                    f"{parent.name}"
                )
                raise CatalogError(msg)
            if unit not in parent.applicable_units and unit not in added:
                added.append(unit)
        # A kind may be on an interval scale under a ratio-scale parent:
        # the modified refractivity M has a conventional origin.
        scale_type = parent.scale_type
        if f["scale_type"] is not None:
            scale_type = _enum(f"{where}.scale_type", ScaleType, f["scale_type"])
        cf = self.cf_links(f"{where}.cf_standard_names", f["cf_standard_names"], parent)
        applicable = (*parent.applicable_units, *added)
        bounds = None
        if f["bounds"] is not None:
            w = f"{where}.bounds"
            required = ("low", "high", "unit", "criterion")
            b = _fields(w, f["bounds"], required, ("infinite",))
            infinite = b["infinite"] is True
            if b["infinite"] not in (None, True):
                msg = f"{w}.infinite: expected true, or no key"
                raise CatalogError(msg)
            unit = self.unit(f"{w}.unit", b["unit"])
            if unit not in applicable:
                msg = f"{w}.unit: {unit} does not apply to {name}"
                raise CatalogError(msg)
            low, high = _bound(f"{w}.low", b["low"]), _bound(f"{w}.high", b["high"])
            opened = math.isinf(low) + math.isinf(high)
            if not low < high or (opened == 2 and not infinite):
                msg = f"{w}: expected low < high, one of them finite"
                raise CatalogError(msg)
            if infinite and not opened:
                msg = f"{w}.infinite: neither end is infinite"
                raise CatalogError(msg)
            if not isinstance(b["criterion"], str) or not b["criterion"]:
                msg = f"{w}.criterion: expected the reason, as text"
                raise CatalogError(msg)
            bounds = KindBounds(low, high, unit, b["criterion"], infinite)
        self.kinds[name] = QuantityKind(
            name=name,
            origin="nomogram",
            iri=None,
            label=f["label"],
            dimension_vector=parent.dimension_vector,
            specialization_of=parent.name,
            scale_type=scale_type,
            delta=parent.delta and scale_type is ScaleType.RATIO,
            applicable_units=applicable,
            added_units=tuple(added),
            matches=_matches(where, f["matches"]) + cf,
            bounds=bounds,
        )

    def check_kind_bounds(self) -> None:
        """A kind narrows the bounds it inherits, never widens them."""
        units = self.semantics.units
        for name, kind in self.kinds.items():
            if kind.bounds is None or kind.specialization_of is None:
                continue
            inherited = _kind_bounds(self.kinds, kind.specialization_of)
            if inherited is None:
                continue
            source, target = units[inherited.unit].pint, units[kind.bounds.unit].pint
            low, high = (
                end if math.isinf(end) else float(Q_(end, source).to(target).magnitude)
                for end in (inherited.low, inherited.high)
            )
            margin = 1e-9 * max(abs(e) for e in (low, high, 1.0) if math.isfinite(e))
            if kind.bounds.low < low - margin or kind.bounds.high > high + margin:
                msg = (
                    f"kinds.{name}.bounds: [{kind.bounds.low:g}, {kind.bounds.high:g}] "
                    f"{kind.bounds.unit} widens those it inherits, [{low:g}, "
                    f"{high:g}]"
                )
                raise CatalogError(msg)

    def cf_links(
        self, where: str, items: Any, kind: QuantityKind | None = None
    ) -> tuple[ExternalMatch, ...]:
        """Links to CF standard names, each with its SKOS relation and date.

        An item is a table (``name``, ``relation``, ``verified``), or a bare
        name, as format 2 writes it: an exact match, checked when the frozen
        CF subset was extracted. Every name is in that subset; the canonical
        unit of a name given to a ``kind`` has the dimension of the kind.
        """
        if items is not None and not isinstance(items, list):
            msg = f"{where}: expected a list"
            raise CatalogError(msg)
        frozen = self.semantics.cf_standard_names
        found = []
        for i, item in enumerate(items or ()):
            w = f"{where}[{i}]"
            if isinstance(item, str):
                name, relation, verified = (
                    item,
                    MatchRelation.EXACT,
                    self.semantics.extracted,
                )
            else:
                f = _fields(w, item, ("name", "relation", "verified"))
                if not isinstance(f["verified"], datetime.date):
                    msg = f"{w}.verified: expected a date (YYYY-MM-DD)"
                    raise CatalogError(msg)
                name = f["name"]
                relation = _enum(f"{w}.relation", MatchRelation, f["relation"])
                verified = f["verified"]
            if name not in frozen:
                msg = (
                    f"{w}: not in the frozen CF subset: {name} "
                    "(scripts/extract_semantics.py)"
                )
                raise CatalogError(msg)
            canonical = _dimensionality(frozen[name].pint)
            units = self.semantics.units
            if kind is not None and not any(
                canonical == _dimensionality(units[u].pint)
                for u in kind.applicable_units
                if u in units
            ):
                msg = (
                    f"{w}: {name} is in {frozen[name].canonical_units}, "
                    f"no unit of {kind.name}"
                )
                raise CatalogError(msg)
            found.append(ExternalMatch(f"{CF_NAMESPACE}{name}/", relation, verified))
        return tuple(found)

    def build_references(self) -> None:
        for key, table in self.data["references"].items():
            where = f"references.{key}"
            f = _fields(
                where,
                table,
                ("authors", "title", "status"),
                ("year", "container", "doi", "url", "note", "matches"),
            )
            self.references[key] = Reference(
                key=key,
                authors=f["authors"],
                year=f["year"],
                title=f["title"],
                container=f["container"],
                doi=f["doi"],
                url=f["url"],
                status=_enum(f"{where}.status", ReferenceStatus, f["status"]),
                note=f["note"],
                matches=_matches(where, f["matches"]),
            )

    def build_assumptions(self) -> None:
        """The named assumptions, those one implies before it."""
        tables = self.data["assumptions"]

        def build(key: str, path: tuple[str, ...]) -> NamedAssumption:
            if key in self.named:
                return self.named[key]
            where = f"assumptions.{key}"
            if key in path:
                cycle = " -> ".join((*path[path.index(key) :], key))
                msg = f"{where}: implications form a cycle ({cycle})"
                raise CatalogError(msg)
            f = _fields(
                where,
                tables[key],
                ("label", "category", "definition", "sources"),
                ("implies", "criterion", "keywords", "matches", "equation"),
            )
            (label,) = _texts(f"{where}.label", [f["label"]])
            (definition,) = _texts(f"{where}.definition", [f["definition"]])
            if not isinstance(f["sources"], list) or not f["sources"]:
                msg = f"{where}.sources: a definition names at least one source"
                raise CatalogError(msg)
            sources = []
            for i, item in enumerate(f["sources"]):
                w = f"{where}.sources[{i}]"
                s = _fields(w, item, ("reference",), ("section",))
                if s["section"] is not None:
                    _texts(f"{w}.section", [s["section"]])
                sources.append(
                    AssumptionSource(
                        self.reference(f"{w}.reference", s["reference"]), s["section"]
                    )
                )
            if f["criterion"] is not None:
                _texts(f"{where}.criterion", [f["criterion"]])
            if f["equation"] not in (None, *self.data["general_equations"]):
                msg = f"{where}.equation: unknown general equation {f['equation']!r}"
                raise CatalogError(msg)
            implies = _texts(f"{where}.implies", f["implies"])
            for name in implies:
                if name not in tables:
                    msg = f"{where}.implies: unknown assumption {name!r}"
                    raise CatalogError(msg)
            if len(set(implies)) < len(implies):
                msg = f"{where}.implies: an assumption named twice"
                raise CatalogError(msg)
            direct = tuple(build(name, (*path, key)) for name in implies)
            _check_implied(f"{where}.implies", direct)
            self.named[key] = NamedAssumption(
                key=key,
                label=label,
                category=_enum(f"{where}.category", AssumptionCategory, f["category"]),
                definition=definition,
                sources=tuple(sources),
                implies=direct,
                criterion=f["criterion"],
                keywords=_keywords(f"{where}.keywords", f["keywords"]),
                matches=_matches(where, f["matches"]),
                equation=f["equation"],
            )
            return self.named[key]

        # In the order written, not that of the implications.
        self.named = {key: build(key, ()) for key in tables}

    def special_cases(self, where: str, items: Any) -> tuple[SpecialCase, ...]:
        """What an entry comes from: ``{ equation, exact, conditions }`` tables."""
        if items is None:
            return ()
        if not isinstance(items, list) or not items:
            msg = (
                f"{where}: expected a list of {{ equation, exact, conditions }} tables"
            )
            raise CatalogError(msg)
        found: dict[str, SpecialCase] = {}
        for i, item in enumerate(items):
            w = f"{where}[{i}]"
            f = _fields(w, item, ("equation", "exact", "conditions"), ("reference",))
            key = f["equation"]
            if not isinstance(key, str) or key not in self.equations:
                msg = f"{w}.equation: unknown general equation {key!r}"
                raise CatalogError(msg)
            if not isinstance(f["exact"], bool):
                msg = f"{w}.exact: expected true or false"
                raise CatalogError(msg)
            (conditions,) = _texts(f"{w}.conditions", [f["conditions"]])
            if key in found:
                msg = f"{where}: {key} named twice"
                raise CatalogError(msg)
            found[key] = SpecialCase(
                self.equations[key],
                f["exact"],
                conditions,
                self.optional_reference(f"{w}.reference", f["reference"]),
            )
        for key in found:
            for case in found.values():
                if key in (e.key for e in case.equation.generalizations):
                    msg = (
                        f"{where}: {case.equation.key} already comes from {key}; "
                        f"name {case.equation.key} alone"
                    )
                    raise CatalogError(msg)
        return tuple(found.values())

    def build_general_equations(self) -> None:
        """The general equations, each after those it comes from."""
        tables = self.data["general_equations"]

        def sources(table: Any) -> list[str]:
            items = table.get("special_case_of") if isinstance(table, dict) else None
            names = [
                item.get("equation")
                for item in (items if isinstance(items, list) else ())
                if isinstance(item, dict)
            ]
            return [name for name in names if isinstance(name, str)]

        pending = dict(tables)
        while pending:
            ready = [
                key
                for key, table in pending.items()
                if not set(sources(table)) & set(pending)
            ]
            if not ready:
                # Without those that only come from the cycle.
                while unused := set(pending) - {
                    s for table in pending.values() for s in sources(table)
                }:
                    for key in unused:
                        del pending[key]
                msg = (
                    "general_equations: special cases form a cycle: "
                    f"{', '.join(sorted(pending))}"
                )
                raise CatalogError(msg)
            for key in ready:
                self.equations[key] = self.general_equation(key, pending.pop(key))
        # In the order written, not that of the special cases.
        self.equations = {key: self.equations[key] for key in tables}

    def general_equation(self, key: str, table: Any) -> GeneralEquation:
        """An equation with derivatives: read, homogeneous, with its sources."""
        where = f"general_equations.{key}"
        f = _fields(
            where,
            table,
            ("label", "equation", "variables", "citations"),
            ("note", "keywords", "matches", "special_case_of"),
        )
        (label,) = _texts(f"{where}.label", [f["label"]])
        (equation,) = _texts(f"{where}.equation", [f["equation"]])
        if f["note"] is not None:
            _texts(f"{where}.note", [f["note"]])
        if not isinstance(f["variables"], list):
            msg = f"{where}.variables: expected a list of tables"
            raise CatalogError(msg)
        variables = []
        for i, item in enumerate(f["variables"]):
            w = f"{where}.variables[{i}]"
            v = _fields(w, item, ("identifier", "kind", "description"))
            _texts(w, [v["identifier"], v["description"]])
            variables.append(
                EquationVariable(
                    v["identifier"],
                    self.kind(f"{w}.kind", v["kind"]).name,
                    v["description"],
                )
            )
        names = [v.identifier for v in variables]
        if len(set(names)) < len(names):
            msg = f"{where}.variables: an identifier declared twice"
            raise CatalogError(msg)
        if not isinstance(f["citations"], list) or not f["citations"]:
            msg = f"{where}.citations: a general equation cites at least one source"
            raise CatalogError(msg)
        for i, item in enumerate(f["citations"]):
            # No domain, unit nor accuracy: it gives no value.
            _fields(
                f"{where}.citations[{i}]",
                item,
                ("reference",),
                ("equation", "notation", "note", "assumptions"),
            )
        citations = self.citations(
            f"{where}.citations", f["citations"], key, (), set(names), set()
        )
        built = GeneralEquation(
            key=key,
            label=label,
            equation=equation,
            variables=tuple(variables),
            citations=citations,
            note=f["note"],
            keywords=_keywords(f"{where}.keywords", f["keywords"]),
            matches=_matches(where, f["matches"]),
            special_case_of=self.special_cases(
                f"{where}.special_case_of", f["special_case_of"]
            ),
            family=self.owners.get(("general_equations", key)),
        )
        try:
            used = {s.name for m in built.members for s in m.free_symbols}
            unused = sorted(set(names) - used)
            if unused:
                msg = f"{where}: declared but not used: {', '.join(unused)}"
                raise CatalogError(msg)
            _check_dimensions(
                built.members, {v.identifier: self.kinds[v.kind] for v in variables}
            )
        except ExpressionError as exc:
            msg = f"{where}.equation: {exc}"
            raise CatalogError(msg) from None
        except DimensionError as exc:
            msg = f"{where}: not dimensionally homogeneous: {exc}"
            raise CatalogError(msg) from None
        return built

    def build_constants(self) -> None:
        for key, table in self.data["constants"].items():
            where = f"constants.{key}"
            f = _fields(
                where,
                table,
                ("identifier", "value", "unit", "description", "reference"),
                (
                    "nature",
                    "uncertainty",
                    "conditions",
                    "definition",
                    "constants",
                    "tolerance",
                    "note",
                    "matches",
                ),
            )
            nature = None
            if f["nature"] is not None:
                nature = _enum(f"{where}.nature", ConstantNature, f["nature"])
            value, printed = _printed_number(f"{where}.value", f["value"])
            uncertainty = None
            if f["uncertainty"] is not None:
                uncertainty = _number(f"{where}.uncertainty", f["uncertainty"])
                if nature is ConstantNature.EXACT:
                    msg = f"{where}.uncertainty: an exact constant has none"
                    raise CatalogError(msg)
                if uncertainty <= 0:
                    msg = f"{where}.uncertainty: expected a positive number"
                    raise CatalogError(msg)
            for name in ("conditions", "definition", "note"):
                text = f[name]
                if text is not None and (not isinstance(text, str) or not text.strip()):
                    msg = f"{where}.{name}: expected a non-empty string"
                    raise CatalogError(msg)
            conditions = f["conditions"]
            components = f["constants"] or []
            if not isinstance(components, list) or not all(
                isinstance(c, str) for c in components
            ):
                msg = f"{where}.constants: expected a list of constant keys"
                raise CatalogError(msg)
            tolerance = None
            if f["tolerance"] is not None:
                tolerance = _number(f"{where}.tolerance", f["tolerance"])
                if tolerance <= 0:
                    msg = f"{where}.tolerance: expected a positive number"
                    raise CatalogError(msg)
                if not f["note"]:
                    msg = (
                        f"{where}.tolerance: a note must say by how much and why "
                        "the source departs from its definition"
                    )
                    raise CatalogError(msg)
            if f["definition"] is None and (components or tolerance is not None):
                name = "constants" if components else "tolerance"
                msg = f"{where}.{name}: only with a definition"
                raise CatalogError(msg)
            self.constants[key] = PhysicalConstant(
                key=key,
                identifier=f["identifier"],
                value=value,
                unit=self.unit(f"{where}.unit", f["unit"]),
                description=f["description"],
                reference=self.reference(f"{where}.reference", f["reference"]),
                matches=_matches(where, f["matches"]),
                nature=nature,
                uncertainty=uncertainty,
                conditions=conditions,
                printed=printed,
                definition=f["definition"],
                components=tuple(components),
                tolerance=tolerance,
                note=f["note"],
            )
        for key in self.constants:
            self.check_definition(key)
        self.check_definition_cycles()
        for key in self.definitions:
            self.check_value(key)

    def check_definition(self, key: str) -> None:
        """The definition of a constant, if any, uses its components and gives its unit."""
        constant = self.constants[key]
        if constant.definition is None:
            return
        where = f"constants.{key}"
        parts = []
        for name in constant.components:
            if name not in self.constants:
                msg = f"{where}.constants: unknown constant {name!r}"
                raise CatalogError(msg)
            parts.append(self.constants[name])
        identifiers = [p.identifier for p in parts]
        for identifier in identifiers:
            if identifiers.count(identifier) > 1:
                msg = f"{where}.constants: {identifier!r} names two constants"
                raise CatalogError(msg)
        try:
            expr = parse_expression(constant.definition, identifiers)
        except ExpressionError as exc:
            msg = f"{where}.definition: {exc}"
            raise CatalogError(msg) from None
        unused = sorted(set(identifiers) - {s.name for s in expr.free_symbols})
        if unused:
            msg = f"{where}.constants: not used by the definition: {', '.join(unused)}"
            raise CatalogError(msg)
        units = self.semantics.units
        target = units[constant.unit].pint
        function = compile_numeric(expr, tuple(identifiers))
        result = Q_(function(*(Q_(p.value, units[p.unit].pint) for p in parts)))
        try:
            factor = Q_(1.0, result.units).to(target).magnitude
        except pint.errors.DimensionalityError:
            unit = format(result.units, "~P") or "1"
            msg = f"{where}.definition: gives {unit}, not {target}"
            raise CatalogError(msg) from None
        self.definitions[key] = expr * _rational(repr(factor))

    def evaluate(self, key: str, value: Callable[[str], Any]) -> Any:
        """The definition of a constant, on the values ``value`` gives its components."""
        expr = self.definitions[key]
        names = {
            self.constants[n].identifier: n for n in self.constants[key].components
        }
        return expr.xreplace({s: value(names[s.name]) for s in expr.free_symbols})

    def unrounded(self, key: str) -> Any:
        """The exact value of a constant: its definition, recursively, else as printed."""
        if key not in self.definitions:
            return _exact(self.constants[key])
        return self.evaluate(key, self.unrounded)

    def check_value(self, key: str) -> None:
        """The value of a constant agrees with its definition.

        The formula is evaluated in exact arithmetic (π exact), so that an
        exact product is not taken for a rounding, on the values the
        components print and on their unrounded values (the definition of a
        component, recursively): a source may derive a constant from either.
        The value agrees with one of the two results within the tolerance
        the catalog states, else the uncertainty the source gives; an exact
        constant prints a truncation of it (less than one unit of its last
        digit below); any other value is rounded to half a unit of its last
        digit.
        """
        constant = self.constants[key]
        results = [
            self.evaluate(key, lambda name: _exact(self.constants[name])),
            self.evaluate(key, self.unrounded),
        ]
        printed = Decimal(constant.printed or repr(constant.value))
        digit = sympy.Rational(10) ** printed.as_tuple().exponent
        differences = [sympy.N(r - _rational(str(printed)), 30) for r in results]
        if constant.tolerance is not None or constant.uncertainty is not None:
            allowed = _rational(repr(constant.tolerance or constant.uncertainty))
            agrees = any(abs(d) <= allowed for d in differences)
            rule = f"beyond {float(allowed):g}"
        elif constant.nature is ConstantNature.EXACT:
            agrees = any(0 <= d < digit for d in differences)
            rule = "an exact constant prints a truncation of its definition"
        else:
            agrees = any(abs(d) <= digit / 2 for d in differences)
            rule = "beyond half a unit of its last digit"
        if not agrees:
            found = f"{sympy.N(results[0], 20)}"
            if results[1] != results[0]:
                found += f" (unrounded components: {sympy.N(results[1], 20)})"
            msg = (
                f"constants.{key}.value: {printed} departs from its definition "
                f"{constant.definition} = {found} ({rule})"
            )
            raise CatalogError(msg)

    def check_definition_cycles(self) -> None:
        """No constant is defined, through others, by itself."""
        done: set[str] = set()

        def visit(key: str, path: tuple[str, ...]) -> None:
            if key in path:
                cycle = " -> ".join((*path[path.index(key) :], key))
                msg = f"constants.{key}: definitions form a cycle ({cycle})"
                raise CatalogError(msg)
            if key in done:
                return
            for name in self.constants[key].components:
                visit(name, (*path, key))
            done.add(key)

        for key in sorted(self.constants):
            visit(key, ())

    def build_notations(self) -> dict[str, Notation]:
        notations = {}
        for key, table in self.data["notations"].items():
            where = f"notations.{key}"
            f = _fields(where, table, ("label", "symbols"), ("reference",))
            _check_symbols(f"{where}.symbols", f["symbols"])
            notations[key] = Notation(
                key=key,
                label=f["label"],
                symbols=MappingProxyType(dict(f["symbols"])),
                reference=self.optional_reference(f"{where}.reference", f["reference"]),
            )
        return notations

    def build_trade_terms(self) -> dict[str, TradeTerm]:
        terms = {}
        for key, table in self.data["trade_terms"].items():
            where = f"trade_terms.{key}"
            f = _fields(where, table, ("term", "language", "meanings"), ("matches",))
            meanings = []
            for i, item in enumerate(f["meanings"]):
                w = f"{where}.meanings[{i}]"
                m = _fields(w, item, ("community", "kind", "definition", "sources"))
                self.kind(f"{w}.kind", m["kind"])
                sources = tuple(self.reference(f"{w}.sources", s) for s in m["sources"])
                meanings.append(
                    TradeMeaning(m["community"], m["kind"], m["definition"], sources)
                )
            terms[key] = TradeTerm(
                key=key,
                term=f["term"],
                language=f["language"],
                meanings=tuple(meanings),
                matches=_matches(where, f["matches"]),
            )
        return terms

    def kind(self, where: str, name: Any) -> QuantityKind:
        if name not in self.kinds:
            msg = f"{where}: unknown kind {name!r}"
            raise CatalogError(msg)
        return self.kinds[name]

    def build_scales(self) -> None:
        tables = self.data["scales"]
        pending = dict(tables)
        # Reference scales first, then each scale after the one it converts to.
        for key, table in pending.items():
            if not isinstance(table, dict):
                msg = f"scales.{key}: expected a table"
                raise CatalogError(msg)
            for name in ("reference_scale", "base"):
                if name in table and not isinstance(table[name], str):
                    msg = f"scales.{key}.{name}: expected a scale key"
                    raise CatalogError(msg)
        while pending:
            ready = [
                key
                for key, table in pending.items()
                if "reference_scale" not in table
                or table.get("base") in self.scales
                or table.get("base") not in tables
            ]
            if not ready:
                msg = f"scales: conversions form a cycle: {', '.join(sorted(pending))}"
                raise CatalogError(msg)
            ready.sort(key=lambda k: "reference_scale" in pending[k])
            for key in ready:
                self.scales[key] = self.scale(key, pending.pop(key))

    def scale(self, key: str, table: Any) -> ConventionalScale:
        where = f"scales.{key}"
        f = _fields(
            where,
            table,
            ("label", "kinds"),
            (
                "reference_scale",
                "unit",
                "differences",
                "reference",
                "symbol",
                "subscript",
                "conversion",
                "base",
                "bounds",
                "convertible",
                "cf_standard_names",
                "note",
            ),
        )
        for name in ("symbol", "subscript", "conversion"):
            if f[name] is not None and (not isinstance(f[name], str) or not f[name]):
                msg = f"{where}.{name}: expected a non-empty string"
                raise CatalogError(msg)
        kinds = tuple(self.kind(f"{where}.kinds", k).name for k in f["kinds"])
        if not kinds:
            msg = f"{where}.kinds: at least one quantity kind"
            raise CatalogError(msg)
        parent = f["reference_scale"]
        if f["convertible"] is not None and not isinstance(f["convertible"], bool):
            msg = f"{where}.convertible: expected true or false"
            raise CatalogError(msg)
        convertible = f["convertible"] is None or f["convertible"]
        cf = self.cf_links(f"{where}.cf_standard_names", f["cf_standard_names"])
        conversion_fields = ("unit", "differences", "conversion", "base", "bounds")
        common = {
            "key": key,
            "label": f["label"],
            "kinds": kinds,
            "reference_scale": parent,
            "reference": self.optional_reference(f"{where}.reference", f["reference"]),
            "symbol": f["symbol"],
            "subscript": f["subscript"],
            "matches": cf,
            "note": f["note"],
        }
        if parent is None:
            given = [n for n in (*conversion_fields, "convertible") if f[n] is not None]
            if given:
                msg = f"{where}: a reference scale has no conversion table ({', '.join(given)})"
                raise CatalogError(msg)
            scale = ConventionalScale(unit=None, points=(), difference=(), **common)
            # One reference scale per kind, specializations included: a
            # reference scale of Temperature is that of the Celsius
            # temperature too. Reference scales are built first: those
            # already built are all reference scales.
            for other in self.scales.values():
                clash = [k for k in kinds if other.applies_to(k, self.kinds)]
                clash += [k for k in other.kinds if scale.applies_to(k, self.kinds)]
                if clash:
                    msg = (
                        f"{where}: {clash[0]} already has a reference scale, "
                        f"{other.key}"
                    )
                    raise CatalogError(msg)
            return scale
        top = self.scales.get(parent)
        if top is None or not top.is_reference:
            msg = f"{where}.reference_scale: {parent!r} is not a reference scale"
            raise CatalogError(msg)
        outside = sorted(k for k in kinds if not top.applies_to(k, self.kinds))
        if outside:
            msg = f"{where}.kinds: {', '.join(outside)} not covered by {parent}"
            raise CatalogError(msg)
        if not convertible:
            given = [n for n in conversion_fields if f[n] is not None and n != "unit"]
            if given:
                msg = f"{where}: a scale without conversion has no {', '.join(given)}"
                raise CatalogError(msg)
            unit = None if f["unit"] is None else self.unit(f"{where}.unit", f["unit"])
            return ConventionalScale(
                unit=unit, points=(), difference=(), convertible=False, **common
            )
        if f["unit"] is None or (f["differences"] is None) == (f["conversion"] is None):
            msg = (
                f"{where}: a derived scale needs a unit and differences, or a unit "
                "and a conversion"
            )
            raise CatalogError(msg)
        unit = self.unit(f"{where}.unit", f["unit"])
        base = None
        if f["base"] is not None and f["base"] != parent:
            base = self.scales.get(f["base"])
            if (
                base is None
                or base.is_reference
                or not base.convertible
                or not set(kinds) <= set(base.kinds)
            ):
                msg = (
                    f"{where}.base: {f['base']!r} is not a convertible scale of "
                    "the same kinds"
                )
                raise CatalogError(msg)
            if base.reference_scale != parent or base.unit != unit:
                msg = (
                    f"{where}.base: {f['base']} must lead to {parent} in the same "
                    f"unit, {unit}"
                )
                raise CatalogError(msg)
        if f["differences"] is not None:
            if f["bounds"] is not None:
                msg = f"{where}: a table holds over its range, without bounds"
                raise CatalogError(msg)
            on = "reference" if base is None else "base"
            expected = f"[{on} value, {on} value - value] pairs"
            rows = f["differences"]
            if not isinstance(rows, list) or not rows:
                msg = f"{where}.differences: expected {expected}"
                raise CatalogError(msg)
            pairs = [
                _pair(f"{where}.differences[{i}]", row, expected)
                for i, row in enumerate(rows)
            ]
            points = tuple(row[0] for row in pairs)
            if any(b <= a for a, b in pairwise(points)):
                msg = f"{where}.differences: reference values must increase"
                raise CatalogError(msg)
            return ConventionalScale(
                unit=unit,
                points=points,
                difference=tuple(row[1] for row in pairs),
                base=base,
                **common,
            )
        try:
            parse_expression(f["conversion"], ["x"])
        except ExpressionError as exc:
            msg = f"{where}.conversion: {exc}"
            raise CatalogError(msg) from None
        bounds = None
        if f["bounds"] is not None:
            values = f["bounds"]
            if (
                not isinstance(values, list)
                or len(values) != 2
                or not all(isinstance(v, int | float) for v in values)
                or not all(math.isfinite(v) for v in values)
            ):
                msg = f"{where}.bounds: expected [low, high], two finite numbers"
                raise CatalogError(msg)
            low, high = (float(v) for v in values)
            if not low < high:
                msg = f"{where}.bounds: empty interval"
                raise CatalogError(msg)
            bounds = (low, high)
        return ConventionalScale(
            unit=unit,
            points=(),
            difference=(),
            base=base,
            conversion=f["conversion"],
            bounds=bounds,
            **common,
        )

    def check_scale(
        self, where: str, variable: Variable, key: Any
    ) -> ConventionalScale:
        """The scale ``key`` for a variable, if it applies to its kind and unit."""
        scale = self.scales.get(key)
        if scale is None:
            msg = f"{where}: unknown scale {key!r}"
            raise CatalogError(msg)
        if not scale.applies_to(variable.kind, self.kinds):
            msg = f"{where}: scale {key} does not apply to {variable.kind}"
            raise CatalogError(msg)
        if scale.unit is not None:
            units = self.semantics.units
            ours = units[variable.unit].dimension_vector
            if ours != units[scale.unit].dimension_vector:
                msg = f"{where}: {variable.unit} cannot be converted to {scale.unit}"
                raise CatalogError(msg)
            # A number, such as a Practical Salinity, is no ratio: 35 is not
            # 35 per mille.
            if scale.unit == "UNITLESS" and variable.unit != "UNITLESS":
                msg = (
                    f"{where}: {key} gives numbers (unit UNITLESS, as Practical "
                    f"Salinity is since 0.4), not values in {variable.unit}"
                )
                raise CatalogError(msg)
        return scale

    def variable(self, where: str, table: Any) -> Variable:
        f = _fields(
            where,
            table,
            ("identifier", "kind", "unit", "description"),
            ("scale", "scale_basis", "band"),
        )
        if f["identifier"] in _RESERVED_IDENTIFIERS:
            msg = (
                f"{where}.identifier: {f['identifier']} names an option of "
                f"evaluate ({', '.join(_RESERVED_IDENTIFIERS)})"
            )
            raise CatalogError(msg)
        kind = self.kind(f"{where}.kind", f["kind"])
        unit = self.unit(f"{where}.unit", f["unit"])
        if unit not in kind.applicable_units:
            msg = f"{where}.unit: {unit} does not apply to {kind.name}"
            raise CatalogError(msg)
        band = f["band"]
        if band is not None and band not in SPECTRAL_BANDS:
            msg = (
                f"{where}.band: unknown spectral band {band!r}; the common names "
                f"are {', '.join(SPECTRAL_BANDS)}"
            )
            raise CatalogError(msg)
        scale, basis = f["scale"], f["scale_basis"]
        if (scale is None) != (basis is None):
            msg = f"{where}: scale and scale_basis go together"
            raise CatalogError(msg)
        if scale is not None:
            plain = Variable(f["identifier"], kind.name, unit, f["description"])
            found = self.check_scale(f"{where}.scale", plain, scale)
            basis = _enum(f"{where}.scale_basis", ScaleBasis, basis)
            if basis is ScaleBasis.STATED:
                msg = (
                    f"{where}: a scale stated by a source goes in its citation "
                    f'(scales = {{ {f["identifier"]} = "{scale}" }})'
                )
                raise CatalogError(msg)
            return Variable(
                f["identifier"],
                kind.name,
                unit,
                f["description"],
                found,
                basis,
                kind_bounds=_kind_bounds(self.kinds, kind.name),
                band=band,
                is_difference=_is_difference(self.kinds, kind.name),
            )
        return Variable(
            f["identifier"],
            kind.name,
            unit,
            f["description"],
            kind_bounds=_kind_bounds(self.kinds, kind.name),
            band=band,
            is_difference=_is_difference(self.kinds, kind.name),
        )

    def coefficients(self, where: str, table: Any) -> tuple[Coefficient, ...]:
        result = []
        for identifier, value in (table or {}).items():
            if isinstance(value, dict):
                place = f"{where}.{identifier}"
                f = _fields(place, value, ("value",), ("unit", "unit_basis", "note"))
                unit, basis = f["unit"], f["unit_basis"]
                if unit is not None:
                    unit = self.unit(f"{place}.unit", unit)
                    if basis is None:
                        msg = (
                            f"{place}: a declared unit needs unit_basis: "
                            '"added" (with a note) here; a unit stated by the '
                            "source goes in its citation (units = { ... })"
                        )
                        raise CatalogError(msg)
                    basis = _enum(f"{place}.unit_basis", UnitBasis, basis)
                    if basis is UnitBasis.STATED:
                        msg = (
                            f"{place}: a unit stated by the source goes in its "
                            f'citation (units = {{ {identifier} = "{unit}" }})'
                        )
                        raise CatalogError(msg)
                    if not f["note"]:
                        msg = f"{place}: an added unit needs a note saying why"
                        raise CatalogError(msg)
                elif basis is not None:
                    msg = f"{place}: unit_basis without a unit"
                    raise CatalogError(msg)
                result.append(
                    Coefficient(
                        identifier,
                        _number(f"{place}.value", f["value"]),
                        unit,
                        f["note"],
                        basis,
                    )
                )
            else:
                number = _number(f"{where}.{identifier}", value)
                result.append(Coefficient(identifier, number, None, None))
        return tuple(result)

    @staticmethod
    def bounds(
        where: str,
        table: Any,
        inputs: tuple[Variable, ...],
        output: Variable | None = None,
    ) -> Mapping[str, tuple[float, float]]:
        """Closed intervals of the inputs, and of the output when given.

        A validity domain (``output`` given) may leave one end open with
        ``inf`` (``[0, inf]``), never both; the bounds of a relation, which
        it samples, are finite.
        """
        names = {v.identifier for v in inputs}
        if output is not None:
            names.add(output.identifier)
        bounds = {}
        if not isinstance(table, dict):
            msg = f"{where}: expected a table of input identifier to [low, high]"
            raise CatalogError(msg)
        for identifier, interval in table.items():
            if identifier not in names:
                what = "an input" if output is None else "an input nor the output"
                msg = f"{where}: {identifier!r} is not {what}"
                raise CatalogError(msg)
            w = f"{where}.{identifier}"
            if output is None:
                low, high = _pair(w, interval, "[low, high], two finite numbers")
            else:
                if not isinstance(interval, list) or len(interval) != 2:
                    msg = f"{w}: expected [low, high], not {interval!r}"
                    raise CatalogError(msg)
                low, high = (_bound(f"{w}[{i}]", v) for i, v in enumerate(interval))
                if math.isinf(low) and math.isinf(high):
                    msg = f"{w}: a domain bounds at least one end; leave it out"
                    raise CatalogError(msg)
            if not low < high:
                msg = f"{where}.{identifier}: empty interval"
                raise CatalogError(msg)
            bounds[identifier] = (low, high)
        return MappingProxyType(bounds)

    def domains(
        self,
        where: str,
        items: Any,
        inputs: tuple[Variable, ...],
        reference: str | None,
        output: Variable | None = None,
    ) -> tuple[ValidityDomain, ...]:
        """Physical domains (``reference`` None), or those a citation states.

        A domain may bound the output too; such a bound states its
        criterion, what makes the source or physics exclude the rest. A
        domain a citation states may give a tolerance at the ends of its
        bounds (see :meth:`tolerance`).
        """
        result = []
        for i, item in enumerate(items or ()):
            w = f"{where}[{i}]"
            optional = (
                "bounds",
                "at_most",
                "at_least",
                "criterion",
                "reference",
                "tolerance",
                "excluded",
            )
            f = _fields(w, item, (), optional)
            if reference is not None and f["reference"] is not None:
                msg = f"{w}: unknown keys: reference"
                raise CatalogError(msg)
            if f["bounds"] is None and f["at_most"] is None and f["at_least"] is None:
                msg = f"{w}: a domain gives bounds, at_most or at_least"
                raise CatalogError(msg)
            bounds: Mapping[str, tuple[float, float]] = MappingProxyType({})
            if f["bounds"] is not None:
                bounds = self.bounds(f"{w}.bounds", f["bounds"], inputs, output)
            at_most = self.relative_bounds(
                f"{w}.at_most", f["at_most"], inputs, output, "at_least"
            )
            at_least = self.relative_bounds(
                f"{w}.at_least", f["at_least"], inputs, output, "at_most"
            )
            bounded = {*bounds, *at_most, *at_least}
            if (
                output is not None
                and output.identifier in bounded
                and not f["criterion"]
            ):
                msg = f"{w}: a bound on the output {output.identifier} states its criterion"
                raise CatalogError(msg)
            tolerance: Mapping[str, tuple[float, float]] = MappingProxyType({})
            if f["tolerance"] is not None:
                if reference is None:
                    msg = (
                        f"{w}.tolerance: a tolerance is the maximum deviation a "
                        "source states; a physical domain has none"
                    )
                    raise CatalogError(msg)
                if not f["criterion"]:
                    msg = f"{w}.tolerance: the criterion states the deviation it comes from"
                    raise CatalogError(msg)
                tolerance = self.tolerance(f"{w}.tolerance", f["tolerance"], bounds)
            excluded: Mapping[str, ExcludedEnd] = MappingProxyType({})
            if f["excluded"] is not None:
                if reference is not None:
                    msg = (
                        f"{w}.excluded: only a physical domain excludes an end, "
                        "where the formula has no value"
                    )
                    raise CatalogError(msg)
                excluded = self.excluded(f"{w}.excluded", f["excluded"], bounds)
            result.append(
                ValidityDomain(
                    basis=DomainBasis.PHYSICAL
                    if reference is None
                    else DomainBasis.STATED,
                    bounds=bounds,
                    criterion=f["criterion"],
                    reference=(
                        reference
                        if reference is not None
                        else self.optional_reference(f"{w}.reference", f["reference"])
                    ),
                    tolerance=tolerance,
                    at_most=at_most,
                    at_least=at_least,
                    excluded=excluded,
                )
            )
        return tuple(result)

    @staticmethod
    def excluded(
        where: str, table: Any, bounds: Mapping[str, tuple[float, float]]
    ) -> Mapping[str, ExcludedEnd]:
        """The ends of bounds that are outside: "low", "high" or "both"."""
        if not isinstance(table, dict) or not table:
            msg = f'{where}: expected a table of variable to "low", "high" or "both"'
            raise CatalogError(msg)
        ends: dict[ExcludedEnd, tuple[int, ...]] = {
            "low": (0,),
            "high": (1,),
            "both": (0, 1),
        }
        for identifier, end in table.items():
            w = f"{where}.{identifier}"
            if identifier not in bounds:
                msg = f"{w}: the domain does not bound {identifier}"
                raise CatalogError(msg)
            if not isinstance(end, str) or end not in ends:
                msg = f'{w}: expected "low", "high" or "both"'
                raise CatalogError(msg)
            if any(math.isinf(bounds[identifier][i]) for i in ends[end]):
                msg = f"{w}: an infinite end has no value to exclude"
                raise CatalogError(msg)
        return MappingProxyType(dict(table))

    @staticmethod
    def relative_bounds(
        where: str,
        table: Any,
        inputs: tuple[Variable, ...],
        output: Variable | None,
        opposite: str,
    ) -> Mapping[str, str]:
        """Relative bounds: a variable to the variable bounding it, by identifier.

        Both are variables of the formulation (inputs, or the output), two
        different ones; a bound involving the output is written on it, the
        one form the search for the root of an implicit equation reads
        (``opposite`` names the table that takes it). Their unit and scale
        are checked on the formulation built (:func:`_check_relative_bounds`).
        """
        if table is None:
            return MappingProxyType({})
        expected = "a table of variable to the variable bounding it"
        if not isinstance(table, dict) or not table:
            msg = f"{where}: expected {expected}"
            raise CatalogError(msg)
        variables = {v.identifier: v for v in (*inputs, *((output,) if output else ()))}
        result = {}
        for identifier, other in table.items():
            w = f"{where}.{identifier}"
            if not isinstance(other, str):
                msg = f"{w}: expected the identifier of a variable"
                raise CatalogError(msg)
            for name in (identifier, other):
                if name not in variables:
                    msg = f"{w}: {name!r} is not a variable of the formulation"
                    raise CatalogError(msg)
            if identifier == other:
                msg = f"{w}: a variable does not bound itself"
                raise CatalogError(msg)
            if output is not None and other == output.identifier:
                msg = (
                    f"{w}: a bound involving the output is written on it: "
                    f'{opposite} = {{ {other} = "{identifier}" }}'
                )
                raise CatalogError(msg)
            result[identifier] = other
        return MappingProxyType(result)

    def tolerance(
        self, where: str, table: Any, bounds: Mapping[str, tuple[float, float]]
    ) -> Mapping[str, tuple[float, float]]:
        """The tolerance at the ends of bounds: one number, or [low, high].

        Positive and finite, in the unit of the variable, taken as a
        difference; only for a variable the domain bounds, and only at a
        finite end.
        """
        if not isinstance(table, dict) or not table:
            msg = f"{where}: expected a table of bounded identifier to a number or [low, high]"
            raise CatalogError(msg)
        result = {}
        for identifier, value in table.items():
            w = f"{where}.{identifier}"
            if identifier not in bounds:
                msg = f"{w}: {identifier!r} is not bounded by this domain"
                raise CatalogError(msg)
            if isinstance(value, list):
                low, high = _pair(w, value, "a number or [low, high]")
            else:
                low = high = _number(w, value)
            for end, number in zip(bounds[identifier], (low, high), strict=True):
                if number < 0:
                    msg = f"{w}: expected a deviation of 0 or more, not {number!r}"
                    raise CatalogError(msg)
                if number > 0 and math.isinf(end):
                    msg = f"{w}: an infinite end takes no tolerance"
                    raise CatalogError(msg)
            if low == 0 and high == 0:
                msg = f"{w}: a tolerance of 0 widens nothing; leave it out"
                raise CatalogError(msg)
            result[identifier] = (low, high)
        return MappingProxyType(result)

    def citations(
        self,
        where: str,
        items: Any,
        formulation: str,
        inputs: tuple[Variable, ...],
        names: set[str],
        coefficients: set[str],
        outputs: tuple[Variable, ...] = (),
    ) -> tuple[Citation, ...]:
        result = []
        seen = set()
        by_identifier = {v.identifier: v for v in (*inputs, *outputs)}
        for i, item in enumerate(items or ()):
            w = f"{where}[{i}]"
            f = _fields(
                w,
                item,
                ("reference",),
                (
                    "equation",
                    "notation",
                    "domains",
                    "units",
                    "scales",
                    "accuracy",
                    "note",
                    "assumptions",
                ),
            )
            reference = self.reference(f"{w}.reference", f["reference"])
            if f["note"] is not None and not isinstance(f["note"], str):
                msg = f"{w}.note: expected a text"
                raise CatalogError(msg)
            equation = f["equation"]
            if type(equation) is int:  # a number may go without quotes
                equation = str(equation)
            if equation is not None and not isinstance(equation, str):
                msg = f"{w}.equation: expected a text or a whole number"
                raise CatalogError(msg)
            if (reference, equation) in seen:
                msg = f"{w}: {reference} cited twice for the same equation"
                raise CatalogError(msg)
            seen.add((reference, equation))
            units = {}
            for identifier, unit in (f["units"] or {}).items():
                if identifier not in coefficients:
                    msg = f"{w}.units: {identifier!r} is not a coefficient"
                    raise CatalogError(msg)
                units[identifier] = self.unit(f"{w}.units.{identifier}", unit)
            scales = {}
            for identifier, scale in (f["scales"] or {}).items():
                variable = by_identifier.get(identifier)
                if variable is None:
                    msg = f"{w}.scales: {identifier!r} is not a variable"
                    raise CatalogError(msg)
                scales[identifier] = self.check_scale(
                    f"{w}.scales.{identifier}", variable, scale
                )
            result.append(
                Citation(
                    reference=reference,
                    equation=equation,
                    notation=self.citation_notation(
                        f"{w}.notation", f["notation"], formulation, reference, names
                    ),
                    domains=self.domains(
                        f"{w}.domains",
                        f["domains"],
                        inputs,
                        reference,
                        outputs[0] if outputs else None,
                    ),
                    units=MappingProxyType(units),
                    scales=MappingProxyType(scales),
                    accuracy=f["accuracy"],
                    note=f["note"],
                    assumptions=self.stated(
                        f"{w}.assumptions", f["assumptions"], reference
                    ),
                )
            )
        return tuple(result)

    def names(self, where: str, items: Any) -> tuple[NamedAssumption, ...]:
        """The named assumptions an assumption amounts to, by key."""
        names = _texts(where, items)
        for name in names:
            if name not in self.named:
                msg = f"{where}: unknown assumption {name!r}"
                raise CatalogError(msg)
        if len(set(names)) < len(names):
            msg = f"{where}: an assumption named twice"
            raise CatalogError(msg)
        found = tuple(self.named[name] for name in names)
        _check_implied(where, found)
        return found

    def stated(self, where: str, items: Any, reference: str) -> tuple[Assumption, ...]:
        """Assumptions a source states: texts, or tables naming them too."""
        if items is None:
            return ()
        if not isinstance(items, list):
            msg = f"{where}: expected a list of texts or {{ text, names }} tables"
            raise CatalogError(msg)
        found = []
        for i, item in enumerate(items):
            w = f"{where}[{i}]"
            table = item if isinstance(item, dict) else {"text": item}
            f = _fields(w, table, ("text",), ("names",))
            (text,) = _texts(f"{w}.text", [f["text"]])
            found.append(
                Assumption(
                    text,
                    AssumptionStatus.STATED,
                    reference,
                    self.names(f"{w}.names", f["names"]),
                )
            )
        return tuple(found)

    def assumptions(self, where: str, items: Any) -> tuple[Assumption, ...]:
        """Assumptions noted on a formulation, those its sources do not state."""
        if items is None:
            return ()
        if not isinstance(items, list):
            msg = f"{where}: expected a list of {{ text, status }} tables"
            raise CatalogError(msg)
        found = []
        for i, item in enumerate(items):
            w = f"{where}[{i}]"
            f = _fields(w, item, ("status",), ("text", "names", "reference"))
            names = self.names(f"{w}.names", f["names"])
            text = f["text"]
            if text is not None:
                (text,) = _texts(f"{w}.text", [text])
            try:
                status = AssumptionStatus(f["status"])
            except ValueError:
                status = None
            if status is None or status is AssumptionStatus.STATED:
                known = ", ".join(
                    s.value
                    for s in AssumptionStatus
                    if s is not AssumptionStatus.STATED
                )
                msg = (
                    f"{w}.status: expected one of {known}; an assumption the "
                    "source states goes in its citation"
                )
                raise CatalogError(msg)
            reference = self.optional_reference(f"{w}.reference", f["reference"])
            if (reference is None) == (status is AssumptionStatus.STATED_BY_OTHER):
                msg = (
                    f"{w}: a reference is given for, and only for, an assumption "
                    "stated by another source"
                )
                raise CatalogError(msg)
            if text is None and (status is not AssumptionStatus.DEDUCED or not names):
                msg = (
                    f"{w}: missing text; only an assumption deduced by nomogram "
                    "may do without one, when it has a name"
                )
                raise CatalogError(msg)
            found.append(Assumption(text, status, reference, names))
        return tuple(found)

    def citation_notation(
        self, where: str, value: Any, formulation: str, reference: str, names: set[str]
    ) -> Notation | None:
        """A convention of the catalog by key, or the source's own symbols."""
        if value is None:
            return None
        if isinstance(value, str):
            if value not in self.notations:
                msg = f"{where}: unknown notation {value!r}"
                raise CatalogError(msg)
            return self.notations[value]
        if not isinstance(value, dict):
            msg = f"{where}: expected a notation key or a table of symbols"
            raise CatalogError(msg)
        unknown = sorted(set(value) - names)
        if unknown:
            msg = f"{where}: not identifiers of the formulation: {', '.join(unknown)}"
            raise CatalogError(msg)
        _check_symbols(where, value)
        return Notation(
            key=f"{formulation}:{reference}",
            label=f"Notation of {reference}",
            symbols=MappingProxyType(dict(value)),
            reference=reference,
        )

    def formulation(self, key: str, table: Any) -> Formulation:
        where = f"formulations.{key}"
        f = _fields(
            where,
            table,
            ("label", "expression", "fixed_units", "output", "inputs"),
            (
                "coefficients",
                "constants",
                "domains",
                "citations",
                "note",
                "matches",
                "keywords",
                "nature",
                "conditions",
                "assumptions",
                "root",
                "special_case_of",
            ),
        )
        output = self.variable(f"{where}.output", f["output"])
        inputs = tuple(
            self.variable(f"{where}.inputs[{i}]", v) for i, v in enumerate(f["inputs"])
        )
        nature = _nature(f"{where}.nature", f["nature"])
        if f["conditions"] is not None and not isinstance(f["conditions"], str):
            msg = f"{where}.conditions: expected a string"
            raise CatalogError(msg)
        constants = []
        for name in f["constants"] or ():
            if name not in self.constants:
                msg = f"{where}.constants: unknown constant {name!r}"
                raise CatalogError(msg)
            constants.append(self.constants[name])
        coefficients = self.coefficients(f"{where}.coefficients", f["coefficients"])
        names = (
            {output.identifier}
            | {v.identifier for v in inputs}
            | {c.identifier for c in coefficients}
            | {k.identifier for k in constants}
        )
        citations = self.citations(
            f"{where}.citations",
            f["citations"],
            key,
            inputs,
            names,
            {c.identifier for c in coefficients},
            (output,),
        )
        if nature is not None:
            # True by definition: nothing fitted, nowhere it stops holding.
            if coefficients:
                msg = f"{where}: a {nature.value} has no empirical coefficient"
                raise CatalogError(msg)
            if any(c.domains for c in citations):
                msg = f"{where}: a {nature.value} holds without a stated domain"
                raise CatalogError(msg)
        formulation = Formulation(
            key=key,
            label=f["label"],
            output=_stated_scales(f"{where}.citations", (output,), citations)[0],
            inputs=_stated_scales(f"{where}.citations", inputs, citations),
            coefficients=_stated_units(f"{where}.citations", coefficients, citations),
            constants=tuple(constants),
            expression=f["expression"],
            fixed_units=_boolean(f"{where}.fixed_units", f["fixed_units"]),
            physical_domains=self.domains(
                f"{where}.domains", f["domains"], inputs, None, output
            ),
            citations=citations,
            note=f["note"],
            matches=_matches(where, f["matches"]),
            family=self.owners.get(("formulations", key)),
            keywords=_keywords(f"{where}.keywords", f["keywords"]),
            nature=nature,
            conditions=f["conditions"],
            noted_assumptions=self.assumptions(
                f"{where}.assumptions", f["assumptions"]
            ),
            root_crossing=_root_crossing(f"{where}.root", f["root"]),
            special_case_of=self.special_cases(
                f"{where}.special_case_of", f["special_case_of"]
            ),
        )
        self.check(where, formulation)
        return formulation

    def feeds(self, output_kind: str, input_kind: str) -> bool:
        """Whether a result of one kind may feed an input of another.

        :func:`nomogram.comparison.feeds` over the kinds of this catalog,
        not those of the bundled one: never a difference for a point, nor
        a kind for one a kind on the way declares it does not feed
        (``QuantityKind.never_feeds``).
        """
        from nomogram.comparison import feeds

        return feeds(output_kind, input_kind, self.kinds)

    @staticmethod
    def part(
        where: str,
        name: Any,
        formulations: Mapping[str, Formulation],
        *,
        explicit: bool = False,
    ) -> Formulation:
        """A formulation of the catalog, by key; ``explicit`` refuses an implicit one.

        A composition, a call or a branch substitutes the expression of
        its parts, which an implicit equation does not have.
        """
        if not isinstance(name, str) or name not in formulations:
            msg = f"{where}: unknown formulation {name!r}"
            raise CatalogError(msg)
        found = formulations[name]
        if explicit and found.implicit:
            msg = (
                f"{where}: {name} is an implicit equation, which a composition, "
                "a call or a branch cannot substitute"
            )
            raise CatalogError(msg)
        return found

    @staticmethod
    def bindings(
        place: str, table: Any, inner: Mapping[str, Formulation]
    ) -> dict[str, dict[str, str]]:
        """The renamings of the inputs of each inner formulation, by its identifier.

        ``bind = { theta = "t" }`` renames an input of every inner
        formulation; ``bind = { theta_1 = { T = "T_1" } }`` those of the
        formulation computing ``theta_1`` only, so that one formulation may
        compute two inputs at different arguments.
        """
        if table is None:
            table = {}
        if not isinstance(table, dict):
            msg = f"{place}.bind: expected a table"
            raise CatalogError(msg)
        every: dict[str, str] = {}
        own: dict[str, dict[str, str]] = {}

        def target(where: str, name: Any) -> str:
            if not isinstance(name, str) or not name:
                msg = f"{where}: expected the identifier of an input"
                raise CatalogError(msg)
            if name in inner:
                msg = f"{where}: {name!r} is computed by {inner[name].key}"
                raise CatalogError(msg)
            return name

        for source, name in table.items():
            if isinstance(name, dict):
                part = inner.get(source)
                if part is None:
                    msg = f"{place}.bind.{source}: no inner formulation computes {source!r}"
                    raise CatalogError(msg)
                names = {v.identifier for v in part.inputs}
                for input_name, renamed in name.items():
                    if input_name not in names:
                        msg = (
                            f"{place}.bind.{source}: {input_name!r} is not an "
                            f"input of {part.key}"
                        )
                        raise CatalogError(msg)
                    own.setdefault(source, {})[input_name] = target(
                        f"{place}.bind.{source}", renamed
                    )
                continue
            if not any(
                source in {v.identifier for v in p.inputs} for p in inner.values()
            ):
                msg = (
                    f"{place}.bind: {source!r} is not an input of an inner formulation"
                )
                raise CatalogError(msg)
            every[source] = target(f"{place}.bind", name)
        renames = {}
        for identifier, part in inner.items():
            rename = {**every, **own.get(identifier, {})}
            renames[identifier] = {
                v.identifier: rename[v.identifier]
                for v in part.inputs
                if v.identifier in rename
            }
        return renames

    def composed(
        self, key: str, table: Any, formulations: Mapping[str, Formulation]
    ) -> Formulation:
        """A formulation written as a composition of others."""
        where = f"formulations.{key}"
        derived = sorted(set(table) & set(_DERIVED))
        if derived:
            msg = f"{where}: a composed formulation takes {', '.join(derived)} from its parts"
            raise CatalogError(msg)
        f = _fields(
            where,
            table,
            ("label", "composition"),
            ("output", "citations", "note", "matches", "keywords", "special_case_of"),
        )
        place = f"{where}.composition"
        c = _fields(place, f["composition"], ("outer", "inner"), ("bind",))
        outer = self.part(f"{place}.outer", c["outer"], formulations, explicit=True)
        if not isinstance(c["inner"], dict) or not c["inner"]:
            msg = f"{place}.inner: expected a table of input identifier to formulation"
            raise CatalogError(msg)
        outer_inputs = {v.identifier: v for v in outer.inputs}
        # Every input a condition reads, alone or in an expression passed to
        # a formulation called (z / L < 0), the pieces having been checked
        # on the formulations that hold them.
        bounded = {
            symbol.name
            for node in sympy.preorder_traversal(outer.sympy_expression)
            if isinstance(node, sympy.Piecewise)
            for _, condition in node.args
            for symbol in condition.free_symbols
        }
        inner: dict[str, Formulation] = {}
        scaled: dict[str, Variable] = {}
        for identifier, name in c["inner"].items():
            w = f"{place}.inner.{identifier}"
            part = self.part(w, name, formulations, explicit=True)
            target = outer_inputs.get(identifier)
            if target is None:
                msg = f"{w}: {outer.key} has no input {identifier!r}"
                raise CatalogError(msg)
            if identifier in bounded:
                # A condition on a computed value is no interval of an input.
                msg = (
                    f"{w}: a condition of {outer.key}'s piecewise definition "
                    f"bounds {identifier}, which {part.key} computes; the "
                    "conditions bound inputs of the composed formulation"
                )
                raise CatalogError(msg)
            if not self.feeds(part.output.kind, target.kind):
                msg = (
                    f"{w}: {part.key} computes {part.output.kind}, "
                    f"but {identifier} is {target.kind}"
                )
                raise CatalogError(msg)
            if not part.output.same_band(target):
                msg = (
                    f"{w}: {part.key} gives the band {part.output.band}, "
                    f"but {identifier} is in the band {target.band}"
                )
                raise CatalogError(msg)
            if part.output.unit != target.unit:
                msg = (
                    f"{w}: {part.key} gives {part.output.unit}, "
                    f"but {identifier} is in {target.unit}"
                )
                raise CatalogError(msg)
            if part.output.scale != target.scale:
                # A part on no scale (an interpolation, a definition) feeds an
                # input on the reference scale, where nothing is converted: its
                # temperatures take that scale. On another scale, converting
                # its inputs would not convert what it computes.
                if (
                    part.output.scale is None
                    and target.scale is not None
                    and target.scale.is_reference
                    and not any(v.scale is not None for v in part.inputs)
                ):
                    scaled[identifier] = target
                else:
                    msg = (
                        f"{w}: {part.key} gives a value on scale "
                        f"{getattr(part.output.scale, 'key', None)}, but {identifier} "
                        f"is on {getattr(target.scale, 'key', None)}"
                    )
                    raise CatalogError(msg)
            inner[identifier] = part
        renames = self.bindings(place, c["bind"], inner)

        # Inputs: those of the outer formulation it still needs, then those of
        # the inner ones; one identifier is one input, alike in every part.
        inputs: dict[str, Variable] = {}
        came_from: dict[str, str] = {}
        pieces = [(outer, v) for v in outer.inputs if v.identifier not in inner]
        for identifier, part in inner.items():
            rename = renames[identifier]
            fed = scaled.get(identifier)
            for v in part.inputs:
                v = dataclasses.replace(
                    v, identifier=rename.get(v.identifier, v.identifier)
                )
                if v.identifier in inner:
                    # One identifier would name two quantities: an input of
                    # this part, and what another part computes.
                    msg = (
                        f"{where}: input {v.identifier!r} of {part.key} is "
                        f"computed by {inner[v.identifier].key}; rename it with bind"
                    )
                    raise CatalogError(msg)
                if (
                    fed is not None
                    and fed.scale is not None
                    and fed.scale.applies_to(v.kind, self.kinds)
                ):
                    v = dataclasses.replace(
                        v, scale=fed.scale, scale_basis=fed.scale_basis
                    )
                pieces.append((part, v))
        for piece, variable in pieces:
            came_from.setdefault(variable.identifier, piece.key)
            known = inputs.setdefault(variable.identifier, variable)
            # An input on no scale merges with one on the reference scale
            # only: on another, its part would receive the converted value.
            other = variable.scale if known.scale is None else known.scale
            if (known.kind, known.unit, known.band) != (
                variable.kind,
                variable.unit,
                variable.band,
            ) or (
                known.scale != variable.scale
                and (
                    None not in (known.scale, variable.scale)
                    or not getattr(other, "is_reference", False)
                )
            ):
                msg = (
                    f"{where}: input {variable.identifier} of {piece.key} differs "
                    "in kind, unit, band or scale from the input of the same name in "
                    "another part; rename it with bind"
                )
                raise CatalogError(msg)
            if known.scale is None and variable.scale is not None:
                # An input on no scale takes any: that of the other part.
                inputs[variable.identifier] = dataclasses.replace(
                    known, scale=variable.scale, scale_basis=variable.scale_basis
                )
                came_from[variable.identifier] = piece.key

        # Part, and formulation that defines it, of each coefficient.
        owner: dict[str, tuple[str, str]] = {}
        coefficients: list[Coefficient] = []
        constants: dict[str, PhysicalConstant] = {}
        for piece in (outer, *inner.values()):
            for coefficient in piece.coefficients:
                origin, _ = _origin(piece, coefficient.identifier)
                if coefficient.identifier in owner:
                    first, defined = owner[coefficient.identifier]
                    if defined == origin:
                        # One part reached twice (directly and inside another):
                        # one coefficient, with the unit a citation states.
                        index = next(
                            i
                            for i, c in enumerate(coefficients)
                            if c.identifier == coefficient.identifier
                        )
                        kept = coefficients[index]
                        if kept.unit is None:
                            coefficients[index] = coefficient
                        elif coefficient.unit not in (None, kept.unit):
                            msg = (
                                f"{where}: coefficient {coefficient.identifier} of "
                                f"{origin} is in {kept.unit} in {first} and in "
                                f"{coefficient.unit} in {piece.key}"
                            )
                            raise CatalogError(msg)
                        continue
                    msg = (
                        f"{where}: coefficient {coefficient.identifier} in both "
                        f"{first} and {piece.key}"
                    )
                    raise CatalogError(msg)
                owner[coefficient.identifier] = (piece.key, origin)
                coefficients.append(coefficient)
            for constant in piece.constants:
                found = constants.setdefault(constant.identifier, constant)
                if found.key != constant.key:
                    msg = (
                        f"{where}: constant {constant.identifier} is {found.key} "
                        f"in one part and {constant.key} in {piece.key}"
                    )
                    raise CatalogError(msg)

        output = outer.output
        if f["output"] is not None:
            output = self.variable(f"{where}.output", f["output"])
            if not self.feeds(output.kind, outer.output.kind):
                msg = (
                    f"{where}.output: {output.kind} is not a specialization of "
                    f"{outer.output.kind}, the output of {outer.key}"
                )
                raise CatalogError(msg)
            if output.unit != outer.output.unit:
                msg = (
                    f"{where}.output: the unit is that of {outer.key}'s output, "
                    f"{outer.output.unit}"
                )
                raise CatalogError(msg)
            if output.scale is not None and output.scale != outer.output.scale:
                msg = (
                    f"{where}.output: the scale is that of {outer.key}'s output, "
                    f"{getattr(outer.output.scale, 'key', None)}"
                )
                raise CatalogError(msg)
            output = dataclasses.replace(
                output,
                scale=outer.output.scale,
                scale_basis=outer.output.scale_basis,
            )

        # Physical domains travel with the inputs they bound. A bound on the
        # outer formulation's output bounds the composed output; one on an
        # inner formulation's output bounds an intermediate value, checked on
        # that part (Formulation.outside_mask), not on the composed one.
        # Relative bounds likewise, under the composed names.
        domains = []
        to_output = {outer.output.identifier: output.identifier}
        for d in outer.physical_domains:
            named = {n for t in (d.at_most, d.at_least) for p in t.items() for n in p}
            if (set(d.bounds) | named) & set(inner):
                continue
            renamed = {to_output.get(k, k): b for k, b in d.bounds.items()}
            domains.append(
                dataclasses.replace(
                    d,
                    bounds=MappingProxyType(renamed),
                    excluded=MappingProxyType(
                        {to_output.get(k, k): end for k, end in d.excluded.items()}
                    ),
                    at_most=_renamed_relative(d.at_most, to_output),
                    at_least=_renamed_relative(d.at_least, to_output),
                )
            )
        for identifier, part in inner.items():
            rename = renames[identifier]
            internal = frozenset({part.output.identifier})
            for d in part.physical_domains:
                on_inputs = {
                    rename.get(k, k): b
                    for k, b in d.bounds.items()
                    if k != part.output.identifier
                }
                at_most = _renamed_relative(d.at_most, rename, internal)
                at_least = _renamed_relative(d.at_least, rename, internal)
                if on_inputs or at_most or at_least:
                    domains.append(
                        dataclasses.replace(
                            d,
                            bounds=MappingProxyType(on_inputs),
                            excluded=MappingProxyType(
                                {
                                    rename.get(k, k): end
                                    for k, end in d.excluded.items()
                                    if k != part.output.identifier
                                }
                            ),
                            at_most=at_most,
                            at_least=at_least,
                        )
                    )

        fixed = any(p.fixed_units for p in (outer, *inner.values()))
        names = {output.identifier} | set(inputs) | set(owner) | set(constants)
        variables = tuple(inputs.values())
        citations = self.citations(
            f"{where}.citations",
            f["citations"],
            key,
            variables,
            names,
            set(owner),
            (output,),
        )
        stated = f"{where}.citations"
        formulation = Formulation(
            key=key,
            label=f["label"],
            output=_stated_scales(
                stated, (output,), citations, {output.identifier: outer.key}
            )[0],
            inputs=_stated_scales(stated, variables, citations, came_from),
            coefficients=_stated_units(
                stated,
                tuple(coefficients),
                citations,
                {identifier: part for identifier, (part, _) in owner.items()},
            ),
            constants=tuple(constants.values()),
            expression=_substitute(outer, inner, renames, fixed),
            fixed_units=fixed,
            physical_domains=tuple(domains),
            citations=citations,
            note=f["note"],
            matches=_matches(where, f["matches"]),
            derivation=Derivation(
                outer.key,
                "composition",
                parts=MappingProxyType({i: p.key for i, p in inner.items()}),
            ),
            family=self.owners.get(("formulations", key)),
            keywords=_keywords(f"{where}.keywords", f["keywords"]),
            special_case_of=self.special_cases(
                f"{where}.special_case_of", f["special_case_of"]
            ),
            parts=(
                *(Part(p, i, MappingProxyType(renames[i])) for i, p in inner.items()),
                Part(outer, None),
            ),
        )
        self.check(where, formulation)
        return formulation

    def called(
        self, key: str, table: Any, formulations: Mapping[str, Formulation]
    ) -> Formulation:
        """A formulation whose expression calls other formulations."""
        where = f"formulations.{key}"
        f = _fields(
            where,
            table,
            ("label", "expression", "fixed_units", "output", "inputs", "calls"),
            (
                "coefficients",
                "constants",
                "domains",
                "citations",
                "note",
                "matches",
                "keywords",
                "conditions",
                "assumptions",
                "root",
                "special_case_of",
            ),
        )
        if f["conditions"] is not None and not isinstance(f["conditions"], str):
            msg = f"{where}.conditions: expected a string"
            raise CatalogError(msg)
        if not isinstance(f["calls"], dict) or not f["calls"]:
            msg = f"{where}.calls: expected a table of alias to formulation"
            raise CatalogError(msg)
        output = self.variable(f"{where}.output", f["output"])
        inputs = tuple(
            self.variable(f"{where}.inputs[{i}]", v) for i, v in enumerate(f["inputs"])
        )
        own_constants: dict[str, PhysicalConstant] = {}
        for name in f["constants"] or ():
            if name not in self.constants:
                msg = f"{where}.constants: unknown constant {name!r}"
                raise CatalogError(msg)
            own_constants[self.constants[name].identifier] = self.constants[name]
        own_coefficients = self.coefficients(f"{where}.coefficients", f["coefficients"])
        own = (
            {output.identifier}
            | {v.identifier for v in inputs}
            | {c.identifier for c in own_coefficients}
            | set(own_constants)
        )
        qualified = sorted(n for n in own if "__" in n)
        if qualified:
            msg = (
                f"{where}: '__' is kept for the coefficients of called "
                f"formulations: {', '.join(qualified)}"
            )
            raise CatalogError(msg)
        aliases: dict[str, Formulation] = {}
        for alias, name in f["calls"].items():
            w = f"{where}.calls.{alias}"
            reserved = (
                alias in FUNCTIONS
                or alias in CONSTANTS
                or alias in (PIECEWISE, MAXIMUM)
            )
            if not alias.isidentifier() or reserved or alias in own:
                msg = f"{w}: {alias!r} cannot name a call: reserved or already used"
                raise CatalogError(msg)
            aliases[alias] = self.part(w, name, formulations, explicit=True)
        try:
            equation = isinstance(f["expression"], str) and _split_equation(
                f["expression"]
            )
        except ExpressionError as exc:
            msg = f"{where}.expression: {exc}"
            raise CatalogError(msg) from None
        # The arguments of an implicit equation may hold its unknown.
        calls = self.calls_written(
            where,
            f["expression"],
            aliases,
            inputs,
            own if equation else own - {output.identifier},
        )
        fixed = _boolean(f"{where}.fixed_units", f["fixed_units"])
        loose = [c.formulation.key for c in calls if c.formulation.fixed_units]
        if loose and not fixed:
            msg = (
                f"{where}: calls {', '.join(dict.fromkeys(loose))}, which only "
                "hold in their declared units: write fixed_units = true"
            )
            raise CatalogError(msg)

        # Each input takes the scale of the inputs it feeds, when that scale
        # applies to its own kind; an input written in an expression feeds
        # the input the expression is passed to (on the reference scale,
        # the only one an expression may reach).
        fed: dict[str, dict[Any, tuple[str, Any]]] = {}
        own_kinds = {v.identifier: v.kind for v in inputs}
        for call in calls:
            for v in call.formulation.inputs:
                if v.scale is None:
                    continue
                argument = call.arguments[v.identifier]
                named = {
                    n.id
                    for n in ast.walk(ast.parse(argument, mode="eval"))
                    if isinstance(n, ast.Name) and n.id in own_kinds
                }
                for name in sorted(named):
                    if v.scale.applies_to(own_kinds[name], self.kinds):
                        target = fed.setdefault(name, {})
                        target[v.scale.key] = (call.formulation.key, v)
        inherited: dict[str, str] = {}
        typed = []
        for variable in inputs:
            scales = fed.get(variable.identifier, {})
            if len(scales) > 1:
                msg = (
                    f"{where}: {variable.identifier} feeds inputs on different "
                    f"scales: {', '.join(sorted(scales))}"
                )
                raise CatalogError(msg)
            if scales:
                (owner, source), *_ = scales.values()
                if variable.scale is not None and variable.scale != source.scale:
                    msg = (
                        f"{where}: {variable.identifier} is on "
                        f"{variable.scale.key}, but feeds {owner} on "
                        f"{source.scale.key}"
                    )
                    raise CatalogError(msg)
                variable = dataclasses.replace(
                    variable, scale=source.scale, scale_basis=source.scale_basis
                )
                inherited[variable.identifier] = owner
            typed.append(variable)

        # Coefficients and constants of the called formulations, renamed:
        # one formulation's coefficients are shared by its calls, and never
        # meet those of another formulation.
        coefficients = list(own_coefficients)
        known = {c.identifier for c in coefficients}
        constants = dict(own_constants)
        renames: list[dict[str, str]] = []
        expressions: list[dict[str, str]] = []
        for call in calls:
            part = call.formulation
            # Inputs passed as such rename the inputs called; expressions
            # are substituted for them.
            rename = {k: a for k, a in call.arguments.items() if a in own_kinds}
            expressions.append(
                {k: a for k, a in call.arguments.items() if a not in own_kinds}
            )
            for coefficient in part.coefficients:
                name = _qualified(part, coefficient.identifier)
                rename[coefficient.identifier] = name
                if name not in known:
                    known.add(name)
                    coefficients.append(
                        dataclasses.replace(coefficient, identifier=name)
                    )
            for constant in part.constants:
                _, written = _origin(part, constant.identifier)
                found = constants.get(written)
                if found is None and written not in own:
                    constants[written] = dataclasses.replace(
                        constant, identifier=written
                    )
                    name = written
                elif found is not None and found.key == constant.key:
                    name = written
                else:
                    name = _qualify(written, constant.key)
                    constants.setdefault(
                        name, dataclasses.replace(constant, identifier=name)
                    )
                rename[constant.identifier] = name
            renames.append(rename)

        names = own | set(known) | set(constants)
        citations = self.citations(
            f"{where}.citations",
            f["citations"],
            key,
            tuple(typed),
            names,
            {c.identifier for c in own_coefficients},
            (output,),
        )
        stated = f"{where}.citations"
        parts: dict[str, Part] = {}
        for call, rename, passed in zip(calls, renames, expressions, strict=True):
            written = ", ".join(f"{k}={v}" for k, v in call.arguments.items())
            parts.setdefault(
                f"{call.alias}({written})",
                Part(
                    call.formulation,
                    f"{call.alias}({written})",
                    MappingProxyType(rename),
                    MappingProxyType(passed),
                ),
            )
        own_names = {c.identifier for c in own_coefficients}
        # A called formulation giving its result on another scale than the
        # reference: the caller states that scale, so that evaluation
        # converts the result back.
        given = _stated_scales(stated, (output,), citations)[0]
        for call in calls:
            scale = call.formulation.output.scale
            if scale is not None and not scale.is_reference and given.scale != scale:
                msg = (
                    f"{where}: {call.formulation.key} gives its result on "
                    f"{scale.key}; state that scale for the output of {key}, "
                    "so that it is converted back"
                )
                raise CatalogError(msg)
        formulation = Formulation(
            key=key,
            label=f["label"],
            output=given,
            inputs=_stated_scales(stated, tuple(typed), citations, inherited),
            coefficients=(
                *_stated_units(stated, tuple(own_coefficients), citations),
                *(c for c in coefficients if c.identifier not in own_names),
            ),
            constants=tuple(constants.values()),
            expression=_developed(f["expression"], calls, renames, expressions, fixed),
            fixed_units=fixed,
            physical_domains=self.domains(
                f"{where}.domains", f["domains"], tuple(typed), None, output
            ),
            citations=citations,
            note=f["note"],
            conditions=f["conditions"],
            matches=_matches(where, f["matches"]),
            derivation=Derivation(
                calls[0].formulation.key,
                "calls",
                parts=MappingProxyType(
                    {s: p.formulation.key for s, p in parts.items()}
                ),
            ),
            family=self.owners.get(("formulations", key)),
            keywords=_keywords(f"{where}.keywords", f["keywords"]),
            parts=tuple(parts.values()),
            calls=tuple(calls),
            written=f["expression"],
            noted_assumptions=self.assumptions(
                f"{where}.assumptions", f["assumptions"]
            ),
            root_crossing=_root_crossing(f"{where}.root", f["root"]),
            special_case_of=self.special_cases(
                f"{where}.special_case_of", f["special_case_of"]
            ),
        )
        _check_passed_units(where, formulation)
        self.check(where, formulation)
        # What the entry declares is used as written, not only by a call.
        declared = set(own_constants) | own_names
        unused = sorted(declared - _written_names(formulation))
        if unused:
            msg = f"{where}: declared but not used: {', '.join(unused)}"
            raise CatalogError(msg)
        return formulation

    def calls_written(
        self,
        where: str,
        expression: Any,
        aliases: Mapping[str, Formulation],
        inputs: tuple[Variable, ...],
        names: Iterable[str],
    ) -> list[Call]:
        """The calls of an expression, checked against what they call.

        An argument is an input of the calling formulation, or an
        expression of its inputs, coefficients and constants (``names``),
        kept as normalized text (``zeta=z_s / L``).
        """
        if not isinstance(expression, str):
            msg = f"{where}.expression: expected a string"
            raise CatalogError(msg)
        try:
            text, sites = _call_sites(expression, aliases)
        except ExpressionError as exc:
            msg = f"{where}.expression: {exc}"
            raise CatalogError(msg) from None
        inside = sorted(
            {
                cast("ast.Name", n.func).id  # found by name
                for node in ast.walk(ast.parse(expression.strip(), mode="eval"))
                if _named_call(node, {PIECEWISE})
                for n in ast.walk(node)
                if _named_call(n, aliases)
            }
        )
        if inside:
            msg = (
                f"{where}.expression: {', '.join(inside)} is called in a "
                "piecewise definition, where its domain would hold in every "
                "branch: define the formulation by branches"
            )
            raise CatalogError(msg)
        bare = sorted(
            {
                n.id
                for n in ast.walk(ast.parse(text, mode="eval"))
                if isinstance(n, ast.Name)
            }
            & set(aliases)
        )
        if bare:
            msg = f"{where}.expression: {', '.join(bare)} is called with its arguments"
            raise CatalogError(msg)
        by_name = {v.identifier: v for v in inputs}
        calls = []
        for site in sites:
            alias = cast("ast.Name", site.func).id  # found by name
            part = aliases[alias]
            w = f"{where}.expression: {alias}()"
            if site.args:
                msg = f"{w}: name its arguments, as {alias}(t=t_d)"
                raise CatalogError(msg)
            arguments: dict[str, str] = {}
            for keyword in site.keywords:
                if keyword.arg is None:
                    msg = f"{w}: name its arguments, as {alias}(t=t_d)"
                    raise CatalogError(msg)
                if keyword.arg in arguments:
                    msg = f"{w}: {keyword.arg} is given twice"
                    raise CatalogError(msg)
                arguments[keyword.arg] = self.call_argument(
                    f"{w}: the argument {keyword.arg}", keyword.value, aliases, names
                )
            expected = [v.identifier for v in part.inputs]
            unknown = sorted(set(arguments) - set(expected))
            missing = [n for n in expected if n not in arguments]
            if unknown or missing:
                msg = (
                    f"{w}: {part.key} takes {', '.join(expected)}"
                    + (f"; unknown {', '.join(unknown)}" if unknown else "")
                    + (f"; missing {', '.join(missing)}" if missing else "")
                )
                raise CatalogError(msg)
            for v in part.inputs:
                argument = arguments[v.identifier]
                if argument in by_name:
                    self.argument(w, part, v, by_name[argument])
                elif v.scale is not None and not v.scale.is_reference:
                    # Only an input takes the scale of the input it feeds,
                    # so that evaluation converts it.
                    msg = (
                        f"{w}: {v.identifier} is on {v.scale.key}; pass it an "
                        "input of the formulation, not an expression"
                    )
                    raise CatalogError(msg)
            calls.append(
                Call(alias, part, MappingProxyType({n: arguments[n] for n in expected}))
            )
        unused = sorted(set(aliases) - {c.alias for c in calls})
        if unused:
            msg = f"{where}.calls: declared but not called: {', '.join(unused)}"
            raise CatalogError(msg)
        return calls

    def call_argument(
        self,
        where: str,
        value: ast.expr,
        aliases: Mapping[str, Formulation],
        names: Iterable[str],
    ) -> str:
        """An argument of a call, as normalized text.

        A name of the calling formulation, or an expression of its inputs,
        coefficients and constants. It may not call a formulation, hold a
        condition or a piecewise definition, nor be a number alone, which
        SymPy would fold into the expression called: a value a source
        gives is a coefficient.
        """
        inner = sorted(
            {
                cast("ast.Name", n.func).id  # found by name
                for n in ast.walk(value)
                if _named_call(n, aliases)
            }
        )
        if inner:
            msg = f"{where} calls {', '.join(inner)}: a call takes no call as argument"
            raise CatalogError(msg)
        if any(
            isinstance(n, ast.Compare | ast.BoolOp) or _named_call(n, {PIECEWISE})
            for n in ast.walk(value)
        ):
            msg = (
                f"{where} holds a condition: define the formulation called by "
                "pieces, or the caller by branches"
            )
            raise CatalogError(msg)
        text = ast.unparse(value)
        try:
            parsed = parse_expression(text, names)
        except ExpressionError as exc:
            msg = (
                f"{where} is an expression of the inputs, coefficients and "
                f"constants of the formulation: {exc}"
            )
            raise CatalogError(msg) from None
        if not parsed.free_symbols:
            msg = f"{where} is a number: declare it as a coefficient, with its source"
            raise CatalogError(msg)
        return text

    def argument(
        self, where: str, part: Formulation, inner: Variable, outer: Variable
    ) -> None:
        """Check that an input may be passed to an input of a called formulation."""
        point = inner.kind in _EVALUATION_POINTS.get(outer.kind, ())
        if not (self.feeds(outer.kind, inner.kind) or point):
            msg = (
                f"{where}: {outer.identifier} is {outer.kind}, but {part.key} "
                f"takes {inner.identifier} as {inner.kind}"
            )
            raise CatalogError(msg)
        if not outer.same_band(inner):
            msg = (
                f"{where}: {outer.identifier} is in the band {outer.band}, but "
                f"{part.key} takes {inner.identifier} in the band {inner.band}"
            )
            raise CatalogError(msg)
        if outer.unit != inner.unit:
            msg = (
                f"{where}: {outer.identifier} is in {outer.unit}, but {part.key} "
                f"takes {inner.identifier} in {inner.unit}"
            )
            raise CatalogError(msg)

    def branched(
        self, key: str, table: Any, formulations: Mapping[str, Formulation]
    ) -> Formulation:
        """A formulation defined by pieces, each a formulation of the catalog."""
        where = f"formulations.{key}"
        derived = sorted(set(table) & set(_DERIVED))
        if derived:
            msg = (
                f"{where}: a formulation by branches takes {', '.join(derived)} "
                "from its branches"
            )
            raise CatalogError(msg)
        f = _fields(
            where,
            table,
            ("label", "branches", "output"),
            ("citations", "note", "matches", "keywords", "special_case_of"),
        )
        if not isinstance(f["branches"], list) or len(f["branches"]) < 2:
            msg = (
                f"{where}.branches: expected a list of at least two "
                "{ formulation, where } tables"
            )
            raise CatalogError(msg)
        output = self.variable(f"{where}.output", f["output"])
        branches: list[tuple[Formulation, str]] = []
        for index, item in enumerate(f["branches"]):
            w = f"{where}.branches[{index}]"
            b = _fields(w, item, ("formulation", "where"), ())
            part = self.part(
                f"{w}.formulation", b["formulation"], formulations, explicit=True
            )
            if not self.feeds(part.output.kind, output.kind):
                msg = (
                    f"{w}: {part.key} computes {part.output.kind}, which is not "
                    f"{output.kind} or a specialization of it"
                )
                raise CatalogError(msg)
            if part.output.unit != output.unit:
                msg = f"{w}: {part.key} gives {part.output.unit}, not {output.unit}"
                raise CatalogError(msg)
            branches.append((part, b["where"]))
        first = branches[0][0]
        for part, _ in branches[1:]:
            if part.output.scale != first.output.scale:
                msg = f"{where}.branches: the branches give values on different scales"
                raise CatalogError(msg)
            if part.fixed_units != first.fixed_units:
                msg = (
                    f"{where}.branches: the branches mix numerical value and "
                    "quantity equations"
                )
                raise CatalogError(msg)
        if output.scale is not None and output.scale != first.output.scale:
            given = first.output.scale.key if first.output.scale else "none"
            msg = (
                f"{where}.output: on {output.scale.key}, but the branches give "
                f"it on {given}"
            )
            raise CatalogError(msg)
        output = dataclasses.replace(
            output, scale=first.output.scale, scale_basis=first.output.scale_basis
        )

        # Inputs: one identifier is one input, alike in every branch.
        inputs: dict[str, Variable] = {}
        came_from: dict[str, str] = {}
        for part, _ in branches:
            for variable in part.inputs:
                came_from.setdefault(variable.identifier, part.key)
                known = inputs.setdefault(variable.identifier, variable)
                if (known.kind, known.unit, known.scale, known.band) != (
                    variable.kind,
                    variable.unit,
                    variable.scale,
                    variable.band,
                ):
                    msg = (
                        f"{where}: input {variable.identifier} of {part.key} "
                        "differs in kind, unit, band or scale from the input of the "
                        "same name in another branch"
                    )
                    raise CatalogError(msg)

        # Formulation that defines each coefficient: one formulation may serve
        # two branches, two formulations may not share a name.
        owner: dict[str, str] = {}
        coefficients: list[Coefficient] = []
        constants: dict[str, PhysicalConstant] = {}
        for part, _ in branches:
            for coefficient in part.coefficients:
                origin, _ = _origin(part, coefficient.identifier)
                if owner.get(coefficient.identifier, origin) != origin:
                    msg = (
                        f"{where}: coefficient {coefficient.identifier} in both "
                        f"{owner[coefficient.identifier]} and {origin}"
                    )
                    raise CatalogError(msg)
                if coefficient.identifier not in owner:
                    owner[coefficient.identifier] = origin
                    coefficients.append(coefficient)
            for constant in part.constants:
                found = constants.setdefault(constant.identifier, constant)
                if found.key != constant.key:
                    msg = (
                        f"{where}: constant {constant.identifier} is {found.key} "
                        f"in one branch and {constant.key} in {part.key}"
                    )
                    raise CatalogError(msg)

        known_names = [*inputs, *owner, *constants]
        for index, (_, condition) in enumerate(branches):
            w = f"{where}.branches[{index}].where"
            try:
                parsed = parse_expression(f"{PIECEWISE}((0, {condition}))", known_names)
            except (ExpressionError, TypeError) as exc:
                msg = f"{w}: {exc}"
                raise CatalogError(msg) from None
            # The condition is pasted into the definition: "t < 0), (1, t > 5"
            # would add a piece no branch gives.
            if len(parsed.args) != 1:
                msg = f"{w}: expected one condition, not {condition!r}"
                raise CatalogError(msg)
        pieces = ", ".join(f"({p.expression}, {c})" for p, c in branches)
        names = {output.identifier} | set(known_names)
        variables = tuple(inputs.values())
        citations = self.citations(
            f"{where}.citations",
            f["citations"],
            key,
            variables,
            names,
            set(owner),
            (output,),
        )
        stated = f"{where}.citations"
        formulation = Formulation(
            key=key,
            label=f["label"],
            output=_stated_scales(
                stated, (output,), citations, {output.identifier: first.key}
            )[0],
            inputs=_stated_scales(stated, variables, citations, came_from),
            coefficients=_stated_units(stated, tuple(coefficients), citations, owner),
            constants=tuple(constants.values()),
            expression=f"{PIECEWISE}({pieces})",
            fixed_units=first.fixed_units,
            physical_domains=(),
            citations=citations,
            note=f["note"],
            matches=_matches(where, f["matches"]),
            derivation=Derivation(
                first.key,
                "branches",
                parts=MappingProxyType({c: p.key for p, c in branches}),
            ),
            family=self.owners.get(("formulations", key)),
            keywords=_keywords(f"{where}.keywords", f["keywords"]),
            branches=tuple(Branch(p, c) for p, c in branches),
            special_case_of=self.special_cases(
                f"{where}.special_case_of", f["special_case_of"]
            ),
        )
        self.check(where, formulation)
        return formulation

    def differentiated(
        self, key: str, table: Any, formulations: Mapping[str, Formulation]
    ) -> Formulation:
        """A formulation derived as the derivative of another.

        See :func:`nomogram.differentiation.derivative`: the inputs,
        coefficients and constants are the source's, the source is its
        part, whose domains apply to the values the derivative receives.
        """
        from nomogram.differentiation import derivative
        from nomogram.similarity import DerivationError

        where = f"formulations.{key}"
        derived = sorted(set(table) & set(_DERIVED))
        if derived:
            msg = f"{where}: a derivative takes {', '.join(derived)} from its source"
            raise CatalogError(msg)
        f = _fields(
            where,
            table,
            ("label", "derivative", "output"),
            ("citations", "note", "matches", "keywords", "special_case_of"),
        )
        place = f"{where}.derivative"
        d = _fields(place, f["derivative"], ("of", "with_respect_to"), ("order",))
        source = self.part(f"{place}.of", d["of"], formulations)
        if not isinstance(d["with_respect_to"], str):
            msg = f"{place}.with_respect_to: expected the identifier of an input"
            raise CatalogError(msg)
        order = 1 if d["order"] is None else d["order"]
        output = self.variable(f"{where}.output", f["output"])
        try:
            formulation = derivative(
                source,
                d["with_respect_to"],
                output,
                order=order,
                key=key,
                label=f["label"],
                kinds=self.kinds,
            )
        except DerivationError as exc:
            msg = f"{place}: {exc}"
            raise CatalogError(msg) from None
        names = {output.identifier, *formulation.names}
        coefficients = {c.identifier for c in formulation.coefficients}
        citations = self.citations(
            f"{where}.citations",
            f["citations"],
            key,
            formulation.inputs,
            names,
            coefficients,
            (output,),
        )
        formulation = dataclasses.replace(
            formulation,
            citations=citations,
            note=f["note"] if f["note"] is not None else formulation.note,
            matches=_matches(where, f["matches"]),
            family=self.owners.get(("formulations", key)),
            keywords=_keywords(f"{where}.keywords", f["keywords"]),
            special_case_of=self.special_cases(
                f"{where}.special_case_of", f["special_case_of"]
            ),
        )
        self.check(where, formulation)
        return formulation

    @staticmethod
    def composition_order(tables: Mapping[str, Any]) -> list[str]:
        """Formulations made of others, each after those it uses."""
        composed = {
            key: table
            for key, table in tables.items()
            if isinstance(table, dict) and set(table) & set(_USING)
        }
        order: list[str] = []

        def visit(key: str, path: list[str]) -> None:
            if key in order:
                return
            if key in path:
                cycle = " -> ".join([*path[path.index(key) :], key])
                msg = f"formulations.{key}: compositions form a cycle: {cycle}"
                raise CatalogError(msg)
            names = _used_formulations(composed[key])
            for name in names:
                if isinstance(name, str) and name in composed:
                    visit(name, [*path, key])
            order.append(key)

        for key in composed:
            visit(key, [])
        return order

    def relation(
        self, key: str, table: Any, formulations: Mapping[str, Formulation]
    ) -> Relation:
        where = f"relations.{key}"
        f = _fields(
            where,
            table,
            ("kind", "subject", "object"),
            ("citation", "accuracy", "at", "bounds", "given", "scale", "note"),
        )
        kind = _enum(f"{where}.kind", RelationKind, f["kind"])
        if f["citation"] is None and kind is RelationKind.APPROXIMATES:
            msg = (
                f"{where}: an approximation states its source; nomogram computes "
                "only equivalences and proportionalities"
            )
            raise CatalogError(msg)
        ends = []
        for role in ("subject", "object"):
            if f[role] not in formulations:
                msg = f"{where}.{role}: unknown formulation {f[role]!r}"
                raise CatalogError(msg)
            ends.append(formulations[f[role]])
        subject, other = ends
        implicit = [e.key for e in ends if e.implicit]
        if implicit and kind is not RelationKind.APPROXIMATES:
            msg = (
                f"{where}: nomogram proves an equivalence or a proportionality on "
                f"explicit expressions; {', '.join(implicit)} is an implicit equation"
            )
            raise CatalogError(msg)
        if subject.output.kind != other.output.kind:
            msg = (
                f"{where}: {subject.key} computes {subject.output.kind}, "
                f"{other.key} computes {other.output.kind}"
            )
            raise CatalogError(msg)
        scale: ScaleConversion = f["scale"] or "convert"
        if scale not in ("convert", "ignore"):
            msg = f"{where}.scale: expected convert or ignore, not {scale!r}"
            raise CatalogError(msg)
        bounds = self.bounds(f"{where}.bounds", f["bounds"] or {}, subject.inputs)
        names = {v.identifier for v in subject.inputs}
        at = {}
        if not isinstance(f["at"] or {}, dict):
            msg = f"{where}.at: expected a table of input identifier to value"
            raise CatalogError(msg)
        for identifier, value in (f["at"] or {}).items():
            if identifier not in names:
                msg = f"{where}.at: {identifier!r} is not an input of {subject.key}"
                raise CatalogError(msg)
            at[identifier] = _number(f"{where}.at.{identifier}", value)
            low, high = bounds.get(identifier, (-math.inf, math.inf))
            if not low <= at[identifier] <= high:
                msg = (
                    f"{where}.at.{identifier}: {value!r} is outside the bounds "
                    f"[{low}, {high}]"
                )
                raise CatalogError(msg)
        accuracy = None
        if f["accuracy"] is not None:
            accuracy = _number(f"{where}.accuracy", f["accuracy"])
            if not accuracy > 0:
                msg = f"{where}.accuracy: expected a positive percentage, not {accuracy!r}"
                raise CatalogError(msg)
        raw_given = f["given"] or {}
        if not isinstance(raw_given, dict) or not all(
            isinstance(v, str) for v in raw_given.values()
        ):
            msg = f"{where}.given: expected a table of expressions, by input identifier"
            raise CatalogError(msg)
        given = dict(raw_given)
        unfed = sorted(
            v.identifier
            for v in other.inputs
            if v.identifier not in match_inputs(subject, other)
            and v.identifier not in given
        )
        if unfed:
            msg = (
                f"{where}: inputs of {other.key} matching no input of "
                f"{subject.key}: {', '.join(unfed)}"
            )
            raise CatalogError(msg)
        if kind is RelationKind.APPROXIMATES:
            if f["accuracy"] is None or set(bounds) != names:
                msg = (
                    f"{where}: an approximation states its accuracy and bounds "
                    f"every input of {subject.key}"
                )
                raise CatalogError(msg)
            if given:
                msg = f"{where}.given: only for an equivalence or a proportionality"
                raise CatalogError(msg)
        else:
            if f["accuracy"] is not None:
                msg = f"{where}.accuracy: only for an approximation"
                raise CatalogError(msg)
            if kind is RelationKind.PROPORTIONAL and set(bounds) != names:
                msg = (
                    f"{where}: a proportionality is checked on a domain: bound "
                    f"every input of {subject.key}"
                )
                raise CatalogError(msg)
            output_unit = semantic_catalog().units[subject.output.unit].pint
            if kind is RelationKind.PROPORTIONAL and is_offset_unit(output_unit):
                msg = (
                    f"{where}: a ratio of points of an interval scale "
                    f"({subject.output.unit}) means nothing: state an "
                    "equivalence, or write the outputs in an absolute unit"
                )
                raise CatalogError(msg)
            others = {v.identifier for v in other.inputs}
            for identifier, source in given.items():
                if identifier not in others:
                    msg = (
                        f"{where}.given: {identifier!r} is not an input of {other.key}"
                    )
                    raise CatalogError(msg)
                try:
                    parse_expression(str(source), sorted(names))
                except ExpressionError as exc:
                    msg = f"{where}.given.{identifier}: {exc}"
                    raise CatalogError(msg) from None
            self.check_units(where, subject, other, given)
        return Relation(
            key=key,
            kind=kind,
            subject=subject.key,
            object=other.key,
            citation=self.optional_reference(f"{where}.citation", f["citation"]),
            accuracy=accuracy,
            at=MappingProxyType(at),
            bounds=bounds,
            given=MappingProxyType({k: str(v) for k, v in given.items()}),
            scale=scale,
            note=f["note"],
        )

    @staticmethod
    def check_units(
        where: str, subject: Formulation, other: Formulation, given: Mapping[str, Any]
    ) -> None:
        """An equivalence is proved on the expressions in the same units.

        The verifier brings the output of the object, and each of its
        inputs fed by a subject input, into the units of the subject by a
        factor (hPa fed by Pa): a unit with an offset (``DEG_C`` fed by
        ``K``) or of another dimension has none. A ``given`` expression is
        taken as written: it converts only with a number
        (``t = "T - 273.16"``, ``P = "100 * p"``), and ``P - e`` converts
        nothing.
        """
        units = {v.identifier: v.unit for v in subject.inputs}
        matched = match_inputs(subject, other)
        found = []
        try:
            _unit_factor(other.output.unit, subject.output.unit)
        except ValueError:
            found.append(f"output in {subject.output.unit} and {other.output.unit}")
        for variable in other.inputs:
            if variable.identifier not in given:
                source = matched[variable.identifier]
                try:
                    _unit_factor(units[source], variable.unit)
                except ValueError:
                    found.append(
                        f"{variable.identifier} in {variable.unit} fed by "
                        f"{source} in {units[source]}"
                    )
                continue
            expr = parse_expression(str(given[variable.identifier]), sorted(units))
            if any(abs(n) != 1 for n in expr.atoms(sympy.Number)):
                continue  # a number states the conversion (P - e has -1 only)
            found += [
                f"{variable.identifier} in {variable.unit} fed by {s} in {units[s]}"
                for s in sorted(s.name for s in expr.free_symbols)
                if units[s] != variable.unit
            ]
        if found:
            msg = (
                f"{where}: no factor converts these units: {'; '.join(found)}; "
                "an equivalence is proved on the expressions brought into the "
                "same units, and an input converted with an offset states it "
                'in given (t = "T - 273.15")'
            )
            raise CatalogError(msg)

    def system(
        self, key: str, table: Any, formulations: Mapping[str, Formulation]
    ) -> System:
        """A system of equations, each given by a formulation of the catalog."""
        from nomogram.systems import Equation, System

        where = f"systems.{key}"
        f = _fields(
            where,
            table,
            ("label", "equations"),
            ("start", "iterations", "reference", "note"),
        )
        for name in ("label", "note"):
            if f[name] is not None and not isinstance(f[name], str):
                msg = f"{where}.{name}: expected a string"
                raise CatalogError(msg)
        if not isinstance(f["equations"], list) or not f["equations"]:
            msg = f"{where}.equations: expected a non-empty list of equations"
            raise CatalogError(msg)
        equations = []
        for i, item in enumerate(f["equations"]):
            w = f"{where}.equations[{i}]"
            e = _fields(w, item, ("formulation",), ("bind", "outside"))
            formulation = self.part(f"{w}.formulation", e["formulation"], formulations)
            bind = e["bind"] or {}
            if not isinstance(bind, dict) or not all(
                isinstance(v, str) for v in bind.values()
            ):
                msg = f"{w}.bind: expected a table of names"
                raise CatalogError(msg)
            try:
                equations.append(Equation(formulation, bind, e["outside"]))
            except ValueError as error:
                raise CatalogError(f"{w}: {error}") from error
        # A system without a loop has no unknown, and no first guess.
        if f["start"] is None:
            f["start"] = {}
        if not isinstance(f["start"], dict):
            msg = f"{where}.start: expected a table of first guesses, by unknown"
            raise CatalogError(msg)
        iterations = f["iterations"]
        if iterations is not None and (
            isinstance(iterations, bool) or not isinstance(iterations, int)
        ):
            msg = f"{where}.iterations: expected a number of passes"
            raise CatalogError(msg)
        reference = None
        if f["reference"] is not None:
            reference = self.reference(f"{where}.reference", f["reference"])
        try:
            return System(
                key,
                f["label"],
                tuple(equations),
                f["start"],
                iterations=iterations,
                note=f["note"] or "",
                reference=reference,
                kinds=self.kinds,
            )
        except (ValueError, TypeError) as error:
            raise CatalogError(str(error)) from error

    def cross_check(
        self, key: str, table: Any, formulations: Mapping[str, Formulation]
    ) -> CrossCheck:
        where = f"cross_checks.{key}"
        f = _fields(
            where,
            table,
            ("implementation", "version", "checked", "cases"),
            ("url", "note"),
        )
        if not isinstance(f["checked"], datetime.date):
            msg = f"{where}.checked: expected a date (YYYY-MM-DD)"
            raise CatalogError(msg)
        if not isinstance(f["cases"], list) or not f["cases"]:
            msg = f"{where}.cases: expected a non-empty list of cases"
            raise CatalogError(msg)
        cases = []
        for i, item in enumerate(f["cases"]):
            w = f"{where}.cases[{i}]"
            c = _fields(w, item, ("formulation", "inputs", "value"), ("call", "rtol"))
            formulation = self.part(f"{w}.formulation", c["formulation"], formulations)
            names = {v.identifier for v in formulation.inputs}
            if not isinstance(c["inputs"], dict) or set(c["inputs"]) != names:
                msg = (
                    f"{w}.inputs: expected a value for each input of "
                    f"{formulation.key}: {', '.join(sorted(names))}"
                )
                raise CatalogError(msg)
            rtol = 1e-12 if c["rtol"] is None else _number(f"{w}.rtol", c["rtol"])
            if not rtol > 0:
                msg = f"{w}.rtol: expected a positive tolerance"
                raise CatalogError(msg)
            cases.append(
                CheckCase(
                    formulation=formulation.key,
                    inputs=MappingProxyType(
                        {
                            k: _number(f"{w}.inputs.{k}", v)
                            for k, v in c["inputs"].items()
                        }
                    ),
                    value=_number(f"{w}.value", c["value"]),
                    call=c["call"],
                    rtol=rtol,
                )
            )
        return CrossCheck(
            key=key,
            implementation=str(f["implementation"]),
            version=str(f["version"]),
            checked=f["checked"],
            cases=tuple(cases),
            url=f["url"],
            note=f["note"],
        )

    @staticmethod
    def check(where: str, formulation: Formulation) -> None:
        _check_relative_bounds(where, formulation)
        if formulation.root_crossing is not None and not formulation.implicit:
            msg = f"{where}.root: an explicit formulation has one value, no root to choose"
            raise CatalogError(msg)
        names = formulation.names
        duplicates = sorted({n for n in names if names.count(n) > 1})
        if formulation.output.identifier in names:
            duplicates.append(formulation.output.identifier)
        if duplicates:
            msg = f"{where}: identifiers declared twice: {', '.join(duplicates)}"
            raise CatalogError(msg)
        if formulation.implicit:
            used = _check_implicit(where, formulation)
        else:
            try:
                expr = formulation.sympy_expression
            except ExpressionError as exc:
                msg = f"{where}.expression: {exc}"
                raise CatalogError(msg) from None
            used = {s.name for s in expr.free_symbols}
        if formulation.calls:
            # Checked on the expression as written: what a call brings needs
            # no use, and what the development simplifies stays declared.
            inputs = {v.identifier for v in formulation.inputs}
            used = _written_names(formulation)
            used |= {
                name
                for part in formulation.parts
                for name in part.rename.values()
                if name not in inputs
            }
        elif formulation.parts:
            # A composition: checked on the parts substituted as written,
            # since SymPy may simplify a factor of two calls of a part away.
            tree = ast.parse(formulation.expression, mode="eval")
            used = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}
            derivation = formulation.derivation
            if derivation is not None and derivation.method == "differentiation":
                # A derivative keeps every input of its source, which its
                # domains bound, even one the differentiation removed.
                used |= {v.identifier for v in formulation.inputs}
        unused = sorted(set(names) - used)
        if unused:
            msg = f"{where}: declared but not used: {', '.join(unused)}"
            raise CatalogError(msg)
        if not formulation.parts or formulation.calls:
            _check_pieces(where, formulation)
        try:
            _ = formulation.output_factor
        except (
            pint.errors.DimensionalityError,
            pint.errors.OffsetUnitCalculusError,
            DimensionError,
        ) as exc:
            msg = f"{where}: not dimensionally homogeneous: {exc}"
            raise CatalogError(msg) from None
        except ExpressionError as exc:
            msg = f"{where}.expression: {exc}"
            raise CatalogError(msg) from None
        # Every coefficient needs a unit, declared or inferred.
        try:
            units = formulation.coefficient_units
        except DimensionError as exc:
            msg = f"{where}: units contradict the expression, {exc}"
            raise CatalogError(msg) from None
        undetermined = sorted(k for k, u in units.items() if u.unit is None)
        if undetermined:
            msg = (
                f"{where}: the expression does not determine the unit of "
                f"{', '.join(undetermined)}; declare it: in the citation of "
                "the source that gives it (units = { ... }), or on the "
                'coefficient with unit_basis = "added" and a note'
            )
            raise CatalogError(msg)

    def build(self) -> Catalog:
        self.build_kinds()
        self.check_kind_bounds()
        self.build_references()
        self.build_assumptions()
        self.build_constants()
        self.build_scales()
        self.notations = self.build_notations()
        self.build_general_equations()
        trade_terms = self.build_trade_terms()
        tables = self.data["formulations"]
        built = {
            key: self.formulation(key, table)
            for key, table in tables.items()
            if not (isinstance(table, dict) and set(table) & set(_USING))
        }
        for key in self.composition_order(tables):
            if "branches" in tables[key]:
                built[key] = self.branched(key, tables[key], built)
            elif "calls" in tables[key]:
                built[key] = self.called(key, tables[key], built)
            elif "derivative" in tables[key]:
                built[key] = self.differentiated(key, tables[key], built)
            else:
                built[key] = self.composed(key, tables[key], built)
        formulations = {key: built[key] for key in tables}
        # Two sources of one formulation make one entry with two citations.
        # Only formulations of the same head (kinds, units, coefficients),
        # then of alike shapes, may be one: the costly signature, which
        # tries every order of the inputs, is computed for those alone.
        heads: dict[str, list[str]] = {}
        for key, f in formulations.items():
            heads.setdefault(_head(f), []).append(key)
        candidates = []
        for keys in heads.values():
            shapes = {key: _shape(formulations[key]) for key in keys if len(keys) > 1}
            candidates += [
                key
                for key in shapes
                if any(
                    _alike(shapes[key], shapes[other])
                    for other in shapes
                    if other != key
                )
            ]
        seen: dict[str, str] = {}
        for key in candidates:
            formulation = formulations[key]
            fingerprint = signature(formulation)
            if fingerprint in seen:
                first = seen[fingerprint]
                crossed = (
                    ", and crossing of the root" if formulation.root_crossing else ""
                )
                msg = (
                    f"formulations.{key}: identical to formulations.{first} (same "
                    f"expression, coefficients, quantity kinds and units{crossed}); "
                    f"add a citation to {first} instead"
                )
                raise CatalogError(msg)
            seen[fingerprint] = key
        relations = {
            key: self.relation(key, table, formulations)
            for key, table in self.data["relations"].items()
        }
        return Catalog(
            kinds=MappingProxyType(self.kinds),
            formulations=MappingProxyType(formulations),
            relations=MappingProxyType(relations),
            cross_checks=MappingProxyType(
                {
                    key: self.cross_check(key, table, formulations)
                    for key, table in self.data["cross_checks"].items()
                }
            ),
            systems=MappingProxyType(
                {
                    key: self.system(key, table, formulations)
                    for key, table in self.data["systems"].items()
                }
            ),
            references=MappingProxyType(self.references),
            assumptions=MappingProxyType(self.named),
            general_equations=MappingProxyType(self.equations),
            constants=MappingProxyType(self.constants),
            notations=MappingProxyType(self.notations),
            trade_terms=MappingProxyType(trade_terms),
            scales=MappingProxyType(self.scales),
        )


Source = str | os.PathLike[str]

_HEADER = "catalog"


def _read(number: int, source: Source) -> tuple[str, dict[str, Any]]:
    """The name of a document and its content, header removed."""
    if isinstance(source, os.PathLike):
        label = Path(source).name
        try:
            # Notepad may write a byte order mark, which TOML refuses.
            text = Path(source).read_text(encoding="utf-8-sig")
        except UnicodeDecodeError:
            msg = f"{label}: not encoded in UTF-8"
            raise CatalogError(msg) from None
    else:
        label, text = f"document {number}", source
    try:
        return label, tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        msg = f"{label}: invalid TOML: {exc}"
        raise CatalogError(msg) from None


def _header(label: str, table: Any) -> dict[str, Any]:
    where = f"{label}: [{_HEADER}]"
    f = _fields(
        where, table, ("name", "format"), ("label", "requires", "matches", "keywords")
    )
    if f["format"] != FORMAT:
        msg = f"{where}: format {f['format']!r} is not supported (expected {FORMAT})"
        raise CatalogError(msg)
    requires = f["requires"] or []
    if not isinstance(requires, list) or not all(isinstance(r, str) for r in requires):
        msg = f"{where}.requires: expected a list of family names"
        raise CatalogError(msg)
    f["requires"] = tuple(requires)
    return f


#: The fields by which a formulation uses others.
_USING = ("composition", "branches", "calls", "derivative")


def _used_formulations(table: Any) -> list[Any]:
    """The formulations a formulation made of others uses, by key.

    Called on unvalidated tables too (to order the entries before building
    them): anything malformed is left to the builder.
    """
    calls = table.get("calls")
    if isinstance(calls, dict):
        return list(calls.values())
    derivative = table.get("derivative")
    if isinstance(derivative, dict):
        return [derivative.get("of")]
    composition = table.get("composition")
    if isinstance(composition, dict):
        inner = composition.get("inner")
        return [
            composition.get("outer"),
            *(inner.values() if isinstance(inner, dict) else ()),
        ]
    branches = table.get("branches")
    if isinstance(branches, list):
        return [b.get("formulation") for b in branches if isinstance(b, dict)]
    return []


def _references(section: str, table: Any) -> set[tuple[str, str]]:
    """The entries of other sections an entry refers to, by key.

    Called on validated data only: the builder has checked every field.
    """
    found: set[tuple[str, str]] = set()

    def add(target: str, value: Any) -> None:
        if isinstance(value, str):  # None when absent, a table for an inline notation
            found.add((target, value))

    for case in table.get("special_case_of", ()):
        add("general_equations", case["equation"])
        add("references", case.get("reference"))
    if section == "formulations":
        for name in _used_formulations(table):
            add("formulations", name)
        variables = [table["output"]] if "output" in table else []
        for variable in (*variables, *table.get("inputs", ())):
            add("kinds", variable["kind"])
            add("scales", variable.get("scale"))
        for constant in table.get("constants", ()):
            add("constants", constant)
        for domain in table.get("domains", ()):
            add("references", domain.get("reference"))
        for assumption in table.get("assumptions", ()):
            add("references", assumption.get("reference"))
            for name in assumption.get("names", ()):
                add("assumptions", name)
        for citation in table.get("citations", ()):
            add("references", citation["reference"])
            for assumption in citation.get("assumptions", ()):
                if isinstance(assumption, dict):  # a text alone has no name
                    for name in assumption.get("names", ()):
                        add("assumptions", name)
            add("notations", citation.get("notation"))
            for scale in citation.get("scales", {}).values():
                add("scales", scale)
    elif section == "general_equations":
        for variable in table["variables"]:
            add("kinds", variable["kind"])
        for citation in table["citations"]:
            add("references", citation["reference"])
            add("notations", citation.get("notation"))
            for assumption in citation.get("assumptions", ()):
                if isinstance(assumption, dict):
                    for name in assumption.get("names", ()):
                        add("assumptions", name)
    elif section == "assumptions":
        add("general_equations", table.get("equation"))
        for name in table.get("implies", ()):
            add("assumptions", name)
        for source in table["sources"]:
            add("references", source["reference"])
    elif section in ("constants", "notations"):
        add("references", table.get("reference"))
        for constant in table.get("constants", ()):
            add("constants", constant)
    elif section == "trade_terms":
        for meaning in table["meanings"]:
            add("kinds", meaning["kind"])
            for source in meaning.get("sources", ()):
                add("references", source)
    elif section == "kinds":
        add("kinds", table["specialization_of"])
    elif section == "cross_checks":
        for case in table["cases"]:
            add("formulations", case["formulation"])
    elif section == "systems":
        for equation in table["equations"]:
            add("formulations", equation["formulation"])
        add("references", table.get("reference"))
    elif section == "relations":  # a computed relation has no citation
        add("formulations", table["subject"])
        add("formulations", table["object"])
        add("references", table.get("citation"))
    elif section == "scales":
        for kind in table["kinds"]:
            add("kinds", kind)
        add("scales", table.get("reference_scale"))
        add("scales", table.get("base"))
        add("references", table.get("reference"))
    return found


def _closure(name: str, requires: Mapping[str, tuple[str, ...]]) -> set[str]:
    seen: set[str] = set()
    pending = list(requires.get(name, ()))
    while pending:
        current = pending.pop()
        if current not in seen:
            seen.add(current)
            pending.extend(requires.get(current, ()))
    return seen


def _used_families(
    name: str,
    data: Mapping[str, Mapping[str, Any]],
    owners: Mapping[tuple[str, str], str | None],
) -> dict[str, tuple[str, str, str, str]]:
    """Families an entry of ``name`` refers to, with one example of use."""
    used: dict[str, tuple[str, str, str, str]] = {}
    for (section, key), owner in owners.items():
        if owner != name:
            continue
        for target in sorted(_references(section, data[section][key])):
            if target not in owners:
                continue  # a QUDT kind, or unknown: the builder says so
            other = owners[target]
            if other == name:
                continue
            if other is None:
                msg = (
                    f"catalog {name}: {section}.{key} uses {target[0]}.{target[1]} "
                    "from a document without [catalog] header"
                )
                raise CatalogError(msg)
            used.setdefault(other, (section, key, *target))
    return used


def _minimal(used: set[str], requires: Mapping[str, tuple[str, ...]]) -> list[str]:
    """The used families not already brought by another used family."""
    return sorted(
        u for u in used if not any(u in _closure(v, requires) for v in used if v != u)
    )


def _check_requires(headers: Mapping[str, dict[str, Any]]) -> None:
    """Required families are loaded, and requires form no cycle."""
    requires = {name: h["requires"] for name, h in headers.items()}
    for name, needed in requires.items():
        for other in needed:
            if other not in requires:
                msg = f"catalog {name}: requires unknown family {other!r}"
                raise CatalogError(msg)
        if name in _closure(name, requires):
            msg = f"catalog {name}: requires form a cycle"
            raise CatalogError(msg)


def _check_families(
    headers: Mapping[str, dict[str, Any]],
    data: Mapping[str, Mapping[str, Any]],
    owners: Mapping[tuple[str, str], str | None],
) -> None:
    """Each family uses only what it requires, and all that it requires."""
    requires = {name: h["requires"] for name, h in headers.items()}
    for name in headers:
        if not any(owner == name for owner in owners.values()):
            continue  # an aggregate: requires only
        used = _used_families(name, data, owners)
        brought = _closure(name, requires)
        for other, (section, key, s2, k2) in sorted(used.items()):
            if other not in brought:
                msg = (
                    f"catalog {name}: {section}.{key} uses {s2}.{k2} from family "
                    f"{other}; add it to requires"
                )
                raise CatalogError(msg)
        for other in requires[name]:
            if not ({other} | _closure(other, requires)) & set(used):
                msg = (
                    f"catalog {name}: requires {other} but uses nothing from it; "
                    f"requires = {_minimal(set(used), requires)}"
                )
                raise CatalogError(msg)


def load_catalog(sources: Iterable[Source]) -> Catalog:
    """Build a catalog from TOML documents, merged section by section.

    Parameters
    ----------
    sources : iterable of str or path-like
        TOML texts, or paths to TOML files, with an optional ``[catalog]``
        header (name, format, requires...) and the sections ``kinds``,
        ``references``, ``assumptions``, ``general_equations``, ``constants``,
        ``notations``, ``trade_terms``, ``scales``, ``formulations``,
        ``relations``, ``cross_checks`` and ``systems`` (all optional). A document with a header is a family: its entries
        may refer only to its own entries and to those of the families it
        requires, and every family it requires must be used.

    Returns
    -------
    Catalog
        The validated catalog.

    Raises
    ------
    CatalogError
        If a document is not valid TOML, an entry or family is defined
        twice, or any check fails; the message names the faulty entry.
    """
    data: dict[str, dict[str, Any]] = {section: {} for section in _SECTIONS}
    owners: dict[tuple[str, str], str | None] = {}
    headers: dict[str, dict[str, Any]] = {}
    for number, source in enumerate(sources, start=1):
        label, document = _read(number, source)
        name = None
        if _HEADER in document:
            header = _header(label, document.pop(_HEADER))
            name = header["name"]
            if name in headers:
                msg = f"{label}: family {name} defined twice"
                raise CatalogError(msg)
            headers[name] = header
        unknown = sorted(set(document) - set(_SECTIONS))
        if unknown:
            msg = f"{label}: unknown sections: {', '.join(unknown)}"
            raise CatalogError(msg)
        for section, entries in document.items():
            if not isinstance(entries, dict):
                msg = f"{label}: {section}: expected tables, [{section}.<key>]"
                raise CatalogError(msg)
            twice = sorted(set(entries) & set(data[section]))
            if twice:
                msg = f"{section}: defined twice: {', '.join(twice)}"
                raise CatalogError(msg)
            data[section].update(entries)
            owners.update(((section, key), name) for key in entries)
    _check_requires(headers)
    built = _Builder(data, owners).build()
    _check_families(headers, data, owners)
    families = {
        name: Family(
            name=name,
            label=h["label"] or name,
            requires=h["requires"],
            matches=_matches(f"[{_HEADER}] {name}", h["matches"]),
            keywords=_keywords(f"[{_HEADER}] {name}.keywords", h["keywords"]),
            contents=MappingProxyType(
                {
                    section: tuple(
                        k for (s, k), o in owners.items() if s == section and o == name
                    )
                    for section in _SECTIONS
                }
            ),
        )
        for name, h in headers.items()
    }
    return dataclasses.replace(
        built,
        families=MappingProxyType(families),
        links=_links(data, owners, headers, built),
    )


def _links(
    data: Mapping[str, Mapping[str, Any]],
    owners: Mapping[tuple[str, str], str | None],
    headers: Mapping[str, dict[str, Any]],
    built: Catalog,
) -> Mapping[str, tuple[str, ...]]:
    """For each entry, the existing entries it refers to (``section.key``).

    A formulation also refers to the kinds, scales and units of its
    variables and to its constants as built: a composition writes none, it
    takes them from its parts. It refers to the units of its constants and
    to the declared units of its coefficients (added or stated, never
    inferred); a constant or a scale to its unit; a kind of the catalog to
    the units it adds to its parent's (``units``). Units were checked
    against the semantic catalog when built. The family check reads the
    written tables only (:func:`_references`): units belong to no family.
    """
    links: dict[str, tuple[str, ...]] = {}
    for section, key in owners:
        references = _references(section, data[section][key])
        if section == "formulations":
            formulation = built.formulations[key]
            for variable in (formulation.output, *formulation.inputs):
                references.add(("kinds", variable.kind))
                references.add(("units", variable.unit))
                if variable.scale is not None:
                    references.add(("scales", variable.scale.key))
            for coefficient in formulation.coefficients:
                if coefficient.unit is not None:
                    references.add(("units", coefficient.unit))
            for constant in formulation.constants:
                references.add(("constants", constant.key))
                references.add(("units", constant.unit))
        elif section == "constants":
            references.add(("units", built.constants[key].unit))
        elif section == "scales":
            scale_unit = built.scales[key].unit
            if scale_unit is not None:
                references.add(("units", scale_unit))
        elif section == "kinds":
            for unit in data[section][key].get("units") or ():
                references.add(("units", unit))
        elif section == "systems":
            system = built.systems[key]
            for name in system.outputs:
                references.add(("kinds", system.variable(name).kind))
        targets = sorted(references)
        found = tuple(
            f"{s}.{k}"
            for s, k in targets
            if (s, k) in owners or (s == "kinds" and k in built.kinds) or s == "units"
        )
        if found:
            links[f"{section}.{key}"] = found
    for name, header in headers.items():
        if header["requires"]:
            links[f"families.{name}"] = tuple(
                f"families.{r}" for r in header["requires"]
            )
    return MappingProxyType(links)


def _bundled() -> dict[str, tuple[str, tuple[str, ...]]]:
    """The bundled families: name to (text, requires)."""
    folder = files("nomogram") / "data" / "catalog"
    found = {}
    entries = sorted(
        (e for e in folder.iterdir() if e.name.endswith(".toml")), key=lambda e: e.name
    )
    for entry in entries:
        text = entry.read_text(encoding="utf-8")
        header = _header(entry.name, tomllib.loads(text).get(_HEADER))
        found[header["name"]] = (text, header["requires"])
    return found


def catalog(*families: str, extra: Iterable[Source] = ()) -> Catalog:
    """Return a catalog of bundled families, read and validated once.

    Parameters
    ----------
    *families : str
        Names of the bundled families to load, with the families they
        require; all of them by default.
    extra : iterable of path-like
        Personal catalogs, loaded in addition: TOML files with a
        ``[catalog]`` header; their keys must start with their family
        name and a colon (``"mylab:buck1996_corrected"``), and the bundled
        families they require are loaded too. A file edited since is read
        again.

    Returns
    -------
    Catalog
        Formulations, references, constants, notations, trade terms,
        scales, relations, cross-checks and families.
    """
    paths = [Path(p).absolute() for p in extra]
    return _catalog(
        tuple(sorted(set(families))),
        tuple(str(p) for p in paths),
        tuple(hashlib.sha256(p.read_bytes()).hexdigest() for p in paths),
    )


@lru_cache(maxsize=16)
def _catalog(
    families: tuple[str, ...],
    extra: tuple[str, ...],
    contents: tuple[str, ...],  # noqa: ARG001 - a file edited since is read again
) -> Catalog:
    bundled = _bundled()
    personal = [_read(0, Path(path)) for path in extra]
    wanted = set(families) or set(bundled)
    for label, document in personal:
        header = _header(label, document.get(_HEADER))
        if header["name"] in bundled:
            msg = f"{label}: {header['name']} is the name of a bundled family"
            raise CatalogError(msg)
        prefix = f"{header['name']}:"
        for section in _SECTIONS:
            for key in document.get(section, {}):
                if not key.startswith(prefix):
                    msg = f"{label}: {section}.{key} must start with {prefix!r}"
                    raise CatalogError(msg)
        wanted |= {r for r in header["requires"] if r in bundled}
    unknown = sorted(wanted - set(bundled))
    if unknown:
        msg = f"unknown families: {', '.join(unknown)}"
        raise CatalogError(msg)
    requires = {name: required for name, (_, required) in bundled.items()}
    for name in list(wanted):
        wanted |= _closure(name, requires) & set(bundled)
    texts: list[Source] = [bundled[name][0] for name in sorted(wanted)]
    return load_catalog([*texts, *(Path(path) for path in extra)])


def describe(source: Source) -> str:
    """The ``[catalog]`` header a TOML file needs, its requires computed.

    The file is read with all the bundled families, and its requires are
    the families its entries use (those already brought by another one
    left out).

    Parameters
    ----------
    source : path-like
        The TOML file.

    Returns
    -------
    str
        The header, to copy into the file.
    """
    path = Path(source)
    _, document = _read(0, path)
    current = document.pop(_HEADER, None) or {}
    name = current.get("name") or path.stem
    data: dict[str, dict[str, Any]] = {section: {} for section in _SECTIONS}
    owners: dict[tuple[str, str], str | None] = {}
    requires: dict[str, tuple[str, ...]] = {}
    documents = [
        (n, tomllib.loads(text)) for n, (text, _) in _bundled().items() if n != name
    ]
    for family, content in [*documents, (name, document)]:
        header = content.pop(_HEADER, None) or {}
        requires[family] = tuple(header.get("requires", ()))
        for section in _SECTIONS:
            entries = content.get(section, {})
            data[section].update(entries)
            owners.update(((section, key), family) for key in entries)
    used = set(_used_families(name, data, owners))
    has_entries = any(document.get(section) for section in _SECTIONS)
    # An aggregate holds no entry: its requires are its own choice.
    needed = (
        _minimal(used, requires) if has_entries else list(current.get("requires", ()))
    )
    lines = [
        f"[{_HEADER}]",
        f'name = "{name}"',
        f'label = "{current.get("label") or name}"',
        f"format = {FORMAT}",
        "requires = [" + ", ".join(f'"{r}"' for r in needed) + "]",
    ]
    return "\n".join(lines) + "\n"


def check(source: Source) -> str:
    """Observations on the formulations of a catalog file, before a review.

    The file is loaded with the bundled families (as a personal catalog
    when it is not one of them): identical formulations are refused at
    that point. For each of its formulations, the report lists those of
    the same form and the deviations observed against every formulation
    of the same kind (:func:`nomogram.relations.report`).

    Parameters
    ----------
    source : path-like
        The TOML file.

    Returns
    -------
    str
        The report, as plain text.

    Raises
    ------
    CatalogError
        If the file, loaded with the bundled families, is not valid.
    """
    path = Path(source).resolve()
    folder = files("nomogram") / "data" / "catalog"
    bundled = {Path(str(e)).resolve() for e in folder.iterdir()}
    loaded = catalog() if path in bundled else catalog(extra=[path])
    _, document = _read(0, path)
    return report(loaded, list(document.get("formulations", {})))


_WIKIDATA = "http://www.wikidata.org/entity/"


def _indicators(loaded: Catalog) -> list[tuple[str, str, int, int]]:
    """(goal, indicator, count, total) for each indicator of the design goals.

    Kinds "used" are those of the formulations' outputs and inputs; an
    input is "on a conventional scale" when its kind, or a kind it
    specializes, is one a scale of the catalog applies to.
    """
    formulations = list(loaded.formulations.values())
    implicit = [f for f in formulations if f.implicit]
    computed = Counter(f.output.kind for f in formulations)
    used = {f.output.kind for f in formulations}
    used |= {v.kind for f in formulations for v in f.inputs}

    def lineage(name: str) -> list[QuantityKind]:
        # A QUDT kind may specialize one outside the bundled subset.
        found = [loaded.kinds[name]]
        while found[-1].specialization_of in loaded.kinds:
            found.append(loaded.kinds[str(found[-1].specialization_of)])
        return found

    on_scale = [
        v
        for f in formulations
        for v in f.inputs
        if any(s.applies_to(v.kind, loaded.kinds) for s in loaded.scales.values())
    ]
    references = list(loaded.references.values())

    def linked(matches: Iterable[ExternalMatch]) -> bool:
        return any(m.target.startswith(_WIKIDATA) for m in matches)

    alternatives = "1. Alternatives side by side"
    stated = "2. Validity, scale and sources stated, never invented"
    shared = "5. Linked to shared vocabularies"
    return [
        (
            alternatives,
            "quantity kinds computed by several formulations",
            sum(n > 1 for n in computed.values()),
            len(computed),
        ),
        (
            alternatives,
            "formulations linked to the general equation they come from",
            sum(bool(f.special_case_of) for f in formulations),
            len(formulations),
        ),
        (
            stated,
            "formulations with a validity domain",
            sum(_reaches_domain(f) for f in formulations),
            len(formulations),
        ),
        (
            stated,
            (
                "implicit equations with their unknown bounded by a physical domain, "
                "a relative bound or its kind"
            ),
            sum(_bounded_unknown(f) for f in implicit),
            len(implicit),
        ),
        (
            stated,
            "inputs on a conventional scale with their scale recorded",
            sum(v.scale is not None for v in on_scale),
            len(on_scale),
        ),
        (
            stated,
            "references checked against the source",
            sum(r.status is ReferenceStatus.VERIFIED for r in references),
            len(references),
        ),
        (
            stated,
            "formulations derived by nomogram, which no source prints",
            sum(f.derived for f in formulations),
            len(formulations),
        ),
        (
            stated,
            "formulations with an assumption declared (the others: not declared)",
            sum(bool(f.assumptions) for f in formulations),
            len(formulations),
        ),
        (
            shared,
            "quantity kinds used that are QUDT kinds or specialize one",
            sum(any(q.origin == "qudt" for q in lineage(k)) for k in used),
            len(used),
        ),
        (
            shared,
            "quantity kinds used that are provisional, pending a QUDT pull request",
            sum(any(q.origin == "provisional" for q in lineage(k)) for k in used),
            len(used),
        ),
        (
            shared,
            "quantity kinds used with a CF standard name",
            sum(bool(loaded.kinds[k].cf_standard_names) for k in used),
            len(used),
        ),
        (
            shared,
            "quantity kinds used with a Wikidata link",
            sum(linked(loaded.kinds[k].matches) for k in used),
            len(used),
        ),
        (
            shared,
            "formulations with a Wikidata link",
            sum(linked(f.matches) for f in formulations),
            len(formulations),
        ),
        (
            shared,
            "references with a Wikidata link",
            sum(linked(r.matches) for r in references),
            len(references),
        ),
    ]


def _bounded_unknown(formulation: Formulation) -> bool:
    """Whether objective bounds choose the root of an implicit equation.

    A physical domain on its output, a relative bound of it by an input
    (T_LC <= T_LM), or the bounds of the output's kind.
    """
    output = formulation.output.identifier
    bounded = any(output in d.bounds for d in formulation.physical_domains)
    bounded = bounded or bool(formulation._relative_ends)
    kind = formulation.output.kind_bounds
    return bounded or (
        kind is not None and (math.isfinite(kind.low) or math.isfinite(kind.high))
    )


def _reaches_domain(formulation: Formulation) -> bool:
    """Whether a validity domain applies to a formulation, its own or a part's.

    The reach of evaluation: parts (compositions, calls) and branches, at
    any depth.
    """
    pieces = [p.formulation for p in formulation.parts]
    pieces += [b.formulation for b in formulation.branches]
    # A domain counts when it bounds an input: a bound on the output alone
    # says where results stop, not where the formulation may be used.
    inputs = {v.identifier for v in formulation.inputs}
    own = any(set(d.bounds) & inputs for d in formulation.domains)
    return own or any(_reaches_domain(p) for p in pieces)


def stats(loaded: Catalog | None = None) -> str:
    """The indicators of the design goals, as plain text.

    The design goals (AGENTS.md) are rules, enforced by the loader and
    the tests, and indicators of how far the catalog covers them: each
    indicator counts what the catalog covers out of what it could cover.

    Parameters
    ----------
    loaded : Catalog, optional
        The catalog to measure; the bundled one by default.

    Returns
    -------
    str
        One line per indicator, under the goal it measures.
    """
    lines = ["Indicators of the design goals (AGENTS.md)"]
    goal = None
    for name, indicator, count, total in _indicators(loaded or catalog()):
        if name != goal:
            lines.append(name)
            goal = name
        lines.append(f"  {indicator}: {count} of {total}")
    return "\n".join(lines) + "\n"


def _verdicts(write: bool) -> str:
    """The verdicts on the relations of the bundled catalog, one per line."""
    loaded = catalog()
    lines = []
    if write:
        computed, reused = record(loaded)
        lines.append(f"registry written: {computed} computed, {reused} reused")
    for key in sorted(loaded.relations):
        relation = loaded.relations[key]
        found = verdict(relation, loaded)
        if found.value is None:
            value = ""
        elif relation.kind is RelationKind.PROPORTIONAL:
            value = f" factor {found.value:.8g}"
        else:
            value = f" {found.value:.4g} %"
        lines.append(f"{key}: {found.status}{value}")
    for key in sorted(loaded.cross_checks):
        check = loaded.cross_checks[key]
        agreeing = sum(r.agrees for r in replay(check, loaded))
        lines.append(
            f"{key}: {agreeing} of {len(check.cases)} cases agree with "
            f"{check.implementation} {check.version} (checked {check.checked})"
        )
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    """Command line: ``python -m nomogram.catalog describe|check FILE``, ``verify``, ``stats``."""
    parser = argparse.ArgumentParser(prog="python -m nomogram.catalog")
    commands = parser.add_subparsers(dest="command", required=True)
    for name, text in (
        ("describe", "print the header a catalog file needs"),
        ("check", "report on the formulations of a catalog file"),
    ):
        commands.add_parser(name, help=text).add_argument("file", type=Path)
    verify_command = commands.add_parser(
        "verify", help="verdicts on the relations of the bundled catalog"
    )
    verify_command.add_argument(
        "--record",
        action="store_true",
        help="compute what is missing and write the registry",
    )
    commands.add_parser(
        "stats", help="indicators of the design goals for the bundled catalog"
    )
    arguments = parser.parse_args(argv)
    try:
        if arguments.command == "verify":
            sys.stdout.write(_verdicts(arguments.record))
            return 0
        if arguments.command == "stats":
            sys.stdout.write(stats())
            return 0
        action = describe if arguments.command == "describe" else check
        sys.stdout.write(action(arguments.file))
    except CatalogError as exc:
        sys.stderr.write(f"{exc}\n")
        return 1
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
