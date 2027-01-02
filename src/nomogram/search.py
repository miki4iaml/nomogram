# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Searching the catalog: one index of every entry, wildcards, links.

Every entry of a catalog (formulations, quantity kinds, references,
constants, notations, trade terms, scales, relations, cross-checks,
general equations, named assumptions, systems,
families, units) is indexed once, the first time a search needs it, and
the index is frozen. A search is a conjunction of terms and field
filters:

- a **term** is a shell-style wildcard pattern (``*``, ``?``, ``[...]``)
  matched against the **words** of an entry; every term must match a
  word;
- words are taken from the entry's names and texts, compared without case
  or accents; identifiers in CamelCase or with underscores are also split
  (``SaturationVapourPressureOverWater`` gives *saturation*, *vapour*,
  *pressure*, *over*, *water*), and kept whole (``itu_r_p453_es_water``);
- symbols are compared in a normal form: ``\\rho_{\\mathrm{v}}``,
  ``ρ_v``, ``rho_v`` and *rhô_v* are all ``rho_v``; Greek letters go by
  their names, in English or in French;
- a **field filter** (``kind=``, ``variable=``, ``source=``...) applies
  the same matching to one field; several words in a filter must all
  match within one value of the field (one variable, one kind).

The result is a :class:`Selection`, which can be searched again and
combined with others (``&``, ``|``, ``-``). Names are added to entries by
providers (identifiers, notations, labels, CF names, Greek letters...):
new providers enrich the results without changing how searches are
written.
"""

from __future__ import annotations

import dataclasses
import re
import unicodedata
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from fnmatch import fnmatchcase
from functools import lru_cache
from typing import TYPE_CHECKING, Any, overload

from nomogram.model import Formulation, _origin
from nomogram.semantics import SPECTRAL_BANDS

if TYPE_CHECKING:
    from nomogram.catalog import Catalog
    from nomogram.general import SpecialCase
    from nomogram.model import Assumption, Variable
    from nomogram.semantics import UnitDefinition

__all__ = [
    "FIELDS",
    "SECTIONS",
    "Entry",
    "Selection",
    "fold",
    "symbol_form",
    "words",
]

#: Sections of the index, in the order results are listed.
SECTIONS = (
    "formulations",
    "kinds",
    "references",
    "assumptions",
    "general_equations",
    "constants",
    "notations",
    "trade_terms",
    "scales",
    "relations",
    "cross_checks",
    "systems",
    "families",
    "units",
)

#: Field filters of :meth:`nomogram.catalog.Catalog.search`, and what each
#: matches.
FIELDS: Mapping[str, str] = {
    "key": "the key of the entry",
    "kind": (
        "the output kind of a formulation, a kind a system gives, or a "
        "quantity kind itself, or that of a variable of a general equation; with "
        "specializations=True (default), kinds specializing it as well, and "
        "those QUDT organizes under it (organizedUnder)"
    ),
    "unit": (
        "a unit an entry works in (variables, constants and declared coefficients "
        "of a formulation; a constant, a scale; the units a kind of the catalog "
        "adds), or a unit itself: QUDT name, "
        "symbol, UCUM code, label or pint expression, compared whole"
    ),
    "output": "the output variable of a formulation: identifier, symbols, kind, description",
    "input": (
        "an input variable of a formulation: identifier, symbols, kind, "
        "description, spectral band"
    ),
    "variable": "any variable, coefficient or constant of a formulation",
    "symbol": "a symbol of a formulation, as written by a notation (see notation=)",
    "notation": (
        "the notation of the symbols matched by symbol=: a notation key, default "
        "for the identifiers, or the reference key of a citation's own symbols "
        "(default: all notations)"
    ),
    "source": "a cited reference: key and authors",
    "equation": "the equation number of a citation, with source= in the same citation",
    "family": "the family the entry belongs to",
    "keyword": (
        "a keyword of a formulation, a family, a named assumption or a general equation"
    ),
    "nature": "the nature of a formulation: definition or identity",
    "assumption": (
        "an assumption of a formulation, stated or noted: its text, or the key, "
        "label and keywords of its names and of those they imply"
    ),
    "general_equation": (
        "the general equation an entry comes from, directly or through others: "
        "its key, label and keywords"
    ),
    "provenance": (
        "where a formulation comes from: cited (a source gives it), derived "
        "(by nomogram, from others) or uncited (written without a source)"
    ),
    "implicit": (
        "whether a formulation is an implicit equation, solved for its output "
        "(implicit=True), or an explicit expression of it (implicit=False)"
    ),
}

# Greek letters by character, after case folding; variants and the micro
# sign (which NFKD turns into mu) go to the letter's name.
_GREEK = dict(
    zip(
        "αβγδεζηθικλμνξοπρστυφχψω",
        [
            "alpha",
            "beta",
            "gamma",
            "delta",
            "epsilon",
            "zeta",
            "eta",
            "theta",
            "iota",
            "kappa",
            "lambda",
            "mu",
            "nu",
            "xi",
            "omicron",
            "pi",
            "rho",
            "sigma",
            "tau",
            "upsilon",
            "phi",
            "chi",
            "psi",
            "omega",
        ],
        strict=True,
    )
) | {"ϕ": "phi", "ϑ": "theta", "ϱ": "rho", "ϵ": "epsilon", "ϖ": "pi"}
_GREEK_NAMES = frozenset(_GREEK.values())
# French names differing from the English ones once accents are dropped.
_FRENCH = {"chi": "khi", "khi": "chi", "xi": "ksi", "ksi": "xi"}

_LATEX_COMMAND = re.compile(r"\\([a-z]+)")
_WRAPPERS = re.compile(r"\\(?:mathrm|mathit|mathbf|mathsf|text|operatorname)\b")
_SEPARATORS = re.compile(r"[^\w.:'\-]+")
_INNER = re.compile(r"[._:'\-]+")
_CAMEL = re.compile(r"(?<=[a-z0-9])(?=[A-Z])|(?<=[A-Z])(?=[A-Z][a-z])")


@lru_cache(maxsize=65536)
def fold(text: str) -> str:
    """Text without case or accents, LaTeX commands and Greek letters by name.

    ``"Équation"`` gives ``"equation"``, ``"\\rho"`` and ``"ρ"`` give
    ``"rho"``. Cached: a search folds the same keys of notations and
    references for every entry it reads.
    """
    text = unicodedata.normalize("NFKD", text)
    text = "".join(c for c in text if not unicodedata.combining(c)).casefold()
    text = _LATEX_COMMAND.sub(r"\1", text)
    return "".join(_GREEK.get(c, c) for c in text)


def symbol_form(tex: str) -> str:
    """The normal form of a symbol: ``\\rho_{\\mathrm{v}}`` gives ``rho_v``.

    Font commands and braces are dropped, Greek letters go by name,
    superscripts become subscripts and primes ``_prime``.
    """
    text = _WRAPPERS.sub("", tex)
    text = re.sub(r"[{}\s]", "", text).replace("^", "_").replace("'", "_prime")
    text = fold(text).replace("\\", "")
    return re.sub(r"_+", "_", text).strip("_")


def _aliases(word: str) -> set[str]:
    found = {word}
    if word.startswith("var") and word[3:] in _GREEK_NAMES:
        found.add(word[3:])
    if word in _FRENCH:
        found.add(_FRENCH[word])
    return found


def words(text: str) -> frozenset[str]:
    """The words of a text, as a search compares them.

    Each token is kept whole and also split at dots, underscores, colons,
    hyphens, apostrophes and CamelCase boundaries; everything is folded
    (:func:`fold`).
    """
    found: set[str] = set()
    for raw in _SEPARATORS.split(text):
        token = raw.strip(".:'-")
        if not token:
            continue
        found |= _aliases(fold(token))
        for part in _INNER.split(_CAMEL.sub(" ", token).replace(" ", "_")):
            if part:
                found |= _aliases(fold(part))
    return frozenset(found)


def _symbol_words(tex: str) -> frozenset[str]:
    """Words of a symbol: its normal form, whole and split.

    The parts a space separates count as well (``\\Sigma m_{\\mathrm{B}}``
    gives ``sigmam_b``, ``sigma`` and ``m_b``): a pattern is split at
    spaces, so the symbol written as its notation writes it finds itself.
    """
    found: set[str] = set()
    for form in {symbol_form(tex), *(symbol_form(part) for part in tex.split())}:
        if form:
            found |= words(form) | {form}
    return frozenset(found)


def _unit_forms(name: str, unit: UnitDefinition) -> tuple[str, ...]:
    """The forms a unit is named by: QUDT name, symbol, UCUM code, label, pint."""
    forms = (name, unit.symbol, unit.ucum, unit.label, unit.pint)
    return tuple(form for form in forms if form)


def _whole(*texts: str | None) -> frozenset[str]:
    """Texts as single words, folded: symbols such as ``g/kg`` or ``°C``, DOIs, URLs.

    :func:`words` splits a text at such signs, and a term is never split:
    kept whole, a symbol or an address finds itself.
    """
    return frozenset(fold(t) for t in texts if t)


@dataclass(frozen=True)
class Entry:
    """An entry of the catalog, as a search finds it.

    Attributes
    ----------
    section : str
        Its section, one of :data:`SECTIONS`.
    key : str
        Its key in the section.
    label : str
        A short description, for display.
    value : object
        The entry itself (a :class:`~nomogram.model.Formulation`, a
        :class:`~nomogram.semantics.QuantityKind`...).
    """

    section: str
    key: str
    label: str
    value: Any = field(repr=False, compare=False)

    @property
    def ref(self) -> str:
        """``section.key``, the reference used by ``uses`` and ``used_by``."""
        return f"{self.section}.{self.key}"


@dataclass(frozen=True)
class _Record:
    entry: Entry
    text: frozenset[str]
    fields: Mapping[str, tuple[frozenset[str], ...]]
    kinds: tuple[str, ...] = ()
    citations: tuple[tuple[str, frozenset[str], str | None], ...] = ()
    symbols: tuple[tuple[str, frozenset[str]], ...] = ()
    units: tuple[str, ...] = ()


def _join(*parts: object) -> str:
    return " ".join(str(p) for p in parts if p)


def _matches_text(items: Iterable[Any]) -> str:
    """Local names of external links (``Q190200``, a QUDT name)."""
    return " ".join(m.target.rstrip("/").rsplit("/", 1)[-1] for m in items)


def _kind_text(catalog: Catalog, name: str) -> str:
    kind = catalog.kinds[name]
    return _join(name, kind.label, *kind.cf_standard_names)


@dataclass(frozen=True)
class _Index:
    records: tuple[_Record, ...]
    by_ref: Mapping[str, _Record]
    used_by: Mapping[str, tuple[str, ...]]
    descendants: Mapping[str, frozenset[str]]
    unit_forms: Mapping[str, frozenset[str]]


def _symbols_of(
    catalog: Catalog, formulation: Formulation, identifier: str
) -> list[tuple[str, str]]:
    """(notation key, symbol) for an identifier, in every notation that has it.

    One source may write it in two ways, in two citations: both are found.
    """
    found = [("default", identifier)]
    for citation in formulation.citations:
        notation = citation.notation
        if notation is not None and identifier in notation.symbols:
            found.append((notation.key, notation.symbols[identifier]))
    for key, notation in catalog.notations.items():
        if identifier in notation.symbols:
            found.append((key, notation.symbols[identifier]))
    return list(dict.fromkeys(found))


def _written_symbols(
    catalog: Catalog, formulation: Formulation, identifier: str, *, owned: bool
) -> list[tuple[str, str]]:
    """Symbols of a coefficient or constant, also as written where it comes from.

    A formulation that calls others holds their coefficients, and some of
    their constants, renamed (``A__sonntag1990_magnus``): they are found by
    the name they are written with too, in the notations of the formulation
    that defines a coefficient.
    """
    found = _symbols_of(catalog, formulation, identifier)
    owner, written = _origin(formulation, identifier)
    if written != identifier:
        source = catalog.formulations.get(owner, formulation) if owned else formulation
        found += _symbols_of(catalog, source, written)
    return found


def _variable_words(
    catalog: Catalog, formulation: Formulation, variable: Variable
) -> frozenset[str]:
    band = SPECTRAL_BANDS.get(variable.band or "")
    found = words(
        _join(
            variable.description,
            _kind_text(catalog, variable.kind),
            *(() if band is None else (band.name, band.label)),
        )
    )
    for _, tex in _symbols_of(catalog, formulation, variable.identifier):
        found |= _symbol_words(tex)
    return found


def _formulation(
    catalog: Catalog, key: str, f: Formulation, family: str | None
) -> _Record:
    references = [catalog.references[r] for r in f.references]
    text = _join(
        key,
        f.label,
        f.note,
        *f.keywords,
        family,
        catalog.families[family].label if family is not None else None,
        _kind_text(catalog, f.output.kind),
        *(_join(r.key, r.authors, r.title, r.year) for r in references),
        _matches_text(f.matches),
        f.nature.value if f.nature is not None else None,
        f.conditions,
        *(_assumption_text(a) for a in f.assumptions),
        # Its keywords are for the field: a search for "scattering" is not
        # one for every formula of the transfer of radiation.
        *(c.equation.label for c in f.special_case_of),
    )
    inputs = tuple(_variable_words(catalog, f, v) for v in f.inputs)
    output = _variable_words(catalog, f, f.output)
    coefficients = [
        _written_symbols(catalog, f, c.identifier, owned=True) for c in f.coefficients
    ]
    constants = [
        _written_symbols(catalog, f, k.identifier, owned=False) for k in f.constants
    ]
    others = tuple(
        frozenset().union(*(_symbol_words(t) for _, t in found)) | words(_join(c.note))
        for c, found in zip(f.coefficients, coefficients, strict=True)
    ) + tuple(
        frozenset().union(*(_symbol_words(t) for _, t in found))
        | words(_join(k.key, k.description))
        for k, found in zip(f.constants, constants, strict=True)
    )
    symbols = tuple(
        (notation, _symbol_words(tex))
        for found in (
            _symbols_of(catalog, f, f.output.identifier),
            *(_symbols_of(catalog, f, v.identifier) for v in f.inputs),
            *coefficients,
            *constants,
        )
        for notation, tex in found
    )
    citations = tuple(
        (
            c.reference,
            words(_join(c.reference, catalog.references[c.reference].authors)),
            c.equation,
        )
        for c in f.citations
    )
    # A source an assumption refers to is a source of the formulation too.
    citations += tuple(
        (r, words(_join(r, catalog.references[r].authors)), None)
        for r in dict.fromkeys(
            a.reference for a in f.assumptions if a.reference is not None
        )
        if r in catalog.references and r not in f.references
    )
    return _Record(
        entry=Entry("formulations", key, f.label, f),
        text=words(text),
        fields={
            "output": (output,),
            "input": inputs,
            "variable": (output, *inputs, *others),
            "keyword": tuple(words(k) for k in f.keywords),
            "nature": (words(f.nature.value),) if f.nature is not None else (),
            "assumption": tuple(words(_assumption_text(a)) for a in f.assumptions),
            "general_equation": tuple(
                words(t) for t in _equation_texts(f.special_case_of)
            ),
            "provenance": _provenance(f),
            "implicit": (words("true" if f.implicit else "false"),),
        },
        kinds=(f.output.kind,),
        citations=citations,
        symbols=symbols,
    )


def _assumption_text(assumption: Assumption) -> str:
    """An assumption with its names, and those they imply, as searched."""
    names = {n.key: n for named in assumption.names for n in (named, *named.implied)}
    return _join(
        assumption.text,
        *(_join(n.key, n.label, *n.keywords) for n in names.values()),
    )


def _equation_texts(cases: Iterable[SpecialCase]) -> list[str]:
    """The general equations an entry comes from, each with its names."""
    found = {e.key: e for c in cases for e in (c.equation, *c.equation.generalizations)}
    return [_join(e.key, e.label, *e.keywords) for e in found.values()]


def _provenance(formulation: Formulation) -> tuple[frozenset[str], ...]:
    if formulation.derived:
        return (words("derived"),)
    return (words("cited" if formulation.citations else "uncited"),)


def _sourced(
    catalog: Catalog, *references: str | None
) -> tuple[tuple[str, frozenset[str], None], ...]:
    found = []
    for r in references:
        if r is None:
            continue
        found.append((r, words(_join(r, catalog.references[r].authors)), None))
    return tuple(found)


def _records(catalog: Catalog) -> list[_Record]:
    from nomogram.semantics import semantic_catalog

    family_of = {
        f"{section}.{key}": name
        for name, family in catalog.families.items()
        for section, keys in family.contents.items()
        for key in keys
    }
    records = []
    for key, f in catalog.formulations.items():
        records.append(
            _formulation(catalog, key, f, family_of.get(f"formulations.{key}"))
        )
    for name, kind in catalog.kinds.items():
        text = _join(
            _kind_text(catalog, name), kind.origin, _matches_text(kind.matches)
        )
        if kind.iri:
            text = _join(text, kind.iri.rsplit("/", 1)[-1])
        if kind.pending is not None:
            text = _join(text, kind.pending.pull_request)
        records.append(
            _Record(
                Entry("kinds", name, kind.label, kind), words(text), {}, kinds=(name,)
            )
        )
    for key, r in catalog.references.items():
        text = _join(key, r.authors, r.title, r.year, r.container, r.doi, r.note)
        records.append(
            _Record(
                Entry("references", key, _join(r.authors, r.year, r.title), r),
                words(_join(text, _matches_text(r.matches)))
                # The address of the DOI, encoded as the graphs and the
                # guides write it, and bare as a reader may paste it.
                | _whole(
                    r.doi,
                    r.url,
                    r.doi_address,
                    f"https://doi.org/{r.doi}" if r.doi else None,
                ),
                {},
                citations=_sourced(catalog, key),
            )
        )
    for key, a in catalog.assumptions.items():
        records.append(
            _Record(
                Entry("assumptions", key, a.label, a),
                words(
                    _join(
                        key,
                        a.label,
                        a.category.value,
                        a.definition,
                        a.criterion,
                        *a.keywords,
                        _matches_text(a.matches),
                    )
                ),
                {"keyword": tuple(words(k) for k in a.keywords)},
                citations=_sourced(catalog, *(s.reference for s in a.sources)),
            )
        )
    for key, g in catalog.general_equations.items():
        notations = {
            "default": {v.identifier: v.identifier for v in g.variables},
            **{c.notation.key: c.notation.symbols for c in g.citations if c.notation},
        }
        records.append(
            _Record(
                Entry("general_equations", key, g.label, g),
                words(
                    _join(
                        key,
                        g.label,
                        g.note,
                        *g.keywords,
                        *(
                            _join(v.description, _kind_text(catalog, v.kind))
                            for v in g.variables
                        ),
                        *_equation_texts(g.special_case_of),
                        _matches_text(g.matches),
                    )
                ),
                {
                    "keyword": tuple(words(k) for k in g.keywords),
                    "general_equation": tuple(
                        words(t) for t in _equation_texts(g.special_case_of)
                    ),
                },
                kinds=tuple(v.kind for v in g.variables),
                citations=tuple(
                    (
                        c.reference,
                        words(
                            _join(c.reference, catalog.references[c.reference].authors)
                        ),
                        c.equation,
                    )
                    for c in g.citations
                ),
                symbols=tuple(
                    (name, _symbol_words(tex))
                    for name, symbols in notations.items()
                    for tex in symbols.values()
                ),
            )
        )
    for key, k in catalog.constants.items():
        records.append(
            _Record(
                Entry("constants", key, k.description, k),
                words(
                    _join(
                        key,
                        k.identifier,
                        k.description,
                        k.nature.value if k.nature else None,
                        k.conditions,
                        k.note,
                        _matches_text(k.matches),
                    )
                ),
                {},
                citations=_sourced(catalog, k.reference),
            )
        )
    for key, n in catalog.notations.items():
        symbols = tuple((key, _symbol_words(tex)) for tex in n.symbols.values())
        text = _join(
            key, n.label, *n.symbols, *(symbol_form(t) for t in n.symbols.values())
        )
        records.append(
            _Record(
                Entry("notations", key, n.label, n),
                words(text),
                {},
                citations=_sourced(catalog, n.reference),
                symbols=symbols,
            )
        )
    for key, t in catalog.trade_terms.items():
        text = _join(
            key,
            t.term,
            t.language,
            *(
                _join(m.community, m.definition, _kind_text(catalog, m.kind))
                for m in t.meanings
            ),
            _matches_text(t.matches),
        )
        records.append(
            _Record(
                Entry("trade_terms", key, f"{t.term} ({t.language})", t),
                words(text) | _whole(t.term),
                {},
                kinds=tuple(m.kind for m in t.meanings),
                citations=_sourced(
                    catalog, *(s for m in t.meanings for s in m.sources)
                ),
            )
        )
    for key, s in catalog.scales.items():
        records.append(
            _Record(
                Entry("scales", key, s.label, s),
                words(
                    _join(
                        key, s.label, s.symbol, s.note, *s.kinds, *s.cf_standard_names
                    )
                )
                | _whole(s.symbol),
                {},
                citations=_sourced(catalog, s.reference),
            )
        )
    for key, rel in catalog.relations.items():
        label = f"{rel.subject} {rel.kind.value} {rel.object}"
        provenance = "computed by nomogram" if rel.computed else None
        records.append(
            _Record(
                Entry("relations", key, label, rel),
                words(_join(key, label, rel.note, provenance)),
                {},
                citations=_sourced(catalog, rel.citation),
            )
        )
    for key, check in catalog.cross_checks.items():
        label = f"{check.implementation} {check.version}"
        records.append(
            _Record(
                Entry("cross_checks", key, label, check),
                words(_join(key, label, check.note)) | _whole(check.url),
                {},
            )
        )
    for key, system in catalog.systems.items():
        given = tuple(system.variable(name).kind for name in system.outputs)
        records.append(
            _Record(
                Entry("systems", key, system.label, system),
                words(
                    _join(
                        key,
                        system.label,
                        system.note,
                        *system.outputs,
                        *system.inputs,
                        *(e.formulation.key for e in system.equations),
                    )
                ),
                {},
                kinds=given,
                citations=_sourced(catalog, system.reference),
            )
        )
    for name, family in catalog.families.items():
        records.append(
            _Record(
                Entry("families", name, family.label, family),
                words(
                    _join(
                        name,
                        family.label,
                        *family.keywords,
                        _matches_text(family.matches),
                    )
                ),
                {"keyword": tuple(words(k) for k in family.keywords)},
            )
        )
    for name, unit in semantic_catalog().units.items():
        text = _join(*_unit_forms(name, unit), _matches_text(unit.matches))
        records.append(
            _Record(
                Entry("units", name, unit.label, unit),
                words(text) | _whole(unit.symbol),
                {},
                units=(name,),
            )
        )
    return [
        dataclasses.replace(
            record,
            fields={
                **record.fields,
                "key": (words(record.entry.key),),
                **(
                    {"family": (words(family_of[record.entry.ref]),)}
                    if record.entry.ref in family_of
                    else {}
                ),
            },
            units=record.units
            + tuple(
                target.removeprefix("units.")
                for target in catalog.links.get(record.entry.ref, ())
                if target.startswith("units.")
            ),
        )
        for record in records
    ]


def index(catalog: Catalog) -> _Index:
    """Build the search index of a catalog (see :meth:`Catalog.search`)."""
    from nomogram.semantics import semantic_catalog

    records = tuple(_records(catalog))
    by_ref = {r.entry.ref: r for r in records}
    used_by: dict[str, list[str]] = {}
    for ref, targets in catalog.links.items():
        for target in targets:
            used_by.setdefault(target, []).append(ref)
    # A kind is found under those it specializes and those QUDT organizes it
    # under (organizedUnder): a search for InverseLength finds the gradient
    # of radio refractivity, which never feeds one of its inputs.
    parents = {
        name: {p for p in (kind.specialization_of, kind.organized_under) if p}
        for name, kind in catalog.kinds.items()
    }
    descendants: dict[str, set[str]] = {name: {name} for name in parents}
    for name, ups in parents.items():
        pending, seen = list(ups), set()
        while pending:
            parent = pending.pop()
            if parent in seen or parent not in descendants:
                continue
            seen.add(parent)
            descendants[parent].add(name)
            pending.extend(parents[parent])
    return _Index(
        records=records,
        by_ref=by_ref,
        used_by={k: tuple(v) for k, v in used_by.items()},
        descendants={k: frozenset(v) for k, v in descendants.items()},
        unit_forms={
            name: frozenset(_unit_forms(name, unit))
            for name, unit in semantic_catalog().units.items()
        },
    )


#: Fields whose patterns are read as symbols (braces and font commands
#: dropped): ``\rho_{\mathrm{v}}`` is ``rho_v``.
_SYMBOLIC = frozenset({"output", "input", "variable"})


#: Marks around a word that name nothing: "Bolton (1980)", as legends write it.
_PUNCTUATION = ",;:.\"'"

#: The dashes and apostrophes of typography, as the catalog writes them.
_TYPOGRAPHY = str.maketrans(
    {"\u2010": "-", "\u2011": "-", "\u2013": "-", "\u2014": "-", "\u2019": "'"}
)


def _bare(word: str) -> str:
    """A word without the marks around it; the brackets it holds whole, as
    the unit g/(kg K) does, are its own."""
    word = word.strip(_PUNCTUATION)
    while word[:1] == "(" and (
        word.count("(") > word.count(")") or (word[-1:] == ")" and "(" not in word[1:])
    ):
        word = word[1:].strip(_PUNCTUATION)
    while word[-1:] == ")" and word.count(")") > word.count("("):
        word = word[:-1].strip(_PUNCTUATION)
    return word


@lru_cache(maxsize=4096)
def _terms(pattern: str, symbol: bool = False) -> tuple[str, ...]:
    """The terms of a pattern, folded or in the normal form of a symbol.

    Cached: a search matches the same pattern against every entry, and
    the normal form of a symbol parses its LaTeX.
    """
    if symbol:
        return tuple(symbol_form(t) for t in pattern.split())
    words = (_bare(fold(t.translate(_TYPOGRAPHY))) for t in pattern.split())
    return tuple(word for word in words if word) or ("*",)


def _notation_matches(key: str, pattern: str) -> bool:
    """Whether a notation key matches a ``notation=`` pattern.

    A citation's own notation, keyed ``formulation:reference``, also
    answers to its reference key alone (``dickson2007``).
    """
    _, _, reference = key.partition(":")
    return fnmatchcase(fold(key), pattern) or (
        bool(reference) and fnmatchcase(fold(reference), pattern)
    )


#: The signs that make a term a pattern for :func:`fnmatch.fnmatchcase`.
_WILDCARDS = frozenset("*?[")


def _all_match(terms: Sequence[str], found: frozenset[str]) -> bool:
    # A word equal to a term matches it, wildcard signs included: an
    # address holding [0] finds itself. A term without them matches no
    # other word, which spares comparing it with every word.
    return all(
        term in found
        or (
            not _WILDCARDS.isdisjoint(term)
            and any(fnmatchcase(word, term) for word in found)
        )
        for term in terms
    )


def _units(forms: Mapping[str, frozenset[str]], pattern: str) -> frozenset[str]:
    """The units a ``unit=`` pattern names, by QUDT name.

    The pattern is compared whole with the forms of each unit: split into
    words, ``K`` would match ``J-PER-KiloGM-K``. A form written exactly as
    the pattern comes first, case included (``mPa`` is not ``MPa``), then
    a form equal to it without case or accents, then wildcards: UCUM's
    ``[ppm]`` or pint's ``J/(kg*K)`` are not read as wildcards.
    """
    wanted = pattern.strip()
    folded = fold(wanted)
    for matches in (
        lambda form: form == wanted,
        lambda form: fold(form) == folded,
        lambda form: fnmatchcase(fold(form), folded),
    ):
        found = frozenset(
            name for name, written in forms.items() if any(map(matches, written))
        )
        if found:
            return found
    return frozenset()


def _keep(
    record: _Record,
    terms: list[str],
    section: str | None,
    filters: Mapping[str, str],
    kinds: frozenset[str] | None,
    units: frozenset[str] | None,
) -> bool:
    if section is not None and not fnmatchcase(record.entry.section, section):
        return False
    if not _all_match(terms, record.text):
        return False
    if kinds is not None and not set(record.kinds) & kinds:
        return False
    if units is not None and not set(record.units) & units:
        return False
    for name, pattern in filters.items():
        if name in ("kind", "unit", "source", "equation", "symbol", "notation"):
            continue
        values = record.fields.get(name)
        wanted = _terms(pattern, symbol=name in _SYMBOLIC)
        if values is None or not any(_all_match(wanted, v) for v in values):
            return False
    if "source" in filters or "equation" in filters:
        source = _terms(filters.get("source", "*"))
        equation = fold(filters.get("equation", "*"))
        if not any(
            _all_match(source, found) and fnmatchcase(fold(eq or ""), equation)
            for _, found, eq in record.citations
        ):
            return False
    if "symbol" in filters or "notation" in filters:
        symbol = _terms(filters.get("symbol", "*"), symbol=True)
        notation = fold(filters.get("notation", "*"))
        if not any(
            _notation_matches(key, notation) and _all_match(symbol, found)
            for key, found in record.symbols
        ):
            return False
    return True


def search(
    catalog: Catalog,
    terms: Sequence[str],
    *,
    section: str | None = None,
    specializations: bool = True,
    filters: Mapping[str, str | bool],
) -> Selection:
    """See :meth:`nomogram.catalog.Catalog.search`."""
    # Checked at run time, whatever the caller passes.
    given: Mapping[str, object] = filters
    odd = sorted(
        name for name, value in given.items() if not isinstance(value, str | bool)
    )
    if odd:
        msg = f"search field(s) {', '.join(odd)}: expected a pattern, or True or False"
        raise TypeError(msg)
    # A flag (implicit=True) is matched as the word it reads.
    patterns = {
        name: str(value).lower() if isinstance(value, bool) else value
        for name, value in filters.items()
    }
    unknown = sorted(set(patterns) - set(FIELDS))
    if unknown:
        msg = (
            f"unknown search field(s): {', '.join(unknown)}; known: {', '.join(FIELDS)}"
        )
        raise TypeError(msg)
    built = catalog._search_index
    kinds = None
    if "kind" in patterns:
        wanted = _terms(patterns["kind"])
        matched = {
            name
            for name in catalog.kinds
            if _all_match(wanted, words(name) | {fold(name)})
        }
        if specializations:
            matched = {d for name in matched for d in built.descendants[name]}
        kinds = frozenset(matched)
    units = _units(built.unit_forms, patterns["unit"]) if "unit" in patterns else None
    folded = [t for term in terms for t in _terms(term)]
    chosen = tuple(
        r.entry
        for r in built.records
        if _keep(r, folded, fold(section) if section else None, patterns, kinds, units)
    )
    return Selection(chosen, catalog)


def _ref(entry: str | Entry | Formulation) -> str:
    value: object = entry  # checked at run time, whatever the caller passes
    if isinstance(value, Entry):
        return value.ref
    if isinstance(value, Formulation):
        return f"formulations.{value.key}"
    if isinstance(value, str):
        return value
    msg = (
        "expected a reference 'section.key', an Entry or a Formulation, "
        f"not {type(value).__name__}"
    )
    raise TypeError(msg)


def uses(catalog: Catalog, entry: str | Entry | Formulation) -> Selection:
    """See :meth:`nomogram.catalog.Catalog.uses`."""
    built = catalog._search_index
    ref = _ref(entry)
    if ref not in built.by_ref:
        msg = f"no entry {ref!r} (expected section.key)"
        raise KeyError(msg)
    targets = catalog.links.get(ref, ())
    return Selection(tuple(built.by_ref[t].entry for t in targets), catalog)


def used_by(catalog: Catalog, entry: str | Entry | Formulation) -> Selection:
    """See :meth:`nomogram.catalog.Catalog.used_by`."""
    built = catalog._search_index
    ref = _ref(entry)
    if ref not in built.by_ref:
        msg = f"no entry {ref!r} (expected section.key)"
        raise KeyError(msg)
    return Selection(
        tuple(built.by_ref[s].entry for s in built.used_by.get(ref, ())), catalog
    )


@dataclass(frozen=True, eq=False)
class Selection(Sequence[Entry]):
    """Entries found by a search: searchable again, and combinable.

    ``a & b`` keeps the entries of ``a`` also in ``b``, ``a | b`` adds
    those of ``b`` (all in the order of the catalog), ``a - b`` removes
    them; the selections must come from the same catalog.
    :attr:`formulations` gives the formulations, for
    :func:`nomogram.comparison.compare` or a plot. In a notebook, a
    selection displays itself as a table.

    Attributes
    ----------
    entries : tuple of Entry
        The entries, in the order of the catalog.
    catalog : Catalog
        The catalog searched.
    """

    entries: tuple[Entry, ...]
    catalog: Catalog = field(repr=False)

    @overload
    def __getitem__(self, index: int) -> Entry: ...
    @overload
    def __getitem__(self, index: slice) -> Selection: ...
    def __getitem__(self, index: int | slice) -> Entry | Selection:
        if isinstance(index, slice):
            return Selection(self.entries[index], self.catalog)
        return self.entries[index]

    def __len__(self) -> int:
        return len(self.entries)

    def __iter__(self) -> Iterator[Entry]:
        return iter(self.entries)

    def __contains__(self, item: object) -> bool:
        if isinstance(item, Entry | str):
            return _ref(item) in self.refs
        return False

    @property
    def refs(self) -> tuple[str, ...]:
        """``section.key`` of each entry."""
        return tuple(e.ref for e in self.entries)

    @property
    def formulations(self) -> tuple[Formulation, ...]:
        """The formulations among the entries."""
        return tuple(e.value for e in self.entries if e.section == "formulations")

    def search(self, *terms: str, **filters: Any) -> Selection:
        """Search again, within this selection."""
        found: Selection = self.catalog.search(*terms, **filters)
        return self & found

    def _other(self, other: object) -> Selection | None:
        if not isinstance(other, Selection):
            return None
        if other.catalog is not self.catalog:
            msg = "selections from different catalogs cannot be combined"
            raise ValueError(msg)
        return other

    def __and__(self, other: object) -> Selection:
        found = self._other(other)
        if found is None:
            return NotImplemented
        keep = set(found.refs)
        return Selection(tuple(e for e in self.entries if e.ref in keep), self.catalog)

    def __or__(self, other: object) -> Selection:
        found = self._other(other)
        if found is None:
            return NotImplemented
        merged = {e.ref: e for e in (*self.entries, *found.entries)}
        order = {ref: i for i, ref in enumerate(self.catalog._search_index.by_ref)}
        return Selection(
            tuple(sorted(merged.values(), key=lambda e: order.get(e.ref, len(order)))),
            self.catalog,
        )

    def __sub__(self, other: object) -> Selection:
        found = self._other(other)
        if found is None:
            return NotImplemented
        drop = set(found.refs)
        return Selection(
            tuple(e for e in self.entries if e.ref not in drop), self.catalog
        )

    def __repr__(self) -> str:
        shown = ", ".join(self.refs[:5]) + (", ..." if len(self) > 5 else "")
        return f"Selection({len(self)} entries: {shown})"

    def to_markdown(self) -> str:
        """The entries as a Markdown table; formulations with their equations."""
        if self.entries and all(e.section == "formulations" for e in self.entries):
            from nomogram.display import table

            return table(self.formulations).to_markdown()
        lines = ["| Entry | Description |", "|---|---|"]
        lines += [f"| `{e.ref}` | {e.label.replace('|', '/')} |" for e in self.entries]
        return "\n".join(lines) + "\n"

    def _repr_markdown_(self) -> str:
        return self.to_markdown()
