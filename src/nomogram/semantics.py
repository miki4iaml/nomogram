# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Quantity kinds, units and CF standard names, from bundled QUDT and CF subsets.

nomogram does not build its own ontology. It bundles a frozen subset of
`QUDT <https://qudt.org/>`_ (quantity kinds and unit definitions, CC BY
4.0) and of the `CF standard name table <https://cfconventions.org/>`_
(CC0 1.0), extracted at development time by
``scripts/extract_semantics.py``. Nothing is fetched at run time.

On top of QUDT, nomogram states the scale type of each kind and whether
it is a difference (QUDT's *delta quantity*, OM's ``Measure``) or a point;
the scale type decides which units apply (offset units only for
interval-scale kinds; the dew point, in degC or in K, takes both). Links
to external vocabularies (Wikidata...) are :class:`ExternalMatch` objects
carrying a SKOS relation and the date they were last verified. ``docs/rosetta.md`` maps this vocabulary.
"""

from __future__ import annotations

import datetime
import json
import math
import re
from collections.abc import Mapping
from dataclasses import dataclass
from enum import Enum
from functools import lru_cache
from importlib.resources import files
from types import MappingProxyType
from typing import Any

from nomogram.units import ScaleType

__all__ = [
    "CF_NAMESPACE",
    "SPECTRAL_BANDS",
    "CFStandardName",
    "ExternalMatch",
    "KindBounds",
    "MatchRelation",
    "PendingPullRequest",
    "QuantityKind",
    "SemanticCatalog",
    "SpectralBand",
    "UnitDefinition",
    "semantic_catalog",
]

#: Namespace of the CF standard names in the NERC Vocabulary Server, which
#: publishes the CF table as SKOS concepts: the target of a link to a CF
#: standard name is this namespace, the name and a slash.
CF_NAMESPACE = "http://vocab.nerc.ac.uk/standard_name/"


@dataclass(frozen=True)
class SpectralBand:
    """A spectral band of the sensors of the Earth, by its common name.

    Attributes
    ----------
    name : str
        The common name, for example ``"nir"``.
    label : str
        What it stands for, in words.
    low, high : float
        The usual range of the band, in micrometres. Each sensor has its
        own: these bounds serve to choose a band, not to check a value.
    """

    name: str
    label: str
    low: float
    high: float


#: The spectral bands an input may name: the common names of the
#: electro-optical extension of STAC (``eo:common_name``, version 2.0.0,
#: read on 2026-12-29 at https://github.com/stac-extensions/eo), with their
#: ranges.
SPECTRAL_BANDS: Mapping[str, SpectralBand] = MappingProxyType(
    {
        band.name: band
        for band in (
            SpectralBand("pan", "panchromatic", 0.40, 1.00),
            SpectralBand("coastal", "coastal aerosol", 0.40, 0.45),
            SpectralBand("blue", "blue", 0.45, 0.53),
            SpectralBand("green", "green", 0.51, 0.60),
            SpectralBand("green05", "narrow green", 0.51, 0.55),
            SpectralBand("yellow", "yellow", 0.58, 0.62),
            SpectralBand("red", "red", 0.62, 0.69),
            SpectralBand("rededge", "red edge", 0.69, 0.79),
            SpectralBand("rededge071", "red edge at 0.71 um", 0.69, 0.73),
            SpectralBand("rededge075", "red edge at 0.75 um", 0.73, 0.76),
            SpectralBand("rededge078", "red edge at 0.78 um", 0.76, 0.79),
            SpectralBand("nir", "near infrared", 0.76, 1.00),
            SpectralBand("nir08", "narrow near infrared", 0.80, 0.90),
            SpectralBand("nir09", "near infrared of water vapour", 0.90, 1.00),
            SpectralBand("cirrus", "cirrus", 1.35, 1.40),
            SpectralBand("swir16", "shortwave infrared at 1.6 um", 1.55, 1.75),
            SpectralBand("swir22", "shortwave infrared at 2.2 um", 2.08, 2.35),
            SpectralBand("lwir", "thermal infrared", 10.4, 12.5),
            SpectralBand("lwir11", "thermal infrared at 11 um", 10.5, 11.5),
            SpectralBand("lwir12", "thermal infrared at 12 um", 11.5, 12.5),
        )
    }
)


def _cf_names(matches: tuple[ExternalMatch, ...]) -> tuple[str, ...]:
    """The CF standard names among links, in order."""
    return tuple(
        m.target.removeprefix(CF_NAMESPACE).rstrip("/")
        for m in matches
        if m.target.startswith(CF_NAMESPACE)
    )


_DIMENSION_VECTOR = re.compile(
    r"^A(-?\d+)E(-?\d+)L(-?\d+)I(-?\d+)M(-?\d+)H(-?\d+)T(-?\d+)D([01])$"
)

#: Base dimensions of a QUDT dimension vector, in order.
_BASE_DIMENSIONS = (
    "amount_of_substance",
    "electric_current",
    "length",
    "luminous_intensity",
    "mass",
    "temperature",
    "time",
)


class MatchRelation(Enum):
    """SKOS mapping relation between a nomogram object and an external one."""

    EXACT = "exact"
    CLOSE = "close"
    BROAD = "broad"
    NARROW = "narrow"

    @property
    def skos(self) -> str:
        """IRI of the corresponding SKOS property."""
        return f"http://www.w3.org/2004/02/skos/core#{self.value}Match"


@dataclass(frozen=True)
class ExternalMatch:
    """Link from a nomogram object to an object of an external vocabulary.

    Attributes
    ----------
    target : str
        IRI of the external object, for example a Wikidata entity.
    relation : MatchRelation
        How close the two objects are. Links imported from QUDT's
        ``wikidataMatch``, a plain annotation, are close matches; those
        imported from its ``siExactMatch``, to the SI Digital Framework of
        the BIPM, are exact matches.
    verified : datetime.date
        Date the link was last verified against its source. For a link
        imported from QUDT, the date it was read in the QUDT version the
        subset records (``semantic_catalog().qudt_version``), not a check of the
        target itself.
    """

    target: str
    relation: MatchRelation
    verified: datetime.date


def _dimensions(vector: str) -> Mapping[str, int]:
    match = _DIMENSION_VECTOR.match(vector)
    if match is None:
        msg = f"invalid QUDT dimension vector: {vector!r}"
        raise ValueError(msg)
    exponents = (int(e) for e in match.groups()[:7])
    return MappingProxyType(
        {d: e for d, e in zip(_BASE_DIMENSIONS, exponents, strict=True) if e}
    )


@dataclass(frozen=True)
class PendingPullRequest:
    """The open pull request that adds a provisional kind to QUDT.

    A kind with no QUDT kind to specialize is admitted only while such a
    pull request is open (design goal 5); its state is checked before each
    minor version. QUDT may adopt the kind under another name or definition:
    nomogram then takes QUDT's kind, and says so in its changelog.

    Attributes
    ----------
    pull_request : str
        Address of the pull request.
    opened : datetime.date
        Date it was opened.
    """

    pull_request: str
    opened: datetime.date


@dataclass(frozen=True)
class KindBounds:
    """The values a quantity kind admits by its definition, with the reason.

    nomogram's addition: QUDT declares no bound on its kinds. A kind
    inherits the bounds of the nearest kind it specializes that has some,
    and may narrow them, never widen them; a kind of differences
    (``delta``) has none.

    Attributes
    ----------
    low, high : float
        Closed interval in ``unit``; an open end is infinite.
    unit : str
        QUDT local name of the unit of the bounds, one that applies to the
        kind.
    criterion : str
        Why the kind admits no other value: its definition.
    infinite : bool
        Whether an infinite end is a value too, which formulas take and
        give: the Obukhov length of a neutral atmosphere. Elsewhere an
        infinite result, a division by zero, is no value. Both ends may then
        be infinite.
    """

    low: float
    high: float
    unit: str
    criterion: str
    infinite: bool = False

    def __post_init__(self) -> None:
        both_open = math.isinf(self.low) and math.isinf(self.high)
        if not self.low < self.high or (both_open and not self.infinite):
            msg = (
                "bounds of a kind: expected low < high, one of them finite, "
                f"not [{self.low}, {self.high}]"
            )
            raise ValueError(msg)


@dataclass(frozen=True)
class QuantityKind:
    """A quantity kind, from QUDT or defined by nomogram, with its scale typing.

    Kinds defined by nomogram (absent from QUDT) specialize a QUDT kind
    and have no IRI yet: their local name is stable and will become the
    end of a persistent IRI once nomogram has one. A provisional kind has
    no QUDT kind to specialize: it is admitted only while a pull request
    adding it to QUDT is open (:attr:`pending`).

    Attributes
    ----------
    name : str
        Local name, for example ``"CelsiusTemperature"``.
    origin : str
        ``"qudt"``, ``"nomogram"``, or ``"provisional"`` for a kind
        pending in QUDT.
    iri : str or None
        QUDT IRI; ``None`` for a kind defined by nomogram.
    label : str
        English label.
    dimension_vector : str
        QUDT dimension vector, for example ``"A0E0L0I0M0H1T0D0"``.
    specialization_of : str or None
        QUDT local name of the kind this one specializes.
    scale_type : ScaleType
        Scale of the kind's values (nomogram's addition).
    delta : bool
        Whether values are differences rather than points (nomogram's
        addition; QUDT records it as ``isDeltaQuantity`` on a quantity in
        its context, not on kinds).
    applicable_units : tuple of str
        QUDT local names of the units that apply.
    added_units : tuple of str
        The applicable units QUDT does not declare, added by nomogram.
    matches : tuple of ExternalMatch
        Links to external vocabularies: a Wikidata item, CF standard
        names (in :data:`CF_NAMESPACE`), each with its SKOS relation and
        the date it was checked.
    bounds : KindBounds or None
        The values the kind admits by its definition, when it declares
        them itself (nomogram's addition); see :class:`KindBounds` for the
        bounds it inherits.
    pending : PendingPullRequest or None
        For a provisional kind, the pull request that adds it to QUDT.
    organized_under : str or None
        QUDT local name of the kind under which QUDT organizes this one
        (``organizedUnder``) without making it a specialization: the
        gradient of radio refractivity under ``InverseLength``. A search
        by kind follows it; feeding an input does not, the two kinds not
        being commensurable.
    never_feeds : tuple of str
        Kinds this one specializes in QUDT whose inputs its values do not
        feed (nomogram's departure, declared in the extraction script):
        the pressure altitude, the geopotential height of the standard
        atmosphere at a pressure, feeds no geopotential height input, which
        may be of an actual atmosphere.
    """

    name: str
    origin: str
    iri: str | None
    label: str
    dimension_vector: str
    specialization_of: str | None
    scale_type: ScaleType
    delta: bool
    applicable_units: tuple[str, ...]
    added_units: tuple[str, ...]
    matches: tuple[ExternalMatch, ...]
    bounds: KindBounds | None = None
    pending: PendingPullRequest | None = None
    organized_under: str | None = None
    never_feeds: tuple[str, ...] = ()

    @property
    def cf_standard_names(self) -> tuple[str, ...]:
        """The CF standard names the kind is linked to (see ``matches``)."""
        return _cf_names(self.matches)

    @property
    def dimensions(self) -> Mapping[str, int]:
        """Non-zero exponents of the base dimensions, by dimension name."""
        return _dimensions(self.dimension_vector)


@dataclass(frozen=True)
class UnitDefinition:
    """A QUDT unit definition, with its pint expression.

    A value v in this unit is ``(v + offset) * multiplier`` in the coherent
    SI unit of the same dimension (QUDT's conversion rule), except in a
    logarithmic unit (``DeciB``), to which QUDT gives the multiplier 0.

    Attributes
    ----------
    name : str
        QUDT local name, for example ``"DEG_C"``.
    iri : str or None
        QUDT IRI; None for a unit QUDT does not have, which nomogram
        declares until QUDT does (``LOCAL_UNITS`` of
        ``scripts/extract_semantics.py``).
    label : str
        QUDT English label.
    symbol : str or None
        QUDT symbol (the glyph).
    dimension_vector : str
        QUDT dimension vector.
    multiplier : float
        QUDT ``conversionMultiplier``.
    offset : float
        QUDT ``conversionOffset``; non-zero for offset units such as
        ``DEG_C``.
    ucum : str or None
        UCUM code.
    udunits : str or None
        UDUNITS code.
    pint : str
        Expression of the unit in pint, for example ``"degC"``.
    matches : tuple of ExternalMatch
        Links to external vocabularies.
    """

    name: str
    iri: str | None
    label: str
    symbol: str | None
    dimension_vector: str
    multiplier: float
    offset: float
    ucum: str | None
    udunits: str | None
    pint: str
    matches: tuple[ExternalMatch, ...]

    @property
    def dimensions(self) -> Mapping[str, int]:
        """Non-zero exponents of the base dimensions, by dimension name."""
        return _dimensions(self.dimension_vector)


@dataclass(frozen=True)
class CFStandardName:
    """A CF standard name and its canonical unit.

    Attributes
    ----------
    name : str
        The standard name, for example ``"relative_humidity"``.
    canonical_units : str
        CF canonical unit, in UDUNITS syntax (``"kg m-3"``).
    pint : str
        The same unit as a pint expression (``"kg * m ** -3"``).
    """

    name: str
    canonical_units: str
    pint: str


@dataclass(frozen=True)
class SemanticCatalog:
    """The bundled subsets, read-only.

    Attributes
    ----------
    quantity_kinds : mapping of str to QuantityKind
        By QUDT local name.
    units : mapping of str to UnitDefinition
        By QUDT local name.
    cf_standard_names : mapping of str to CFStandardName
        By standard name.
    qudt_version : str
        QUDT release the subset was extracted from.
    cf_version : str
        CF standard name table version.
    extracted : datetime.date
        Extraction date.
    """

    quantity_kinds: Mapping[str, QuantityKind]
    units: Mapping[str, UnitDefinition]
    cf_standard_names: Mapping[str, CFStandardName]
    qudt_version: str
    cf_version: str
    extracted: datetime.date


def _matches(items: list[dict[str, str]]) -> tuple[ExternalMatch, ...]:
    return tuple(
        ExternalMatch(
            target=item["target"],
            relation=MatchRelation(item["relation"]),
            verified=datetime.date.fromisoformat(item["verified"]),
        )
        for item in items
    )


def _bounds(data: dict[str, Any] | None) -> KindBounds | None:
    """Bounds as the frozen subset writes them, an open end as null."""
    if data is None:
        return None
    low = -math.inf if data["low"] is None else float(data["low"])
    high = math.inf if data["high"] is None else float(data["high"])
    return KindBounds(low, high, data["unit"], data["criterion"])


def _kind(name: str, data: dict[str, Any]) -> QuantityKind:
    """A kind of the frozen subset: from QUDT, or provisional.

    Raises
    ------
    ValueError
        If a kind absent from QUDT records no pull request adding it there.
    """
    pending = None
    if data.get("pending") is not None:
        pending = PendingPullRequest(
            pull_request=data["pending"]["pull_request"],
            opened=datetime.date.fromisoformat(data["pending"]["opened"]),
        )
    if data["iri"] is None and pending is None:
        msg = (
            f"{name}: a kind absent from QUDT is admitted only while a pull "
            "request adding it to QUDT is open, recorded with the kind"
        )
        raise ValueError(msg)
    return QuantityKind(
        name=name,
        origin="qudt" if pending is None else "provisional",
        iri=data["iri"],
        label=data["label"],
        dimension_vector=data["dimension_vector"],
        specialization_of=data["specialization_of"],
        scale_type=ScaleType(data["scale_type"]),
        delta=data["delta"],
        applicable_units=tuple(data["applicable_units"]),
        added_units=tuple(data["added_units"]),
        matches=_matches(data["matches"]),
        bounds=_bounds(data.get("bounds")),
        pending=pending,
        organized_under=data.get("organized_under"),
        never_feeds=tuple(data.get("never_feeds") or ()),
    )


def _unit(name: str, data: dict[str, Any]) -> UnitDefinition:
    return UnitDefinition(
        name=name,
        iri=data["iri"],
        label=data["label"],
        symbol=data["symbol"],
        dimension_vector=data["dimension_vector"],
        multiplier=data["multiplier"],
        offset=data["offset"],
        ucum=data["ucum"],
        udunits=data["udunits"],
        pint=data["pint"],
        matches=_matches(data["matches"]),
    )


@lru_cache(maxsize=1)
def semantic_catalog() -> SemanticCatalog:
    """Return the bundled QUDT and CF subsets.

    The file is read once; the catalog is immutable and shared.

    Returns
    -------
    SemanticCatalog
        Quantity kinds, unit definitions and CF standard names.
    """
    resource = files("nomogram") / "data" / "semantics.json"
    data = json.loads(resource.read_text(encoding="utf-8"))
    sources = data["sources"]
    return SemanticCatalog(
        quantity_kinds=MappingProxyType(
            {n: _kind(n, d) for n, d in data["quantity_kinds"].items()}
        ),
        units=MappingProxyType({n: _unit(n, d) for n, d in data["units"].items()}),
        cf_standard_names=MappingProxyType(
            {
                n: CFStandardName(n, d["canonical_units"], d["pint"])
                for n, d in data["cf_standard_names"].items()
            }
        ),
        qudt_version=sources["qudt"]["version"],
        cf_version=sources["cf_standard_names"]["version"],
        extracted=datetime.date.fromisoformat(sources["extracted"]),
    )
