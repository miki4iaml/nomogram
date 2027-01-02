# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""The coefficients and constants behind a result, and the same with others.

A coefficient is named by the formulation that defines it,
``"sonntag1990_magnus.A"``, and a physical constant by its key,
``"nu_ecmwf_ifs"``: one name for one number, wherever a target uses it, in a
composition, in the parts and branches of a formulation or in several
equations of a system. :func:`changed` gives it another value everywhere.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from dataclasses import dataclass, fields, replace
from typing import Any

from nomogram.comparison import Composition, Partial
from nomogram.expression import PIECEWISE
from nomogram.inversion import _OFFSET, NumericalInverse
from nomogram.model import (
    Coefficient,
    ConstantNature,
    Formulation,
    PhysicalConstant,
    _origin,
    _unqualified,
)
from nomogram.semantics import semantic_catalog
from nomogram.systems import System
from nomogram.units import Q_

#: The constants that do not change: those of the SI and the values each
#: source gives them, and conventions (gravity, the shape of the Earth, the
#: molar masses of air and water and what follows from them, reference
#: temperatures and pressures). The others are properties of matter and
#: thresholds (latent and specific heats, a viscosity, the von Karman
#: constant), which may change when named.
CONVENTIONS = frozenset(
    {
        "M_0_ussa1976",
        "M_d_ecmwf_ifs",
        "M_d_metpy",
        "M_v_ecmwf_ifs",
        "M_w_metpy",
        "N_ecmwf_ifs",
        "N_A_si2019",
        "R_codata2022",
        "R_d_bechtold2015",
        "R_d_ecmwf_ifs",
        "R_d_metpy",
        "R_a_romps2017",
        "R_d_wmo2024",
        "R_ecmwf_ifs",
        "R_iso2533",
        "R_metpy",
        "R_star_ussa1976",
        "R_v_bechtold2015",
        "R_v_ecmwf_ifs",
        "R_v_iapws95",
        "R_v_metpy",
        "R_v_romps2017",
        "T_0_ecmwf_ifs",
        "T_0_metpy",
        "T_0_si2019",
        "T_trip_romps2017",
        "a_ecmwf_ifs",
        "a_wgs84",
        "c_ecmwf_ifs",
        "c_si2019",
        "epsilon_ashrae2017",
        "epsilon_bechtold2015",
        "epsilon_ecmwf_ifs",
        "epsilon_metpy",
        "epsilon_schumann1996",
        "epsilon_wmo2024",
        "g_bechtold2015",
        "g_kilgore2024",
        "g_n_cgpm1901",
        "g_romps2017",
        "h_ecmwf_ifs",
        "h_si2019",
        "k_ecmwf_ifs",
        "k_si2019",
        "p_0_bechtold2015",
        "p_0_metpy",
        "rf_wgs84",
        "sigma_codata2022",
        "sigma_ecmwf_ifs",
    }
)


@dataclass(frozen=True)
class Held:
    """A coefficient or a constant of a target.

    Attributes
    ----------
    name : str
        ``"formulation.identifier"``, or the key of a constant.
    item : Coefficient or PhysicalConstant
        What the catalog says of it.
    refused : str
        Why it cannot change; empty when it can.
    """

    name: str
    item: Coefficient | PhysicalConstant
    refused: str = ""

    @property
    def value(self) -> Any:
        """Its value, without a unit when none is declared."""
        unit = self.item.unit
        pint = "" if unit is None else semantic_catalog().units[unit].pint
        return Q_(self.item.value, pint)


def formulations(target: Any) -> Iterator[Formulation]:
    """The formulations a target evaluates, without their own parts."""
    if isinstance(target, Formulation):
        yield target
    elif isinstance(target, Partial):
        yield from formulations(target.formulation)
    elif isinstance(target, Composition):
        for part in (target.outer, *target.inner.values()):
            yield from formulations(part)
    elif isinstance(target, NumericalInverse):
        yield target.source
    elif isinstance(target, System):
        for equation in target.equations:
            yield equation.formulation


def coefficient_name(formulation: Formulation, identifier: str) -> str:
    """The name of a coefficient, by the formulation that defines it."""
    key, written = _origin(formulation, identifier)
    derivation = formulation.derivation
    if (
        key == formulation.key
        and derivation is not None
        and derivation.method in ("symbolic inversion", "integration")
    ):
        # Its coefficients are those of its source, under their names: a
        # coefficient of a formulation called is qualified there.
        found = _unqualified(written)
        if found is not None:
            name, definer = found
            return f"{definer}.{name}"
        return f"{derivation.source}.{written}"
    return f"{key}.{written}"


def held(target: Any) -> dict[str, Held]:
    """The coefficients of a target, then its constants, by name."""
    coefficients: dict[str, Held] = {}
    constants: dict[str, Held] = {}
    for formulation in formulations(target):
        # The branches of an inverse meet where its source's do, at numbers
        # computed once.
        fixed = ""
        derivation = formulation.derivation
        if (
            derivation is not None
            and derivation.method == "symbolic inversion"
            and PIECEWISE in formulation.expression
        ):
            fixed = (
                f"{formulation.key} is an inverse by pieces, whose bounds were "
                "computed with it: change it in the formulation inverted"
            )
        for coefficient in formulation.coefficients:
            if coefficient.identifier.startswith(_OFFSET):
                continue  # 273.15 K, added to pass from K to degC
            name = coefficient_name(formulation, coefficient.identifier)
            known = coefficients.get(name)
            if known is None or (fixed and not known.refused):
                coefficients[name] = Held(name, coefficient, fixed)
        for constant in formulation.constants:
            refused = fixed
            if constant.nature is ConstantNature.EXACT or constant.key in CONVENTIONS:
                refused = "it is a universal constant or a convention"
            constants.setdefault(constant.key, Held(constant.key, constant, refused))
    return {**coefficients, **constants}


def changed(target: Any, values: Mapping[str, float]) -> Any:
    """The target with other values of some coefficients or constants.

    Each is changed wherever it is used, in the parts, the branches and the
    formulations called too: they judge the validity domains. What uses none
    of them is kept as it is.
    """
    if not values:
        return target
    if isinstance(target, Formulation):
        return _formulation(target, values)
    if isinstance(target, Partial):
        inner = changed(target.formulation, values)
        return replace(target, formulation=inner)
    if isinstance(target, Composition):
        return replace(
            target,
            outer=changed(target.outer, values),
            inner={name: changed(f, values) for name, f in target.inner.items()},
        )
    if isinstance(target, NumericalInverse):
        source = _formulation(target.source, values)
        if source is target.source:
            return target
        # Its plateaus and steps move with the coefficient: examined again.
        return replace(target, source=source, monotonicity=None)
    if isinstance(target, System):
        # Its links are those of the system, already checked.
        system = object.__new__(System)
        for field in fields(System):
            object.__setattr__(system, field.name, getattr(target, field.name))
        equations = tuple(
            replace(e, formulation=_formulation(e.formulation, values))
            for e in target.equations
        )
        object.__setattr__(system, "equations", equations)
        return system
    return target


def _formulation(formulation: Formulation, values: Mapping[str, float]) -> Formulation:
    def several(items: tuple[Any, ...]) -> tuple[Any, ...]:
        return tuple(
            replace(item, formulation=inner)
            if (inner := _formulation(item.formulation, values)) is not item.formulation
            else item
            for item in items
        )

    found: dict[str, tuple[Any, ...]] = {
        "coefficients": tuple(
            replace(c, value=values[name])
            if (name := coefficient_name(formulation, c.identifier)) in values
            else c
            for c in formulation.coefficients
        ),
        "constants": tuple(
            replace(k, value=values[k.key]) if k.key in values else k
            for k in formulation.constants
        ),
        "parts": several(formulation.parts),
        "branches": several(formulation.branches),
        "calls": several(formulation.calls),
    }
    if all(
        new is old
        for name, items in found.items()
        for new, old in zip(items, getattr(formulation, name), strict=True)
    ):
        return formulation
    changes: dict[str, Any] = found
    return replace(formulation, **changes)
