# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for :mod:`nomogram.model`, on the bundled catalog."""

import dataclasses
import math
import re
import warnings
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog, load_catalog
from nomogram.model import DomainBasis, OutOfDomainError, ValidityWarning, cited_authors
from nomogram.units import Q_

CATALOG = catalog()
SONNTAG = CATALOG.formulations["sonntag1990_magnus"]
IDEAL_GAS = CATALOG.formulations["mass_concentration_ideal_gas"]
SONNTAG_20C_HPA = 6.112 * math.exp(17.62 * 20 / (243.12 + 20))


@pytest.mark.parametrize(
    "temperature",
    [Q_(20, "degC"), Q_(293.15, "K"), Q_(68, "degF")],
)
def test_inputs_are_converted_to_the_unit_and_scale_of_the_formula(
    temperature: object,
) -> None:
    result = SONNTAG.evaluate(t=temperature)
    assert str(result.units) == "hectopascal"
    assert result.magnitude == pytest.approx(SONNTAG_20C_HPA)


def test_coefficients_are_never_converted() -> None:
    assert [c.value for c in SONNTAG.coefficients] == [17.62, 243.12, 6.112]
    assert SONNTAG.fixed_units
    assert SONNTAG.output_factor == 1.0


def test_evaluation_is_vectorised_and_nan_outside_the_stated_domain() -> None:
    result = SONNTAG.evaluate(t=Q_(np.array([-50.0, 0.0, 20.0, 100.0]), "degC"))
    assert np.isnan(result.magnitude[[0, 3]]).all()
    assert result.magnitude[1] == pytest.approx(6.112)


def test_outside_can_warn_and_compute() -> None:
    with pytest.warns(ValidityWarning, match="1 value"):
        result = SONNTAG.evaluate(t=Q_(100, "degC"), outside="warn")
    # Magnus overestimates by 2 to 3 % at 100 degC (IAPWS: 1014.18 hPa).
    assert 1.02 < result.magnitude / 1014.18 < 1.03


def test_outside_can_raise() -> None:
    with pytest.raises(OutOfDomainError, match="outside its validity domain"):
        SONNTAG.evaluate(t=Q_(-50, "degC"), outside="raise")


def test_outside_can_be_ignored_for_comparisons() -> None:
    result = SONNTAG.evaluate(t=Q_(-50, "degC"), outside="ignore")
    assert not math.isnan(result.magnitude)


def test_basis_selects_the_domains() -> None:
    # No physical domain is declared for Sonntag: nothing is masked.
    result = SONNTAG.evaluate(t=Q_(-50, "degC"), basis="physical")
    assert not math.isnan(result.magnitude)
    assert math.isnan(SONNTAG.evaluate(t=Q_(-50, "degC"), basis="all").magnitude)
    assert SONNTAG.domains[0].basis is DomainBasis.STATED


def test_quantity_equation_reproduces_the_iapws_value() -> None:
    # Saturation at 20 degC: e_s = 23.392 hPa (IAPWS) gives 17.290 g/m3.
    result = IDEAL_GAS.evaluate(
        RH=Q_(100, "percent"), e_s=Q_(23.392, "hPa"), T=Q_(20, "degC")
    )
    assert result.to("g/m^3").magnitude == pytest.approx(17.290, abs=0.001)
    assert not IDEAL_GAS.fixed_units


def test_missing_or_unexpected_inputs_are_reported() -> None:
    with pytest.raises(TypeError, match="missing inputs: t; unexpected: T"):
        SONNTAG.evaluate(T=Q_(20, "degC"))


def test_latex_in_a_notation() -> None:
    wmo = CATALOG.notations["wmo"]
    assert SONNTAG.latex(wmo).startswith(r"e_{\mathrm{w}} = C \times \exp\left(")
    assert SONNTAG.latex().startswith(r"e_{\mathrm{s}} = ")


@pytest.mark.parametrize(
    "option",
    [{"scale": "Convert"}, {"scale": "conversion"}, {"outside": "NaN"}, {"basis": "x"}],
)
def test_a_misspelt_option_is_refused(option: dict[str, str]) -> None:
    # A typo would otherwise skip the scale conversion or the domains.
    name = next(iter(option))
    with pytest.raises(ValueError, match=f"{name}: expected one of"):
        SONNTAG.evaluate(t=Q_(20, "degC"), **option)  # type: ignore[arg-type]


def test_outside_mask_refuses_a_misspelt_basis() -> None:
    with pytest.raises(ValueError, match="basis: expected one of all, physical"):
        SONNTAG.outside_mask({"t": 20.0}, "stat")  # type: ignore[arg-type]


def test_the_basis_removed_says_what_to_write() -> None:
    # Up to 0.12, "stated" left the physical domains aside.
    with pytest.raises(ValueError, match='leave basis out, or write basis="all"'):
        SONNTAG.evaluate(t=Q_(20.0, "degC"), basis="stated")  # type: ignore[arg-type]


def test_outside_mask_needs_every_input_but_not_the_output() -> None:
    # A misspelt input would otherwise be taken as inside every domain.
    with pytest.raises(KeyError, match="no value given for the input"):
        SONNTAG.outside_mask({"T": -300.0}, "all")
    assert SONNTAG.outside_mask({"t": -300.0}, "all")
    assert not SONNTAG.outside_mask({"t": 20.0, "e_w": 23.4}, "all")


BOUNDED_SCALES = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[scales.ref]
label = "Reference scale"
kinds = ["CelsiusTemperature"]

[scales.old]
label = "Old scale"
kinds = ["CelsiusTemperature"]
reference_scale = "ref"
unit = "DEG_C"
conversion = "x"
bounds = [-2.0, 30.0]

[formulations.fitted]
label = "Fitted on the old scale"
expression = "a * t"
fixed_units = true
output = { identifier = "e", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in", scale = "old", scale_basis = "inferred-from-date" }]
coefficients = { a = 2.0 }
citations = [{ reference = "src", domains = [{ bounds = { t = [0.0, 40.0] } }] }]

[formulations.gives]
label = "Gives a value on the old scale"
expression = "a * t"
fixed_units = true
output = { identifier = "y", kind = "CelsiusTemperature", unit = "DEG_C", description = "out", scale = "old", scale_basis = "inferred-from-date" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 2.0 }
"""
BOUNDED = load_catalog([BOUNDED_SCALES]).formulations


@pytest.mark.parametrize(
    ("key", "inputs", "identifier"),
    [
        # 35 degC lies inside the stated domain but beyond the conversion.
        ("fitted", {"t": Q_(np.array([20.0, 35.0]), "degC")}, "t"),
        # 2 x 20 degC = 40 degC on the old scale has no reference value.
        ("gives", {"t": Q_(np.array([10.0, 20.0]), "degC")}, "y"),
    ],
)
def test_values_beyond_a_scale_conversion_follow_outside(
    key: str, inputs: dict[str, Any], identifier: str
) -> None:
    formulation = BOUNDED[key]
    message = f"1 value\\(s\\) of {identifier} beyond the conversion of scale old"
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        default = formulation.evaluate(**inputs).magnitude
        ignored = formulation.evaluate(outside="ignore", **inputs).magnitude
    assert np.isnan(default[1])
    assert not np.isnan(default[0])
    # A value that cannot be converted has no value: NaN, even with "ignore".
    assert np.isnan(ignored[1])
    with pytest.raises(OutOfDomainError, match=message):
        formulation.evaluate(outside="raise", **inputs)
    with pytest.warns(ValidityWarning, match=message):
        warned = formulation.evaluate(outside="warn", **inputs).magnitude
    assert np.isnan(warned[1])
    # Without conversion, nothing is beyond a scale.
    assert not np.isnan(
        formulation.evaluate(outside="raise", scale="ignore", **inputs).magnitude
    ).any()


def test_formulations_are_immutable() -> None:
    with pytest.raises(dataclasses.FrozenInstanceError):
        SONNTAG.label = "changed"  # type: ignore[misc]
    with pytest.raises(TypeError):
        SONNTAG.domains[0].bounds["t"] = (0.0, 1.0)  # type: ignore[index]


def test_authors_are_cited_whichever_way_the_catalog_lists_them() -> None:
    from nomogram.model import cited_authors

    # Separated by semicolons, or listed with commas and "and".
    assert cited_authors("Wagner, W.; Pruß, A.") == "Wagner and Pruß"
    assert cited_authors("Large, W. G. and Yeager, S. G.") == "Large and Yeager"
    assert cited_authors("Holtslag, A. A. M. and De Bruin, H. A. R.") == (
        "Holtslag and De Bruin"
    )
    assert (
        cited_authors("Edson, J. B., Jampana, V., Weller, R. A. and Hersbach, H.")
        == "Edson et al."
    )
    # An initial without a period: Edgar L Andreas signs "Andreas, E. L".
    assert (
        cited_authors("Grachev, A. A., Andreas, E. L, Fairall, C. W. and Guest, P. S.")
        == "Grachev et al."
    )
    assert cited_authors("Andreas, E. L and Fairall, C. W.") == "Andreas and Fairall"
    # A body keeps its whole name, commas and "and" included.
    assert cited_authors("IOC, SCOR and IAPSO") == "IOC, SCOR and IAPSO"
    assert cited_authors("NOAA, NASA, US Air Force") == "NOAA, NASA, US Air Force"
    assert cited_authors("NOAA Physical Sciences Laboratory") == (
        "NOAA Physical Sciences Laboratory"
    )


def test_no_list_of_persons_of_the_catalog_is_cited_by_its_first_name_alone() -> None:
    # A list of persons ("Surname, I." and "and", no semicolon) is cited
    # "A and B" or "A et al.", never by the first surname alone.
    lists = {
        key: reference.authors
        for key, reference in catalog().references.items()
        if ";" not in reference.authors
        and " and " in reference.authors
        and re.search(r",\s*[A-ZÀ-Þ]\.", reference.authors)
    }
    assert len(lists) == 19
    for key, authors in lists.items():
        cited = cited_authors(authors)
        assert " et al." in cited or " and " in cited, (key, cited)


def test_the_address_of_a_doi_is_encoded() -> None:
    references = catalog().references
    assert references["edson2013"].doi_address == (
        "https://doi.org/10.1175/JPO-D-12-0173.1"
    )
    assert references["fairall2003"].doi_address == (
        "https://doi.org/10.1175/1520-0442(2003)016%3C0571:BPOASF%3E2.0.CO;2"
    )
    without_doi = dataclasses.replace(references["fairall2003"], doi=None)
    assert without_doi.doi_address is None


def test_a_reference_is_cited_by_its_authors_and_year() -> None:
    references = catalog().references
    assert references["edson2013"].author_year == "Edson et al. (2013)"
    assert references["buck1981"].author_year == "Buck (1981)"
    undated = dataclasses.replace(references["buck1981"], year=None)
    assert undated.author_year == "Buck"
