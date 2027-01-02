# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for :mod:`nomogram.search`: words, wildcards, fields, links."""

import pytest

from nomogram.catalog import catalog, load_catalog
from nomogram.search import FIELDS, SECTIONS, Entry, Selection, fold, symbol_form, words

CATALOG = catalog()


def refs(selection: Selection) -> set[str]:
    return set(selection.refs)


# --- Words and symbols --------------------------------------------------


def test_fold_drops_case_accents_and_names_greek_letters() -> None:
    assert fold("Équation") == "equation"
    assert fold("ρ") == fold(r"\rho") == fold("Rhô") == "rho"
    assert fold("Ω ϕ ς µ") == "omega phi sigma mu"


def test_symbol_form() -> None:
    assert symbol_form(r"\rho_{\mathrm{v}}") == "rho_v"
    assert symbol_form("ρ_v") == symbol_form("rho_v") == "rho_v"
    assert symbol_form(r"p_{\mathrm{ws}}") == "p_ws"
    assert symbol_form("e'_w") == "e_prime_w"
    assert symbol_form("T^*") == "t_*"


def test_words_split_identifiers_and_keep_them_whole() -> None:
    found = words("SaturationVapourPressureOverWater itu_r_p453_es_water P.453-14")
    assert {"saturation", "vapour", "pressure", "over", "water"} <= found
    assert "saturationvapourpressureoverwater" in found
    assert {"itu_r_p453_es_water", "itu", "p453", "es"} <= found
    assert {"p.453-14", "453", "14"} <= found
    assert words("IAPWSFormulation") >= {"iapws", "formulation"}
    assert words(r"\varphi khi") >= {"varphi", "phi", "khi", "chi"}
    assert words(" , ... ") == frozenset()
    assert words("trailing_") == {"trailing_", "trailing"}


# --- Searches on the bundled catalog -------------------------------------


def test_terms_are_wildcards_matched_against_words() -> None:
    assert refs(CATALOG.search("buck*", section="formulations")) == {
        "formulations.bechtold2015_magnus_water",
        "formulations.buck1981",
        "formulations.buck1981_magnus",
        "formulations.buck1981_ice",
        "formulations.buck1996",
        "formulations.buck1996_ice",
        "formulations.ecmwf_ifs_saturation_water",
        "formulations.ecmwf_ifs_saturation_mixed_phase",
        "formulations.ecmwf_ifs_relative_humidity",
        "formulations.ecmwf_ifs_condensate_after_adjustment",
        "formulations.ecmwf_ifs_saturation_adjustment_temperature",
        "formulations.ecmwf_ifs_saturation_mixed_phase_slope",
        "formulations.ecmwf_ifs_saturation_slope_water",
        "formulations.ecmwf_ifs_saturation_specific_humidity",
        "formulations.ecmwf_ifs_saturation_specific_humidity_slope",
    }
    assert refs(CATALOG.search("absolute", "humidity")) == {
        "kinds.AbsoluteHumidity",
        "trade_terms.absolute_humidity",
        "formulations.wmo_vapour_concentration_definition",
        "formulations.vaisala2013_absolute_humidity",
        "references.vaisala2013",
    }
    assert "kinds.Altitude" in CATALOG.search("Q190200").refs  # a Wikidata item
    assert "references.itu_r_p453_14" in (CATALOG.search("*453*", section="ref*")).refs
    # The provisional kinds, each pending a pull request to QUDT.
    assert refs(CATALOG.search("provisional", section="kinds")) == {
        "kinds.PsychrometricConstant",
        "kinds.TransferResistance",
    }
    assert "kinds.MixingLineSlope" in CATALOG.search("qudt", section="kinds").refs
    # A kind is found under the kind QUDT organizes it under, as under
    # those it specializes.
    assert "kinds.RefractivityGradient" in CATALOG.search(kind="InverseLength").refs
    assert "kinds.RefractiveIndex" in CATALOG.search(kind="DimensionlessRatio").refs


def test_every_section_is_searchable() -> None:
    for section in SECTIONS:
        assert CATALOG.search(section=section), section


def test_kind_with_and_without_specializations() -> None:
    kinds = refs(CATALOG.search(kind="VapourPressure", section="kinds"))
    assert {"kinds.VapourPressure", "kinds.SaturationVapourPressureOverWater"} <= kinds
    exact = CATALOG.search(kind="VapourPressure", specializations=False)
    assert "formulations.itu_r_p453_vapour_pressure" in exact.refs
    assert "formulations.buck1996" not in exact.refs
    assert "formulations.buck1996" in (CATALOG.search(kind="VapourPressure")).refs
    assert "formulations.buck1996" in (CATALOG.search(kind="SaturationVapour*")).refs


def test_a_cf_name_finds_temperatures_on_either_scale() -> None:
    # The Magnus forms take a Celsius temperature, IAPWS a thermodynamic
    # one: the CF name air_temperature reaches both.
    found = CATALOG.search(input="air_temperature").refs
    for key in ("tetens1930", "buck1981_magnus", "sonntag1990_magnus", "iapws_sr1_86"):
        assert f"formulations.{key}" in found, key
    kinds = refs(CATALOG.search("air_temperature", section="kinds"))
    assert kinds == {"kinds.CelsiusTemperature", "kinds.ThermodynamicTemperature"}


def test_a_cf_name_finds_a_kind_defined_by_nomogram() -> None:
    assert refs(CATALOG.search("virtual_temperature", section="kinds")) == {
        "kinds.VirtualTemperature"
    }
    found = CATALOG.search(output="virtual_temperature").refs
    assert "formulations.bechtold2015_virtual_temperature" in found
    found = CATALOG.search(input="air_density").refs
    assert found == ("formulations.bechtold2015_virtual_temperature_definition",)
    # Close rather than exact: mean sea level, which the geoid approximates.
    assert refs(CATALOG.search("height_above_mean_sea_level", section="kinds")) == {
        "kinds.Altitude"
    }


def test_variables_whatever_their_notation() -> None:
    # Within a family of standards, which new formulations seldom join: a
    # density appears in most families.
    expected = {
        "formulations.itu_r_p835_water_vapour_density",
        "formulations.itu_r_p835_water_vapour_density_upper",
        "formulations.iso2533_air_density",
        "formulations.iso2533_kinematic_viscosity",
    }
    for pattern in ("rho*", "ρ*", r"\rho*", "rhô*"):
        found = CATALOG.search(variable=pattern, family="atmosphere")
        assert refs(found) == expected, pattern
    assert refs(CATALOG.search(variable=r"\rho_{\mathrm{v}}")) == {
        "formulations.mass_concentration_ideal_gas",
        "formulations.wmo_vapour_concentration_definition",
        "formulations.vaisala2013_absolute_humidity",
    }
    assert (
        "formulations.itu_r_p453_vapour_pressure"
        in (CATALOG.search(input="relative humidity")).refs
    )
    assert (
        "formulations.itu_r_p453_es_water"
        in (CATALOG.search(output="saturation vapour pressure")).refs
    )
    # Coefficients and constants are variables too.
    assert (
        "formulations.mixing_ratio_from_vapour_pressure"
        in (CATALOG.search(variable="epsilon")).refs
    )
    assert "formulations.buck1996" in (CATALOG.search(variable="D")).refs


def test_symbols_in_a_given_notation() -> None:
    ashrae = CATALOG.search(symbol="φ", notation="ashrae", section="formulations")
    assert "formulations.vapour_pressure_from_relative_humidity" in ashrae.refs
    assert not CATALOG.search(symbol="phi", notation="wmo")
    # P.453 writes a, b, c, d for the coefficients of Buck.
    p453 = CATALOG.search(symbol="d", notation="itu_r_p453_es_*")
    assert refs(p453) == {
        "formulations.itu_r_p453_es_water",
        "formulations.itu_r_p453_es_ice",
    }
    assert "notations.wmo" in (CATALOG.search(notation="wmo")).refs


def test_every_symbol_finds_itself_as_its_notation_writes_it() -> None:
    # Each symbol is searched once, for all the formulations that write it.
    by_notation: dict[tuple[str, str], set[str]] = {}
    by_symbol: dict[str, set[str]] = {}
    for key, formulation in CATALOG.formulations.items():
        notations = [c.notation for c in formulation.citations if c.notation]
        notations += CATALOG.notations.values()
        identifiers = [
            formulation.output.identifier,
            *(v.identifier for v in formulation.inputs),
            *(c.identifier for c in formulation.coefficients),
            *(k.identifier for k in formulation.constants),
        ]
        for notation in notations:
            for identifier in identifiers:
                tex = notation.symbols.get(identifier)
                if tex is not None:
                    ref = f"formulations.{key}"
                    by_notation.setdefault((notation.key, tex), set()).add(ref)
                    by_symbol.setdefault(tex, set()).add(ref)
    for (notation_key, tex), expected in by_notation.items():
        found = refs(CATALOG.search(symbol=tex, notation=notation_key))
        assert not expected - found, (notation_key, tex, expected - found)
    for tex, expected in by_symbol.items():
        found = refs(CATALOG.search(variable=tex))
        assert not expected - found, (tex, expected - found)


def test_a_symbol_with_a_space_is_found_whole_or_by_its_parts() -> None:
    # Dickson writes the total molality \Sigma m_{\mathrm{B}}.
    expected = {
        "formulations.dickson2007_total_molality",
        "formulations.dickson2007_osmotic_coefficient",
        "formulations.vapour_pressure_from_osmotic_coefficient",
    }
    for pattern in (r"\Sigma m_{\mathrm{B}}", "Σ m_B", "Σm_B", "m_B"):
        assert refs(CATALOG.search(symbol=pattern)) == expected, pattern
    assert refs(CATALOG.search(variable=r"\Sigma m_{\mathrm{B}}")) == expected


def test_a_citation_notation_answers_to_its_reference_key() -> None:
    dickson = CATALOG.search(symbol="Σm_B", notation="dickson2007")
    assert "formulations.dickson2007_total_molality" in dickson.refs
    full = "dickson2007_total_molality:dickson2007"
    assert "formulations.dickson2007_total_molality" in (
        CATALOG.search(symbol="Σm_B", notation=full).refs
    )
    assert not CATALOG.search(symbol="Σm_B", notation="dickson2007_total_molality")
    assert not CATALOG.search(symbol="Σm_B", notation="wmo")


def test_units_and_scales_are_found_by_their_symbols() -> None:
    from nomogram.semantics import semantic_catalog

    for name, unit in semantic_catalog().units.items():
        if unit.symbol:
            assert f"units.{name}" in CATALOG.search(unit.symbol).refs, unit.symbol
    for key, scale in CATALOG.scales.items():
        if scale.symbol:
            assert f"scales.{key}" in CATALOG.search(scale.symbol).refs, scale.symbol
    assert refs(CATALOG.search("°C")) >= {"units.DEG_C"}
    assert "units.GM-PER-KiloGM" in CATALOG.search("g/kg").refs
    assert "units.PERCENT" in CATALOG.search("%").refs


def test_dois_and_urls_are_kept_whole() -> None:
    for key, reference in CATALOG.references.items():
        for address in (reference.doi, reference.url):
            if address:
                found = CATALOG.search(address).refs
                assert f"references.{key}" in found, address
    for key, check in CATALOG.cross_checks.items():
        if check.url:
            assert f"cross_checks.{key}" in CATALOG.search(check.url).refs, check.url
    doi = "10.1016/0304-4203(80)90024-9"
    assert "references.weiss_price1980" in CATALOG.search(doi).refs
    assert "references.weiss_price1980" in CATALOG.search(f"https://doi.org/{doi}").refs
    # A SICI-style DOI, in lower case as Crossref returns it.
    sici = "10.1175/1520-0450(1981)020<1527:nefcvp>2.0.co;2"
    assert "references.buck1981" in CATALOG.search(sici).refs
    # Its address, bare as a reader pastes it, or encoded as the graphs and
    # the guides write it.
    buck = CATALOG.references["buck1981"]
    assert buck.doi_address is not None
    assert "%3C1527" in buck.doi_address
    for address in (f"https://doi.org/{buck.doi}", buck.doi_address):
        assert "references.buck1981" in CATALOG.search(address).refs, address
    assert "references.robinson1954" in CATALOG.search("*archive.org*").refs


def test_an_address_with_wildcard_signs_finds_itself() -> None:
    url = "https://example.org/page?id[0]=x"
    document = f'[references.r]\nauthors = "A"\ntitle = "T"\nurl = "{url}"\nstatus = "verified"\n'
    assert load_catalog([document]).search(url).refs == ("references.r",)


def test_unit_finds_what_works_in_a_unit() -> None:
    hpa = refs(CATALOG.search(unit="hPa"))
    assert hpa == refs(CATALOG.search(unit="HectoPA"))
    assert hpa == refs(CATALOG.search(unit="hectopascal"))
    assert {"units.HectoPA", "formulations.buck1996"} <= hpa
    assert "formulations.buck1996" in CATALOG.search(unit="°C").refs  # an input
    assert "constants.R_v_iapws95" in CATALOG.search(unit="J/(kg·K)").refs
    # Knudsen and Cox salinities are in per mille; Practical Salinity is a number.
    per_mille = CATALOG.search(unit="‰").refs
    assert "scales.cox1967" in per_mille
    assert "scales.pss78" not in per_mille
    assert refs(CATALOG.search(unit="*Pa", section="units")) == {
        "units.HectoPA",
        "units.KiloPA",
        "units.PA",
        "units.PER-HectoPA",
        "units.PER-PA",
    }
    assert not CATALOG.search(unit="furlong")


def test_a_unit_is_matched_whole() -> None:
    # Split into words, K would match J-PER-KiloGM-K, the unit of R_v.
    kelvin = CATALOG.search(unit="K")
    assert "constants.R_v_iapws95" not in kelvin.refs
    for entry in kelvin:
        assert entry.ref == "units.K" or "units.K" in CATALOG.uses(entry).refs


def test_every_form_of_a_unit_finds_that_unit_alone() -> None:
    from nomogram.semantics import semantic_catalog

    # A form is taken literally before wildcards: UCUM's [ppm], pint's J/(kg*K).
    for name, unit in semantic_catalog().units.items():
        for form in (name, unit.symbol, unit.ucum, unit.label, unit.pint):
            if form:
                found = refs(CATALOG.search(unit=form, section="units"))
                assert found == {f"units.{name}"}, form


def test_a_unit_written_exactly_comes_before_case_and_wildcards() -> None:
    from nomogram.search import _units

    # SI symbols differ by case alone: mPa is not MPa.
    forms = {"MilliPA": frozenset({"mPa"}), "MegaPA": frozenset({"MPa"})}
    assert _units(forms, "mPa") == {"MilliPA"}
    assert _units(forms, "MPa") == {"MegaPA"}
    assert _units(forms, "mpa") == {"MilliPA", "MegaPA"}
    assert _units(forms, "*pa") == {"MilliPA", "MegaPA"}
    assert _units(forms, "kPa") == frozenset()


def test_constants_are_found_by_their_nature_and_conditions() -> None:
    for nature in ("exact", "conventional"):
        found = CATALOG.search(nature, section="constants")
        assert set(found.refs) == {
            f"constants.{k}"
            for k, c in CATALOG.constants.items()
            if c.nature is not None and c.nature.value == nature
        }
    document = """
[references.src]
authors = "A."
title = "T"
status = "verified"

[constants.c_pd]
identifier = "c_pd"
value = 1004.0
unit = "J-PER-KiloGM-K"
description = "Specific heat capacity of dry air"
reference = "src"
nature = "measured"
conditions = "at 300 K"
"""
    loaded = load_catalog([document])
    assert loaded.search("measured", "300").refs == ("constants.c_pd",)


def test_source_and_equation_in_the_same_citation() -> None:
    nine = CATALOG.search(source="itu_r_p453*", equation="9")
    assert "formulations.itu_r_p453_es_water" in nine.refs
    assert "formulations.itu_r_p453_vapour_pressure" not in nine.refs
    assert (
        "relations.itu_r_p453_total_pressure_form"
        in (CATALOG.search(source="itu_r_p453*", section="relations")).refs
    )
    assert "formulations.buck1996" in (CATALOG.search(source="buck*")).refs


def test_family_keyword_and_key() -> None:
    radio = CATALOG.search(family="radio", section="formulations")
    assert "formulations.itu_r_p453_refractivity" in radio.refs
    assert "kinds.RadioRefractivity" in (CATALOG.search(family="radio")).refs
    assert "families.radio" in (CATALOG.search(keyword="refractivity")).refs
    assert "formulations.buck1996" in (CATALOG.search(key="buck1996")).refs


def test_an_unknown_field_is_refused() -> None:
    with pytest.raises(TypeError, match="unknown search field"):
        CATALOG.search(colour="blue")
    assert set(FIELDS) >= {"kind", "variable", "symbol", "source"}


# --- Links ---------------------------------------------------------------


def test_uses_and_used_by() -> None:
    parts = refs(CATALOG.uses("formulations.itu_r_p453_es_water"))
    assert {
        "formulations.buck1996",
        "formulations.itu_r_p453_ef_water",
        "references.itu_r_p453_14",
    } <= parts
    citing = CATALOG.used_by("references.itu_r_p453_14")
    assert "relations.itu_r_p453_total_pressure_form" in citing.refs
    built_on_buck = CATALOG.used_by("formulations.buck1996") & CATALOG.search(
        source="itu_r_p453*"
    )
    assert refs(built_on_buck) == {"formulations.itu_r_p453_es_water"}
    entry = CATALOG.search(key="radio", section="families")[0]
    assert refs(CATALOG.uses(entry)) == {"families.atmosphere"}
    assert "families.radio" in (CATALOG.used_by("families.atmosphere")).refs
    assert (
        "cross_checks.itu_rpy_p453"
        in (CATALOG.used_by("formulations.itu_r_p453_refractivity")).refs
    )
    with pytest.raises(KeyError, match="no entry"):
        CATALOG.uses("formulations.nope")


def test_links_of_a_formulation_given_as_itself() -> None:
    formulation = CATALOG.formulations["itu_r_p453_es_water"]
    assert (
        CATALOG.uses(formulation).refs
        == CATALOG.uses("formulations.itu_r_p453_es_water").refs
    )
    buck = CATALOG.formulations["buck1996"]
    assert "formulations.itu_r_p453_es_water" in CATALOG.used_by(buck).refs
    with pytest.raises(TypeError, match="not Reference"):
        CATALOG.uses(CATALOG.references["itu_r_p453_14"])  # type: ignore[arg-type]
    with pytest.raises(KeyError, match="no entry"):
        CATALOG.used_by("nope")


def test_formulations_link_to_the_units_they_work_in() -> None:
    # Declared coefficient units only (added or stated): never the inference.
    for key, f in CATALOG.formulations.items():
        expected = {
            f.output.unit,
            *(v.unit for v in f.inputs),
            *(c.unit for c in f.coefficients if c.unit is not None),
            *(k.unit for k in f.constants),
        }
        linked = {
            e.key for e in CATALOG.uses(f"formulations.{key}") if e.section == "units"
        }
        assert linked == expected, key


def test_constants_and_scales_link_to_their_unit() -> None:
    for key, constant in CATALOG.constants.items():
        assert f"units.{constant.unit}" in CATALOG.uses(f"constants.{key}").refs
    assert "constants.R_v_iapws95" in CATALOG.used_by("units.J-PER-KiloGM-K").refs
    assert {"scales.ipts68", "scales.ipts48"} <= refs(CATALOG.used_by("units.DEG_C"))
    assert "scales.cox1967" in CATALOG.used_by("units.PERMILLE").refs
    assert "scales.pss78" in CATALOG.used_by("units.UNITLESS").refs
    assert not CATALOG.uses("scales.its90").search(section="units")


def test_kinds_of_the_catalog_link_to_the_units_they_add() -> None:
    scale = "kinds.SurfaceLayerScaleOfSpecificHumidity"
    assert {"units.GM-PER-KiloGM", "units.KiloGM-PER-KiloGM"} <= refs(
        CATALOG.uses(scale)
    )
    assert scale in CATALOG.search(unit="g/kg", section="kinds").refs
    # A kind that adds none links to no unit.
    assert not CATALOG.uses("kinds.ObukhovLength").search(section="units")


# --- Selections ----------------------------------------------------------


def test_selections_combine_and_chain() -> None:
    water = CATALOG.search(family="water-vapour", section="formulations")
    buck = CATALOG.search("buck*")
    assert set((water & buck).refs) <= set(water.refs)
    assert len(water | buck) == len(set(water.refs) | set(buck.refs))
    assert not set((water - buck).refs) & set(buck.refs)
    assert water.search("buck*").refs == (water & buck).refs
    with pytest.raises(TypeError):
        _ = water & 3
    with pytest.raises(TypeError):
        _ = water | 3
    with pytest.raises(TypeError):
        _ = water - 3
    # A union keeps the order of the catalog.
    order = list(CATALOG.search().refs)
    tail = CATALOG.search(section="formulations")[-3:]
    union = (tail | buck).refs
    assert list(union) == sorted(union, key=order.index)
    assert set(union) == set(tail.refs) | set(buck.refs)
    other = load_catalog([])
    with pytest.raises(ValueError, match="different catalogs"):
        _ = water & Selection((), other)


def test_selection_behaves_as_a_sequence() -> None:
    found = catalog("moist-air").search("buck*", section="formulations")
    assert isinstance(found[0], Entry)
    assert isinstance(found[1:3], Selection)
    assert len(found[1:3]) == 2
    assert [e.key for e in found] == [e.key for e in found.entries]
    assert "formulations.buck1996" in found  # type: ignore[comparison-overlap]
    assert found[0] in found
    assert 3 not in found  # type: ignore[comparison-overlap]
    # By its own words, or by those of a formulation it calls or derives from.
    assert all(
        "Buck" in f.label + (f.note or "") or f.key.startswith("ecmwf_ifs_")
        for f in found.formulations
    )
    assert repr(found).startswith(
        "Selection(13 entries: formulations.bechtold2015_magnus_water"
    )
    assert repr(found[:2]).endswith("formulations.ecmwf_ifs_saturation_water)")
    assert found[0].ref == "formulations.bechtold2015_magnus_water"


def test_selection_displays_as_a_table() -> None:
    formulas = CATALOG.search("buck1996")
    assert (
        "| Formulation | Equation |"
        in formulas.search(section="formulations").to_markdown()
    )
    mixed = CATALOG.search("buck1996")
    assert "| `references.buck1996` |" in mixed.to_markdown()
    assert mixed._repr_markdown_() == mixed.to_markdown()
    assert CATALOG.search("nothing-matches-this").to_markdown().count("\n") == 2


def test_entries_without_a_reference_are_indexed() -> None:
    document = """
[notations.plain]
label = "Plain"
symbols = { t = "\\\\theta" }

[formulations.f]
label = "Test formulation"
expression = "a * t"
fixed_units = true
output = { identifier = "e", kind = "VapourPressure", unit = "HectoPA", description = "out" }
inputs = [{ identifier = "t", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }]
coefficients = { a = 2.0 }
"""
    loaded = load_catalog([document])
    assert refs(loaded.search(symbol="theta", section="formulations")) == {
        "formulations.f"
    }
    assert "notations.plain" in (loaded.search("plain")).refs
    assert not loaded.uses("formulations.f").search(section="references")


def test_a_symbol_part_without_letters_adds_no_word() -> None:
    from nomogram.search import _symbol_words

    # "{}" has an empty normal form: only "m" and the whole count.
    assert _symbol_words("m {}") == frozenset({"m"})


def test_the_examples_of_the_search_docstring_give_what_they_show() -> None:
    import doctest

    from nomogram.catalog import Catalog

    runner = doctest.DocTestRunner()
    for test in doctest.DocTestFinder().find(
        Catalog.search, "Catalog.search", globs={"catalog": catalog}
    ):
        runner.run(test)
    assert runner.summarize(verbose=False).failed == 0


def test_formulations_written_without_a_source_are_uncited() -> None:
    found = set(CATALOG.search(provenance="uncited").refs)
    assert "formulations.height_above_surface" in found
    assert not found & set(CATALOG.search(provenance="cited").refs)
    assert not found & set(CATALOG.search(provenance="derived").refs)


def test_the_note_of_a_constant_is_searched() -> None:
    noted = load_catalog(
        [
            """
[references.src]
authors = "A."
title = "T"
status = "verified"

[constants.k]
identifier = "k"
value = 1.0
unit = "UNITLESS"
description = "a constant"
reference = "src"
nature = "conventional"
note = "Rounded from the Smithsonian tables."
"""
        ]
    )
    assert "constants.k" in noted.search("smithsonian", section="constants").refs


@pytest.mark.parametrize(
    ("typed", "plain"),
    [("Bolton (1980)", "Bolton 1980"), ("Penman\u2013Monteith", "Penman-Monteith")],
)
def test_the_punctuation_around_a_word_is_left_out(typed: str, plain: str) -> None:
    found = [entry.key for entry in catalog().search(typed)]
    assert found
    assert found == [entry.key for entry in catalog().search(plain)]
