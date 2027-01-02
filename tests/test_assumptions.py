# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the assumptions of formulations, stated or noted."""

import math
import re
from pathlib import Path

import numpy as np
import pytest

from nomogram.catalog import CatalogError, catalog, load_catalog, stats
from nomogram.inversion import invert
from nomogram.model import (
    AssumptionCategory,
    AssumptionSource,
    AssumptionStatus,
    Formulation,
)
from nomogram.units import Q_

CATALOG = catalog()

SOURCE = """
[references.src]
authors = "A."
title = "T"
status = "verified"

[references.other]
authors = "B."
title = "U"
status = "verified"
"""


#: Names for a test: "all" implies "layer", which implies "gas".
NAMED = """
[assumptions.all]
label = "All of them"
category = "framework"
definition = "The two others."
sources = [{ reference = "src", section = "p. 1" }]
implies = ["layer"]

[assumptions.layer]
label = "A thin layer"
category = "approximation"
definition = "The layer is thin."
sources = [{ reference = "src" }]
implies = ["gas"]
criterion = "Below 10 m (A., p. 2)."

[assumptions.gas]
label = "Ideal gas"
category = "idealization"
definition = "p V = n R T."
sources = [{ reference = "other" }]
keywords = ["perfect gas"]
"""


def entry(assumptions: str = "", cited: str = "") -> str:
    """A formulation with assumptions, written for a test."""
    return f"""
[formulations.d]
label = "d"
expression = "p - e"
fixed_units = false
output = {{ identifier = "p_d", kind = "Pressure", unit = "PA", description = "p_d" }}
inputs = [
  {{ identifier = "p", kind = "Pressure", unit = "PA", description = "p" }},
  {{ identifier = "e", kind = "VapourPressure", unit = "PA", description = "e" }},
]
{assumptions}
[[formulations.d.citations]]
reference = "src"
{cited}
"""


def load(document: str) -> Formulation:
    return load_catalog([SOURCE + NAMED + document]).formulations["d"]


# --- The model -------------------------------------------------------------------


def test_stated_assumptions_come_first_then_the_noted_ones() -> None:
    f = load(
        entry(
            "assumptions = [\n"
            '  { text = "Ideal gases.", status = "stated-by-other", reference = "other" },\n'
            '  { text = "Dry air of fixed composition.", status = "suspected" },\n'
            "]",
            'assumptions = ["Partial pressures add up."]',
        )
    )
    found = [(a.text, a.status, a.reference) for a in f.assumptions]
    assert found == [
        ("Partial pressures add up.", AssumptionStatus.STATED, "src"),
        ("Ideal gases.", AssumptionStatus.STATED_BY_OTHER, "other"),
        ("Dry air of fixed composition.", AssumptionStatus.SUSPECTED, None),
    ]
    markdown = f.render().markdown
    assert "- Partial pressures add up. (stated by src)" in markdown
    assert "(stated by other, not by the sources of the formula)" in markdown
    assert "(suspected by nomogram, to be checked)" in markdown
    found_by_search = load_catalog(
        [
            SOURCE
            + entry('assumptions = [{ text = "Ideal gases.", status = "deduced" }]')
        ]
    ).search(assumption="ideal gas*")
    assert [x.key for x in found_by_search.formulations] == ["d"]


@pytest.mark.parametrize(
    ("assumptions", "cited", "message"),
    [
        (
            'assumptions = [{ text = "A.", status = "stated" }]',
            "",
            "goes in its citation",
        ),
        ('assumptions = [{ text = "A.", status = "guessed" }]', "", "expected one of"),
        (
            'assumptions = [{ text = "A.", status = "stated-by-other" }]',
            "",
            "only for, an assumption stated by another source",
        ),
        (
            'assumptions = [{ text = "A.", status = "deduced", reference = "other" }]',
            "",
            "only for, an assumption stated by another source",
        ),
        ('assumptions = [{ text = " ", status = "deduced" }]', "", "non-empty strings"),
        ('assumptions = { text = "A.", status = "deduced" }', "", "expected a list"),
        ("", "assumptions = [3]", "non-empty strings"),
        ("", 'assumptions = "A."', "expected a list"),
        ("", 'assumptions = [{ names = ["gas"] }]', "missing keys: text"),
        ("", 'assumptions = [{ text = "A.", names = ["none"] }]', "unknown assumption"),
        ("", 'assumptions = [{ text = "A.", names = ["gas", "gas"] }]', "named twice"),
        (
            "",
            'assumptions = [{ text = "A.", names = ["all", "gas"] }]',
            "all already implies gas; name all alone",
        ),
        ('assumptions = [{ status = "deduced" }]', "", "missing text"),
        (
            'assumptions = [{ names = ["gas"], status = "suspected" }]',
            "",
            "missing text",
        ),
        (
            (
                'assumptions = [{ names = ["gas"], status = "stated-by-other", '
                'reference = "other" }]'
            ),
            "",
            "missing text",
        ),
    ],
)
def test_malformed_assumptions_are_refused(
    assumptions: str, cited: str, message: str
) -> None:
    with pytest.raises(CatalogError, match=message):
        load(entry(assumptions, cited))


# --- Named assumptions -------------------------------------------------------------


def test_a_named_assumption_is_read_with_what_it_implies() -> None:
    loaded = load_catalog([SOURCE + NAMED])
    assert list(loaded.assumptions) == ["all", "layer", "gas"]
    everything = loaded.assumptions["all"]
    assert everything.category is AssumptionCategory.FRAMEWORK
    assert everything.sources == (AssumptionSource("src", "p. 1"),)
    assert [n.key for n in everything.implies] == ["layer"]
    assert [n.key for n in everything.implied] == ["layer", "gas"]
    assert loaded.assumptions["layer"].criterion == "Below 10 m (A., p. 2)."
    assert loaded.assumptions["gas"].implied == ()


def edited(old: str, new: str) -> str:
    assert old in NAMED
    return NAMED.replace(old, new, 1)


@pytest.mark.parametrize(
    ("named", "message"),
    [
        (edited('category = "framework"', 'category = "law"'), "'law' is not one of"),
        (edited('label = "Ideal gas"', 'label = " "'), "label: expected"),
        (edited('"p V = n R T."', '""'), "definition: expected"),
        (edited('[{ reference = "other" }]', "[]"), "at least one source"),
        (edited('sources = [{ reference = "other" }]\n', ""), "missing keys: sources"),
        (edited('reference = "other"', 'reference = "none"'), "unknown reference"),
        (edited('section = "p. 1"', 'section = ""'), "section: expected"),
        (edited('["layer"]', '["layer", "layer"]'), "named twice"),
        (edited('["layer"]', '["none"]'), "unknown assumption 'none'"),
        (edited('["layer"]', '["layer", "gas"]'), "layer already implies gas"),
        (edited('reference = "other"', "reference = []"), "unknown reference"),
        (edited('["perfect gas"]', "[]\nmatches = 3"), "matches: expected a list"),
        (
            edited(
                '["perfect gas"]',
                '[]\nmatches = [{ target = [1], relation = "exact", '
                "verified = 2026-12-31 }]",
            ),
            "target: expected",
        ),
        ("[[assumptions]]\nx = 1\n", "assumptions: expected tables"),
        (edited('["layer"]', '["all"]'), "form a cycle"),
        (edited('["gas"]', '["all"]'), "form a cycle"),
        (
            edited('criterion = "Below 10 m (A., p. 2)."', "criterion = 10"),
            "criterion: expected",
        ),
        (edited('["perfect gas"]', "[1]"), "keywords: expected"),
        (edited('category = "framework"', 'category = "framework"\nx = 1'), "unknown"),
    ],
)
def test_malformed_named_assumptions_are_refused(named: str, message: str) -> None:
    with pytest.raises(CatalogError, match=message):
        load_catalog([SOURCE + named])


def test_a_name_leads_to_the_formulations_and_to_those_that_imply_it() -> None:
    cited = 'assumptions = [{ text = "Thin (p. 3).", names = ["layer"] }, "Calm."]'
    loaded = load_catalog([SOURCE + NAMED + entry(cited=cited)])
    for words in ("layer", "thin layer", "gas", "perfect gas", "ideal*", "calm"):
        assert loaded.search(assumption=words).formulations, words
    assert not loaded.search(assumption="all").formulations
    # The links are those written, not those implied.
    assert "assumptions.layer" in loaded.uses("formulations.d").refs
    assert "assumptions.gas" not in loaded.uses("formulations.d").refs
    assert loaded.used_by("assumptions.layer").refs == (
        "formulations.d",
        "assumptions.all",
    )
    assert loaded.used_by("references.other").refs == ("assumptions.gas",)
    assert loaded.search("thin", section="assumptions").refs == ("assumptions.layer",)


def test_the_legend_gives_the_names_then_the_text() -> None:
    noted = 'assumptions = [{ names = ["gas"], status = "deduced" }]'
    cited = 'assumptions = [{ text = "Thin (p. 3).", names = ["layer"] }]'
    f = load(entry(noted, cited))
    assert f.assumptions[1].text is None
    markdown = f.render().markdown
    assert "- A thin layer: Thin (p. 3). (stated by src)" in markdown
    assert "- Ideal gas (deduced by nomogram)" in markdown


def test_a_personal_catalog_uses_the_names_and_defines_its_own(
    tmp_path: Path,
) -> None:
    mine = (
        """
[catalog]
name = "mylab"
format = 2
requires = ["moist-air"]
"""
        + SOURCE.replace("[references.src]", '[references."mylab:src"]').replace(
            "[references.other]", '[references."mylab:other"]'
        )
        + """
[assumptions."mylab:calm"]
label = "Calm air"
category = "regime"
definition = "No wind."
sources = [{ reference = "mylab:src" }]
"""
        + entry(
            cited="assumptions = ["
            '{ text = "Calm.", names = ["mylab:calm", "ideal_gas"] }]'
        )
        .replace("formulations.d", 'formulations."mylab:d"')
        .replace('"src"', '"mylab:src"')
        .replace('expression = "p - e"', 'expression = "p - 2 * e"')
    )
    path = tmp_path / "mylab.toml"
    path.write_text(mine, encoding="utf-8")
    loaded = catalog("moist-air", extra=[path])
    (stated,) = loaded.formulations["mylab:d"].assumptions
    assert [n.label for n in stated.names] == ["Calm air", "Ideal gas"]
    assert loaded.search(assumption="calm").formulations


# --- The catalog -------------------------------------------------------------------


def test_the_ifs_states_constant_specific_heats_of_water_and_ice() -> None:
    for key, phase in (
        ("ecmwf_ifs_latent_heat_vaporization", "liquid water"),
        ("ecmwf_ifs_latent_heat_sublimation", "ice"),
    ):
        stated, deduced, ideal = CATALOG.formulations[key].assumptions
        assert ideal.names == (CATALOG.assumptions["ideal_gas"],)
        assert stated.status is AssumptionStatus.STATED
        assert stated.reference == "ecmwf_ifs_cy49r1"
        assert f"specific heat of {phase} is taken as constant" in (stated.text or "")
        assert deduced.status is AssumptionStatus.DEDUCED
        assert "c_pv = 4 R_v" in (deduced.text or "")


def test_murray_is_tetens_in_kelvins_with_0_degc_at_273_16_k() -> None:
    # A = 7.5 ln 10 and B = 273.16 - 237.3: Tetens with t = T - 273.16 K.
    murray = CATALOG.formulations["murray1967"]
    tetens = CATALOG.formulations["tetens1930"]
    values = {c.identifier: c.value for c in murray.coefficients}
    assert values["A"] == pytest.approx(7.5 * math.log(10), abs=1e-6)
    assert values["B"] == pytest.approx(273.16 - 237.3)
    temperatures = np.array([253.16, 273.16, 293.16, 313.16])
    ratio = (
        murray.evaluate(T=Q_(temperatures, "K"), scale="ignore").magnitude
        / tetens.evaluate(t=Q_(temperatures - 273.16, "degC"), scale="ignore").magnitude
    )
    assert ratio == pytest.approx(np.full(4, 6.1078 / 6.11))
    # Its C is the value of Goff and Gratch at 273.16 K, their 0 degC.
    goff_gratch = CATALOG.formulations["goff_gratch1946"]
    at_t0 = goff_gratch.evaluate(T=Q_(273.16, "K"), scale="ignore").to("hPa")
    assert at_t0.magnitude == pytest.approx(values["C"], abs=5e-5)
    (assumption,) = murray.assumptions
    assert assumption.status is AssumptionStatus.DEDUCED
    assert "273.16 K" in (assumption.text or "")
    assert "triple point" not in values_note(murray, "T_0")


def values_note(formulation: Formulation, identifier: str) -> str:
    (coefficient,) = (c for c in formulation.coefficients if c.identifier == identifier)
    return coefficient.note or ""


def test_leaving_out_the_enhancement_factor_lowers_e_as_stated() -> None:
    # 1/f - 1 with the enhancement factor of WMO-No. 8 (4.B.5), which holds
    # around 1000 hPa only.
    f = CATALOG.formulations["wmo_enhancement_factor"]
    low, high = (
        1 / float(f.evaluate(p=Q_(p, "hPa")).magnitude) - 1 for p in (1000.0, 1100.0)
    )
    assert (round(low * 100, 2), round(high * 100, 2)) == (-0.47, -0.5)
    found = {
        f.key for f in CATALOG.search(assumption="enhancement factor").formulations
    }
    assert found >= {
        "mass_concentration_ideal_gas",
        "vapour_pressure_from_relative_humidity",
        "metpy171_saturation_mixing_ratio",
        "ecmwf_ifs_relative_humidity",
        "relative_humidity_ice_from_relative_humidity",
    }
    assert "0.47 % at 1000 hPa and 0.50 % at 1100 hPa" in (
        CATALOG.formulations["mass_concentration_ideal_gas"].assumptions[1].text or ""
    )


def test_a_composition_holds_under_the_assumptions_of_its_parts() -> None:
    # L_f = L_s - L_v from two IFS latent heats, each with constant specific
    # heats: the difference assumes them too.
    fusion = CATALOG.formulations["ecmwf_ifs_latent_heat_fusion"]
    assert not fusion.citations
    texts = [a.text or "" for a in fusion.assumptions]
    assert len(texts) == len(set(texts)) == 4
    assert any("specific heat of ice" in t for t in texts)
    found = CATALOG.search(assumption="specific heat of ice").refs
    assert "formulations.ecmwf_ifs_latent_heat_fusion" in found


def test_the_source_of_an_assumption_is_linked_and_searched() -> None:
    # 4.A.11 of WMO-No. 8, stated by another source than the one cited.
    key = "formulations.mass_concentration_ideal_gas"
    f = CATALOG.formulations["mass_concentration_ideal_gas"]
    assert "wmo2024" not in f.references
    assert "references.wmo2024" in CATALOG.uses(key).refs
    assert key in CATALOG.used_by("references.wmo2024").refs
    assert key in CATALOG.search(source="wmo2024").refs


def declared(formulation: Formulation) -> set[str]:
    """The names a formulation declares itself, not those of its parts."""
    own = [a for c in formulation.citations for a in c.assumptions]
    return {n.key for a in (*own, *formulation.noted_assumptions) for n in a.names}


def test_a_name_enters_with_three_formulations_and_a_label_of_its_own() -> None:
    names = [n for f in CATALOG.formulations.values() for n in declared(f)]
    rare = {key for key in CATALOG.assumptions if names.count(key) < 3}
    assert rare == set()
    labels = [a.label.lower() for a in CATALOG.assumptions.values()]
    assert len(set(labels)) == len(labels)


def test_ideal_gas_finds_every_wording_and_nothing_else() -> None:
    found = {f.key for f in CATALOG.search(assumption="ideal_gas").formulations}
    written = {
        f.key
        for f in CATALOG.formulations.values()
        if any(
            w in (a.text or "").lower()
            for a in f.assumptions
            for w in ("ideal gas", "perfect gas")
        )
    }
    assert found == written
    assert {"iso2533_air_density", "bechtold2015_virtual_temperature"} <= found
    assert not found & {"bechtold2015_virtual_temperature_definition", "tetens1930"}


def test_a_name_belongs_to_the_lowest_family_its_formulations_load() -> None:
    owner = {
        f"{section}.{key}": name
        for name, family in CATALOG.families.items()
        for section, keys in family.contents.items()
        for key in keys
    }

    def loaded(name: str) -> set[str]:
        return {name}.union(*(loaded(r) for r in CATALOG.families[name].requires))

    for key in CATALOG.assumptions:
        users = [
            r
            for r in CATALOG.used_by(f"assumptions.{key}").refs
            if r.startswith(("assumptions.", "formulations."))
        ]
        common = set.intersection(*(loaded(owner[r]) for r in users))
        home = owner[f"assumptions.{key}"]
        # Two families may be common to all and neither load the other.
        lower = {name for name in common if loaded(name) > loaded(home)}
        assert home in common, (key, home, common)
        # A regional fit belongs to no field: any family may need its name.
        assert not lower or key == "regional_fit", (key, home, lower)


def test_an_isothermal_layer_is_found_among_constant_lapse_rates() -> None:
    found = {
        f.key for f in CATALOG.search(assumption="constant_lapse_rate").formulations
    }
    assert {
        "ussa1976_pressure_layer_gradient",
        "ussa1976_pressure_layer_isothermal",
    } <= found


@pytest.mark.parametrize(
    ("key", "solve_for"),
    [
        ("murray1967", "T"),
        ("ecmwf_ifs_latent_heat_vaporization", "T"),
        ("fairall1978_mixing_ratio", "e"),
    ],
)
def test_an_inverse_keeps_the_assumptions_of_its_formulation(
    key: str, solve_for: str
) -> None:
    formulation = CATALOG.formulations[key]
    assert formulation.noted_assumptions
    inverse = invert(
        formulation,
        solve_for,
        output=formulation.inputs[0],
        input=formulation.output,
    )
    assert isinstance(inverse, Formulation)
    assert inverse.assumptions == formulation.assumptions


def test_the_indicators_count_what_is_declared() -> None:
    count = sum(bool(f.assumptions) for f in CATALOG.formulations.values())
    line = "formulations with an assumption declared (the others: not declared)"
    assert f"{line}: {count} of {len(CATALOG.formulations)}" in stats()


def test_the_glossary_names_assumptions_of_the_catalog() -> None:
    text = Path(__file__).parents[1].joinpath("docs/rosetta.md").read_text("utf-8")
    table = text.split("## Physical assumptions")[1].split("\n## ")[0]
    keys = re.findall(r"^\| [^|`]+\(`(\w+)`\) \|", table, re.MULTILINE)
    assert "ideal_gas" in keys
    assert set(keys) <= set(CATALOG.assumptions)


def test_the_schmidt_appleman_criterion_is_told_from_the_thresholds_over_ice() -> None:
    found = {
        f.key
        for f in CATALOG.search(assumption="water_saturation_criterion").formulations
    }
    assert {
        "appleman1953_available_moisture",
        "schumann1996_threshold_temperature_liquid",
        "schumann2012_critical_relative_humidity",
        "gierens2021_maximum_threshold_temperature_cubic",
    } <= found
    assert not {key for key in found if "ice" in key}


def test_the_standard_atmosphere_states_dry_ideal_gas_in_equilibrium() -> None:
    for key in ("ussa1976_pressure_layer_gradient", "itu_r_p835_pressure"):
        names = {n.key for a in CATALOG.formulations[key].assumptions for n in a.names}
        assert {"dry_air", "ideal_gas", "hydrostatic", "constant_lapse_rate"} <= names


def test_the_expanded_forms_carry_the_assumptions_of_the_exact_ones() -> None:
    for exact, expanded in (
        ("ecmwf_mean_sea_level_pressure_exact", "fullpos_mean_sea_level_pressure"),
        ("ecmwf_temperature_below_ground_exact", "ecmwf_temperature_below_ground"),
        ("ecmwf_geopotential_below_ground_exact", "ecmwf_geopotential_below_ground"),
    ):
        names = [
            {n.key for a in CATALOG.formulations[key].assumptions for n in a.names}
            for key in (exact, expanded)
        ]
        assert names[0] <= names[1]


def test_similarity_brings_its_three_conditions_only_where_a_source_states_them() -> (
    None
):
    similar = {f.key for f in CATALOG.search(assumption="monin_obukhov").formulations}
    assert {
        "businger1971_keyps",
        "ecmwf_ifs_gradient_function_momentum_unstable",
        "fairall1978_gradient_function_momentum_stable",
    } <= similar
    for name in ("steady_state", "horizontally_homogeneous", "constant_flux_layer"):
        found = {f.key for f in CATALOG.search(assumption=name).formulations}
        assert similar < found
    # Neither source states the three conditions of the similarity.
    assert not {key for key in similar if key.startswith(("grachev", "cheng"))}


def test_paulus_alone_has_a_constant_roughness_length() -> None:
    found = {
        f.key
        for f in CATALOG.search(assumption="constant_roughness_length").formulations
    }
    assert found
    assert all(key.startswith("paulus1989_") for key in found)


def test_a_black_body_is_told_from_an_emissivity_taken_as_1() -> None:
    black = {f.key for f in CATALOG.search(assumption="blackbody").formulations}
    taken = {f.key for f in CATALOG.search(assumption="unit_emissivity").formulations}
    assert "stefan_boltzmann_exitance" in black
    assert "net_downward_longwave_flux_of_black_surface" in taken
    assert not black & taken


def test_values_near_the_ground_stand_for_the_column_in_longwave_formulas() -> None:
    found = {
        f.key
        for f in CATALOG.search(assumption="surface_values_for_column").formulations
    }
    assert {"brunt1932_clear_sky", "anderson1954_brunt"} <= found
    assert "ecmwf_ifs_moisture_flux" not in found


def test_a_clear_sky_is_named_only_where_the_kind_does_not_say_it() -> None:
    for formulation in CATALOG.search(assumption="clear_sky").formulations:
        assert not (formulation.output.kind or "").startswith("ClearSky")


def test_a_lambertian_surface_is_found_from_satellites_to_solar_panels() -> None:
    found = {
        f.key for f in CATALOG.search(assumption="lambertian_reflection").formulations
    }
    assert {
        "nicodemus1977_lambertian_brdf",
        "ground_reflected_flux_on_tilted_surface",
        "cristobal2018_sensor_radiance",
    } <= found


def test_the_level_of_the_reflectances_of_an_index_is_stated() -> None:
    # What an index takes as input is no assumption: its citation notes it.
    def noted(text: str) -> set[str]:
        return {
            key
            for key, f in CATALOG.formulations.items()
            if any(text in (c.note or "") for c in f.citations)
        }

    surface = noted("The reflectances are those of the surface")
    above = noted("The reflectances are those at the top of the atmosphere")
    assert {"huete2002_evi", "jiang2008_evi2"} <= surface
    assert {"mcfeeters1996_ndwi", "xu2006_mndwi"} <= above
    assert not surface & above
    assert not CATALOG.search(assumption="reflectances are those").formulations


def test_a_reflectivity_factor_from_the_rain_rate_supposes_one_drop_spectrum() -> None:
    found = {
        f.key
        for f in CATALOG.search(
            assumption="one_drop_spectrum_per_rain_rate"
        ).formulations
    }
    assert {"fmh11_marshall_palmer_z_r", "srivastava_kapoor1961_steady_z_r"} <= found
    assert not {"fmh11_snow_z_r", "douglas1963_wet_hail_z_r"} & found


def test_the_radar_and_the_clear_sky_share_rayleigh_scattering() -> None:
    found = {
        f.key for f in CATALOG.search(assumption="rayleigh_scattering").formulations
    }
    assert {"fmh11_radar_equation", "bodhaine1999_rayleigh_optical_depth"} <= found


def test_the_number_of_drops_of_a_class_supposes_a_narrow_class() -> None:
    narrow = {f.key for f in CATALOG.search(assumption="class is narrow").formulations}
    assert narrow == {
        key for key in CATALOG.formulations if key.endswith("_number_in_class")
    }


def test_the_gamma_distribution_links_rain_and_optical_links() -> None:
    found = {
        f.key for f in CATALOG.search(assumption="gamma_size_distribution").formulations
    }
    assert {
        "steiner2004_median_volume_diameter",
        "itu_r_p1814_attenuation_by_rain_mu_0",
    } <= found


def test_the_laws_of_visibility_suppose_a_uniform_extinction() -> None:
    found = {
        f.key
        for f in CATALOG.search(assumption="homogeneous_extinction_path").formulations
    }
    assert {
        "wmo2024_meteorological_optical_range",
        "koschmieder1924_apparent_contrast",
        "allard1876_illuminance",
    } <= found


def test_no_formula_of_the_humidity_assumes_dry_air() -> None:
    found = CATALOG.search(assumption="dry_air").formulations
    assert found
    for f in found:
        kinds = {f.output.kind, *(v.kind for v in f.inputs)}
        assert not {k for k in kinds if "Humidity" in k or "Vapour" in k}, f.key


def test_what_two_layers_do_not_share() -> None:
    def names(key: str) -> set[str]:
        return {
            n.key
            for a in CATALOG.formulations[key].assumptions
            for m in a.names
            for n in (m, *m.implied)
        }

    isothermal = names("ussa1976_pressure_layer_isothermal")
    assert isothermal ^ names("ussa1976_pressure_layer_gradient") == {
        "isothermal_layer"
    }


def test_a_regional_fit_names_its_place() -> None:
    """The name alone would not tell where the data come from."""
    found = CATALOG.search(assumption="regional_fit").formulations
    texts = {
        f.key: [
            a.text or ""
            for a in f.assumptions
            if "regional_fit" in {name.key for name in a.names}
        ]
        for f in found
    }
    assert len(found) >= 50
    generic = {"The", "Lake", "I"}
    for key, own in texts.items():
        assert own, key
        for text in own:
            # A proper noun, or the elevation or latitudes of the site.
            nouns = set(re.findall(r"(?<!^)\b[A-Z][a-z]+", text)) - generic
            assert nouns or re.search(r"site, \d+ m|latitudes|polar", text), key


def test_the_place_of_a_formula_is_searched_by_its_name() -> None:
    for place, expected in (
        ("Hamburg", "kasten_czeplak1980_cloudy_sky"),
        ("Oklahoma", "anderson1954_brunt"),
        ("Benin", "moumouni2021_gamma_number_in_class"),
        ("Barrow", "maykut_church1973_cloudy_sky"),
    ):
        found = CATALOG.search(assumption=place).formulations
        assert expected in {f.key for f in found}, place


@pytest.mark.parametrize(
    ("name", "expected", "left_out"),
    [
        (
            "steady_state",
            {
                "monin_obukhov": "businger1971_keyps",
                "ekman_layer": "stewart2008_ekman_surface_speed",
                "steady_uniform_flow": "manning_discharge",
                "fetch_limited_sea": "jonswap_spectrum",
                "a groundwater": "thiem1906_confined_transmissivity",
                "an ocean": "munk_deep_thermocline_temperature",
                "an ice": "stefan_ice_thickness",
                "a hillslope": "topmodel_mean_deficit",
            },
            {"theis1935_drawdown", "horton_infiltration_capacity"},
        ),
        (
            "neutral_stratification",
            {
                "the sea bottom": "log_layer_bottom_drag_coefficient",
                "a field": "fao56_wind_speed_at_2m",
                "the sea surface": "coare36_neutral_drag_coefficient",
            },
            {"ecmwf_ifs_wind_speed_10m"},
        ),
        (
            "kinematic_wave",
            {
                "a plane": "beven2020_time_to_equilibrium",
                "a sheet flow": "nrcs2010_sheet_flow_travel_time",
            },
            {"manning_discharge"},
        ),
        (
            "independent_events",
            {
                "floods": "england2018_exceedance_probability_over_years",
                "rains": "chow1953_return_period_annual_from_partial",
            },
            {"chow1953_gumbel_intensity"},
        ),
    ],
)
def test_a_condition_shared_across_fields_finds_each_of_them(
    name: str, expected: dict[str, str], left_out: set[str]
) -> None:
    found = {f.key for f in CATALOG.search(assumption=name).formulations}
    assert set(expected.values()) <= found
    assert left_out <= set(CATALOG.formulations)
    assert not left_out & found
