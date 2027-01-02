# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for catalog families: selection, dependencies, personal catalogs."""

from pathlib import Path

import pytest

from nomogram._coefficients import held
from nomogram.catalog import (
    FORMAT,
    CatalogError,
    Family,
    catalog,
    describe,
    load_catalog,
    main,
)
from nomogram.display import render
from nomogram.inversion import invert
from nomogram.model import Formulation, _qualify, _unqualified
from nomogram.units import Q_

FOLDER = Path(__file__).parents[1] / "src" / "nomogram" / "data" / "catalog"


def test_bundled_families_are_layered() -> None:
    families = catalog().families
    assert set(families) == {
        "core",
        "water-vapour",
        "moist-air",
        "humidity",
        "atmosphere",
        "radio",
        "sea-water",
        "boundary-layer",
        "evaporation-duct",
        "contrail",
        "radiation",
        "geodesy",
        "sun-moon-geometry",
        "surface-radiation",
        "atmospheric-optics",
        "moonlight",
        "sky-radiation",
        "multispectral",
        "land-surface-temperature",
        "clouds",
        "rain",
        "visibility",
        "precipitation-frequency",
        "soil-water",
        "runoff",
        "evapotranspiration",
        "snow",
        "open-channel-flow",
        "groundwater",
        "crop-water",
        "sediment",
        "hydrology",
        "ocean-waves",
        "sea-surface-temperature",
        "tides",
        "sea-water-state",
        "wind-sea",
        "hydrography",
        "ocean-dynamics",
        "ocean-models",
        "ocean-profiles",
        "ocean-acoustics",
        "ocean-optics",
        "ocean-numerics",
        "sea-ice",
        "surface-resistance",
        "soil-heat",
        "convection",
    }
    assert families["core"].requires == ()
    assert families["water-vapour"].requires == ("core",)
    assert families["moist-air"].requires == ("water-vapour",)
    assert families["atmosphere"].requires == ("moist-air",)
    assert families["radio"].requires == ("atmosphere",)
    assert families["boundary-layer"].requires == (
        "atmosphere",
        "sea-water",
        "ocean-waves",
    )
    assert families["ocean-waves"].requires == ()
    assert families["sea-water-state"].requires == ("sea-water", "atmosphere")
    assert families["wind-sea"].requires == ("ocean-waves", "boundary-layer")
    assert families["sea-surface-temperature"].requires == (
        "boundary-layer",
        "surface-radiation",
    )
    assert families["tides"].requires == ("sun-moon-geometry",)
    assert families["hydrography"].requires == ()
    assert families["ocean-dynamics"].requires == (
        "sea-water-state",
        "ocean-waves",
        "boundary-layer",
        "geodesy",
    )
    assert families["ocean-models"].requires == ("ocean-dynamics", "sediment")
    assert families["ocean-numerics"].requires == ("ocean-models",)
    assert families["sea-ice"].requires == (
        "ocean-numerics",
        "surface-radiation",
        "snow",
    )
    assert families["soil-heat"].requires == ("surface-resistance",)
    assert families["convection"].requires == ("boundary-layer",)
    assert families["ocean-optics"].requires == ("ocean-models",)
    assert families["ocean-acoustics"].requires == ("ocean-profiles",)
    assert families["ocean-profiles"].requires == (
        "ocean-models",
        "sea-surface-temperature",
    )
    assert families["evaporation-duct"].requires == ("boundary-layer", "radio")
    assert families["contrail"].requires == ("moist-air",)
    assert families["radiation"].requires == ("core",)
    assert families["geodesy"].requires == ("atmosphere",)
    assert families["sun-moon-geometry"].requires == ("geodesy",)
    assert families["surface-radiation"].requires == (
        "radiation",
        "sun-moon-geometry",
    )
    assert families["atmospheric-optics"].requires == (
        "sun-moon-geometry",
        "radiation",
    )
    assert families["moonlight"].requires == (
        "sun-moon-geometry",
        "atmospheric-optics",
    )
    assert families["sky-radiation"].requires == (
        "boundary-layer",
        "surface-radiation",
    )
    assert families["multispectral"].requires == ("radiation", "sun-moon-geometry")
    assert families["land-surface-temperature"].requires == (
        "multispectral",
        "sky-radiation",
    )
    assert families["clouds"].requires == ("atmospheric-optics",)
    assert families["rain"].requires == ("clouds",)
    assert families["visibility"].requires == ("boundary-layer", "rain")
    assert families["precipitation-frequency"].requires == ("rain",)
    assert families["runoff"].requires == ("precipitation-frequency", "soil-water")
    assert families["evapotranspiration"].requires == ("surface-radiation",)
    assert families["snow"].requires == ("rain", "evapotranspiration")
    assert families["open-channel-flow"].requires == ("runoff",)
    assert families["groundwater"].requires == ("runoff",)
    assert families["crop-water"].requires == ("soil-water", "evapotranspiration")
    assert families["sediment"].requires == ("open-channel-flow",)
    assert families["hydrology"].is_aggregate
    humidity = families["humidity"]
    assert isinstance(humidity, Family)
    assert humidity.is_aggregate
    assert set(humidity.requires) == {"water-vapour", "moist-air"}
    assert not families["water-vapour"].is_aggregate


@pytest.mark.parametrize(
    ("name", "loaded"),
    [
        ("core", {"core"}),
        ("water-vapour", {"core", "water-vapour"}),
        ("moist-air", {"core", "water-vapour", "moist-air"}),
        ("humidity", {"core", "water-vapour", "moist-air", "humidity"}),
    ],
)
def test_each_family_loads_with_its_requires_only(name: str, loaded: set[str]) -> None:
    selected = catalog(name)
    assert set(selected.families) == loaded
    expected = {k for f in loaded for k in catalog().families[f].formulations}
    assert set(selected.formulations) == expected


def test_selections_are_cached_whatever_the_order() -> None:
    assert catalog() is catalog()
    assert catalog("moist-air", "core") is catalog("core", "moist-air")
    assert catalog("core") is not catalog()


def test_entries_know_their_family_from_their_file() -> None:
    c = catalog()
    assert c.formulations["iapws_sr1_86"].family == "water-vapour"
    assert c.formulations["mixing_ratio_from_vapour_pressure"].family == "moist-air"
    assert "iapws_sr1_86" in c.families["water-vapour"].formulations
    assert "its90" in c.families["core"].contents["scales"]
    assert c.families["water-vapour"].keywords


def test_unknown_family_is_refused() -> None:
    with pytest.raises(CatalogError, match="unknown families: nope"):
        catalog("nope")


def header(name: str, requires: str = "", extra: str = "") -> str:
    return f'[catalog]\nname = "{name}"\nformat = {FORMAT}\nrequires = [{requires}]\n{extra}'


BASE = (
    header("base")
    + '[references.src]\nauthors = "A."\ntitle = "T"\nstatus = "verified"\n'
)
USER = header("user", '"base"') + (
    '[constants.k]\nidentifier = "k"\nvalue = 2.0\nunit = "K"\n'
    'description = "d"\nreference = "src"\nnature = "conventional"\n'
)


def test_a_family_uses_what_it_requires() -> None:
    loaded = load_catalog([BASE, USER])
    assert loaded.constants["k"].reference == "src"
    assert set(loaded.families) == {"base", "user"}


def test_a_derived_constant_requires_the_family_of_its_components() -> None:
    derived = header("derived") + (
        '[constants.k2]\nidentifier = "k2"\nvalue = 4.0\nunit = "K"\n'
        'description = "d"\nreference = "src"\ndefinition = "2 * k"\n'
        'constants = ["k"]\n'
    )
    with pytest.raises(CatalogError, match="constants.k2 uses constants.k from"):
        load_catalog([BASE, USER, derived.replace("[]", '["base"]')])
    requiring = derived.replace("requires = []", 'requires = ["user"]')
    assert load_catalog([BASE, USER, requiring]).constants["k2"].components == ("k",)


@pytest.mark.parametrize(
    ("documents", "message"),
    [
        (
            [BASE, USER.replace('["base"]', "[]")],
            "constants.k uses references.src from family base",
        ),
        (
            [BASE, header("other"), USER.replace('["base"]', '["base", "other"]')],
            r"requires other but uses nothing from it; requires = \['base'\]",
        ),
        ([USER], "requires unknown family 'base'"),
        (
            [header("a", '"b"'), header("b", '"a"')],
            "requires form a cycle",
        ),
        ([BASE, BASE], "family base defined twice"),
        (
            [BASE.replace(f"format = {FORMAT}", "format = 1")],
            "format 1 is not supported",
        ),
        ([BASE.replace(f"format = {FORMAT}\n", "")], "missing keys: format"),
        (
            [BASE.replace("requires = []", 'requires = "x"')],
            "expected a list of family names",
        ),
        (
            [BASE.replace(header("base"), ""), USER.replace('["base"]', "[]")],
            "uses references.src from a document without \\[catalog\\] header",
        ),
    ],
)
def test_family_rules_are_enforced(documents: list[str], message: str) -> None:
    with pytest.raises(CatalogError, match=message):
        load_catalog(documents)


def test_documents_may_be_paths(tmp_path: Path) -> None:
    path = tmp_path / "base.toml"
    path.write_text(BASE, encoding="utf-8")
    assert "src" in load_catalog([path]).references
    broken = tmp_path / "broken.toml"
    broken.write_text("[references", encoding="utf-8")
    with pytest.raises(CatalogError, match="broken.toml: invalid TOML"):
        load_catalog([broken])


PERSONAL = header("mylab", '"water-vapour"') + (
    '[references."mylab:note"]\nauthors = "Lab"\ntitle = "Internal note"\nstatus = "verified"\n\n'
    '[formulations."mylab:twice_buck"]\nlabel = "Twice a vapour pressure"\nexpression = "2 * e"\n'
    "fixed_units = false\n"
    'output = { identifier = "y", kind = "VapourPressure", unit = "PA", description = "out" }\n'
    'inputs = [{ identifier = "e", kind = "SaturationVapourPressureOverWater", unit = "PA", '
    'description = "in" }]\n'
    'keywords = ["laboratory"]\n'
    '[[formulations."mylab:twice_buck".citations]]\nreference = "mylab:note"\n'
)


def test_personal_catalogs_extend_the_bundled_ones(tmp_path: Path) -> None:
    path = tmp_path / "mylab.toml"
    path.write_text(PERSONAL, encoding="utf-8")
    extended = catalog(extra=[path])
    formulation = extended.formulations["mylab:twice_buck"]
    assert formulation.family == "mylab"
    assert formulation.keywords == ("laboratory",)
    # Only the families it requires come along when one is chosen.
    small = catalog("core", extra=[path])
    assert set(small.families) == {"core", "water-vapour", "mylab"}


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            ('[references."mylab:note"]', "[references.note]"),
            "references.note must start with 'mylab:'",
        ),
        (('name = "mylab"', 'name = "core"'), "core is the name of a bundled family"),
        (
            ('keywords = ["laboratory"]', 'keywords = "laboratory"'),
            "expected a list of non-empty strings",
        ),
    ],
)
def test_personal_catalog_rules(
    tmp_path: Path, change: tuple[str, str], message: str
) -> None:
    path = tmp_path / "mylab.toml"
    path.write_text(PERSONAL.replace(*change), encoding="utf-8")
    with pytest.raises(CatalogError, match=message):
        catalog(extra=[path])


@pytest.mark.parametrize("name", ["core", "water-vapour", "moist-air", "humidity"])
def test_describe_gives_the_header_of_each_bundled_family(name: str) -> None:
    text = (FOLDER / f"{name}.toml").read_text(encoding="utf-8")
    described = describe(FOLDER / f"{name}.toml")
    for line in described.splitlines():
        assert line in text, line


def test_describe_computes_the_requires_of_a_new_file(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    path = tmp_path / "mylab.toml"
    path.write_text(
        PERSONAL.replace('requires = ["water-vapour"]', "requires = []"),
        encoding="utf-8",
    )
    assert 'requires = ["water-vapour"]' in describe(path)
    no_header = tmp_path / "draft.toml"
    no_header.write_text(
        PERSONAL.split("[references", 1)[1].join(["[references", ""]), encoding="utf-8"
    )
    assert 'name = "draft"' in describe(no_header)
    assert main(["describe", str(path)]) == 0
    assert 'name = "mylab"' in capsys.readouterr().out


def test_a_physical_domain_counts_as_a_use_of_its_reference() -> None:
    formulation = header("dom") + (
        '[formulations.f]\nlabel = "F"\nexpression = "2 * t"\nfixed_units = false\n'
        'output = { identifier = "e", kind = "TemperatureDifference", unit = "K", '
        'description = "out" }\n'
        'inputs = [{ identifier = "t", kind = "TemperatureDifference", unit = "K", '
        'description = "in" }]\n'
        '[[formulations.f.domains]]\nbounds = { t = [0.0, 1.0] }\nreference = "src"\n'
    )
    with pytest.raises(
        CatalogError, match="formulations.f uses references.src from family base"
    ):
        load_catalog([BASE, formulation])
    fixed = formulation.replace("requires = []", 'requires = ["base"]')
    assert load_catalog([BASE, fixed]).formulations["f"].family == "dom"


CALLED = PERSONAL + (
    '[formulations."mylab:scaled"]\nlabel = "Scaled"\nexpression = "A * e"\n'
    "fixed_units = false\ncoefficients = { A = 2.0 }\n"
    'output = { identifier = "y", kind = "VapourPressure", unit = "PA", description = "out" }\n'
    'inputs = [{ identifier = "e", kind = "SaturationVapourPressureOverWater", unit = "PA", '
    'description = "in" }]\n'
    '[[formulations."mylab:scaled".citations]]\nreference = "mylab:note"\n'
    '[formulations."mylab:caller"]\nlabel = "Caller"\nexpression = "f(e=x) + x"\n'
    'fixed_units = false\ncalls = { f = "mylab:scaled" }\n'
    'output = { identifier = "w", kind = "VapourPressure", unit = "PA", description = "out" }\n'
    'inputs = [{ identifier = "x", kind = "SaturationVapourPressureOverWater", unit = "PA", '
    'description = "in" }]\n'
    '[[formulations."mylab:caller".citations]]\nreference = "mylab:note"\n'
)


def test_a_personal_formulation_calls_another_with_coefficients(tmp_path: Path) -> None:
    path = tmp_path / "mylab.toml"
    path.write_text(CALLED, encoding="utf-8")
    caller = catalog(extra=[path]).formulations["mylab:caller"]
    assert [c.identifier for c in caller.coefficients] == ["A__mylab\u02d0scaled"]
    assert caller.evaluate(x=Q_(3.0, "Pa")).magnitude == 9.0
    assert list(held(caller)) == ["mylab:scaled.A"]
    inverse = invert(caller, "x", output=caller.inputs[0], input=caller.output)
    assert list(held(inverse)) == ["mylab:scaled.A"]
    assert isinstance(inverse, Formulation)
    assert "mylab" not in render(inverse).latex


@pytest.mark.parametrize(
    "key", ["my-lab:x", "mylab:x-1", "mylab:x.1", "mylab:a__b", "mylab:_x", "mylab:x_"]
)
@pytest.mark.parametrize("written", ["A", "A_", "A__2", "A__w"])
def test_a_qualified_name_is_an_identifier_that_reads_back(
    key: str, written: str
) -> None:
    name = _qualify(written, key)
    assert name.isidentifier()
    assert _unqualified(name) == (written, key)


def test_two_personal_keys_never_share_a_coefficient() -> None:
    # Written with '__' for the colon, these pairs would be one name.
    for one, other in (
        (("A", "mylab:_b"), ("A", "mylab_:b")),
        (("A", "mylab:a_:b"), ("A", "mylab:a:_b")),
        (("A__mylab", "mylab:b"), ("A", "mylab:mylab:b")),
    ):
        assert _qualify(*one) != _qualify(*other)
    assert _qualify("A", "sonntag1990_magnus") == "A__sonntag1990_magnus"


def test_two_called_formulations_keep_their_own_coefficients(tmp_path: Path) -> None:
    head, rest = CALLED.split('[formulations."mylab:scaled"]\n')
    scaled, caller = rest.split('[formulations."mylab:caller"]\n')
    one, other = "mylab:a_:b", "mylab:a:_b"
    text = head
    for key, value in ((one, "2.0"), (other, "5.0")):
        text += f'[formulations."{key}"]\n' + scaled.replace(
            "mylab:scaled", key
        ).replace("A = 2.0", f"A = {value}")
    text += '[formulations."mylab:caller"]\n' + caller.replace(
        "f(e=x) + x", "f(e=x) + g(e=x)"
    ).replace('f = "mylab:scaled"', f'f = "{one}", g = "{other}"')
    path = tmp_path / "pair.toml"
    path.write_text(text, encoding="utf-8")
    both = catalog(extra=[path]).formulations["mylab:caller"]
    assert both.evaluate(x=Q_(1.0, "Pa")).magnitude == 7.0
