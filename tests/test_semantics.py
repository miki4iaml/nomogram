# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for :mod:`nomogram.semantics` and the bundled QUDT and CF subsets."""

import dataclasses
import datetime
import math

import pytest

from nomogram.semantics import (
    CF_NAMESPACE,
    ExternalMatch,
    MatchRelation,
    QuantityKind,
    semantic_catalog,
)
from nomogram.units import Q_, ScaleType, is_offset_unit, ureg

CATALOG = semantic_catalog()

#: QUDT base dimensions, as named by pint.
PINT_DIMENSIONS = {
    "amount_of_substance": "[substance]",
    "electric_current": "[current]",
    "length": "[length]",
    "luminous_intensity": "[luminosity]",
    "mass": "[mass]",
    "temperature": "[temperature]",
    "time": "[time]",
}


def pint_dimensions(expression: str) -> dict[str, object]:
    dimensionality = Q_(1, expression).dimensionality
    return {d: e for d, e in dimensionality.items() if e}


def expected_dimensions(dimensions: dict[str, int]) -> dict[str, int]:
    return {PINT_DIMENSIONS[d]: e for d, e in dimensions.items()}


def test_sources_are_recorded() -> None:
    assert CATALOG.qudt_version == "3.5.5"
    assert CATALOG.cf_version == "96"
    assert CATALOG.extracted == datetime.date(2026, 12, 26)


def test_catalog_is_read_once() -> None:
    assert semantic_catalog() is CATALOG


def test_unit_symbols_follow_the_si_brochure() -> None:
    # SI Brochure, 9th ed., 2.3.3 and 5.4.7, as QUDT writes them since 3.5.4.
    assert CATALOG.units["UNITLESS"].symbol == "1"
    assert CATALOG.units["PPM"].symbol == "ppm"
    assert CATALOG.units["PERCENT"].symbol == "%"
    # Table 1 writes mol⁻¹; QUDT writes /mol.
    assert CATALOG.units["PER-MOL"].symbol == "mol⁻¹"


def test_reference_case_kinds_are_present() -> None:
    for name in (
        "ThermodynamicTemperature",
        "CelsiusTemperature",
        "TemperatureDifference",
        "RelativeHumidity",
        "VapourPressure",
        "MassConcentrationOfWaterVapour",
        "MassRatioOfWaterVapourToDryGas",
        "SpecificHumidity",
        "DewPointTemperature",
        "Pressure",
    ):
        assert name in CATALOG.quantity_kinds


#: Units of levels and of their gradients.
LOGARITHMIC = {"DeciB", "DeciBZ", "DeciB-PER-KiloM"}


@pytest.mark.parametrize("name", sorted(CATALOG.units))
def test_pint_expression_has_the_qudt_dimension(name: str) -> None:
    unit = CATALOG.units[name]
    assert pint_dimensions(unit.pint) == expected_dimensions(dict(unit.dimensions))


@pytest.mark.parametrize("name", sorted(CATALOG.units))
def test_pint_expression_follows_the_qudt_conversion_rule(name: str) -> None:
    # QUDT: a value v in the unit is (v + offset) * multiplier in SI.
    unit = CATALOG.units[name]
    if name in LOGARITHMIC:
        # QUDT gives its logarithmic units the multiplier 0: the rule does
        # not apply to them.
        assert unit.multiplier == 0.0
        return
    for value in (0.0, 10.0):
        si = Q_(value, unit.pint).to_base_units().magnitude
        # QUDT rounds the foot-candle, 10.7639 lx, to 10.764 lx.
        rel = 1e-5 if name == "FC" else 1e-6
        expected = (value + unit.offset) * unit.multiplier
        assert si == pytest.approx(expected, rel=rel)


@pytest.mark.parametrize("name", sorted(CATALOG.units))
def test_offset_units_are_the_qudt_units_with_an_offset(name: str) -> None:
    unit = CATALOG.units[name]
    # A level has an offset too: 0 dB is a ratio of 1.
    offset = unit.offset != 0.0 or name in {"DeciB", "DeciBZ"}
    assert is_offset_unit(unit.pint) is offset


#: Interval-scale kinds whose zero is a reference surface or point rather
#: than a unit: multiplicative units (``offset_units=False`` in the extraction).
SURFACE_ZERO = frozenset(
    {
        "Acidity",
        "Altitude",
        "CartesianCoordinates",
        "Geopotential",
        "GeopotentialHeight",
        "PressureAltitude",
    }
)

#: Temperature points written with or without an offset, in degC or in K
#: (``offset_units="any"`` in the extraction).
ANY_OFFSET = frozenset({"DewPointTemperature", "Temperature", "WetBulbTemperature"})


@pytest.mark.parametrize("name", sorted(CATALOG.quantity_kinds))
def test_applicable_units_follow_the_scale_rule(name: str) -> None:
    kind = CATALOG.quantity_kinds[name]
    assert kind.applicable_units
    offset = kind.scale_type is ScaleType.INTERVAL and name not in SURFACE_ZERO
    for unit_name in kind.applicable_units:
        unit = CATALOG.units[unit_name]
        assert unit.dimensions == kind.dimensions
        assert name in ANY_OFFSET or (unit.offset != 0.0) is offset
    assert set(kind.added_units) <= set(kind.applicable_units)


def test_radio_refractivity_kinds_and_units() -> None:
    kinds, units = CATALOG.quantity_kinds, CATALOG.units
    assert kinds["RefractiveIndex"].applicable_units == ("UNITLESS",)
    assert set(kinds["DimensionlessRatio"].applicable_units) == {
        "PERCENT",
        "PERMILLE",
        "PPM",
        "UNITLESS",
    }
    lengths = {"M", "KiloM", "FT", "MilliM", "MicroM", "NanoM", "AU", "MI_N"}
    lengths |= {"CentiM", "IN"}
    assert set(kinds["Height"].applicable_units) == lengths
    assert kinds["Height"].cf_standard_names == ("height",)
    # ppm, as ITU-R P.453 and QUDT (since 3.5.4) write it.
    assert units["PPM"].symbol == "ppm"
    assert units["PPM"].multiplier == 1e-6


def test_celsius_is_not_a_unit_of_thermodynamic_temperature() -> None:
    kinds = CATALOG.quantity_kinds
    assert kinds["ThermodynamicTemperature"].applicable_units == ("K",)
    assert "DEG_C" in kinds["CelsiusTemperature"].applicable_units
    assert kinds["CelsiusTemperature"].scale_type is ScaleType.INTERVAL


def test_a_dew_point_is_given_in_degc_or_in_k() -> None:
    # QUDT has one kind for the dew point, which CF gives in K and empirical
    # formulas in degC; nomogram's scale rule would keep only degC and degF.
    kind = CATALOG.quantity_kinds["DewPointTemperature"]
    assert set(kind.applicable_units) == {"DEG_C", "DEG_F", "K"}
    assert kind.scale_type is ScaleType.INTERVAL
    assert not kind.added_units


def test_kinds_of_vertical_coordinates_and_of_the_wind() -> None:
    kinds = CATALOG.quantity_kinds
    lengths = {"M", "KiloM", "FT", "MilliM", "MicroM", "NanoM", "AU", "MI_N"}
    lengths |= {"CentiM", "IN"}
    assert set(kinds["Length"].applicable_units) == lengths
    assert kinds["AccelerationOfGravity"].applicable_units == ("M-PER-SEC2",)
    assert kinds["TemperatureGradient"].applicable_units == ("K-PER-M",)
    # The wind is the air's velocity: narrower than the kinds.
    assert kinds["Velocity"].cf_standard_names == ("eastward_wind", "northward_wind")
    assert kinds["Speed"].cf_standard_names == ("wind_speed",)
    assert {m.relation for m in kinds["Speed"].matches[1:]} == {MatchRelation.NARROW}
    assert CATALOG.units["M2-PER-SEC2"].symbol == "m²/s²"


def test_specific_energy_is_in_joules_per_kilogram() -> None:
    kind = CATALOG.quantity_kinds["SpecificEnergy"]
    assert kind.applicable_units == (
        "J-PER-KiloGM",
        "KiloJ-PER-KiloGM",
        "M2-PER-SEC2",
        "MegaJ-PER-KiloGM",
    )
    # CF gives the geopotential in m2 s-2, a unit QUDT declares elsewhere.
    assert kind.added_units == ("M2-PER-SEC2",)


def test_air_temperature_names_both_temperatures() -> None:
    # CF names a temperature by its medium, not by its scale: air_temperature
    # may be in degC, so it names the Celsius temperature too. So do the
    # temperatures of the soil and of the snow.
    kinds = CATALOG.quantity_kinds
    names = ("air_temperature", "soil_temperature", "temperature_in_surface_snow")
    assert kinds["ThermodynamicTemperature"].cf_standard_names == names
    assert kinds["CelsiusTemperature"].cf_standard_names == names


@pytest.mark.parametrize(
    ("value", "unit", "expected", "target"),
    [
        (1.0, "YR", 365.25 * 86400, "s"),
        (24.0, "MilliM-PER-DAY", 1.0, "mm/hour"),
        (365.25, "MilliM-PER-YR", 1.0, "mm/day"),
        (1.0, "IN-PER-DAY", 25.4 / 24, "mm/hour"),
        (1.0, "L-PER-SEC-HA", 0.36, "mm/hour"),
        (86400.0, "M2-PER-DAY", 1.0, "m^2/s"),
        (1.0, "MilliM-PER-DAY-K", 1e-3 / 86400, "m/s/K"),
        (1.0, "PER-HectoPA", 0.01, "1/Pa"),
        (1.0, "TONNE-PER-HA", 0.1, "kg/m^2"),
        (1.0, "FT3-PER-SEC", 0.3048**3, "m^3/s"),
        (1.0, "HA", 1e4, "m^2"),
    ],
)
def test_units_of_hydrology(
    value: float, unit: str, expected: float, target: str
) -> None:
    from nomogram.units import ureg

    quantity = value * ureg.Unit(CATALOG.units[unit].pint)
    assert quantity.to(target).magnitude == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize(
    ("value", "unit", "expected", "target"),
    [
        (1.0, "KiloW-PER-M", 1000.0, "W/m"),
        (1.0, "M2-PER-HZ", 1.0, "m^2*s"),
        (360.0, "DEG-PER-HR", 2 * math.pi / 3600, "radian/s"),
        (1.0, "RAD-PER-M", 1.0, "1/m"),
        (1.0, "DeciBAR", 1e4, "Pa"),
        (1.0, "BAR", 1e5, "Pa"),
        (1.0, "KiloHZ", 1000.0, "Hz"),
        (1.0, "M3-PER-SEC2", 1.0, "m^3/s^2"),
        (1.0, "GigaJ-PER-M2", 1e9, "J/m^2"),
        (1.0, "MegaJ-PER-M2", 1e6, "J/m^2"),
        (1.0, "W-PER-KiloGM", 1.0, "m^2/s^3"),
        (1.0, "KiloN-PER-M", 1000.0, "N/m"),
        (1.0, "K-DAY", 86400.0, "K*s"),
        (1.0, "MilliGM-PER-M3", 1e-6, "kg/m^3"),
    ],
)
def test_units_of_the_sea(
    value: float, unit: str, expected: float, target: str
) -> None:
    from nomogram.units import ureg

    quantity = value * ureg.Unit(CATALOG.units[unit].pint)
    assert quantity.to(target).magnitude == pytest.approx(expected, rel=1e-12)


def test_a_depth_of_water_per_time_is_a_volumetric_flux() -> None:
    units = CATALOG.quantity_kinds["VolumetricFlux"].applicable_units
    assert {"MilliM-PER-HR", "MilliM-PER-DAY", "IN-PER-HR", "L-PER-SEC-HA"} <= set(
        units
    )
    # A return period is counted in years; it is no duration.
    period = CATALOG.quantity_kinds["TimePerCount"]
    assert "YR" in period.applicable_units
    assert "MO" not in CATALOG.units


def test_temperature_difference_is_the_only_delta_kind() -> None:
    deltas = [k.name for k in CATALOG.quantity_kinds.values() if k.delta]
    assert deltas == ["TemperatureDifference"]


@pytest.mark.parametrize("name", sorted(CATALOG.quantity_kinds))
def test_cf_canonical_units_fit_the_kind(name: str) -> None:
    kind = CATALOG.quantity_kinds[name]
    for cf_name in kind.cf_standard_names:
        cf = CATALOG.cf_standard_names[cf_name]
        assert pint_dimensions(cf.pint) == expected_dimensions(dict(kind.dimensions))


def test_cf_canonical_units_keep_the_udunits_syntax() -> None:
    cf = CATALOG.cf_standard_names["mass_concentration_of_water_vapor_in_air"]
    assert cf.canonical_units == "kg m-3"
    assert ureg.Quantity(1, cf.pint).to("g/m^3").magnitude == pytest.approx(1000)
    # A scale factor of CF is the pint unit it is: 1e-3, the per mille.
    salinity = CATALOG.cf_standard_names["sea_water_salinity"]
    assert (salinity.canonical_units, salinity.pint) == ("1e-3", "permille")
    assert Q_(0.035, "dimensionless").to(salinity.pint).magnitude == pytest.approx(35.0)


def test_links_of_qudt_to_the_si_and_to_wikidata() -> None:
    si = "https://si-digital-framework.org/"
    pressure = [
        m for m in CATALOG.quantity_kinds["Pressure"].matches if m.target.startswith(si)
    ]
    assert [(m.target, m.relation) for m in pressure] == [
        (f"{si}quantities/PRES", MatchRelation.EXACT)
    ]
    kelvin = [m for m in CATALOG.units["K"].matches if m.target.startswith(si)]
    assert [(m.target, m.relation) for m in kelvin] == [
        (f"{si}SI/units/kelvin", MatchRelation.EXACT)
    ]
    links = [m for k in CATALOG.quantity_kinds.values() for m in k.matches]
    links += [m for u in CATALOG.units.values() for m in u.matches]
    # 23 with QUDT 3.5.4, and those of Force and the newton, kept for the
    # thrust of the criterion of contrail formation; then those of the
    # black body (the hertz, its frequency...) and of the light of the Moon
    # (the lux, the steradian...), of the mass concentration, and of the
    # power (the watt...), of the angular velocity of the tides, and of the
    # acceleration.
    assert sum(m.target.startswith(si) for m in links) == 50
    # The per mille's own item since QUDT 3.5.4, no longer the percent's.
    assert [m.target for m in CATALOG.units["PERMILLE"].matches] == [
        "http://www.wikidata.org/entity/Q181011"
    ]


def test_external_links_carry_their_relation_and_verification_date() -> None:
    kind = CATALOG.quantity_kinds["MassConcentrationOfWaterVapour"]
    checked = datetime.date(2026, 12, 26)
    assert kind.matches == (
        ExternalMatch(
            "http://www.wikidata.org/entity/Q76378808", MatchRelation.CLOSE, checked
        ),
        ExternalMatch(
            f"{CF_NAMESPACE}mass_concentration_of_water_vapor_in_air/",
            MatchRelation.EXACT,
            checked,
        ),
    )
    # CF names the temperature of the air: narrower than the kind.
    (temperature,) = (
        m
        for m in CATALOG.quantity_kinds["ThermodynamicTemperature"].matches
        if m.target == f"{CF_NAMESPACE}air_temperature/"
    )
    assert temperature.relation is MatchRelation.NARROW
    altitude = CATALOG.quantity_kinds["Altitude"]
    assert [m.relation.value for m in altitude.matches[1:]] == ["exact", "close"]
    assert CATALOG.units["DEG_C"].matches[0].target.endswith("/Q25267")


def test_ambiguous_absolute_humidity_has_no_wikidata_link_in_qudt() -> None:
    assert CATALOG.quantity_kinds["AbsoluteHumidity"].matches == ()


def test_skos_relations() -> None:
    assert MatchRelation.EXACT.skos == "http://www.w3.org/2004/02/skos/core#exactMatch"
    assert {r.value for r in MatchRelation} == {"exact", "close", "broad", "narrow"}


def test_catalog_is_immutable() -> None:
    kind = CATALOG.quantity_kinds["VapourPressure"]
    with pytest.raises(dataclasses.FrozenInstanceError):
        kind.label = "changed"  # type: ignore[misc]
    with pytest.raises(TypeError):
        CATALOG.quantity_kinds["New"] = kind  # type: ignore[index]
    with pytest.raises(TypeError):
        kind.dimensions["mass"] = 2  # type: ignore[index]


def test_invalid_dimension_vector_is_rejected() -> None:
    kind = dataclasses.replace(
        CATALOG.quantity_kinds["VapourPressure"], dimension_vector="L-1M1T-2"
    )
    assert isinstance(kind, QuantityKind)
    with pytest.raises(ValueError, match="invalid QUDT dimension vector"):
        _ = kind.dimensions


def test_a_provisional_kind_waits_for_its_pull_request_in_qudt() -> None:
    from nomogram.semantics import _kind

    # The kinematic heat flux, provisional until QUDT 3.5.4, is QUDT's.
    kinematic = CATALOG.quantity_kinds["KinematicHeatFlux"]
    assert (kinematic.origin, kinematic.pending) == ("qudt", None)
    assert kinematic.iri == "http://qudt.org/vocab/quantitykind/KinematicHeatFlux"
    assert kinematic.applicable_units == ("K-M-PER-SEC",)
    assert Q_(1.0, CATALOG.units["K-M-PER-SEC"].pint).to("K*m/s").magnitude == 1.0
    # So are the two slopes of the criterion of contrail formation since
    # QUDT 3.5.5 (qudt/qudt-public-repo#1621 and #1622), with the units
    # nomogram gave them. Two kinds wait, with the units of their requests.
    waiting = {
        name: (k.pending.pull_request.rsplit("/", 1)[-1], k.applicable_units)
        for name, k in CATALOG.quantity_kinds.items()
        if k.pending is not None
    }
    assert waiting == {
        "TransferResistance": ("1655", ("SEC-PER-M",)),
        "PsychrometricConstant": (
            "1656",
            ("HectoPA-PER-K", "KiloPA-PER-K", "PA-PER-K"),
        ),
    }
    slope = CATALOG.quantity_kinds["MixingLineSlope"]
    assert (slope.origin, slope.iri, slope.applicable_units) == (
        "qudt",
        "http://qudt.org/vocab/quantitykind/MixingLineSlope",
        ("HectoPA-PER-K", "PA-PER-K"),
    )
    assert CATALOG.quantity_kinds["SaturationVapourPressureSlope"].applicable_units == (
        "HectoPA-PER-K",
        "KiloPA-PER-K",
        "PA-PER-K",
    )
    assert Q_(1.0, CATALOG.units["HectoPA-PER-K"].pint).to("Pa/K").magnitude == 100.0
    # A provisional kind as the extraction writes one.
    data = {
        "bounds": None,
        "iri": None,
        "label": "Kinematic Heat Flux",
        "dimension_vector": "A0E0L1I0M0H1T-1D0",
        "specialization_of": None,
        "organized_under": None,
        "scale_type": "ratio",
        "delta": False,
        "applicable_units": ["K-M-PER-SEC"],
        "added_units": ["K-M-PER-SEC"],
        "matches": [],
        "pending": {
            "pull_request": "https://github.com/qudt/qudt-public-repo/pull/1612",
            "opened": "2026-11-08",
        },
    }
    kind = _kind("KinematicHeatFlux", data)
    assert kind.origin == "provisional"
    assert kind.pending is not None
    assert kind.pending.opened == datetime.date(2026, 11, 8)
    with pytest.raises(ValueError, match="admitted only while a pull request"):
        _kind("KinematicHeatFlux", {**data, "pending": None})


def test_a_kind_absent_from_qudt_without_pull_request_is_refused() -> None:
    from nomogram.semantics import _kind

    data: dict[str, object] = {
        "iri": None,
        "label": "Nameless",
        "dimension_vector": "A0E0L0I0M0H0T0D1",
        "specialization_of": None,
        "scale_type": "ratio",
        "delta": False,
        "applicable_units": [],
        "added_units": [],
        "matches": [],
    }
    with pytest.raises(ValueError, match="pull request adding it to QUDT is open"):
        _kind("Nameless", data)
