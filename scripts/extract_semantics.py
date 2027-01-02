# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Development tool: extract nomogram's subset of QUDT and CF standard names.

Reads a frozen release of QUDT (Turtle files) and of the CF standard name
table (XML), and writes ``src/nomogram/data/semantics.json``: the quantity
kinds, units and CF standard names nomogram uses, nothing more. The
package reads that file at run time with :mod:`importlib.resources`;
neither rdflib nor any network access is needed then.

Never edit ``semantics.json`` by hand: change the selection below and run
the script again. Sources (download them into a local folder first):

- QUDT 3.5.5 (CC BY 4.0),
  ``https://raw.githubusercontent.com/qudt/qudt-public-repo/v3.5.5/src/main/rdf/``
  + ``vocab/quantitykinds/VOCAB_QUDT-QUANTITY-KINDS-ALL.ttl`` and
  ``vocab/unit/VOCAB_QUDT-UNITS-ALL.ttl``;
- CF standard name table 96 (CC0 1.0),
  ``https://cfconventions.org/Data/cf-standard-names/96/src/cf-standard-name-table.xml``.

Usage::

    uv run python scripts/extract_semantics.py --qudt-version 3.5.5 \\
        --kinds VOCAB_QUDT-QUANTITY-KINDS-ALL.ttl \\
        --units VOCAB_QUDT-UNITS-ALL.ttl \\
        --cf cf-standard-name-table.xml \\
        --output src/nomogram/data/semantics.json

What nomogram adds to the sources is stated here, not hidden in the data:
the scale type and the point/difference typing of each kind (QUDT
records it as ``isDeltaQuantity`` on a quantity in its context, not on
kinds), the link from each kind to CF
standard names, the pint expression of each unit, and the few units QUDT
does not have (``LOCAL_UNITS``), until it does.
"""

from __future__ import annotations

import argparse
import datetime
import json
import re
import sys
import xml.etree.ElementTree as ET  # parses a trusted, pinned CF release
from pathlib import Path
from typing import Any, Literal, NamedTuple

from rdflib import Graph, Namespace, URIRef

QUDT = Namespace("http://qudt.org/schema/qudt/")
QK = Namespace("http://qudt.org/vocab/quantitykind/")
UNIT = Namespace("http://qudt.org/vocab/unit/")
RDFS_LABEL = URIRef("http://www.w3.org/2000/01/rdf-schema#label")

#: Links to CF standard names: the namespace of the NERC Vocabulary
#: Server, as nomogram.semantics.CF_NAMESPACE.
CF_NAMESPACE = "http://vocab.nerc.ac.uk/standard_name/"


class KindSpec(NamedTuple):
    """nomogram's additions to a QUDT quantity kind."""

    scale_type: str
    delta: bool
    #: CF standard names with their SKOS relation: "exact", "close", or
    #: "narrow" when the CF name is narrower (the temperature of air).
    cf_standard_names: tuple[tuple[str, str], ...] = ()
    #: Units QUDT does not declare for the kind, added by nomogram.
    added_units: tuple[str, ...] = ()
    #: Whether its units carry an offset (degC); by default, those of an
    #: interval scale do. An interval scale whose zero is a reference
    #: surface rather than a unit (altitude) takes multiplicative units;
    #: ``"any"`` takes both (a temperature point written in degC or in K).
    offset_units: bool | Literal["any"] | None = None
    #: Date its links were read, for a kind added after the extraction date
    #: of the others; the extraction date by default.
    checked: str | None = None
    #: The values the kind admits by its definition, which QUDT does not
    #: state: (low, high, unit, criterion), None for an open end.
    bounds: tuple[float | None, float | None, str, str] | None = None
    #: Wikidata items nomogram links to a kind QUDT gives no
    #: ``wikidataMatch``: identifier, SKOS relation, and the date nomogram
    #: last checked the item, which the extraction does not read.
    wikidata: tuple[tuple[str, str, str], ...] = ()
    #: Kinds the kind specializes in QUDT whose inputs its values must not
    #: feed (nomogram's departure): their inputs take other values of the
    #: same quantity, which the kind's would only approximate.
    never_feeds: tuple[str, ...] = ()


class LocalKind(NamedTuple):
    """A quantity kind absent from QUDT, with no QUDT kind to specialize.

    Provisional (AGENTS.md, design goal 5): admitted only while a pull
    request adding it to QUDT is open, written as that pull request writes
    it. Each extraction before a minor version checks its state
    (CONTRIBUTING, Releasing): merged and released, QUDT's kind replaces it;
    closed without merge, it is removed or reworked.
    """

    label: str
    dimension_vector: str
    scale_type: str
    delta: bool
    #: QUDT local names of its units.
    units: tuple[str, ...]
    #: The pull request adding it to QUDT, and the date it was opened.
    pull_request: str
    opened: str


#: The criterion of bounds that only exclude negative values.
_NEVER_NEGATIVE = "A {what}, never negative by its definition."


#: Quantity kinds kept, by QUDT local name.
KINDS: dict[str, KindSpec] = {
    "ThermodynamicTemperature": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(
            ("air_temperature", "narrow"),
            ("soil_temperature", "narrow"),
            ("temperature_in_surface_snow", "narrow"),
        ),
    ),
    # CF names a temperature by its medium, not by its scale: a variable
    # named air_temperature may be in degC, any unit convertible to the
    # canonical K being allowed (CF conventions, section 3.3). The
    # temperature of the air, the soil or the snow is narrower than the kind;
    # so is the air's pressure.
    "CelsiusTemperature": KindSpec(
        "interval",
        delta=False,
        cf_standard_names=(
            ("air_temperature", "narrow"),
            ("soil_temperature", "narrow"),
            ("temperature_in_surface_snow", "narrow"),
        ),
    ),
    # A temperature point, never matched with air temperature. Empirical
    # formulas give it in degC; CF (its canonical unit) and the IFS give it
    # in K. QUDT has one kind for both, where the air temperature has two,
    # so it takes units with and without an offset.
    "DewPointTemperature": KindSpec(
        "interval",
        delta=False,
        cf_standard_names=(("dew_point_temperature", "exact"),),
        offset_units="any",
    ),
    # The parent of the dew point and of the wet-bulb temperature, under
    # which the catalog declares the frost point and the ice-bulb
    # temperature as their siblings: a frost point must not feed a dew
    # point input.
    "Temperature": KindSpec(
        "interval",
        delta=False,
        offset_units="any",
        bounds=(
            0.0,
            None,
            "K",
            (
                "A temperature, never below absolute zero, 0 K, the zero of "
                "thermodynamic temperature, from which the Celsius temperature is "
                "t = T - 273.15 K (SI Brochure, 9th edition, 2.3.1); the negative "
                "absolute temperatures of some spin systems lie outside nomogram. A "
                "temperature difference has no such bound."
            ),
        ),
    ),
    # The temperature of a wet-bulb thermometer (psychrometer), in degC in
    # the formulas, in K for CF.
    "WetBulbTemperature": KindSpec(
        "interval",
        delta=False,
        cf_standard_names=(("wet_bulb_temperature", "exact"),),
        offset_units="any",
    ),
    "TemperatureDifference": KindSpec("ratio", delta=True),
    # ISO 80000 psi = x / x_sat, the mixing ratio over its saturation value:
    # the "relative humidity" r / r_sat of some textbooks (TEOS-10 3.40.2).
    # QUDT 3.5.3 declares the unit 1; a ratio, it takes % too.
    "RelativeMassRatioOfVapour": KindSpec(
        "ratio",
        delta=False,
        added_units=("PERCENT",),
        bounds=(
            0.0,
            None,
            "UNITLESS",
            (
                "A ratio of mass ratios, never negative by its definition; not "
                "bounded above, supersaturation existing."
            ),
        ),
    ),
    # p / p_sat over either phase, the parent of the relative humidity (with
    # respect to water, as QUDT defines it) under which the catalog declares
    # the relative humidity with respect to ice as its sibling: one must
    # not feed an input of the other. QUDT 3.5.4 gives it % and FRACTION,
    # through PressureRatio; a ratio, it takes 1 as well.
    "RelativePartialPressure": KindSpec(
        "ratio",
        delta=False,
        added_units=("UNITLESS",),
        bounds=(
            0.0,
            None,
            "UNITLESS",
            (
                "A ratio of partial pressures, never negative by its definition; not "
                "bounded above, supersaturation existing."
            ),
        ),
    ),
    # CF's canonical unit for relative humidity is 1.
    "RelativeHumidity": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("relative_humidity", "exact"),),
        added_units=("UNITLESS",),
    ),
    "Pressure": KindSpec(
        "ratio", delta=False, cf_standard_names=(("air_pressure", "narrow"),)
    ),
    "VapourPressure": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("water_vapor_partial_pressure_in_air", "exact"),),
        bounds=(
            0.0,
            None,
            "PA",
            _NEVER_NEGATIVE.format(what="partial pressure of a gas"),
        ),
    ),
    "MassConcentrationOfWaterVapour": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("mass_concentration_of_water_vapor_in_air", "exact"),),
        bounds=(
            0.0,
            None,
            "KiloGM-PER-M3",
            _NEVER_NEGATIVE.format(what="mass per volume"),
        ),
    ),
    # A specialization of MassRatio since QUDT 3.5.4, from which it takes
    # g/kg, its usual unit, and kg/kg.
    "MassRatioOfWaterVapourToDryGas": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("humidity_mixing_ratio", "exact"),),
        bounds=(
            0.0,
            None,
            "KiloGM-PER-KiloGM",
            _NEVER_NEGATIVE.format(what="mass of water vapour over that of dry air"),
        ),
    ),
    # CF's canonical unit for specific humidity is 1.
    "SpecificHumidity": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("specific_humidity", "exact"),),
        added_units=("UNITLESS",),
        bounds=(
            0.0,
            1.0,
            "KiloGM-PER-KiloGM",
            (
                "The mass of water vapour over that of the moist air, from 0 to 1 by "
                "its definition."
            ),
        ),
    ),
    # Kept although nomogram does not use it as a kind: the term is
    # ambiguous across trades (see docs/rosetta.md).
    "AbsoluteHumidity": KindSpec("ratio", delta=False),
    # Energy per unit mass, in which latent heats are given; QUDT declares
    # J/kg for it. QUDT 3.5.4 declares m2 s-2 for the geopotential and the
    # specific modulus, not for SpecificEnergy: added for its children of
    # the catalog, the static energies, written in m2 s-2 as the
    # geopotential is.
    "SpecificEnergy": KindSpec("ratio", delta=False, added_units=("M2-PER-SEC2",)),
    # The geopotential (CF), on an interval scale whose zero is the geoid,
    # in m2 s-2 (declared by QUDT): a local kind of nomogram until QUDT 3.5.4
    # (qudt/qudt-public-repo#1594).
    "Geopotential": KindSpec(
        "interval",
        delta=False,
        cf_standard_names=(("geopotential", "exact"),),
        offset_units=False,
    ),
    # Latent heat per unit mass, the parent of the latent heats of
    # vaporization, sublimation and fusion (catalog): a local kind of
    # nomogram until QUDT 3.5.4 (qudt/qudt-public-repo#1578).
    "SpecificLatentHeat": KindSpec("ratio", delta=False),
    # Radio refractivity (ITU-R P.453): the refractive index, the parent of
    # the dimensionless kinds nomogram defines, and heights above the
    # surface (CF: "the vertical distance above the surface").
    "RefractiveIndex": KindSpec("ratio", delta=False),
    "DimensionlessRatio": KindSpec("ratio", delta=False),
    "Height": KindSpec("ratio", delta=False, cf_standard_names=(("height", "exact"),)),
    # Altitude: height above the geoid (CF), a reference surface fixed by
    # convention, hence an interval scale; QUDT's description leaves the
    # reference to the context. CF's height above mean sea level is close:
    # the time-mean sea surface, which the geoid approximates; ITU-R writes
    # "above sea level" for the altitude of the surface.
    "Altitude": KindSpec(
        "interval",
        delta=False,
        cf_standard_names=(
            ("altitude", "exact"),
            ("height_above_mean_sea_level", "close"),
        ),
        offset_units=False,
    ),
    # Salinity and chlorinity of sea water are mass fractions; QUDT has no
    # kind for either (nomogram defines them in the sea-water family). QUDT
    # 3.5.4 gives MassFraction the per mille and g/kg in which CF writes
    # salinities (qudt/qudt-public-repo#1564).
    "MassFraction": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            1.0,
            "UNITLESS",
            "A part of a mass over the whole mass, from 0 to 1 by its definition.",
        ),
    ),
    # Vapour pressure of sea water from its osmotic coefficient and the total
    # molality of dissolved species (Dickson et al. 2007).
    "OsmoticCoefficient": KindSpec("ratio", delta=False),
    "MolalityOfSolute": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "MOL-PER-KiloGM",
            _NEVER_NEGATIVE.format(what="amount of substance per mass"),
        ),
    ),
    # The definitions of WMO-No. 8, Annex 4.A: the mixing ratio, specific
    # humidity and vapour concentration from masses and a volume, the mole
    # fraction of water vapour from amounts of substance.
    "Mass": KindSpec(
        "ratio",
        delta=False,
        bounds=(0.0, None, "KiloGM", _NEVER_NEGATIVE.format(what="mass")),
    ),
    "Volume": KindSpec(
        "ratio",
        delta=False,
        bounds=(0.0, None, "M3", _NEVER_NEGATIVE.format(what="volume")),
    ),
    "AmountOfSubstance": KindSpec(
        "ratio",
        delta=False,
        bounds=(0.0, None, "MOL", _NEVER_NEGATIVE.format(what="amount of substance")),
    ),
    "MoleFraction": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            1.0,
            "UNITLESS",
            (
                "A part of an amount of substance over the whole, from 0 to 1 by its "
                "definition."
            ),
        ),
    ),
    # Bechtold (2015): the density of moist air, which defines the virtual
    # temperature, and the total water mixing ratio of the equivalent
    # potential temperature, specialized in the catalog.
    "Density": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "KiloGM-PER-M3",
            _NEVER_NEGATIVE.format(what="mass per volume"),
        ),
    ),
    # The reciprocal of the density, which the hydrostatic and the
    # Clausius-Clapeyron equations are written with.
    "SpecificVolume": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "M3-PER-KiloGM",
            _NEVER_NEGATIVE.format(what="volume per mass"),
        ),
    ),
    # The mass of a constituent per volume of the mixture, under which QUDT
    # puts the one of water vapour: the water content of a cloud. It takes
    # g/m3 and ug/m3 from Density, which it specializes.
    "MassConcentration": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "KiloGM-PER-M3",
            _NEVER_NEGATIVE.format(what="mass per volume"),
        ),
        checked="2026-12-30",
    ),
    # Droplets, ice crystals or aerosol particles per volume of air. QUDT
    # gives it m-3, and cm-3, the unit of cloud physics, to InverseVolume.
    "NumberDensity": KindSpec(
        "ratio",
        delta=False,
        added_units=("PER-CentiM3",),
        bounds=(
            0.0,
            None,
            "PER-M3",
            _NEVER_NEGATIVE.format(what="number per volume"),
        ),
        checked="2026-12-30",
    ),
    # The densities of dry and of moist air: local kinds of nomogram until
    # QUDT 3.5.4 (qudt/qudt-public-repo#1600), which links them to no
    # Wikidata item; the item of the density of the atmosphere, moist or
    # dry, is broader than either.
    "DensityOfDryAir": KindSpec(
        "ratio", delta=False, wikidata=(("Q1511415", "broad", "2026-11-04"),)
    ),
    "DensityOfMoistAir": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("air_density", "exact"),),
        wikidata=(("Q1511415", "broad", "2026-11-04"),),
    ),
    # WMO-No. 8: the psychrometer coefficient A, in K-1 (4.1, 4.2), and the
    # specific heats of dry air and water vapour of the wet-bulb
    # temperature (4.A.19).
    "InverseTemperature": KindSpec("ratio", delta=False),
    "SpecificHeatCapacityAtConstantPressure": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "J-PER-KiloGM-K",
            "Positive for matter in stable thermodynamic equilibrium.",
        ),
    ),
    "MassRatio": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "KiloGM-PER-KiloGM",
            _NEVER_NEGATIVE.format(what="ratio of two masses"),
        ),
    ),
    # Vertical coordinates: the parent of the geopotential height
    # (catalog), which must not feed an altitude input: the two differ by
    # 19 m at 11 km.
    "Length": KindSpec("ratio", delta=False),
    # Signed by the side the curve bends to: a ray of sound in the sea.
    "RadiusOfCurvature": KindSpec("ratio", delta=False, checked="2027-01-01"),
    # The geopotential over the standard acceleration of free fall, in
    # metres, on an interval scale: under Length, not Altitude, which it
    # must not feed. Local kinds of nomogram until QUDT 3.5.4
    # (qudt/qudt-public-repo#1594), as the pressure altitude, the
    # geopotential height of the standard atmosphere at a pressure.
    "GeopotentialHeight": KindSpec(
        "interval",
        delta=False,
        cf_standard_names=(("geopotential_height", "exact"),),
        offset_units=False,
    ),
    # A pressure altitude is the geopotential height of the standard
    # atmosphere at a pressure: equal to the geopotential height within the
    # standard atmosphere, it only approximates that of an actual one, about
    # 8 m per hectopascal of departure near the ground. QUDT makes it a
    # specialization of GeopotentialHeight; nomogram keeps it from feeding
    # a geopotential height input, which may be of an actual atmosphere.
    "PressureAltitude": KindSpec(
        "interval",
        delta=False,
        offset_units=False,
        never_feeds=("GeopotentialHeight",),
        cf_standard_names=(("barometric_altitude", "close"),),
        checked="2026-12-31",
    ),
    # The acceleration of free fall, local or conventional (g_n).
    "AccelerationOfGravity": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "M-PER-SEC2",
            "The magnitude of the acceleration of free fall, never negative.",
        ),
    ),
    # A temperature difference per length, without a sign. Its children:
    # QUDT's lapse rate, -dT/dz, and the catalog's dT/dz, siblings of
    # opposite signs.
    "TemperatureGradient": KindSpec("ratio", delta=False),
    # The lapse rate of air temperature, -dT/dz as CF writes it: a local
    # kind of nomogram until QUDT 3.5.4 (qudt/qudt-public-repo#1597).
    "LapseRate": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("air_temperature_lapse_rate", "exact"),),
    ),
    # The wind: the components of the velocity of the air, and its speed.
    # QUDT's Velocity is an exact match of LinearVelocity.
    "Velocity": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("eastward_wind", "narrow"), ("northward_wind", "narrow")),
    ),
    # QUDT declares the knot for Velocity and LinearVelocity, not for
    # Speed (3.5.3), whose magnitude it measures as well.
    "Speed": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("wind_speed", "narrow"),),
        added_units=("KN",),
        bounds=(0.0, None, "M-PER-SEC", "The magnitude of a velocity, never negative."),
    ),
    # The parent of the geodetic latitude (catalog), in normal gravity
    # formulas.
    "PlaneAngle": KindSpec("ratio", delta=False),
    # The parent of the geocentric coordinates X, Y, Z (geodesy family), on an
    # interval scale, its origin being a choice.
    "CartesianCoordinates": KindSpec("interval", delta=False, offset_units=False),
    # The parent of the azimuths of a surface and of a celestial body.
    "Azimuth": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("sensor_azimuth_angle", "narrow"),),
        checked="2026-12-31",
    ),
    # The Sun (sun-moon-geometry family): the parents of the true and
    # apparent zenith angles, of the times and of the day of the year.
    # QUDT counts in NUM, another name of the unit one.
    "ZenithAngle": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(
            ("zenith_angle", "exact"),
            ("solar_zenith_angle", "narrow"),
        ),
        bounds=(
            0.0,
            180.0,
            "DEG",
            "The angle between two directions, from 0 to 180 degrees.",
        ),
        checked="2026-12-29",
    ),
    "Time": KindSpec("ratio", delta=False),
    "Count": KindSpec("ratio", delta=False, added_units=("UNITLESS",)),
    "Distance": KindSpec("ratio", delta=False),
    "Irradiance": KindSpec(
        "ratio",
        delta=False,
        checked="2026-12-29",
        bounds=(
            0.0,
            None,
            "W-PER-M2",
            _NEVER_NEGATIVE.format(what="radiant power received"),
        ),
    ),
    # Radiation at the surface (surface-radiation family): what leaves it,
    # emitted and reflected, and the parts it reflects and emits.
    "Radiosity": KindSpec(
        "ratio",
        delta=False,
        checked="2026-12-29",
        bounds=(
            0.0,
            None,
            "W-PER-M2",
            _NEVER_NEGATIVE.format(what="radiant power leaving a surface"),
        ),
    ),
    "Reflectance": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "UNITLESS",
            _NEVER_NEGATIVE.format(what="ratio of two radiant powers"),
        ),
    ),
    "Emissivity": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            1.0,
            "UNITLESS",
            "The part of the radiation of a black body, at the same temperature, that is emitted.",
        ),
    ),
    # Optics of the atmosphere (atmospheric-optics family). QUDT's
    # MassAttenuationCoefficient covers absorption and scattering.
    "Transmittance": KindSpec(
        "ratio",
        delta=False,
        bounds=(0.0, 1.0, "UNITLESS", "The part of a flux that is transmitted."),
    ),
    "MassAttenuationCoefficient": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "M2-PER-KiloGM",
            _NEVER_NEGATIVE.format(what="cross section per mass"),
        ),
    ),
    # The light of the Moon (moonlight family). QUDT declares the
    # foot-candle for LuminousFluxPerArea only.
    "Illuminance": KindSpec(
        "ratio",
        delta=False,
        added_units=("FC",),
        bounds=(
            0.0,
            None,
            "LUX",
            _NEVER_NEGATIVE.format(what="luminous power received"),
        ),
    ),
    "Luminance": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "CD-PER-M2",
            _NEVER_NEGATIVE.format(what="luminous power per area and solid angle"),
        ),
    ),
    # The lights of a runway or of a ship (visibility family).
    "LuminousIntensity": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "CD",
            _NEVER_NEGATIVE.format(what="luminous power per solid angle"),
        ),
        checked="2026-12-30",
    ),
    "SpectralIrradiance": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "W-PER-M2-NanoM",
            _NEVER_NEGATIVE.format(what="radiant power received"),
        ),
    ),
    # Radiation of the sky (sky-radiation family): the precipitable water,
    # and the photons of photosynthesis.
    "MassPerArea": KindSpec("ratio", delta=False),
    "PhotosyntheticPhotonFluxDensity": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "MicroMOL-PER-M2-SEC",
            _NEVER_NEGATIVE.format(what="number of photons received"),
        ),
    ),
    # Multispectral images (multispectral family). QUDT 3.5.5 describes
    # ReflectanceFactor in words as a reflectance; its LaTeX definition, the
    # flux reflected in a cone over that of a perfect diffuser, is the one
    # used here, that of Nicodemus et al. (1977).
    "ReflectanceFactor": KindSpec("ratio", delta=False, checked="2026-12-29"),
    # ISO 2533: the speed of sound (equation 21), the dynamic viscosity of
    # Sutherland (22), the kinematic viscosity (23) and the thermal
    # conductivity (24) of air. CF names the speed of sound by its medium.
    "SpeedOfSound": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(
            ("speed_of_sound_in_air", "narrow"),
            ("speed_of_sound_in_sea_water", "narrow"),
        ),
    ),
    "DynamicViscosity": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "PA-SEC",
            "Never negative: viscous dissipation produces entropy (second law).",
        ),
    ),
    "KinematicViscosity": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "M2-PER-SEC",
            "Never negative: viscous dissipation produces entropy (second law).",
        ),
    ),
    "ThermalConductivity": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "W-PER-M-K",
            "Never negative: heat flows from hot to cold (second law).",
        ),
    ),
    # The IFS: the parent of the square of the Brunt-Vaisala frequency
    # (catalog), in s-2.
    "InverseSquareTime": KindSpec("ratio", delta=False),
    # The IFS: the extinction coefficient of its visibility, in m-1;
    # QUDT's LinearAttenuationCoefficient, narrower, declares no unit.
    "AttenuationCoefficient": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "PER-M",
            "An attenuation, never negative in a passive medium.",
        ),
    ),
    # Under which QUDT organizes the gradient of radio refractivity.
    "InverseLength": KindSpec("ratio", delta=False),
    # dN/dh, in N-units per metre (Fairall et al. 1978), h increasing
    # upward: organized under InverseLength, not commensurable with its
    # other children. A local kind of nomogram,
    # VerticalRadioRefractivityGradient, until QUDT 3.5.4
    # (qudt/qudt-public-repo#1613).
    "RefractivityGradient": KindSpec("ratio", delta=False),
    # Surface fluxes of the IFS and of Large and Yeager (2004), signed as
    # their sources write them: the parent of the sensible heat flux
    # (catalog), in W/m2; of the magnitude of the surface stress
    # (catalog), in Pa.
    "HeatFluxDensity": KindSpec("ratio", delta=False),
    # The parent of the flux of water vapour (catalog), in kg m-2 s-1, since
    # QUDT 3.5.4 labels it in English (qudt/qudt-public-repo#1614).
    "MassFluxDensity": KindSpec("ratio", delta=False),
    "Stress": KindSpec("ratio", delta=False),
    # A heat flux density over rho c_p, in K m/s: the flux of the Obukhov
    # length and of the convective velocity scale w* of the IFS (CY49R1,
    # Part IV, equations 3.10, 3.19 and 3.20). A provisional kind until
    # QUDT 3.5.4 (qudt/qudt-public-repo#1612).
    "KinematicHeatFlux": KindSpec("ratio", delta=False),
    # The criterion of contrail formation (Schumann 1996): the overall
    # propulsion efficiency eta = F V / (Q m_F), of the thrust F, the true
    # air speed V, the heating value Q of the fuel and its mass flow rate
    # m_F (equation 1). Efficiency is the parent of the overall propulsion
    # efficiency (catalog), HeatingValue of the lower heating value
    # (catalog), in MJ/kg; Force and MassPerTime keep the lineage of
    # Thrust and MassFlowRate.
    "Efficiency": KindSpec("ratio", delta=False),
    "HeatingValue": KindSpec("ratio", delta=False),
    "Force": KindSpec("ratio", delta=False),
    "Thrust": KindSpec("ratio", delta=False),
    "MassPerTime": KindSpec("ratio", delta=False),
    "MassFlowRate": KindSpec("ratio", delta=False),
    # The slope G of the mixing line in a diagram of water vapour partial
    # pressure versus temperature, in Pa/K (Schumann 1996, equation 8;
    # Gierens 2021, equation 1), and de_s/dT, the slope of a saturation
    # vapour pressure curve: the slope the mixing line takes at the
    # threshold temperature of contrail formation (Schumann 1996, equation
    # 10), the Delta of Penman-Monteith (FAO-56, equation 13, in kPa/K).
    # Provisional kinds of nomogram until QUDT 3.5.5
    # (qudt/qudt-public-repo#1621 and #1622).
    "MixingLineSlope": KindSpec("ratio", delta=False),
    "SaturationVapourPressureSlope": KindSpec("ratio", delta=False),
    # The black body (radiation family). QUDT defines SpectralRadiance and
    # SpectralEmittance per unit wavelength only: a radiance per unit
    # frequency or wavenumber, of another dimension, feeds neither. QUDT
    # gives Wavenumber the unit m-1 only in 3.5.5; spectroscopy writes cm-1.
    "PowerPerAreaAngle": KindSpec("ratio", delta=False),
    "Radiance": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "W-PER-M2-SR",
            _NEVER_NEGATIVE.format(what="radiant power emitted or received"),
        ),
        checked="2026-12-29",
    ),
    "SpectralRadiance": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("toa_outgoing_radiance_per_unit_wavelength", "narrow"),),
        checked="2026-12-29",
    ),
    "SpectralEmittance": KindSpec(
        "ratio",
        delta=False,
        added_units=("W-PER-M2-MicroM",),
        bounds=(
            0.0,
            None,
            "W-PER-M2-M",
            _NEVER_NEGATIVE.format(what="radiant power emitted"),
        ),
        checked="2026-12-29",
    ),
    # Net fluxes, signed (surface-radiation family): QUDT declares the
    # MJ m-2 d-1 of FAO-56 for Irradiance only.
    "PowerPerArea": KindSpec("ratio", delta=False, added_units=("MegaJ-PER-M2-DAY",)),
    "RadiantExitance": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "W-PER-M2",
            _NEVER_NEGATIVE.format(what="radiant power emitted"),
        ),
        checked="2026-12-29",
    ),
    "Wavelength": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("radiation_wavelength", "narrow"),),
        bounds=(0.0, None, "M", _NEVER_NEGATIVE.format(what="wavelength")),
        checked="2026-12-29",
    ),
    "Wavenumber": KindSpec(
        "ratio",
        delta=False,
        added_units=("PER-CentiM",),
        bounds=(0.0, None, "PER-M", _NEVER_NEGATIVE.format(what="wavenumber")),
        checked="2026-12-29",
    ),
    "Frequency": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("radiation_frequency", "narrow"),),
        bounds=(0.0, None, "HZ", _NEVER_NEGATIVE.format(what="frequency")),
        checked="2026-12-29",
    ),
    # The parent of the rate of precipitation (rain family), of the rainfall
    # intensity, evapotranspiration, infiltration and hydraulic conductivity
    # (hydrology), in units of depth per time QUDT gives to Velocity.
    "VolumetricFlux": KindSpec(
        "ratio",
        delta=False,
        added_units=(
            "MilliM-PER-HR",
            "M-PER-SEC",
            "MilliM-PER-DAY",
            "MilliM-PER-YR",
            "M-PER-DAY",
            "CentiM-PER-HR",
            "IN-PER-HR",
        ),
        checked="2026-12-30",
    ),
    # The size of a drop, in mm.
    "Diameter": KindSpec(
        "ratio",
        delta=False,
        added_units=("M", "MilliM"),
        bounds=(0.0, None, "M", _NEVER_NEGATIVE.format(what="length")),
        checked="2026-12-30",
    ),
    # The parent of the specific differential phase of a radar, which adds
    # degree per kilometre to the rad/m of QUDT.
    "PhaseCoefficient": KindSpec(
        "ratio",
        delta=False,
        added_units=("DEG-PER-KiloM",),
        checked="2026-12-30",
    ),
    # The power a radar transmits and the power it receives.
    "Power": KindSpec("ratio", delta=False, checked="2026-12-30"),
    # The parent of the rates at which cloud water turns into rain, in mass
    # per mass of air and per second.
    "InverseTime": KindSpec(
        "ratio", delta=False, added_units=("PER-SEC", "PER-HR"), checked="2026-12-30"
    ),
    # The parent of the rates at which cloud water turns into rain, in mass
    # per volume of air and per second.
    "MassConcentrationRateOfChange": KindSpec(
        "ratio",
        delta=False,
        added_units=("KiloGM-PER-M3-SEC", "GM-PER-M3-SEC"),
        checked="2026-12-30",
    ),
    # The parent of the specific attenuation of a radio wave, in dB/km.
    "Log10RatioPerLength": KindSpec("ratio", delta=False, checked="2026-12-30"),
    # The parent of the kinetic energy of rain per area and depth of water.
    "EnergyDensity": KindSpec("ratio", delta=False, checked="2026-12-30"),
    # Hydrology. The parent of the return period: a time per occurrence, not
    # a duration. QUDT gives it the year per number, not the year.
    "TimePerCount": KindSpec(
        "ratio",
        delta=False,
        added_units=("YR",),
        bounds=(0.0, None, "YR", _NEVER_NEGATIVE.format(what="time per occurrence")),
        checked="2026-12-31",
    ),
    # Catchments and flow cross-sections.
    "Area": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # Discharges, with the kind QUDT puts above.
    "VolumePerTime": KindSpec("ratio", delta=False, checked="2026-12-31"),
    "VolumeFlowRate": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # Water contents and porosities.
    "VolumeFraction": KindSpec(
        "ratio",
        delta=False,
        added_units=("PERCENT", "UNITLESS"),
        bounds=(
            0.0,
            1.0,
            "UNITLESS",
            "A part of a volume over the whole volume, from 0 to 1 by its definition.",
        ),
        checked="2026-12-31",
    ),
    # Transmissivity, discharge per width and soil water diffusivity. QUDT's
    # MoistureDiffusivity is a volume per time (3.5.5), not this.
    "AreaPerTime": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # The intrinsic permeability, not the hydraulic conductivity.
    "HydraulicPermeability": KindSpec(
        "ratio",
        delta=False,
        bounds=(0.0, None, "M2", _NEVER_NEGATIVE.format(what="permeability")),
        checked="2026-12-31",
    ),
    "PermeabilityRatio": KindSpec(
        "ratio",
        delta=False,
        added_units=("UNITLESS",),
        bounds=(0.0, None, "UNITLESS", _NEVER_NEGATIVE.format(what="ratio")),
        checked="2026-12-31",
    ),
    # Slopes and the hydraulic gradient.
    "Gradient": KindSpec(
        "ratio", delta=False, added_units=("UNITLESS",), checked="2026-12-31"
    ),
    # The leaf area index.
    "AreaRatio": KindSpec(
        "ratio", delta=False, added_units=("UNITLESS",), checked="2026-12-31"
    ),
    # The depth of a flow of water and of the sea; positive downward (QUDT, CF).
    "Depth": KindSpec(
        "ratio",
        delta=False,
        cf_standard_names=(("depth", "exact"),),
        checked="2026-12-31",
    ),
    # The response of the stomata to dry air.
    "InversePressure": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # The degree-day factor of snowmelt. QUDT gives it no unit.
    "TemperatureBasedVelocity": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # Soil loss per area and year.
    "MassPerAreaTime": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # The shear stress of a flow on its bed.
    "ShearStress": KindSpec("ratio", delta=False, checked="2026-12-31"),
    "ReynoldsNumber": KindSpec(
        "ratio",
        delta=False,
        bounds=(0.0, None, "UNITLESS", _NEVER_NEGATIVE.format(what="Reynolds number")),
        checked="2026-12-31",
    ),
    # Waves of the sea. The periods of a sea state specialize Period, the
    # dispersion relation holding for any of them.
    "Period": KindSpec(
        "ratio",
        delta=False,
        bounds=(0.0, None, "SEC", _NEVER_NEGATIVE.format(what="duration of a cycle")),
        checked="2026-12-31",
    ),
    # k = 2 pi / L: QUDT 3.5.5 says the reciprocal of the wavelength in words,
    # 2 pi / lambda in its LaTeX definition, used here. Wave guides write m-1.
    "AngularWavenumber": KindSpec(
        "ratio", delta=False, added_units=("PER-M",), checked="2026-12-31"
    ),
    "AngularFrequency": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # The parent of the variance spectral density of the waves. QUDT 3.5.5
    # leaves m2/Hz without a quantity kind (Unknown).
    "AreaTime": KindSpec(
        "ratio", delta=False, added_units=("M2-PER-HZ",), checked="2026-12-31"
    ),
    # The parent of the wave energy flux, per metre of crest.
    "LineicPower": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # Tides: the parent of the speed of a constituent, in degrees per hour;
    # GM of the Earth, the Moon and the Sun.
    "AngularVelocity": KindSpec("ratio", delta=False, checked="2026-12-31"),
    "StandardGravitationalParameter": KindSpec(
        "ratio",
        delta=False,
        bounds=(
            0.0,
            None,
            "M3-PER-SEC2",
            _NEVER_NEGATIVE.format(what="mass times a constant"),
        ),
        checked="2026-12-31",
    ),
    # Sea water: the parent of the sea pressure, 0 at the surface, and of the
    # secant bulk modulus of the equation of state EOS-80. Neither feeds the
    # input of an absolute pressure; QUDT makes its GaugePressure a Pressure.
    "ForcePerArea": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # The thermal expansion of sea water, negative in cold brackish water.
    "CubicExpansionCoefficient": KindSpec("ratio", delta=False, checked="2026-12-31"),
    # The parent of the heat content of a layer of the ocean.
    "EnergyPerArea": KindSpec("ratio", delta=False, checked="2027-01-01"),
    # The parent of the dissipation of turbulent kinetic energy.
    "SpecificPower": KindSpec("ratio", delta=False, checked="2027-01-01"),
    # Sea ice: the parent of its compressive strength, and the freezing
    # degree-days.
    "ForcePerLength": KindSpec("ratio", delta=False, checked="2027-01-01"),
    "TimeTemperature": KindSpec("ratio", delta=False, checked="2027-01-01"),
    # Heat conducted through the soil, the snow and the ice: a resistance
    # (m2 K/W), its inverse, and the heat a volume stores.
    "ThermalInsulance": KindSpec("ratio", delta=False, checked="2027-01-01"),
    "CoefficientOfHeatTransfer": KindSpec("ratio", delta=False, checked="2027-01-01"),
    "VolumetricHeatCapacity": KindSpec("ratio", delta=False, checked="2027-01-01"),
    # The parent of the buoyancy of a parcel of air, signed, which must not
    # feed the acceleration of free fall.
    "Acceleration": KindSpec("ratio", delta=False, checked="2027-01-01"),
    # The parent of the pH of sea water, which the absorption of sound by the
    # boric acid depends on. An interval scale: pH 0 is no absence of acidity.
    # QUDT's unit PH is not kept: a pH is a pure number, and pint reads "pH"
    # as the picohenry.
    "Acidity": KindSpec(
        "interval",
        delta=False,
        added_units=("UNITLESS",),
        offset_units=False,
        checked="2027-01-01",
    ),
}


class LocalUnit(NamedTuple):
    """A unit QUDT does not have, declared by nomogram until it does."""

    label: str
    symbol: str
    dimension_vector: str
    multiplier: float
    ucum: str | None
    pint: str
    #: Quantity kinds, by QUDT local name, the unit is declared for.
    kinds: tuple[str, ...]


#: Provisional quantity kinds, by the local name the pull request adding
#: them to QUDT gives them, with the reason.
LOCAL_KINDS: dict[str, LocalKind] = {
    # The aerodynamic and surface resistances of Penman-Monteith (FAO-56,
    # equation 3), s/m. QUDT declares SEC-PER-M for Pace, a duration per
    # length travelled, which is none of them.
    "TransferResistance": LocalKind(
        label="Transfer Resistance",
        dimension_vector="A0E0L-1I0M0H0T1D0",
        scale_type="ratio",
        delta=False,
        units=("SEC-PER-M",),
        pull_request="https://github.com/qudt/qudt-public-repo/pull/1655",
        opened="2027-01-01",
    ),
    # c_p P / (epsilon lambda), a property of the air (FAO-56, equation 8),
    # kPa/K: added to the slope of the saturation vapour pressure curve, it
    # is not such a slope.
    "PsychrometricConstant": LocalKind(
        label="Psychrometric Constant",
        dimension_vector="A0E0L-1I0M1H-1T-2D0",
        scale_type="ratio",
        delta=False,
        units=("HectoPA-PER-K", "KiloPA-PER-K", "PA-PER-K"),
        pull_request="https://github.com/qudt/qudt-public-repo/pull/1656",
        opened="2027-01-01",
    ),
}

#: Units absent from QUDT, declared by nomogram, with the reason; written
#: as QUDT writes its neighbours (PPM-PER-K, PERCENT-PER-M).
LOCAL_UNITS: dict[str, LocalUnit] = {
    # Gram of water per kilogram of air per kelvin: the moisture the exhaust
    # of an aircraft adds per degree of temperature rise, 0.0336 g kg-1 K-1
    # (Appleman 1953, p. 15), and the contrail factor of Schumann (2000,
    # equation 14), 0.0292 g kg-1 K-1. QUDT 3.5.5 has J-, KiloJ- and
    # MOL-PER-KiloGM-K, not this one; written as PPM-PER-K.
    "GM-PER-KiloGM-K": LocalUnit(
        label="Gram per Kilogram Kelvin",
        symbol="g/(kg·K)",
        dimension_vector="A0E0L0I0M0H-1T0D0",
        multiplier=0.001,
        ucum="g.kg-1.K-1",
        pint="g/kg/K",
        kinds=("InverseTemperature",),
    ),
    # The radar reflectivity factor, a sum of sixth powers of diameters per
    # volume (FMH-11 Part B, equation 5-2). QUDT 3.5.5 has none.
    "MilliM6-PER-M3": LocalUnit(
        label="Millimetre to the Sixth Power per Cubic Metre",
        symbol="mm⁶/m³",
        dimension_vector="A0E0L3I0M0H0T0D0",
        multiplier=1e-18,
        ucum="mm6.m-3",
        pint="mm^6/m^3",
        kinds=("Volume",),
    ),
    # The level of the radar reflectivity factor over 1 mm6/m3, the canonical
    # unit of CF for equivalent_reflectivity_factor. QUDT 3.5.5 has the
    # decibel, not this one; its DeciB_Z is the Z weighting of acoustics.
    # Multiplier 0, as QUDT writes its logarithmic units, and no kind: it is
    # declared by the kind of the reflectivity factor (rain family), not for
    # every volume.
    "DeciBZ": LocalUnit(
        label="Decibel relative to 1 mm⁶/m³",
        symbol="dBZ",
        dimension_vector="A0E0L3I0M0H0T0D0",
        multiplier=0.0,
        ucum=None,
        pint="dBZ",
        kinds=(),
    ),
    # The rate of accretion of Kessler (1995, equation 12). QUDT 3.5.5 has
    # KiloGM- and MilliGM-PER-M3-SEC.
    "GM-PER-M3-SEC": LocalUnit(
        label="Gram per Cubic Metre Second",
        symbol="g/(m³·s)",
        dimension_vector="A0E0L-3I0M1H0T-1D0",
        multiplier=0.001,
        ucum="g.m-3.s-1",
        pint="g/(m^3*s)",
        kinds=("MassConcentrationRateOfChange",),
    ),
    # The specific differential phase of a radar. QUDT 3.5.5 has DEG-PER-M.
    "DEG-PER-KiloM": LocalUnit(
        label="Degree per Kilometre",
        symbol="°/km",
        dimension_vector="A0E0L-1I0M0H0T0D0",
        multiplier=1.7453292519943295e-05,
        ucum="deg.km-1",
        pint="degree/km",
        kinds=("PhaseCoefficient",),
    ),
    # The kinetic energy of rain per hectare and millimetre of water
    # (RUSLE2, equation 3.14).
    "MegaJ-PER-HA-MilliM": LocalUnit(
        label="Megajoule per Hectare Millimetre",
        symbol="MJ/(ha·mm)",
        dimension_vector="A0E0L-1I0M1H0T-2D0",
        multiplier=100000.0,
        ucum="MJ.har-1.mm-1",
        pint="MJ/(hectare*mm)",
        kinds=("EnergyDensity",),
    ),
    # The rainfall intensity of sewer design, 1 L/(s ha) being 0.36 mm/h.
    # QUDT 3.5.5 has none.
    "L-PER-SEC-HA": LocalUnit(
        label="Litre per Second Hectare",
        symbol="L/(s·ha)",
        dimension_vector="A0E0L1I0M0H0T-1D0",
        multiplier=1e-7,
        ucum="L.s-1.har-1",
        pint="L/s/hectare",
        kinds=("VolumetricFlux",),
    ),
    # Snowmelt and daily rain (EM 1110-2-1406, equations 5-19 and 5-20).
    # QUDT 3.5.5 has the inch per hour.
    "IN-PER-DAY": LocalUnit(
        label="Inch per Day",
        symbol="in/d",
        dimension_vector="A0E0L1I0M0H0T-1D0",
        multiplier=0.0254 / 86400,
        ucum="[in_i].d-1",
        pint="inch/day",
        kinds=("VolumetricFlux",),
    ),
    # The transmissivity of aquifers. QUDT 3.5.5 has M2-PER-SEC and -HR.
    "M2-PER-DAY": LocalUnit(
        label="Square Metre per Day",
        symbol="m²/d",
        dimension_vector="A0E0L2I0M0H0T-1D0",
        multiplier=1 / 86400,
        ucum="m2.d-1",
        pint="m^2/day",
        kinds=("AreaPerTime",),
    ),
    # The degree-day factor of snowmelt. QUDT 3.5.5 has none.
    "MilliM-PER-DAY-K": LocalUnit(
        label="Millimetre per Day Kelvin",
        symbol="mm/(d·K)",
        dimension_vector="A0E0L1I0M0H-1T-1D0",
        multiplier=1e-3 / 86400,
        ucum="mm.d-1.K-1",
        pint="mm/day/K",
        kinds=("TemperatureBasedVelocity",),
    ),
    # The response of the stomata to dry air (ECMWF IFS). QUDT 3.5.5 has
    # PER-PA and PER-BAR.
    "PER-HectoPA": LocalUnit(
        label="Reciprocal Hectopascal",
        symbol="hPa⁻¹",
        dimension_vector="A0E0L1I0M-1H0T2D0",
        multiplier=0.01,
        ucum="hPa-1",
        pint="1/hPa",
        kinds=("InversePressure",),
    ),
    # The extinction of light by haze, whose regulations and algorithms are
    # written for it (40 CFR 51.301). QUDT 3.5.5 has PER-M and PER-KiloM.
    "PER-MegaM": LocalUnit(
        label="Reciprocal Megametre",
        symbol="Mm⁻¹",
        dimension_vector="A0E0L-1I0M0H0T0D0",
        multiplier=1e-6,
        ucum="Mm-1",
        pint="1/Mm",
        kinds=("InverseLength", "AttenuationCoefficient"),
    ),
    # The power of waves per metre of crest (WMO-No. 702, 1998, p. 13: J in
    # kW/m). QUDT 3.5.5 has W-PER-M.
    "KiloW-PER-M": LocalUnit(
        label="Kilowatt per Metre",
        symbol="kW/m",
        dimension_vector="A0E0L1I0M1H0T-3D0",
        multiplier=1000.0,
        ucum="kW.m-1",
        pint="kW/m",
        kinds=("LineicPower",),
    ),
}

#: Units kept, by QUDT local name, with their pint expression.
UNITS: dict[str, str] = {
    "K": "K",
    "DEG_C": "degC",
    "DEG_F": "degF",
    "PA": "Pa",
    "HectoPA": "hPa",
    "KiloPA": "kPa",
    # Surface fluxes (boundary-layer family).
    "W-PER-M2": "W/m^2",
    "KiloGM-PER-M2-SEC": "kg/m^2/s",
    "GM-PER-M3": "g/m^3",
    "MicroGM-PER-M3": "ug/m^3",
    # Number concentrations (clouds family).
    "PER-M3": "1/m^3",
    "PER-CentiM3": "1/cm^3",
    "KiloGM-PER-M3": "kg/m^3",
    "GM-PER-KiloGM": "g/kg",
    "KiloGM-PER-KiloGM": "kg/kg",
    "PERCENT": "percent",
    "UNITLESS": "dimensionless",
    "J-PER-KiloGM-K": "J/(kg*K)",
    "PPM": "ppm",
    "PERMILLE": "permille",
    "MilliM_HG": "mmHg",
    "ATM": "atm",
    "MOL-PER-KiloGM": "mol/kg",
    "M": "m",
    "KiloM": "km",
    "KiloGM": "kg",
    "GM": "g",
    "M3": "m^3",
    "L": "L",
    "MOL": "mol",
    # Units of physical constants.
    "J-PER-K": "J/K",
    "J-SEC": "J*s",
    "M-PER-SEC": "m/s",
    "PER-MOL": "1/mol",
    "PER-K": "1/K",
    "J-PER-MOL-K": "J/(mol*K)",
    "W-PER-M2-K4": "W/(m^2*K^4)",
    "KiloGM-PER-MOL": "kg/mol",
    "J-PER-KiloGM": "J/kg",
    # ASHRAE (via PsychroLib): the coefficients of equations 33 and 35.
    "KiloJ-PER-KiloGM": "kJ/kg",
    "KiloJ-PER-KiloGM-K": "kJ/(kg*K)",
    # Vertical coordinates and the hydrostatic atmosphere: gravity, the
    # geopotential (CF writes m2 s-2), temperature gradients, and the foot
    # of pressure altitudes and flight levels.
    "M-PER-SEC2": "m/s^2",
    "M2-PER-SEC2": "m^2/s^2",
    "K-PER-M": "K/m",
    "FT": "ft",
    # Angles: the latitude, in radians where sin or cos take it.
    "RAD": "radian",
    "DEG": "degree",
    # ISO 2533 and the IFS: the viscosities, the thermal conductivity of
    # air, and the square of a frequency.
    "PA-SEC": "Pa*s",
    "M2-PER-SEC": "m^2/s",
    "W-PER-M-K": "W/(m*K)",
    "PER-SEC2": "1/s^2",
    # The IFS: the extinction coefficient of the visibility.
    "PER-M": "1/m",
    "PER-KiloM": "1/km",
    # Paulus (1989), NOSC TD 1596: the wind speed of the evaporation duct
    # height, in knots.
    "KN": "knot",
    # The kinematic heat flux.
    "K-M-PER-SEC": "K*m/s",
    # The vertical gradient of radio refractivity, in N-units per metre.
    "PPM-PER-M": "ppm/m",
    # The criterion of contrail formation: the slopes of the mixing line
    # and of the saturation curves, the thrust, the
    # mass flow rate of the fuel, its heating value and the molar masses of
    # the emission index of water vapour (Schumann 1996, equation 29).
    "PA-PER-K": "Pa/K",
    "HectoPA-PER-K": "hPa/K",
    "KiloPA-PER-K": "kPa/K",
    "N": "N",
    "KiloN": "kN",
    "KiloGM-PER-SEC": "kg/s",
    "MegaJ-PER-KiloGM": "MJ/kg",
    "GM-PER-MOL": "g/mol",
    # The black body: wavelengths, wavenumbers, frequencies, radiances and
    # exitances.
    "MicroM": "um",
    "NanoM": "nm",
    "PER-CentiM": "1/cm",
    "HZ": "Hz",
    "GigaHZ": "GHz",
    "TeraHZ": "THz",
    "W-PER-M2-SR": "W/(m^2*sr)",
    "W-PER-M2-M-SR": "W/(m^2*m*sr)",
    "W-PER-M2-MicroM-SR": "W/(m^2*um*sr)",
    "W-PER-M2-M": "W/(m^2*m)",
    "W-PER-M2-MicroM": "W/(m^2*um)",
    # The Sun: times, the astronomical unit, and the energy received in a
    # day (FAO-56).
    "SEC": "s",
    "SEC-PER-M": "s/m",
    "MIN": "min",
    "HR": "h",
    "DAY": "day",
    "AU": "astronomical_unit",
    "MegaJ-PER-M2-DAY": "MJ/(m^2*day)",
    # Optics: mass extinction coefficients and phase functions.
    "M2-PER-KiloGM": "m^2/kg",
    "M2-PER-GM": "m^2/g",
    "M3-PER-KiloGM": "m^3/kg",
    "PER-SR": "1/sr",
    # The light of the Moon: illuminances and luminances, in the units of
    # Krisciunas and Schaefer (1991) too, and the irradiance of a band.
    "LUX": "lux",
    "FC": "lumen/ft^2",
    "CD-PER-M2": "cd/m^2",
    "LA": "lambert",
    "SR": "sr",
    "W-PER-M2-NanoM": "W/(m^2*nm)",
    # The precipitable water, and photons.
    "KiloGM-PER-M2": "kg/m^2",
    "GM-PER-CentiM2": "g/cm^2",
    # The liquid water path of a cloud.
    "GM-PER-M2": "g/m^2",
    "MicroMOL-PER-M2-SEC": "umol/(m^2*s)",
    # Rain and weather radar (rain family).
    "MilliM": "mm",
    "PER-MilliM": "1/mm",
    "MilliM-PER-HR": "mm/hour",
    "PER-SEC": "1/s",
    "W": "W",
    "J-PER-M3": "J/m^3",
    "KiloGM-PER-M3-SEC": "kg/(m^3*s)",
    "DeciB": "dB",
    "DeciB-PER-KiloM": "dB/km",
    # Lights and their range (visibility family).
    "CD": "cd",
    "MI_N": "nautical_mile",
    # Hydrology. The year of QUDT is the Julian one, 365.25 days, as pint's.
    "YR": "year",
    "CentiM": "cm",
    "IN": "inch",
    "M2": "m^2",
    "HA": "hectare",
    "KiloM2": "km^2",
    "MI2": "mile^2",
    "M3-PER-SEC": "m^3/s",
    "M3-PER-DAY": "m^3/day",
    "L-PER-SEC": "L/s",
    "FT3-PER-SEC": "foot^3/s",
    "FT-PER-SEC": "foot/s",
    "MilliM-PER-DAY": "mm/day",
    "MilliM-PER-YR": "mm/year",
    "M-PER-DAY": "m/day",
    "CentiM-PER-HR": "cm/hour",
    "IN-PER-HR": "inch/hour",
    "M3-PER-M3": "m^3/m^3",
    "M2-PER-M2": "m^2/m^2",
    "M-PER-M": "m/m",
    "PER-HR": "1/hour",
    "PER-PA": "1/Pa",
    "TONNE-PER-HA": "tonne/hectare",
    "TONNE-PER-HA-YR": "tonne/hectare/year",
    # The sea: waves, tides, pressure counted from the surface, heat, ice.
    "RAD-PER-M": "radian/m",
    "RAD-PER-SEC": "radian/s",
    "M2-PER-HZ": "m^2/Hz",
    "W-PER-M": "W/m",
    "KiloHZ": "kHz",
    "DEG-PER-HR": "degree/hour",
    "M3-PER-SEC2": "m^3/s^2",
    "BAR": "bar",
    "DeciBAR": "dbar",
    "J-PER-M2": "J/m^2",
    "W-PER-M2-K": "W/(m^2*K)",
    "M2-K-PER-W": "m^2*K/W",
    "J-PER-M3-K": "J/(m^3*K)",
    "MegaJ-PER-M2": "MJ/m^2",
    "GigaJ-PER-M2": "GJ/m^2",
    "W-PER-KiloGM": "W/kg",
    "N-PER-M": "N/m",
    "KiloN-PER-M": "kN/m",
    "K-DAY": "K*day",
    "MilliGM-PER-M3": "mg/m^3",
}

#: Date the links of a unit added after the extraction date of the
#: others were read; the extraction date for the others.
UNITS_CHECKED: dict[str, str] = dict.fromkeys(
    (
        "MicroM",
        "NanoM",
        "PER-CentiM",
        "HZ",
        "GigaHZ",
        "TeraHZ",
        "W-PER-M2-SR",
        "W-PER-M2-M-SR",
        "W-PER-M2-MicroM-SR",
        "W-PER-M2-M",
        "W-PER-M2-MicroM",
        "SEC",
        "MIN",
        "HR",
        "DAY",
        "AU",
        "MegaJ-PER-M2-DAY",
        "M2-PER-KiloGM",
        "PER-SR",
        "LUX",
        "FC",
        "CD-PER-M2",
        "LA",
        "SR",
        "W-PER-M2-NanoM",
        "KiloGM-PER-M2",
        "GM-PER-CentiM2",
        "GM-PER-M2",
        "MicroMOL-PER-M2-SEC",
    ),
    "2026-12-29",
) | dict.fromkeys(
    (
        "MicroGM-PER-M3",
        "PER-M3",
        "PER-CentiM3",
        "MilliM",
        "PER-MilliM",
        "MilliM-PER-HR",
        "PER-SEC",
        "W",
        "J-PER-M3",
        "KiloGM-PER-M3-SEC",
        "DeciB",
        "DeciB-PER-KiloM",
        "CD",
        "MI_N",
    ),
    "2026-12-30",
)
UNITS_CHECKED |= dict.fromkeys(
    (
        "YR",
        "CentiM",
        "IN",
        "M2",
        "HA",
        "KiloM2",
        "MI2",
        "M3-PER-SEC",
        "M3-PER-DAY",
        "L-PER-SEC",
        "FT3-PER-SEC",
        "FT-PER-SEC",
        "MilliM-PER-DAY",
        "MilliM-PER-YR",
        "M-PER-DAY",
        "CentiM-PER-HR",
        "IN-PER-HR",
        "M3-PER-M3",
        "M2-PER-M2",
        "M-PER-M",
        "PER-HR",
        "PER-PA",
        "TONNE-PER-HA",
        "TONNE-PER-HA-YR",
    ),
    "2026-12-31",
)
UNITS_CHECKED |= dict.fromkeys(
    (
        "RAD-PER-M",
        "RAD-PER-SEC",
        "M2-PER-HZ",
        "W-PER-M",
        "KiloHZ",
        "DEG-PER-HR",
        "M3-PER-SEC2",
        "BAR",
        "DeciBAR",
    ),
    "2026-12-31",
)
UNITS_CHECKED |= dict.fromkeys(
    (
        "J-PER-M2",
        "MegaJ-PER-M2",
        "GigaJ-PER-M2",
        "W-PER-KiloGM",
        "N-PER-M",
        "KiloN-PER-M",
        "K-DAY",
        "MilliGM-PER-M3",
        "W-PER-M2-K",
        "M2-K-PER-W",
        "J-PER-M3-K",
    ),
    "2027-01-01",
)

#: CF standard names of conventional scales (catalog `[scales]`), kept
#: in the frozen subset so that the catalog can check them.
SCALE_CF_NAMES: tuple[str, ...] = (
    "sea_water_knudsen_salinity",
    "sea_water_cox_salinity",
    "sea_water_practical_salinity",
    "sea_water_reference_salinity",
    "sea_water_absolute_salinity",
)

#: CF standard names of the quantity kinds the catalog declares (catalog
#: `[kinds]`), kept in the frozen subset so that the catalog can check
#: them.
LOCAL_KIND_CF_NAMES: tuple[str, ...] = (
    "virtual_temperature",
    "air_potential_temperature",
    "air_equivalent_potential_temperature",
    "mole_fraction_of_water_vapor_in_air",
    "sea_water_salinity",
    "surface_altitude",
    # Vertical coordinates (atmosphere family).
    "atmosphere_layer_thickness_expressed_as_geopotential_height_difference",
    "surface_air_pressure",
    "air_pressure_at_mean_sea_level",
    "height_above_reference_ellipsoid",
    "geoid_height_above_reference_ellipsoid",
    "latitude",
    # Static stability (ECMWF IFS).
    "square_of_brunt_vaisala_frequency_in_air",
    # Surface layer (boundary-layer family, ECMWF IFS).
    "atmosphere_obukhov_length",
    "magnitude_of_surface_friction_velocity_in_air",
    "surface_roughness_length_for_momentum_in_air",
    "surface_roughness_length_for_heat_in_air",
    "surface_roughness_length_for_humidity_in_air",
    "surface_drag_coefficient_for_momentum_in_air",
    "surface_drag_coefficient_for_heat_in_air",
    "sea_ice_area_fraction",
    "visibility_in_air",
    # Surface fluxes, positive downward as the IFS and Large and Yeager
    # (2004) write them.
    "surface_downward_sensible_heat_flux",
    "surface_downward_latent_heat_flux",
    "magnitude_of_surface_downward_stress",
    # The brightness temperature (radiation family).
    "brightness_temperature",
    "toa_brightness_temperature",
    # The Sun (sun-moon-geometry family).
    "longitude",
    "distance_from_sun",
    "solar_irradiance",
    "toa_incoming_shortwave_flux",
    # The balance at the top of the atmosphere (surface-radiation family).
    "toa_outgoing_shortwave_flux",
    "toa_outgoing_longwave_flux",
    "toa_net_downward_shortwave_flux",
    "toa_net_downward_longwave_flux",
    "toa_net_downward_radiative_flux",
    "planetary_albedo",
    "atmosphere_net_rate_of_absorption_of_shortwave_energy",
    "atmosphere_net_rate_of_absorption_of_longwave_energy",
    # The Sun (sun-moon-geometry family), continued.
    "solar_azimuth_angle",
    "solar_elevation_angle",
    "angle_of_incidence",
    "ground_slope_angle",
    "ground_slope_direction",
    # Radiation at the surface (surface-radiation family).
    "surface_downwelling_shortwave_flux_in_air",
    "surface_downwelling_shortwave_flux_in_air_assuming_clear_sky",
    "surface_direct_along_beam_shortwave_flux_in_air",
    "surface_diffuse_downwelling_shortwave_flux_in_air",
    "surface_upwelling_shortwave_flux_in_air",
    "surface_net_downward_shortwave_flux",
    "surface_albedo",
    "surface_downwelling_longwave_flux_in_air",
    "surface_downwelling_longwave_flux_in_air_assuming_clear_sky",
    "surface_upwelling_longwave_flux_in_air",
    "surface_net_downward_longwave_flux",
    "surface_net_upward_longwave_flux",
    "surface_net_downward_radiative_flux",
    "surface_longwave_emissivity",
    "cloud_area_fraction",
    "duration_of_sunshine",
    # Optics of the atmosphere (atmospheric-optics family).
    "atmosphere_optical_thickness_due_to_ambient_aerosol_particles",
    "optical_thickness_of_atmosphere_layer_due_to_ambient_aerosol_particles",
    "atmosphere_absorption_optical_thickness_due_to_ambient_aerosol_particles",
    "single_scattering_albedo_in_air_due_to_ambient_aerosol_particles",
    "asymmetry_factor_of_ambient_aerosol_particles",
    "angstrom_exponent_of_ambient_aerosol_in_air",
    "atmosphere_optical_thickness_due_to_cloud",
    "atmosphere_mass_content_of_cloud_liquid_water",
    "effective_radius_of_cloud_liquid_water_particles",
    "convective_cloud_longwave_emissivity",
    # Radiation of the sky (sky-radiation family).
    "atmosphere_mass_content_of_water_vapor",
    "surface_downwelling_photosynthetic_radiative_flux_in_air",
    # Multispectral images (multispectral family).
    "toa_bidirectional_reflectance",
    "surface_bidirectional_reflectance",
    "solar_irradiance_per_unit_wavelength",
    "normalized_difference_vegetation_index",
    # The temperature of the land (land-surface-temperature family).
    "surface_temperature",
    "surface_skin_temperature",
    "vegetation_area_fraction",
    # Clouds (clouds family).
    "mass_concentration_of_cloud_liquid_water_in_air",
    "mass_concentration_of_rain_in_air",
    "mass_fraction_of_cloud_liquid_water_in_air",
    "mass_fraction_of_cloud_ice_in_air",
    "mass_fraction_of_cloud_condensed_water_in_air",
    "mass_fraction_of_liquid_precipitation_in_air",
    "mass_fraction_of_snow_in_air",
    "mass_fraction_of_water_in_air",
    "number_concentration_of_cloud_liquid_water_particles_in_air",
    "number_concentration_of_ice_crystals_in_air",
    "number_concentration_of_ambient_aerosol_particles_in_air",
    "effective_radius_of_stratiform_cloud_ice_particles",
    "volume_extinction_coefficient_of_radiative_flux_in_air_due_to_cloud_particles",
    "cloud_area_fraction_in_atmosphere_layer",
    # The angle of view (land-surface-temperature family).
    "sensor_zenith_angle",
    # Rain (rain family).
    "lwe_precipitation_rate",
    "rainfall_rate",
    "lwe_snowfall_rate",
    "equivalent_reflectivity_factor",
    # Hydrology.
    "lwe_thickness_of_precipitation_amount",
    "thickness_of_rainfall_amount",
    "water_volume_transport_in_river_channel",
    "lwe_water_evaporation_rate",
    "water_vapor_saturation_deficit_in_air",
    "downward_heat_flux_at_ground_level_in_soil",
    "sea_floor_sediment_grain_size",
    "water_surface_height_above_reference_datum",
    "volume_fraction_of_condensed_water_in_soil",
    "volume_fraction_of_water_in_soil_at_saturation",
    "volume_fraction_of_condensed_water_in_soil_at_field_capacity",
    "volume_fraction_of_condensed_water_in_soil_at_wilting_point",
    "soil_hydraulic_conductivity_at_saturation",
    "mass_content_of_water_in_soil_layer",
    "surface_runoff_amount",
    "leaf_area_index",
    "lwe_thickness_of_snowfall_amount",
    "surface_snow_density",
    "surface_snow_thickness",
    "lwe_thickness_of_surface_snow_amount",
    "root_depth",
    "canopy_height",
    "runoff_amount",
    "subsurface_runoff_amount",
    "lwe_thickness_of_convective_precipitation_amount",
    "lwe_thickness_of_stratiform_precipitation_amount",
    "lwe_convective_precipitation_rate",
    "lwe_stratiform_precipitation_rate",
    "lwe_convective_snowfall_rate",
    "lwe_stratiform_snowfall_rate",
    "lwe_thickness_of_water_evaporation_amount",
    "water_evapotranspiration_flux",
    "water_potential_evaporation_amount",
    "water_potential_evapotranspiration_amount",
    "lwe_thickness_of_canopy_water_amount",
    # The sea.
    "sea_surface_wave_significant_height",
    "sea_surface_wave_mean_height",
    "sea_surface_wave_mean_height_of_highest_tenth",
    "sea_surface_wave_maximum_height",
    "sea_surface_wave_mean_period",
    "sea_surface_wave_significant_period",
    "sea_surface_wave_period_at_variance_spectral_density_maximum",
    "sea_surface_wave_mean_period_from_variance_spectral_density_first_frequency_moment",
    "sea_surface_wave_mean_period_from_variance_spectral_density_second_frequency_moment",
    "sea_surface_wave_mean_period_from_variance_spectral_density_inverse_frequency_moment",
    "sea_surface_wave_frequency_at_variance_spectral_density_maximum",
    "sea_surface_wave_variance_spectral_density",
    "sea_surface_wave_energy_flux",
    "sea_surface_wave_maximum_steepness",
    "sea_surface_wave_stokes_drift_speed",
    "sea_floor_depth_below_sea_surface",
    "sea_water_density",
    "sea_water_pressure_due_to_sea_water",
    "freezing_temperature_of_sea_water",
    "sea_water_conservative_temperature",
    "square_of_brunt_vaisala_frequency_in_sea_water",
    "tidal_sea_surface_height_above_lowest_astronomical_tide",
    "coriolis_parameter",
    "ocean_vertical_momentum_diffusivity",
    "ocean_vertical_heat_diffusivity",
    "richardson_number_in_sea_water",
    "ocean_mixed_layer_thickness",
    "specific_turbulent_kinetic_energy_dissipation_in_sea_water",
    "integral_wrt_depth_of_sea_water_conservative_temperature_expressed_as_heat_content",
    "integral_wrt_depth_of_sea_water_potential_temperature_expressed_as_heat_content",
    "steric_change_in_sea_surface_height",
    "surface_geostrophic_eastward_sea_water_velocity",
    "surface_geostrophic_northward_sea_water_velocity",
    "mass_concentration_of_chlorophyll_in_sea_water",
    "secchi_depth_of_sea_water",
    "sea_ice_thickness",
    "compressive_strength_of_sea_ice",
    "sea_surface_skin_temperature",
    "sea_surface_subskin_temperature",
    "sea_water_potential_temperature",
    "sea_surface_height_above_geoid",
    "global_average_steric_sea_level_change",
    "sea_water_speed_due_to_ekman_drift",
    "ocean_momentum_xy_laplacian_diffusivity",
    "mass_concentration_of_chlorophyll_a_in_sea_water",
    "volume_attenuation_coefficient_of_downwelling_radiative_flux_in_sea_water",
    "volume_absorption_coefficient_of_radiative_flux_in_sea_water",
    "volume_backwards_scattering_coefficient_of_radiative_flux_in_sea_water",
    "surface_ratio_of_upwelling_radiance_emerging_from_sea_water_to_downwelling_radiative_flux_in_air",
    "aerodynamic_resistance",
    "canopy_resistance_to_evapotranspiration",
    "stomatal_resistance_to_transpiration_assuming_fully_open",
    # The heat in the soil, and the air that rises.
    "soil_thermal_conductivity",
    "surface_upward_latent_heat_flux",
    "atmosphere_lifting_condensation_level",
    "air_pseudo_equivalent_potential_temperature",
    "wet_bulb_potential_temperature",
    "mass_content_of_water_vapor_in_atmosphere_layer",
    "atmosphere_convective_available_potential_energy",
    "atmosphere_convective_inhibition",
    "atmosphere_stability_k_index",
    "atmosphere_stability_total_totals_index",
    "atmosphere_stability_showalter_index",
    "temperature_difference_between_ambient_air_and_air_lifted_adiabatically",
    "wind_from_direction",
    # The absorption of sound in the sea.
    "sea_water_ph_reported_on_total_scale",
    # The vertical coordinates of an ocean model.
    "ocean_sigma_coordinate",
    "ocean_s_coordinate",
    "ocean_s_coordinate_g1",
    "ocean_s_coordinate_g2",
)

#: Labels nomogram displays instead of QUDT's, with the reason.
LABELS: dict[str, str] = {
    # QUDT 3.5.5 labels these two kinds "Measurement Unit of Spectral ...",
    # the label of a unit, not of a quantity kind.
    "SpectralRadiance": "Spectral Radiance",
    "SpectralEmittance": "Spectral Emittance",
}

#: Symbols nomogram displays instead of QUDT's, with the reason.
SYMBOLS: dict[str, str] = {
    # QUDT wrote "PPM" until 3.5.4, which writes "ppm" as the SI Brochure
    # (9th ed., 5.4.7), ITU-R P.453 (its N_wet in ppm) and UCUM ("[ppm]")
    # do: kept as a guard.
    "PPM": "ppm",
    # QUDT wrote the CJK sign U+4E00 until 3.5.4, a deliberate choice
    # (qudt/qudt-public-repo#712, where "1" and "-" were proposed), and
    # writes 1 since, the symbol the SI Brochure (9th ed., 2.3.3 and 5.4.7)
    # gives the unit one, rarely written: kept as a guard.
    "UNITLESS": "1",
    # QUDT writes "/mol"; the SI Brochure (9th ed., table 1) writes mol⁻¹,
    # as does UCUM ("mol-1").
    "PER-MOL": "mol⁻¹",
    # Likewise "/K" for QUDT, K⁻¹ for the SI Brochure.
    "PER-K": "K⁻¹",
    # QUDT writes "L" for the lambert, the symbol of the litre; its
    # description gives Lb too.
    "LA": "Lb",
    # And "/s²" for QUDT, s⁻² for the SI Brochure.
    "PER-SEC2": "s⁻²",
    # And "/m³" and "/cm³", m⁻³ and cm⁻³ for the SI Brochure.
    "PER-M3": "m⁻³",
    "PER-CentiM3": "cm⁻³",
    # And "/mm" and "/s", mm⁻¹ and s⁻¹ for the SI Brochure.
    "PER-MilliM": "mm⁻¹",
    "PER-SEC": "s⁻¹",
    # And "/h" and "/Pa", h⁻¹ and Pa⁻¹ for the SI Brochure.
    "PER-HR": "h⁻¹",
    "PER-PA": "Pa⁻¹",
}

#: QUDT's ``wikidataMatch`` is a plain annotation, not a SKOS mapping
#: property: its links are imported as close matches.
WIKIDATA_RELATION = "close"
#: QUDT's ``siExactMatch`` names the same unit or quantity in the SI
#: Digital Framework of the BIPM: its links are imported as exact matches.
SI_RELATION = "exact"

#: UDUNITS names CF gives to angles of a direction: latitudes are in
#: degree_north, longitudes in degree_east (CF conventions, 4.1 and 4.2).
_UDUNITS_ALIASES: dict[str, str] = {"degree_north": "degree", "degree_east": "degree"}

#: Scale factors CF writes as canonical units, as the pint units they are.
_UDUNITS_SCALES: dict[str, str] = {"1e-3": "permille", "1e-6": "ppm"}

_UDUNITS_FACTOR = re.compile(r"^([A-Za-z]+)(-?\d+)?$")
_UDUNITS_NUMBER = re.compile(r"^\d+(\.\d+)?([eE]-?\d+)?$")


def udunits_to_pint(expression: str) -> str:
    """Translate a CF canonical unit (UDUNITS syntax) into a pint expression.

    Only the syntax of CF canonical units is handled: factors separated by
    spaces, each a unit symbol with an optional integer exponent
    (``kg m-3``) or a number (``1e-3``), or ``1`` for dimensionless.

    Parameters
    ----------
    expression : str
        The canonical unit, for example ``"kg m-3"``.

    Returns
    -------
    str
        The pint expression, for example ``"kg * m ** -3"``.

    Raises
    ------
    ValueError
        If a factor is outside the handled syntax.
    """
    if expression.strip() == "1":
        return "dimensionless"
    factors = []
    for factor in expression.split():
        factor = _UDUNITS_ALIASES.get(factor, factor)
        if _UDUNITS_NUMBER.match(factor):
            # A scale factor, written as the pint unit it is, since a pint
            # unit has no numeric factor: 1e-3 is the per mille.
            if factor not in _UDUNITS_SCALES:
                msg = f"unsupported UDUNITS scale factor: {factor!r}"
                raise ValueError(msg)
            factors.append(_UDUNITS_SCALES[factor])
            continue
        match = _UDUNITS_FACTOR.match(factor)
        if match is None:
            msg = f"unsupported UDUNITS factor: {factor!r}"
            raise ValueError(msg)
        symbol, exponent = match.groups()
        factors.append(symbol if exponent is None else f"{symbol} ** {exponent}")
    return " * ".join(factors)


def _value(graph: Graph, subject: URIRef, predicate: URIRef) -> str | None:
    values = sorted(str(o) for o in graph.objects(subject, predicate))
    return values[0] if values else None


def _local(iri: str | None) -> str | None:
    return None if iri is None else iri.rstrip("/").rsplit("/", 1)[-1]


def _english_label(graph: Graph, subject: URIRef) -> str:
    labels = list(graph.objects(subject, RDFS_LABEL))
    english = [str(o) for o in labels if getattr(o, "language", None) == "en"]
    plain = [str(o) for o in labels if getattr(o, "language", None) is None]
    candidates = sorted(english) or sorted(plain)
    if not candidates:
        msg = f"no label for {subject}"
        raise ValueError(msg)
    return candidates[0]


def _matches(graph: Graph, subject: URIRef, date: str) -> list[dict[str, str]]:
    """The Wikidata and SI links QUDT gives an entry, read at ``date``."""
    found = [
        {"target": target, "relation": WIKIDATA_RELATION, "verified": date}
        for target in sorted(str(o) for o in graph.objects(subject, QUDT.wikidataMatch))
    ]
    found += [
        {"target": target, "relation": SI_RELATION, "verified": date}
        for target in sorted(str(o) for o in graph.objects(subject, QUDT.siExactMatch))
    ]
    return found


def _require(graph: Graph, subject: URIRef) -> None:
    if (subject, None, None) not in graph:
        msg = f"not found in the source: {subject}"
        raise ValueError(msg)


def unit_kinds(graph: Graph) -> dict[str, set[str]]:
    """Quantity kinds each selected unit is declared for in QUDT."""
    kinds: dict[str, set[str]] = {}
    for name in UNITS:
        subject = UNIT[name]
        declared = set(graph.objects(subject, QUDT.unitForQuantityKind))
        declared |= set(graph.objects(subject, QUDT.hasQuantityKind))
        kinds[name] = {str(_local(str(k))) for k in declared}
    for name, local in LOCAL_UNITS.items():
        kinds[name] = set(local.kinds)
    return kinds


def ancestors(graph: Graph, name: str) -> set[str]:
    """Quantity kinds that ``name`` specializes, directly or not."""
    found: set[str] = set()
    pending = [name]
    while pending:
        parent = _local(_value(graph, QK[pending.pop()], QUDT.specializationOf))
        if parent is not None and parent not in found:
            found.add(parent)
            pending.append(parent)
    return found


def extract_units(graph: Graph, date: str) -> dict[str, dict[str, Any]]:
    """Extract the selected units from the QUDT units graph."""
    units: dict[str, dict[str, Any]] = {}
    for name, pint_expression in UNITS.items():
        subject = UNIT[name]
        _require(graph, subject)
        multiplier = _value(graph, subject, QUDT.conversionMultiplier)
        offset = _value(graph, subject, QUDT.conversionOffset)
        units[name] = {
            "iri": str(subject),
            "label": _english_label(graph, subject),
            "symbol": SYMBOLS.get(name, _value(graph, subject, QUDT.symbol)),
            "dimension_vector": _local(_value(graph, subject, QUDT.hasDimensionVector)),
            "multiplier": float(multiplier) if multiplier is not None else 1.0,
            "offset": float(offset) if offset is not None else 0.0,
            "ucum": _value(graph, subject, QUDT.ucumCode),
            "udunits": _value(graph, subject, QUDT.udunitsCode),
            "pint": pint_expression,
            "matches": _matches(graph, subject, UNITS_CHECKED.get(name, date)),
        }
    for name, local in LOCAL_UNITS.items():
        if (UNIT[name], None, None) in graph:
            msg = f"{name} is now in QUDT: remove it from LOCAL_UNITS"
            raise ValueError(msg)
        units[name] = {
            "iri": None,
            "label": local.label,
            "symbol": local.symbol,
            "dimension_vector": local.dimension_vector,
            "multiplier": local.multiplier,
            "offset": 0.0,
            "ucum": local.ucum,
            "udunits": None,
            "pint": local.pint,
            "matches": [],
        }
    return units


def extract_kinds(
    graph: Graph,
    units: dict[str, dict[str, Any]],
    declared: dict[str, set[str]],
    date: str,
) -> dict[str, dict[str, Any]]:
    """Extract the selected quantity kinds from the QUDT quantity kinds graph.

    QUDT declares units for general kinds (``DEG_C`` for ``Temperature``),
    so a unit applies to a kind when it is declared for that kind or for
    one it specializes. nomogram then applies its scale rule: offset units
    only for interval-scale kinds, multiplicative units only for the
    others. Without it, QUDT would make ``DEG_C`` applicable to the
    thermodynamic temperature. A kind may set ``offset_units`` when its
    scale's zero comes from a reference surface rather than from the unit
    (an altitude is on an interval scale, in metres), or to take both
    (the dew point, in degC or in K).
    """
    kinds: dict[str, dict[str, Any]] = {}
    for name, spec in KINDS.items():
        subject = QK[name]
        _require(graph, subject)
        lineage = {name} | ancestors(graph, name)
        astray = sorted(set(spec.never_feeds) - lineage)
        if astray:
            msg = f"never_feeds of {name}: {', '.join(astray)} is not a kind it specializes"
            raise ValueError(msg)
        offset = spec.offset_units
        if offset is None:
            offset = spec.scale_type == "interval"
        applicable = {
            unit
            for unit, data in units.items()
            if declared[unit] & lineage
            and (offset == "any" or (data["offset"] != 0.0) == offset)
        }
        added = set(spec.added_units) - applicable
        bounds = None
        if spec.bounds is not None:
            low, high, unit, criterion = spec.bounds
            if unit not in applicable | added:
                msg = f"bounds of {name}: {unit} does not apply to it"
                raise ValueError(msg)
            bounds = {"low": low, "high": high, "unit": unit, "criterion": criterion}
        kinds[name] = {
            "bounds": bounds,
            "iri": str(subject),
            "label": LABELS.get(name, _english_label(graph, subject)),
            "dimension_vector": _local(_value(graph, subject, QUDT.hasDimensionVector)),
            "specialization_of": _local(_value(graph, subject, QUDT.specializationOf)),
            "organized_under": _local(_value(graph, subject, QUDT.organizedUnder)),
            "never_feeds": list(spec.never_feeds),
            "scale_type": spec.scale_type,
            "delta": spec.delta,
            "applicable_units": sorted(applicable | added),
            "added_units": sorted(added),
            "matches": _matches(graph, subject, spec.checked or date)
            + [
                {
                    "target": f"http://www.wikidata.org/entity/{item}",
                    "relation": relation,
                    "verified": checked,
                }
                for item, relation, checked in spec.wikidata
            ]
            + [
                {
                    "target": f"{CF_NAMESPACE}{cf}/",
                    "relation": relation,
                    "verified": spec.checked or date,
                }
                for cf, relation in spec.cf_standard_names
            ],
        }
        targets = [match["target"] for match in kinds[name]["matches"]]
        if len(targets) != len(set(targets)):
            msg = f"{name}: a link given twice, by QUDT and by nomogram"
            raise ValueError(msg)
    return kinds


def provisional_kinds(
    graph: Graph, units: dict[str, dict[str, Any]]
) -> dict[str, dict[str, Any]]:
    """The provisional kinds of :data:`LOCAL_KINDS`, with their pull request.

    Refused once QUDT defines one: its kind then replaces the provisional
    one, with a CHANGELOG entry (CONTRIBUTING, Releasing).
    """
    kinds: dict[str, dict[str, Any]] = {}
    for name, spec in LOCAL_KINDS.items():
        if (QK[name], None, None) in graph:
            msg = f"{name}: QUDT defines it now; replace the provisional kind"
            raise ValueError(msg)
        missing = sorted(set(spec.units) - set(units))
        if missing:
            msg = f"{name}: units not extracted: {', '.join(missing)}"
            raise ValueError(msg)
        kinds[name] = {
            "bounds": None,
            "iri": None,
            "label": spec.label,
            "dimension_vector": spec.dimension_vector,
            "specialization_of": None,
            "organized_under": None,
            "never_feeds": [],
            "scale_type": spec.scale_type,
            "delta": spec.delta,
            "applicable_units": sorted(spec.units),
            "added_units": sorted(spec.units),
            "matches": [],
            "pending": {"pull_request": spec.pull_request, "opened": spec.opened},
        }
    return kinds


def extract_cf(path: Path, names: set[str]) -> tuple[str, dict[str, dict[str, str]]]:
    """Extract the selected standard names and the version of a CF table."""
    root = ET.parse(path).getroot()
    version = root.findtext("version_number")
    if version is None:
        msg = f"no version_number in {path}"
        raise ValueError(msg)
    entries: dict[str, dict[str, str]] = {}
    for entry in root.iter("entry"):
        name = entry.get("id")
        if name in names:
            canonical = entry.findtext("canonical_units") or ""
            entries[name] = {
                "canonical_units": canonical,
                "pint": udunits_to_pint(canonical),
            }
    missing = sorted(names - entries.keys())
    if missing:
        msg = "CF standard names not found: " + ", ".join(missing)
        raise ValueError(msg)
    return version.strip(), dict(sorted(entries.items()))


def extract(
    kinds_path: Path,
    units_path: Path,
    cf_path: Path,
    qudt_version: str,
    date: str,
) -> dict[str, Any]:
    """Build the content of ``semantics.json`` from the source files."""
    units_graph = Graph()
    units_graph.parse(units_path, format="turtle")
    kinds_graph = Graph()
    kinds_graph.parse(kinds_path, format="turtle")
    units = extract_units(units_graph, date)
    kinds = extract_kinds(kinds_graph, units, unit_kinds(units_graph), date)
    kinds.update(provisional_kinds(kinds_graph, units))
    cf_names = {n for spec in KINDS.values() for n, _ in spec.cf_standard_names}
    cf_names |= set(SCALE_CF_NAMES) | set(LOCAL_KIND_CF_NAMES)
    cf_version, cf = extract_cf(cf_path, cf_names)
    return {
        "sources": {
            "qudt": {
                "version": qudt_version,
                "license": "CC-BY-4.0",
                "attribution": "QUDT.org, https://qudt.org/",
            },
            "cf_standard_names": {
                "version": cf_version,
                "license": "CC0-1.0",
                "attribution": "CF Conventions, https://cfconventions.org/",
            },
            "extracted": date,
        },
        "quantity_kinds": kinds,
        "units": units,
        "cf_standard_names": cf,
    }


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--kinds", type=Path, required=True)
    parser.add_argument("--units", type=Path, required=True)
    parser.add_argument("--cf", type=Path, required=True)
    parser.add_argument("--qudt-version", required=True)
    parser.add_argument(
        "--date",
        default=datetime.datetime.now(tz=datetime.UTC).date().isoformat(),
        help=(
            "extraction date, recorded as the verification date of links: "
            "a link imported from QUDT was read in the QUDT version given, "
            "on that date"
        ),
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        data = extract(args.kinds, args.units, args.cf, args.qudt_version, args.date)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    text = json.dumps(data, indent=2, ensure_ascii=True, sort_keys=True) + "\n"
    args.output.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
