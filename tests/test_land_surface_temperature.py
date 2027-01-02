# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the land-surface-temperature family.

Expected values are computed apart, with the standard library, from the
equations and the tables of the sources.
"""

import math

import pytest

from nomogram.catalog import catalog
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
RADIANCE = "W/(m^2*um*sr)"
#: Constants of the band 10 of Landsat 8.
K_1, K_2 = 774.8853, 1321.0789
ATMOSPHERE = {"tau": 0.8, "L_up": Q_(1.6, RADIANCE), "L_down": Q_(2.7, RADIANCE)}
#: Two bands: 295 K near 11 um and 293 K near 12 um, emissivities 0.970
#: and 0.975.
TWO_BANDS = {
    "T_1": Q_(295, "K"),
    "T_2": Q_(293, "K"),
    "epsilon": 0.9725,
    "Delta_epsilon": -0.005,
}


def value(name: str, unit: str = "", /, **inputs: object) -> float:
    quantities = {
        k: x if hasattr(x, "magnitude") else Q_(x, "") for k, x in inputs.items()
    }
    return float(F[name].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


def sensor_radiance() -> float:
    black = K_1 / (math.exp(K_2 / 300) - 1)
    return value(
        "cristobal2018_sensor_radiance",
        RADIANCE,
        B=Q_(black, RADIANCE),
        epsilon=0.97,
        **ATMOSPHERE,
    )


def test_the_radiative_transfer_and_its_inversion() -> None:
    radiance = sensor_radiance()
    assert radiance == pytest.approx(9.111900, abs=1e-6)
    found = value(
        "sekertekin2020_lst_radiative_transfer",
        "K",
        L=Q_(radiance, RADIANCE),
        epsilon=0.97,
        K_1=Q_(K_1, RADIANCE),
        K_2=Q_(K_2, "K"),
        **ATMOSPHERE,
    )
    assert found == pytest.approx(300, abs=1e-9)


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("cristobal2018_lst_single_channel", 300.0554),
        ("sekertekin2020_lst_single_channel", 300.0968),
    ],
)
def test_the_single_channel_algorithm_nears_the_radiative_transfer(
    name: str, expected: float
) -> None:
    psi_1 = value("cristobal2018_psi_1", tau=0.8)
    psi_2 = value("cristobal2018_psi_2", RADIANCE, **ATMOSPHERE)
    psi_3 = value("cristobal2018_psi_3", RADIANCE, L_down=ATMOSPHERE["L_down"])
    assert (psi_1, psi_2, psi_3) == pytest.approx((1.25, -4.7, 2.7))
    radiance = sensor_radiance()
    found = value(
        name,
        "K",
        T_b=Q_(K_2 / math.log(K_1 / radiance + 1), "K"),
        L=Q_(radiance, RADIANCE),
        epsilon=0.97,
        psi_1=psi_1,
        psi_2=Q_(psi_2, RADIANCE),
        psi_3=Q_(psi_3, RADIANCE),
        lambda_e=Q_(10.904, "um"),
    )
    assert found == pytest.approx(expected, abs=2e-4)


def test_the_atmospheric_functions_of_landsat_8() -> None:
    water, air = Q_(2, "g/cm^2"), Q_(290, "K")
    units = ("", RADIANCE, RADIANCE)
    both = [
        value(f"cristobal2018_psi_{n}_landsat8", u, w=water, T_a=air)
        for n, u in enumerate(units, 1)
    ]
    assert both == pytest.approx([1.24844, -4.14356, 2.34925], abs=1e-4)
    alone = [
        value(f"jimenez_munoz2014_psi_{n}_landsat8", u, w=Q_(20, "kg/m^2"))
        for n, u in enumerate(units, 1)
    ]
    assert alone == pytest.approx([1.23431, -4.33596, 2.48302], abs=1e-5)


def test_the_mono_window_algorithm() -> None:
    found = value(
        "qin2001_lst_mono_window",
        "K",
        T_b=Q_(290, "K"),
        T_m=Q_(285, "K"),
        tau=0.8,
        epsilon=0.97,
    )
    assert found == pytest.approx(292.94368, abs=1e-4)


@pytest.mark.parametrize(
    ("name", "others", "expected"),
    [
        ("du2015_lst_range_1", {}, 301.778015),
        ("du2015_lst_range_2", {}, 302.022258),
        ("du2015_lst_range_3", {}, 301.669690),
        ("du2015_lst_range_4", {}, 301.106633),
        ("du2015_lst_range_5", {}, 300.133628),
        ("du2015_lst_full_range", {}, 301.702419),
        ("jimenez_munoz2014_lst_split_window", {"w": Q_(2, "g/cm^2")}, 300.072160),
    ],
)
def test_the_split_windows_of_landsat_8(
    name: str, others: dict[str, object], expected: float
) -> None:
    assert value(name, "K", **TWO_BANDS, **others) == pytest.approx(expected, abs=1e-5)


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("day_dry", 298.031298),
        ("day_moist", 296.873897),
        ("night_dry", 298.099260),
        ("night_moist", 297.343813),
    ],
)
def test_the_split_windows_of_goes_r(name: str, expected: float) -> None:
    inputs = {k: x for k, x in TWO_BANDS.items() if k != "Delta_epsilon"}
    found = value(f"goes_r_lst_{name}", "K", theta_v=Q_(45, "degree"), **inputs)
    assert found == pytest.approx(expected, abs=1e-5)


def test_the_two_bands_do_not_swap() -> None:
    bands = {v.identifier: v.band for v in F["du2015_lst_full_range"].inputs}
    assert bands == {
        "T_1": "lwir11",
        "T_2": "lwir12",
        "epsilon": None,
        "Delta_epsilon": None,
    }
    emissivities = {"epsilon_1": 0.970, "epsilon_2": 0.975}
    assert value("du2015_mean_emissivity", **emissivities) == pytest.approx(0.9725)
    difference = value("du2015_emissivity_difference", **emissivities)
    assert difference == pytest.approx(-0.005)


def test_the_emissivity_from_the_vegetation_index() -> None:
    wide = [
        value("ermida2020_vegetation_fraction", V_i=x) for x in (0.1, 0.4, 0.86, 0.9)
    ]
    assert wide == pytest.approx([0, (0.2 / 0.66) ** 2, 1, 1])
    fraction = value("sekertekin2020_vegetation_fraction", V_i=0.4)
    assert fraction == pytest.approx(4 / 9)
    assert value("van_de_griend_owe1993_emissivity", V_i=0.4) == pytest.approx(
        0.966334, abs=1e-6
    )
    assert value("valor_caselles1996_emissivity", P_v=fraction) == pytest.approx(
        0.985926, abs=1e-6
    )
    assert value("ermida2020_emissivity", P_v=0.25, epsilon_s=0.95) == pytest.approx(
        0.96
    )
    parts = [
        value("sobrino2008_emissivity", V_i=x, R=0.1, P_v=p)
        for x, p in ((0.1, 0), (0.2, 0), (0.4, fraction), (0.6, 1))
    ]
    assert parts == pytest.approx([0.9755, 0.986, 0.987778, 0.99], abs=1e-6)


def test_the_kinds_keep_look_alikes_apart() -> None:
    kinds = CATALOG.kinds
    assert kinds["LandSurfaceTemperature"].specialization_of == (
        "ThermodynamicTemperature"
    )
    for name in ("ThermalBandEmissivity", "SurfaceLongwaveEmissivity"):
        assert kinds[name].specialization_of == "Emissivity"
    entries = [f for f in F.values() if f.output.kind == "LandSurfaceTemperature"]
    assert len(entries) == 15
    assert not any(
        v.kind == "SurfaceLongwaveEmissivity" for f in entries for v in f.inputs
    )


def test_formulas_not_read_in_the_original_say_so() -> None:
    for key in (
        "qin2001",
        "jimenez_munoz2014",
        "carlson_ripley1997",
        "van_de_griend_owe1993",
        "valor_caselles1996",
        "sobrino2008",
    ):
        assert CATALOG.references[key].status.value == "to-confirm"


def test_the_range_of_the_profiles_of_landsat_8() -> None:
    # Cristobal et al. (2018), section 3: 0 to 6 g/cm2, 231 to 314 K.
    for n, unit in enumerate(("", RADIANCE, RADIANCE), 1):
        name = f"cristobal2018_psi_{n}_landsat8"
        for water, air, known in (
            (0, 231, True),
            (6, 314, True),
            (6.1, 300, False),
            (2, 230, False),
        ):
            found = value(name, unit, w=Q_(water, "g/cm^2"), T_a=Q_(air, "K"))
            assert math.isfinite(found) is known, (name, water, air)
