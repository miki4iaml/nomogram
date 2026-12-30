# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the multispectral family.

Expected values are computed apart, with the standard library, from the
formulas and the tables of the sources.
"""

import math

import pytest

from nomogram.catalog import catalog
from nomogram.comparison import compare, compose
from nomogram.relations import signature
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
RADIANCE = "W/(m^2*um*sr)"
#: Reflectances chosen for the test: near infrared, red, green, blue, and
#: shortwave infrared at 1.6 and 2.2 um.
N, R, V, B, S16, S22 = 0.40, 0.05, 0.08, 0.04, 0.20, 0.10


def value(name: str, unit: str = "", /, **inputs: object) -> float:
    quantities = {
        k: x if hasattr(x, "magnitude") else Q_(x, "") for k, x in inputs.items()
    }
    return float(F[name].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("name", "inputs", "expected"),
    [
        ("tucker1979_ndvi", {"N": N, "R": R}, 0.777778),
        ("tucker1979_simple_ratio", {"N": N, "R": R}, 8),
        ("huete1988_savi", {"N": N, "R": R}, 0.552632),
        ("qi1994_msavi2", {"N": N, "R": R}, 0.568338),
        ("huete2002_evi", {"N": N, "R": R, "B": B}, 0.625000),
        ("jiang2008_evi2", {"N": N, "R": R}, 0.575658),
        ("mod13_evi_backup", {"N": N, "R": R}, 0.603448),
        ("gitelson1996_gndvi", {"N": N, "V": V}, 0.666667),
        ("badgley2017_nirv", {"N": N, "R": R}, 0.279111),
        ("badgley2017_nirv_definition", {"V_i": 7 / 9, "N": N}, 0.311111),
        ("camps_valls2021_kndvi", {"N": N, "R": R}, 0.540554),
        (
            "camps_valls2021_kndvi_general",
            {"N": N, "R": R, "sigma_k": (N + R) / 2},
            0.540554,
        ),
        ("mcfeeters1996_ndwi", {"V": V, "N": N}, -0.666667),
        ("xu2006_mndwi", {"V": V, "S": S16}, -0.428571),
        ("gao1996_ndwi", {"N": N, "W": 0.30}, 1 / 7),
        ("wilson_sader2002_ndmi", {"N": N, "S": S16}, 0.333333),
        ("hall1995_ndsi", {"V": V, "S": S16}, -0.428571),
        ("normalized_burn_ratio", {"N": N, "S": S22}, 0.600000),
        ("differenced_normalized_burn_ratio", {"NBR_1": 0.6, "NBR_2": -0.1}, 0.7),
    ],
)
def test_indices(name: str, inputs: dict[str, float], expected: float) -> None:
    assert value(name, **inputs) == pytest.approx(expected, abs=1e-6)


def test_landsat_from_the_digital_number_to_the_reflectance() -> None:
    """Band 3 of ETM+, high gain: the values of table 4 of Chander et al."""
    low, high = Q_(-5.0, RADIANCE), Q_(152.9, RADIANCE)
    gain = F["chander2009_gain"].evaluate(
        L_max=high, L_min=low, Q_max=Q_(255, ""), Q_min=Q_(1, "")
    )
    bias = F["chander2009_bias"].evaluate(L_min=low, G=gain, Q_min=Q_(1, ""))
    assert gain.to(RADIANCE).magnitude == pytest.approx(0.621654, abs=1e-6)
    assert bias.to(RADIANCE).magnitude == pytest.approx(-5.62, abs=0.005)
    radiance = F["chander2009_radiance"].evaluate(Q=Q_(120, ""), G=gain, B=bias)
    assert radiance.to(RADIANCE).magnitude == pytest.approx(68.977, abs=0.002)
    sun = {"E_sun": Q_(1533, "W/(m^2*um)"), "theta_s": Q_(40, "degree")}
    rho = value("chander2009_toa_reflectance", L=radiance, d=Q_(1, "au"), **sun)
    assert rho == pytest.approx(0.18453, abs=1e-5)
    # Sentinel-2 writes the distance on the other side: U = 1/d^2.
    far = value("chander2009_toa_reflectance", L=radiance, d=Q_(1.01, "au"), **sun)
    back = value("sentinel2_radiance", RADIANCE, rho=far, U=1.01**-2, **sun)
    assert back == pytest.approx(radiance.to(RADIANCE).magnitude, rel=1e-9)


def test_the_reflectance_of_landsat_8() -> None:
    zenith = Q_(40, "degree")
    rho = value("landsat8_toa_reflectance", Q=12000, M=2e-5, A=-0.1, theta_s=zenith)
    assert rho == pytest.approx(0.182757, abs=1e-6)


@pytest.mark.parametrize(
    ("k_1", "k_2", "expected"),
    [
        (671.62, 1284.30, 304.200),
        (607.76, 1260.56, 305.700),
        (666.09, 1282.71, 304.411),
    ],
)
def test_the_brightness_temperature_of_landsat(
    k_1: float, k_2: float, expected: float
) -> None:
    """The constants of table 7 of Chander et al., for 10 W m-2 sr-1 um-1."""
    constants = {"K_1": Q_(k_1, RADIANCE), "K_2": Q_(k_2, "K")}
    name = "chander2009_brightness_temperature"
    found = value(name, "K", L=Q_(10, RADIANCE), **constants)
    assert found == pytest.approx(expected, abs=1e-3)


def test_the_offset_of_sentinel_2_changes_a_normalized_difference() -> None:
    def reflectance(q: float, offset: float) -> float:
        return value("sentinel2_l2a_reflectance", Q=q, O=offset, Q_0=10000)

    assert value("sentinel2_l1c_reflectance", Q=3500, O=-1000, Q_0=1e4) == 0.25
    right, wrong = (
        value("tucker1979_ndvi", N=reflectance(5000, o), R=reflectance(1500, o))
        for o in (-1000, 0)
    )
    assert (right, wrong) == pytest.approx((0.778, 0.538), abs=1e-3)
    # 0 stands for no data.
    assert math.isnan(reflectance(0, -1000))


def test_a_perfectly_diffuse_surface() -> None:
    f_r = F["nicodemus1977_lambertian_brdf"].evaluate(rho_d=Q_(0.30, ""))
    assert f_r.to("1/sr").magnitude == pytest.approx(0.095493, abs=1e-6)
    assert value("nicodemus1977_reflectance_factor", f_r=f_r) == pytest.approx(0.30)


# --- The bands of the indices -----------------------------------------------


def test_two_indices_of_one_form_differ_by_their_bands() -> None:
    assert signature(F["gitelson1996_gndvi"]) != signature(F["mcfeeters1996_ndwi"])


def test_formulations_compare_by_kind_and_band() -> None:
    names = ("huete1988_savi", "qi1994_msavi2")
    values = {"ReflectanceFactor:nir": Q_(N, ""), "ReflectanceFactor:red": Q_(R, "")}
    found = compare([F[n] for n in names], F[names[0]], values)
    assert float(found.values["qi1994_msavi2"].magnitude) == pytest.approx(
        0.568338, abs=1e-6
    )
    with pytest.raises(ValueError, match="would feed N, R; fix all but one"):
        compare([], F[names[0]], {"ReflectanceFactor": Q_(N, "")})
    with pytest.raises(ValueError, match="input R .ReflectanceFactor:red. needs"):
        compare([], F[names[0]], {"ReflectanceFactor:nir": Q_(N, "")})


def test_a_formula_for_any_band_feeds_every_one() -> None:
    compose(F["tucker1979_ndvi"], {"N": F["sentinel2_l2a_reflectance"]})
    bands = {v.identifier: v.band for v in F["badgley2017_nirv"].inputs}
    assert bands == {"N": "nir", "R": "red"}


def test_a_band_is_searched_as_a_word_of_an_input() -> None:
    found = {entry.key for entry in CATALOG.search(input="swir16")}
    assert found == {"xu2006_mndwi", "hall1995_ndsi", "wilson_sader2002_ndmi"}
    words = {entry.key for entry in CATALOG.search(input="shortwave infrared")}
    assert found | {"normalized_burn_ratio"} <= words
