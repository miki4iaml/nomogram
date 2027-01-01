# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Light in the sea: penetration, attenuation, transparency."""

from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations


def value(key: str, to: str, **inputs: Any) -> Any:
    return F[key].evaluate(**inputs).to(to).magnitude


def two_bands(z: Any, r: float, fast: float, slow: float) -> Any:
    return value(
        "paulson_simpson1977_solar_fraction",
        "",
        z=Q_(z, "m"),
        R=Q_(r, ""),
        xi_0=Q_(fast, "m"),
        xi_1=Q_(slow, "m"),
    )


def three_bands(z: Any) -> Any:
    return value("ecmwf_ifs_solar_fraction_in_sea", "", z=Q_(z, "m"))


def attenuation_at_490(chlorophyll: Any) -> Any:
    c = Q_(chlorophyll, "mg/m^3")
    return value("gattuso2020_attenuation_at_490_nm", "1/m", C=c)


def par_attenuation(k_490: Any) -> Any:
    return value("gattuso2020_par_attenuation", "1/m", K_490=Q_(k_490, "1/m"))


def euphotic_depth(chlorophyll: float) -> float:
    k = par_attenuation(attenuation_at_490(chlorophyll))
    return float(value("euphotic_depth_from_attenuation", "m", K_PAR=Q_(k, "1/m")))


def test_all_the_sunlight_enters_and_none_reaches_the_abyss() -> None:
    assert two_bands(0.0, 0.58, 0.35, 23.0) == pytest.approx(1)
    assert three_bands(0.0) == pytest.approx(1)
    assert two_bands(1000.0, 0.58, 0.35, 23.0) < 1e-15
    assert np.isnan(three_bands(-1.0))
    assert np.isnan(two_bands(-1.0, 0.58, 0.35, 23.0))


def test_two_and_three_exponentials_agree_in_clear_water() -> None:
    # From 1 to 10 m, the IFS and type I of Jerlov differ by less than 0.035
    # of the sunlight.
    depths = np.array([1.0, 3.0, 5.0, 10.0])
    clear = two_bands(depths, 0.58, 0.35, 23.0)
    assert three_bands(depths) == pytest.approx(clear, abs=0.035)
    # Computed apart from the package.
    assert clear[1] == pytest.approx(0.368750, abs=1e-6)
    assert two_bands(3.0, 0.78, 1.4, 7.9) == pytest.approx(0.2420, abs=5e-5)
    shallow = np.array([0.01, 0.5, 3.0])
    expected = np.array([0.849249, 0.503282, 0.375932])
    assert three_bands(shallow) == pytest.approx(expected, abs=1e-6)
    # Below 2 m, the more chlorophyll, the less sunlight.
    for z in (3.0, 10.0, 30.0):
        one, intermediate, three = (
            two_bands(z, *water)
            for water in ((0.58, 0.35, 23.0), (0.67, 1.0, 17.0), (0.78, 1.4, 7.9))
        )
        assert one > intermediate > three


def test_the_attenuation_grows_with_the_chlorophyll() -> None:
    # Without chlorophyll, then 1 mg/m3, the sum of the two numbers.
    assert attenuation_at_490(0.1) == pytest.approx(0.036036, abs=1e-6)
    assert attenuation_at_490(0.0) == pytest.approx(0.0166)
    assert attenuation_at_490(1.0) == pytest.approx(0.10009)
    assert par_attenuation(0.1) == pytest.approx(0.0665 + 0.0874 - 0.0121)
    chlorophyll = np.array([0.03, 0.1, 0.3, 1.0, 3.0, 10.0])
    assert np.all(np.diff(par_attenuation(attenuation_at_490(chlorophyll))) > 0)
    # Less than without chlorophyll does not exist.
    assert np.isnan(par_attenuation(0.01))


def test_one_hundredth_of_the_light_reaches_the_euphotic_depth() -> None:
    depth = euphotic_depth(0.3)
    k = Q_(float(par_attenuation(attenuation_at_490(0.3))), "1/m")
    key = "exponential_light_fraction_at_depth"
    assert value(key, "", K_d=k, z=Q_(depth, "m")) == pytest.approx(0.01)
    # Some tens of metres, more than 100 m in the clearest waters.
    assert euphotic_depth(0.03) > 100 > euphotic_depth(0.1) > euphotic_depth(10.0) > 10


def test_the_secchi_depth_from_the_colour_of_the_sea() -> None:
    def attenuation(sun: float, b_b: float = 0.003, pure: float = 0.002) -> float:
        k = value(
            "lee2015_diffuse_attenuation",
            "1/m",
            theta_s=Q_(sun, "deg"),
            a=Q_(0.02, "1/m"),
            b_b=Q_(b_b, "1/m"),
            b_bw=Q_(pure, "1/m"),
        )
        return float(k)

    # By hand: 1.15 x 0.02 + (1 - 0.265 x 2/3) x 4.26 x (1 - 0.52 e^-0.216) x 0.003.
    assert attenuation(30.0) == pytest.approx(0.029114, rel=1e-4)
    # A low sun sends its light on a longer path.
    assert attenuation(60.0) - attenuation(0.0) == pytest.approx(0.006)
    # The pure water is a part of the whole.
    assert np.isnan(attenuation(30.0, b_b=0.001))
    assert np.isnan(attenuation(91.0))

    def secchi(k: float, colour: float) -> float:
        inputs = {"K_min": Q_(k, "1/m"), "R_rs": Q_(colour, "1/sr")}
        return float(value("lee2015_secchi_depth", "m", **inputs))

    assert secchi(attenuation(30.0), 0.006) == pytest.approx(32.05, abs=0.01)
    assert secchi(0.2, 0.006) < secchi(0.1, 0.006)
    # In a very bright water the contrast is down to the threshold of the eye.
    assert secchi(0.1, 0.127) == pytest.approx(0, abs=1e-12)
    assert np.isnan(secchi(0.1, 0.2))


def test_the_attenuation_of_the_irradiance_is_not_that_of_a_beam() -> None:
    diffuse = "DiffuseAttenuationCoefficientOfSeaWater"
    assert not feeds(diffuse, "AttenuationCoefficient")
    assert feeds("DiffuseAttenuationCoefficientOfPAR", diffuse)
    pure = "BackscatteringCoefficientOfPureSeaWater"
    assert not feeds(pure, "BackscatteringCoefficientOfSeaWater")


def test_the_light_of_the_sea_is_found() -> None:
    def found(text: str) -> set[str]:
        return {f.key for f in CATALOG.search(text).formulations}

    assert "lee2015_secchi_depth" in found("transparency")
    assert "paulson_simpson1977_solar_fraction" in found("Jerlov water type")
    assert "euphotic_depth_from_attenuation" in found("euphotic zone")
    for kind, name in (
        ("SecchiDepth", "secchi_depth_of_sea_water"),
        (
            "ChlorophyllConcentrationInSeaWater",
            "mass_concentration_of_chlorophyll_a_in_sea_water",
        ),
        (
            "DiffuseAttenuationCoefficientOfSeaWater",
            "volume_attenuation_coefficient_of_downwelling_radiative_flux_in_sea_water",
        ),
    ):
        assert name in CATALOG.kinds[kind].cf_standard_names
