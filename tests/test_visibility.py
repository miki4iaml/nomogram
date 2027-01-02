# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the visibility and of the range of lights.

Expected values are printed by the sources: tables 9.1 and 9.2 of
WMO-No. 8, table 84.14(b) of 33 CFR, or follow from their definitions.
"""

import math

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

LUX = "lux"
DB_KM = "dB/km"


def value(name: str, unit: str = "", /, **inputs: object) -> float:
    quantities = {
        k: x if hasattr(x, "magnitude") else Q_(x, "") for k, x in inputs.items()
    }
    return float(F[name].evaluate(**quantities).to(unit).magnitude)  # type: ignore[arg-type]


def test_the_optical_range_leaves_a_twentieth_of_the_flux() -> None:
    optical_range = value(
        "wmo2024_meteorological_optical_range", "m", sigma=Q_(0.01, "1/m")
    )
    assert math.exp(-0.01 * optical_range) == pytest.approx(0.05)
    by_transmissometer = value(
        "wmo2024_meteorological_optical_range_transmissometer",
        "m",
        T=math.exp(-0.01 * 75),
        a=Q_(75, "m"),
    )
    assert by_transmissometer == pytest.approx(optical_range)


def test_the_two_contrasts_give_two_quantities() -> None:
    """The ratio 1.31 of ITU-R P.1814-1, equation 7, and the IFS at 0.02."""
    sigma = Q_(3e-3, "1/m")
    optical_range = value("wmo2024_meteorological_optical_range", "m", sigma=sigma)
    visibility = value(
        "itu_r_p1814_visibility_from_optical_range", "m", P=Q_(optical_range, "m")
    )
    assert visibility / optical_range == pytest.approx(1.31, abs=0.005)
    assert visibility == pytest.approx(
        value("ecmwf_ifs_visibility", "m", beta_tot=sigma)
    )
    assert not feeds("MeteorologicalOpticalRange", "Visibility")
    assert not feeds("Visibility", "MeteorologicalOpticalRange")


def test_a_black_object_is_at_the_optical_range_for_a_contrast_of_0_05() -> None:
    black = value(
        "wmo2024_luminance_contrast",
        L_b=Q_(0, "cd/m^2"),
        L_h=Q_(1000, "cd/m^2"),
    )
    assert black == -1
    apparent = value(
        "koschmieder1924_apparent_contrast",
        C_0=black,
        sigma=Q_(math.log(20) / 800, "1/m"),
        x=Q_(800, "m"),
    )
    assert apparent == pytest.approx(-0.05)


@pytest.mark.parametrize(
    ("optical_range", "distances"),
    [
        (100, (250, 290, 345)),
        (500, (830, 1030, 1270)),
        (1000, (1340, 1720, 2170)),
        (5000, (3500, 5000, 6970)),
        (50000, (7900, 14500, 25900)),
    ],
)
def test_lamp_of_100_cd_of_table_9_2(
    optical_range: float, distances: tuple[float, ...]
) -> None:
    """Twilight, moonlight and complete darkness; the table is rounded."""
    sigma = Q_(math.log(20) / optical_range, "1/m")
    for exponent, printed in zip((-6.0, -6.7, -7.5), distances, strict=True):
        threshold = Q_(10**exponent, LUX)
        found = value(
            "allard1876_visual_range_of_light",
            "m",
            I=Q_(100, "cd"),
            sigma=sigma,
            E_t=threshold,
        )
        assert found == pytest.approx(printed, rel=0.013)
        back = value(
            "wmo2024_optical_range_from_light",
            "m",
            x=Q_(found, "m"),
            I=Q_(100, "cd"),
            E_t=threshold,
        )
        assert back == pytest.approx(optical_range)


@pytest.mark.parametrize(
    ("optical_range", "exponent", "intensity"),
    [(100, -6.0, 0.2), (1000, -6.7, 4), (5000, -6.0, 500), (50000, -7.5, 1580)],
)
def test_lamps_of_table_9_1(
    optical_range: float, exponent: float, intensity: float
) -> None:
    """A lamp just visible at the optical range gives the threshold there."""
    illuminance = value(
        "allard1876_illuminance",
        LUX,
        I=Q_(intensity, "cd"),
        x=Q_(optical_range, "m"),
        sigma=Q_(math.log(20) / optical_range, "1/m"),
    )
    assert illuminance == pytest.approx(10**exponent, rel=0.013)


def test_ship_lights_of_table_84_14() -> None:
    for miles, printed in {1: 0.9, 2: 4.3, 3: 12}.items():
        found = value(
            "us_cfr_minimum_light_intensity",
            "cd",
            D=Q_(miles, "nautical_mile"),
            T=Q_(2e-7, LUX),
            K=0.8,
        )
        assert found == pytest.approx(printed, abs=0.5 if printed > 10 else 0.05)
    # The law of Allard gives the range back, with the same air.
    sigma = Q_(-math.log(0.8) / 1852, "1/m")
    light = Q_(found, "cd")
    seen = value(
        "allard1876_visual_range_of_light",
        "nautical_mile",
        I=light,
        sigma=sigma,
        E_t=Q_(2e-7, LUX),
    )
    assert seen == pytest.approx(3, rel=1e-3)


def test_illuminance_thresholds_of_wmo_and_of_the_faa() -> None:
    def threshold(name: str, symbol: str, luminance: float) -> float:
        return value(name, LUX, **{symbol: Q_(luminance, "cd/m^2")})

    assert threshold("wmo2024_illuminance_threshold", "L", 1) == pytest.approx(
        10**-6.667
    )
    assert threshold("wmo2024_illuminance_threshold", "L", 1e4) == pytest.approx(
        10**-3.575
    )
    assert threshold("faa_illuminance_threshold", "B", 1) == 6.8e-6
    assert threshold("faa_illuminance_threshold", "B", 1e4) == pytest.approx(10**-3.14)
    # The night limit joins the law, to the rounding of 6.8e-6.
    assert threshold("faa_illuminance_threshold", "B", 6.85) == pytest.approx(
        6.8e-6, rel=0.01
    )


def test_runway_visual_range_by_either_instrument() -> None:
    sigma = math.log(20) / 200
    lights = {"I": Q_(10000, "cd"), "E_t": Q_(10**-6.667, LUX)}
    by_scatter = value(
        "faa_runway_visual_range_lights", "m", sigma=Q_(sigma, "1/m"), **lights
    )
    by_transmissometer = value(
        "wmo2024_runway_visual_range_transmissometer",
        "m",
        T=math.exp(-sigma * 30),
        a=Q_(30, "m"),
        **lights,
    )
    assert by_scatter == pytest.approx(by_transmissometer)
    # The range at which the lights give the threshold.
    assert 1e4 / by_scatter**2 * math.exp(-sigma * by_scatter) == pytest.approx(
        10**-6.667
    )
    assert by_scatter > 200


def test_the_wavelength_exponent_is_continuous_but_at_50_km() -> None:
    visibility = np.array([0.3, 0.5, 1, 6, 6.001, 50, 51])
    found = F["itu_r_p1814_wavelength_exponent"].evaluate(V=Q_(visibility, "km"))
    np.testing.assert_allclose(
        found.magnitude, [0, 0, 0.5, 1.3, 1.3, 1.3, 1.6], atol=1e-12
    )


@pytest.mark.parametrize(
    ("visibility", "wavelength", "attenuation"),
    [(0.05, 0.785, 340), (0.05, 1.55, 340), (0.2, 1.55, 85), (0.5, 0.785, 34)],
)
def test_dense_fog_weakens_all_wavelengths_alike(
    visibility: float, wavelength: float, attenuation: float
) -> None:
    found = value(
        "itu_r_p1814_attenuation_by_particles",
        DB_KM,
        V=Q_(visibility, "km"),
        lambda_=Q_(wavelength, "um"),
    )
    assert found == pytest.approx(attenuation, rel=1e-6)


def test_attenuation_is_the_extinction_in_decibels() -> None:
    """17 dB/km for 1 km is 10 log10(1/0.02), rounded by the source."""
    found = value(
        "itu_r_p1814_attenuation_by_particles",
        DB_KM,
        V=Q_(1, "km"),
        lambda_=Q_(0.55, "um"),
    )
    assert found == pytest.approx(-10 * math.log10(0.02), rel=2e-3)


def test_infrared_attenuation_joins_at_half_a_kilometre() -> None:
    for band, high in (("3_7", 10), ("10_6", 3)):
        name = f"itu_r_p1814_attenuation_by_particles_{band}_um"
        below = value(name, DB_KM, V=Q_(0.4999999, "km"))
        assert below == pytest.approx(value(name, DB_KM, V=Q_(0.5, "km")), rel=0.01)
        outside = F[name].evaluate(V=Q_(high + 1, "km"))
        assert math.isnan(outside.magnitude)


def test_attenuation_by_rain_of_table_4() -> None:
    """The shape of the distribution counts more as the rain grows."""
    coefficients = {
        "minus_2": (2.2838, 0.4050),
        "minus_1": (1.5921, 0.5506),
        "0": (1.2924, 0.6436),
        "1": (1.1394, 0.7057),
        "2": (1.0505, 0.7497),
    }
    for shape, (k, alpha) in coefficients.items():
        name = f"itu_r_p1814_attenuation_by_rain_mu_{shape}"
        assert value(name, DB_KM, R=Q_(1, "mm/hour")) == pytest.approx(k)
        assert value(name, DB_KM, R=Q_(100, "mm/hour")) == pytest.approx(k * 100**alpha)


def test_the_terms_of_visibility_are_found_together() -> None:
    kinds = {m.kind for m in CATALOG.trade_terms["visibility"].meanings}
    assert kinds == {
        "Visibility",
        "MeteorologicalOpticalRange",
        "AeronauticalVisibility",
    }


def test_the_larger_range_is_the_runway_visual_range() -> None:
    """FAA-E-2772B, 3.2.1.3: by the lights alone below 6.85 cd/m2."""
    for contrast, lights, luminance, expected in (
        (800, 500, 100, 800),
        (300, 500, 100, 500),
        (800, 500, 6.85, 800),
        (800, 500, 6.8, 500),
    ):
        found = value(
            "faa_runway_visual_range",
            "m",
            R_K=Q_(contrast, "m"),
            R_A=Q_(lights, "m"),
            B=Q_(luminance, "cd/m^2"),
        )
        assert found == expected


def test_the_visibility_of_a_metar_by_day_and_by_night() -> None:
    """A light of 1000 cd carries farther than contrast at night."""
    sigma = Q_(3e-3, "1/m")
    optical_range = F["wmo2024_meteorological_optical_range"].evaluate(sigma=sigma)
    for threshold, by_light in ((1e-3, False), (10**-6.7, True)):
        light = F["allard1876_visual_range_of_light"].evaluate(
            I=Q_(1000, "cd"), sigma=sigma, E_t=Q_(threshold, LUX)
        )
        found = value("wmo2024_aeronautical_visibility", "m", P=optical_range, x=light)
        larger = light if by_light else optical_range
        assert found == pytest.approx(larger.to("m").magnitude)


#: Federal Meteorological Handbook No. 1 (2019), tables D-1 and D-2: the
#: transmittances over 250 ft, by day and by night, between two reported
#: ranges, here at the middle of them, in feet, light setting 5.
FMH1 = [
    (700, 0.1038, 0.0113), (900, 0.1974, 0.0351), (1100, 0.2905, 0.0707),
    (1300, 0.3746, 0.1134), (1500, 0.4479, 0.1590), (1700, 0.5107, 0.2048),
    (1900, 0.5644, 0.2492), (2100, 0.6104, 0.2913), (2300, 0.6499, 0.3307),
    (2500, 0.6840, 0.3674), (2700, 0.7136, 0.4014), (2900, 0.7395, 0.4328),
    (3250, 0.7774, 0.4820), (3750, None, 0.5415), (4250, None, 0.5906),
    (4750, None, 0.6317), (5250, None, 0.6662), (5750, None, 0.6957),
    (6250, None, 0.7209),
]  # fmt: skip


@pytest.mark.parametrize(("feet", "day", "night"), FMH1)
def test_the_runway_visual_range_of_fmh_1(
    feet: float, day: float | None, night: float
) -> None:
    # 10000 cd, and 1000 or 2 mile-candles, inferred from the tables: the
    # transmittance that gives the range back is the printed one.
    formula = CATALOG.formulations["wmo2024_runway_visual_range_transmissometer"]
    mile_candle = 1 / 1609.344**2
    for threshold, printed in ((1000, day), (2, night)):
        if printed is None:  # by day, the contrast decides
            continue
        ends = [
            formula.evaluate(
                I=Q_(1e4, "cd"),
                T=Q_(printed + half, ""),
                a=Q_(250, "ft"),
                E_t=Q_(threshold * mile_candle, "lux"),
            )
            .to("ft")
            .magnitude
            for half in (-6e-5, 6e-5)
        ]
        assert ends[0] < feet < ends[1]


@pytest.mark.parametrize(
    ("feet", "printed"),
    [(4250, 0.8384), (4750, 0.8541), (5250, 0.8671), (5750, 0.8779), (6250, 0.8871)],
)
def test_the_range_by_contrast_of_fmh_1(feet: float, printed: float) -> None:
    # Table D-2, by day, where the contrast of 5 % decides.
    formula = CATALOG.formulations[
        "wmo2024_meteorological_optical_range_transmissometer"
    ]
    ends = [
        formula.evaluate(T=Q_(printed + half, ""), a=Q_(250, "ft")).to("ft").magnitude
        for half in (-6e-5, 6e-5)
    ]
    assert ends[0] < feet < ends[1]


def test_the_fog_of_kunkel() -> None:
    formula = CATALOG.formulations["kunkel1982_extinction_liquid"]
    extinction = formula.evaluate(W=Q_([0.01, 0.1, 0.4], "g/m^3")).to("1/km")
    np.testing.assert_allclose(extinction.magnitude, [2.04, 17.78, 65.46], atol=0.01)


#: Larsson (1970), FAA-RD-70-58, tables I and III: the transmittance over
#: 250 ft of a runway visual range in feet, for a threshold of 1000
#: mile-candles, by the light (candelas) or by a contrast (fraction).
LARSSON = [
    (600, 1e4, 6.2555347e-02),
    (600, 2000, 0.12232125),
    (1000, 1e4, 0.24472764),
    (1000, 2000, 0.36595319),
    (1200, 1e4, 0.33385769),
    (1300, 2000, 0.51050248),
    (1000, 0.05, 0.4728708),
    (1200, 0.05, 0.53573754),
    (1500, 0.05, 0.60696223),
]


@pytest.mark.parametrize(("feet", "target", "printed"), LARSSON)
def test_the_runway_visual_range_of_larsson(
    feet: float, target: float, printed: float
) -> None:
    if target < 1:
        found = value(
            "wmo2024_meteorological_optical_range_transmissometer",
            "ft",
            T=printed,
            a=Q_(250, "ft"),
        )
        assert found == pytest.approx(feet, rel=1e-6)
        return
    found = value(
        "wmo2024_runway_visual_range_transmissometer",
        "ft",
        I=Q_(target, "cd"),
        T=printed,
        a=Q_(250, "ft"),
        E_t=Q_(1000 / 1609.344**2, LUX),
    )
    assert found == pytest.approx(feet, rel=1e-5)


def test_the_visibility_factor_of_an_object_against_the_sky() -> None:
    name = "douglas1977_visibility_factor_sky"
    assert value(name, C_0=1) == 1
    assert value(name, C_0=0.05) == pytest.approx(0, abs=1e-15)
    assert value(name, C_0=5) > 1.5
    assert math.isnan(value(name, C_0=0.04))
    # At its visual range, the object has the contrast of the threshold.
    sigma = math.log(20) / 1000
    distance = 1000 * value(name, C_0=0.4)
    seen = value(
        "koschmieder1924_apparent_contrast",
        C_0=0.4,
        sigma=Q_(sigma, "1/m"),
        x=Q_(distance, "m"),
    )
    assert seen == pytest.approx(0.05)


@pytest.mark.parametrize("ratio", [0.01, 0.25, 1, 5])
@pytest.mark.parametrize("contrast", [0.2, 0.5, 2])
def test_a_mark_on_the_ground_at_its_visual_range(
    ratio: float, contrast: float
) -> None:
    """Equation 4.16 is equation 4.15 at the threshold; 4.14 for a ratio of 1."""
    luminances = {"L_b": Q_(ratio * 1000, "cd/m^2"), "L_h": Q_(1000, "cd/m^2")}
    factor = value("douglas1977_visibility_factor_ground", C_0=contrast, **luminances)
    seen = value(
        "douglas1977_apparent_contrast_ground",
        C_0=contrast,
        sigma=Q_(math.log(20) / 800, "1/m"),
        x=Q_(800 * factor, "m"),
        **luminances,
    )
    assert seen == pytest.approx(0.05)
    if ratio == 1:
        sky = value("douglas1977_visibility_factor_sky", C_0=contrast)
        assert factor == pytest.approx(sky)
    if ratio == 0.25 and contrast == 0.5:  # overcast: 0.3 to 0.6 (p. 4-7)
        assert 0.3 < factor < 0.6


def test_the_effective_intensity_of_a_flash() -> None:
    name = "blondel1911_effective_intensity"
    light = Q_(1000, "cd")
    assert value(name, "cd", I=light, t=Q_(0.2, "s")) == pytest.approx(500)
    assert value(name, "cd", I=light, t=Q_(1e6, "s")) == pytest.approx(1000)
    assert feeds("EffectiveLuminousIntensity", "LuminousIntensity")


#: Tables 5.1 and 5.2: the threshold in footcandles, the range in feet, and
#: F V / b for a baseline of 500 ft and a light of 10000 cd.
ERROR_FACTORS = [
    (7.17e-8, 500, 0.066), (7.17e-8, 1000, 0.14), (7.17e-8, 2000, 0.32),
    (7.17e-8, 5000, 0.94), (7.17e-8, 10000, 2.2),
    (3.59e-5, 500, 0.11), (3.59e-5, 1000, 0.26), (3.59e-5, 2000, 0.64),
    (3.59e-5, 5000, 2.3), (3.59e-5, 10000, 6.6),
]  # fmt: skip


@pytest.mark.parametrize(("threshold", "feet", "printed"), ERROR_FACTORS)
def test_the_transmissometer_errors_of_douglas_and_booker(
    threshold: float, feet: float, printed: float
) -> None:
    lights = {"I": Q_(1e4, "cd"), "E_t": Q_(threshold / 0.3048**2, LUX)}
    found = value(
        "douglas1977_range_error_light",
        V=Q_(feet, "ft"),
        b=Q_(500, "ft"),
        e_t=1,
        **lights,
    )
    assert found == pytest.approx(printed, rel=0.035)  # two figures
    # And the derivative of the law of Allard, by a small change.
    sigma = -math.log(lights["E_t"].magnitude * (feet * 0.3048) ** 2 / 1e4) / (
        feet * 0.3048
    )
    ranges = [
        value(
            "wmo2024_runway_visual_range_transmissometer",
            "ft",
            T=math.exp(-sigma * 500 * 0.3048) * (1 + e),
            a=Q_(500, "ft"),
            **lights,
        )
        for e in (-1e-5, 1e-5)
    ]
    assert (ranges[1] - ranges[0]) / (2e-5 * feet) == pytest.approx(found, rel=1e-4)


def test_the_error_of_the_optical_range_of_a_transmissometer() -> None:
    """Three baselines: the error of the range is that of the transmittance."""
    found = value(
        "douglas1977_range_error_object", V=Q_(1500, "m"), b=Q_(500, "m"), e_t=0.01
    )
    assert found == pytest.approx(0.01, rel=2e-3)
    formula = F["wmo2024_meteorological_optical_range_transmissometer"]
    ends = [
        formula.evaluate(T=Q_(0.05 ** (1 / 3) * (1 + e), ""), a=Q_(500, "m"))
        for e in (-1e-5, 1e-5)
    ]
    slope = float((ends[1] - ends[0]).to("m").magnitude) / (2e-5 * 1500)
    assert slope == pytest.approx(found / 0.01, rel=1e-6)


def test_the_attenuation_by_snow_of_itu_r_f2106() -> None:
    """The example of page 16, and the coefficients of equation 11."""
    wet = value(
        "itu_r_f2106_attenuation_by_wet_snow",
        DB_KM,
        S=Q_(40, "mm/hour"),
        lambda_=Q_(850, "nm"),
    )
    assert wet == pytest.approx(55.14, abs=0.005)
    dry = value(
        "itu_r_f2106_attenuation_by_dry_snow",
        DB_KM,
        S=Q_(1, "mm/hour"),
        lambda_=Q_(1550, "nm"),
    )
    assert dry == pytest.approx(5.4958776 + 0.084010, abs=1e-6)


def test_the_snowfall_rate_from_the_visibility() -> None:
    """Rasmussen et al. (1999), p. 1552: dry and wet snow at 2 mm/h.

    The text gives 0.3 and 2.6 km, without the factor 1.3 of equation 13.
    """
    for product, speed, text in ((0.017, 1, 0.3), (0.072, 2, 2.6)):
        rate = value(
            "rasmussen1999_snowfall_rate",
            "mm/hour",
            Vis=Q_(1.3 * text, "km"),
            C_3=Q_(product, "g/cm^2"),
            V_t=Q_(speed, "m/s"),
        )
        assert rate == pytest.approx(2, rel=0.03)


def test_the_range_by_day_from_that_of_a_light_at_night() -> None:
    """Rasmussen et al. (1999), p. 1561 and figure 24."""

    def day(night: float) -> float:
        found = F["rasmussen1999_daytime_visual_range"].evaluate(V_n=Q_(night, "mile"))
        return float(found.to("mile").magnitude)

    # More than 2.4 times as far below 0.1 mile, a little less than twice at
    # 0.5 mile, about equal at 15 miles; the curve passes near (1.2, 2).
    assert day(0.24) < 0.1
    assert 0.5 < day(1) < 0.52
    assert day(2) == pytest.approx(1.17, abs=0.03)
    assert day(15) == pytest.approx(15, rel=0.03)
    # The same extinction by the laws of Allard and of Koschmieder.
    night = 2 * 1609.344
    light = value(
        "wmo2024_optical_range_from_light",
        "m",
        x=Q_(night, "m"),
        I=Q_(25, "cd"),
        E_t=Q_(0.084 / 2 / 1609.344**2, "lux"),
    )
    expected = light * math.log(0.055) / math.log(0.05) / 1609.344
    assert day(2) == pytest.approx(expected, rel=1e-9)
    assert math.isnan(day(300))


def test_the_haze_from_its_particles_to_the_deciview() -> None:
    haze = F["improve_extinction_original"].evaluate(
        f=Q_(2.5, ""),
        c_AS=Q_(2, "ug/m^3"),
        c_AN=Q_(1, "ug/m^3"),
        c_OM=Q_(1.5, "ug/m^3"),
        c_EC=Q_(0.2, "ug/m^3"),
        c_FS=Q_(0.5, "ug/m^3"),
        c_CM=Q_(5, "ug/m^3"),
    )
    # 3 * 2.5 * 3 + 4 * 1.5 + 10 * 0.2 + 0.5 + 0.6 * 5 + 10
    assert haze.to("1/Mm").magnitude == pytest.approx(44.0)
    index = value("us_cfr_deciview_index", b_ext=haze)
    assert index == pytest.approx(10 * math.log(4.4))
    assert value("us_cfr_deciview_index", b_ext=Q_(10, "1/Mm")) == 0
    # The air without particles carries the sight to 300 km.
    clean = value("wmo2024_meteorological_optical_range", "km", sigma=Q_(10, "1/Mm"))
    assert clean == pytest.approx(299.6, abs=0.05)
