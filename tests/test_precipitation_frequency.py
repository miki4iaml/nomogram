# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the family of the extreme rainfall.

Expected values are printed by the sources or by a public table, or
computed with the laws of SciPy 1.18.1, whose shape parameter c is -xi.
"""

import math
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import CatalogError, catalog, load_catalog
from nomogram.comparison import compare, feeds
from nomogram.units import Q_

FOLDER = Path(__file__).parents[1] / "src" / "nomogram" / "data" / "catalog"
CATALOG = catalog()
F = CATALOG.formulations

MM_H = "mm/hour"
INTENSITY = "MaximumMeanRainfallIntensity"
UNITS = {
    "T": "year",
    "T_M": "year",
    "T_E": "year",
    "beta": "year",
    "t": "hour",
    "d": "hour",
    "k": "hour",
    "alpha": "hour",
    "theta": "hour",
    "P_24": "mm",
    "h": "mm",
    "mu": MM_H,
    "sigma": MM_H,
    "lam": MM_H,
    "x_m": MM_H,
    "s": MM_H,
}


def value(name: str, unit: str = MM_H, /, **inputs: float) -> float:
    quantities: dict[str, Any] = {k: Q_(x, UNITS.get(k, "")) for k, x in inputs.items()}
    return float(F[name].evaluate(**quantities).to(unit).magnitude)


# --- Return period and probability ------------------------------------


def test_the_return_period_is_the_inverse_of_the_annual_probability() -> None:
    assert value("calvani_perona2026_return_period", "year", p=0.01) == pytest.approx(
        100
    )


@pytest.mark.parametrize(
    ("years", "printed"), [(25, 0.22), (30, 0.26), (50, 0.40), (100, 0.63)]
)
def test_the_risk_over_several_years_of_bulletin_17c(
    years: int, printed: float
) -> None:
    """Page 5, in whole percents: 39.5 % is printed 40 %."""
    found = value("england2018_exceedance_probability_over_years", "", p=0.01, n=years)
    assert found == pytest.approx(printed, abs=0.0051)


# The table of the Australian Bureau of Meteorology (glossary of Australian
# Rainfall and Runoff, 1987) from the average recurrence interval to the
# annual exceedance probability.
@pytest.mark.parametrize(
    ("interval", "probability"),
    [(1, 0.632), (2, 0.393), (5, 0.181), (10, 0.095), (20, 0.049), (50, 0.020)],
)
def test_the_two_return_periods(interval: float, probability: float) -> None:
    annual = value("chow1953_return_period_annual_from_partial", "year", T_E=interval)
    assert 1 / annual == pytest.approx(probability, abs=0.0006)
    back = value("chow1953_return_period_partial_from_annual", "year", T_M=annual)
    assert back == pytest.approx(interval, rel=1e-9)


def test_a_return_period_does_not_stand_for_the_other_nor_for_a_duration() -> None:
    kinds = ("ReturnPeriod", "PartialSeriesReturnPeriod", "RainfallDuration")
    for one in kinds:
        for other in kinds:
            assert feeds(one, other) == (one == other)
    assert not feeds("ReturnPeriod", "Time")


@pytest.mark.parametrize(
    ("a", "rank", "position"),
    [
        (0, 1, 0.09091),
        (0, 10, 0.90909),
        (0.40, 2, 0.15686),
        (0.44, 1, 0.05534),
        (0.44, 10, 0.94466),
    ],
)
def test_plotting_positions_of_scipy(a: float, rank: int, position: float) -> None:
    found = value("england2018_plotting_position", "", i=rank, n=10, a=a)
    assert found == pytest.approx(position, abs=5e-6)


def test_the_empirical_return_period_and_its_two_constants() -> None:
    gamma = 0.5772156649015329
    exact = (50 + math.exp(1 - gamma) - 1) / (50 - 50 + math.exp(-gamma))
    found = value("koutsoyiannis2024_empirical_return_period", "year", i=50, n=50)
    assert found == pytest.approx(exact, rel=1e-3)


# --- Laws of the annual maxima ----------------------------------------


@pytest.mark.parametrize(
    ("period", "factor"),
    [
        (2, -0.16428),
        (5, 0.71945),
        (10, 1.30455),
        (25, 2.04383),
        (50, 2.59228),
        (100, 3.13667),
    ],
)
def test_the_gumbel_frequency_factor(period: float, factor: float) -> None:
    found = value("chow1953_gumbel_frequency_factor", "", T=period)
    assert found == pytest.approx(factor, abs=6e-6)


@pytest.mark.parametrize(
    ("period", "gumbel", "gev"),
    [(2, 33.4814, 33.5492), (10, 57.0296, 59.7207), (100, 86.4019, 98.4093)],
)
def test_the_quantiles_of_scipy(period: float, gumbel: float, gev: float) -> None:
    law = {"mu": 28.9, "sigma": 12.5, "T": period}
    assert value("chow1953_gumbel_intensity", **law) == pytest.approx(gumbel, abs=6e-5)
    assert value("sane2018_gev_intensity", xi=0.08, **law) == pytest.approx(
        gev, abs=6e-5
    )
    # The law of Gumbel is the limit for a shape of zero.
    assert value("sane2018_gev_intensity", xi=1e-6, **law) == pytest.approx(
        gumbel, rel=1e-4
    )


def test_the_frequency_factor_gives_back_the_gumbel_quantile() -> None:
    mu, sigma = 28.9, 12.5
    factor = value("chow1953_gumbel_frequency_factor", "", T=10)
    found = value(
        "chow1953_intensity_from_frequency_factor",
        x_m=mu + 0.5772156649015329 * sigma,
        s=math.pi / math.sqrt(6) * sigma,
        K=factor,
    )
    assert found == pytest.approx(
        value("chow1953_gumbel_intensity", mu=mu, sigma=sigma, T=10), rel=1e-12
    )


def test_a_year_or_less_has_no_annual_maximum_quantile() -> None:
    with np.errstate(all="ignore"):
        found = F["chow1953_gumbel_intensity"].evaluate(
            mu=Q_(28.9, MM_H), sigma=Q_(12.5, MM_H), T=Q_([0.5, 1.0], "year")
        )
    assert np.isnan(np.asarray(found.magnitude)).all()


# --- Intensity, duration and return period ----------------------------


def test_the_intensity_from_the_depth_of_astee() -> None:
    assert value("astee2017_mean_rainfall_intensity", h=48, d=4) == pytest.approx(12)


KOUTSOYIANNIS = {"lam": 50, "beta": 0.5, "xi": 0.1, "alpha": 0.1, "eta": 0.7}


@pytest.mark.parametrize(
    ("hours", "period", "all_events", "annual"),
    [
        (1, 2, 1.3877, 1.0432),
        (1, 10, 3.2597, 3.1941),
        (1, 100, 6.5201, 6.5121),
        (24, 2, 0.1599, 0.1202),
        (24, 100, 0.7513, 0.7504),
    ],
)
def test_the_relations_of_koutsoyiannis(
    hours: float, period: float, all_events: float, annual: float
) -> None:
    every = value(
        "koutsoyiannis2024_intensity_all_events", k=hours, T=period, **KOUTSOYIANNIS
    )
    assert every == pytest.approx(all_events, abs=6e-5)
    yearly = value(
        "koutsoyiannis2024_intensity_annual_maxima", k=hours, T=period, **KOUTSOYIANNIS
    )
    assert yearly == pytest.approx(annual, abs=6e-5)
    # One is the other, its return period converted as Chow does.
    partial = value("chow1953_return_period_partial_from_annual", "year", T_M=period)
    assert yearly == pytest.approx(
        value(
            "koutsoyiannis2024_intensity_all_events",
            k=hours,
            T=partial,
            **KOUTSOYIANNIS,
        ),
        rel=1e-9,
    )


# KOSTRA-DWD-2020, cell 135174: the parameters and the depths printed.
@pytest.mark.parametrize(
    ("hours", "period", "depth"),
    [(1, 20, 36.2), (1, 100, 50.0), (24, 20, 74.2), (24, 100, 102.6)],
)
def test_the_duration_dependent_law_against_kostra(
    hours: float, period: float, depth: float
) -> None:
    found = value(
        "ulrich2020_intensity_duration_dependent_gev",
        T=period,
        d=hours,
        mu_r=16.31773663 / 5.91904825,
        sigma_0=5.91904825,
        xi=0.1,
        theta=0.02177761,
        eta=0.77907788,
    )
    assert found * hours == pytest.approx(depth, abs=0.05)


# --- Relations fitted in one region -----------------------------------


def test_the_relations_of_kothyari() -> None:
    at = {"T": 10, "t": 1, "P_24": 100}
    expected = {"india": 8.31, "northern_india": 8.0, "central_india": 7.7}
    expected |= {"eastern_india": 9.1, "southern_india": 7.1}
    expected |= {"western_india": 8.3}
    for region, factor in expected.items():
        assert value(f"kothyari1990_intensity_{region}", **at) == pytest.approx(
            factor * 10**0.2 * 100**0.33
        )
    assert value(
        "kothyari1990_intensity_india_without_depth", T=10, t=1
    ) == pytest.approx(40.10 * 10**0.2)


def test_the_nomograph_of_ram_babu() -> None:
    """The two ends of the scale of figure 2, southern India."""
    name = "ram_babu2006_intensity_southern_india"
    assert value(name, "cm/hour", T=10, t=24) == pytest.approx(0.3884, abs=2e-4)
    assert value(name, "cm/hour", T=100, t=0.1) == pytest.approx(21.10, abs=5e-3)


def test_the_zones_of_ram_babu_in_1979() -> None:
    # Table 1 of Goel and Sarkar (2007), ten years, worked out separately.
    for zone, hours, expected in (
        ("central", 1, 6.47006),
        ("central", 24, 0.508754),
        ("eastern", 1, 6.62588),
        ("eastern", 24, 0.567043),
    ):
        name = f"ram_babu1979_intensity_{zone}_india"
        assert value(name, "cm/hour", T=10, t=hours) == pytest.approx(
            expected, rel=1e-5
        )


@pytest.mark.parametrize(
    ("region", "numbers"),
    [
        ("northern", (4.4008, 0.2239, 0.40, 0.9323)),
        ("western", (5.7557, 0.2131, 0.60, 0.9676)),
        ("southern", (8.0787, 0.1838, 0.80, 1.0771)),
    ],
)
def test_the_general_form_with_the_coefficients_of_a_region(
    region: str, numbers: tuple[float, float, float, float]
) -> None:
    at: dict[str, Any] = {"T": Q_(25, "year"), "t": Q_(3, "hour")}
    k, a, b, d = numbers
    found = F["ram_babu2006_intensity_general"].evaluate(
        **at, K=Q_(k, ""), a=Q_(a, ""), b=Q_(b, "hour"), d=Q_(d, "")
    )
    expected = F[f"ram_babu2006_intensity_{region}_india"].evaluate(**at)
    assert found.to(MM_H).magnitude == pytest.approx(expected.to(MM_H).magnitude)


#: Table 1 of the page of the SMHI on extreme short rainfall, from the
#: original of Dahlström (2010), in L/(s ha), for these minutes.
SMHI_MINUTES = (5, 10, 15, 20, 30, 40, 50, 60, 90, 120, 360, 720, 1440)
SMHI = {
    0.5: (116.8, 85.2, 67.8, 56.9, 43.9, 36.3, 31.2, 27.6, 20.9, 17.2, 8.4, 5.6, 4.0),
    1: (146.6, 106.9, 84.9, 71.2, 54.8, 45.2, 38.8, 34.2, 25.8, 21.1, 10.0, 6.5, 4.5),
    2: (184.2, 134.1, 106.5, 89.2, 68.5, 56.4, 48.4, 42.6, 32.0, 26.1, 12.1, 7.7, 5.2),
    5: (
        *(249.3, 181.3, 143.8, 120.3, 92.3, 75.8, 64.9),
        *(57.1, 42.7, 34.7, 15.7, 9.8, 6.3),
    ),
    10: (
        *(313.5, 228.0, 180.6, 151.0, 115.7, 95.0, 81.3),
        *(71.4, 53.3, 43.1, 19.2, 11.8, 7.5),
    ),
}


@pytest.mark.parametrize("period", SMHI)
def test_the_table_of_dahlstrom_2010(period: float) -> None:
    found = F["dahlstrom2010_intensity_sweden"].evaluate(
        T=Q_(period, "year"), t=Q_(SMHI_MINUTES, "minute")
    )
    assert np.asarray(found.to("L/s/hectare").magnitude) == pytest.approx(
        np.array(SMHI[period]), abs=0.06
    )


def test_the_depths_of_dahlstrom_2021() -> None:
    at = {"T": 10, "t": 1}
    sweden = value("dahlstrom2021_depth_sweden", "mm", **at)
    assert sweden == pytest.approx(81 * 120**0.27 * math.log(60) / 60**0.93)
    london = value("dahlstrom2021_depth_london", "mm", **at)
    assert london / sweden == pytest.approx(79.6 / 81)


def test_the_factor_of_the_spanish_norm() -> None:
    """The index at one hour, 1 at 28 h; 6 h as the former writing gives."""
    name = "norma_5_2_ic_intensity_factor"
    assert value(name, "", r=10, t=1) == pytest.approx(10)
    assert value(name, "", r=10, t=28) == pytest.approx(1, abs=1e-3)
    former = 10 ** ((28**0.1 - 6**0.1) / (28**0.1 - 1))
    assert value(name, "", r=10, t=6) == pytest.approx(former, rel=1e-4)


# --- From the rain of the day, or of a point --------------------------


def test_the_example_of_montana_of_astee() -> None:
    """Table 2 and the example of page 44: 10 years, 4 hours."""
    at: dict[str, Any] = {"d": Q_(4, "hour"), "a": Q_(22.095, ""), "b": Q_(0.857, "")}
    depth = F["astee2017_montana_depth"].evaluate(**at)
    assert depth.to("mm").magnitude == pytest.approx(48, abs=0.5)
    intensity = F["astee2017_montana_intensity"].evaluate(**at)
    assert intensity.to(MM_H).magnitude == pytest.approx(12, abs=0.1)
    mean = F["astee2017_mean_rainfall_intensity"].evaluate(h=depth, d=Q_(4, "hour"))
    assert mean.to(MM_H).magnitude == pytest.approx(intensity.to(MM_H).magnitude)


def test_the_one_third_rule_against_a_published_table() -> None:
    """Sam et al. (2021), table 1: the intensities of a day of 113.4 mm."""
    printed = {0.25: 99.11, 0.5: 62.4, 1: 39.3, 2: 24.8, 6: 11.9, 12: 7.5, 24: 4.7}
    for hours, intensity in printed.items():
        depth = F["al_mamun2018_depth_one_third_rule"].evaluate(
            P_24=Q_(113.4, "mm"), t=Q_(hours, "hour")
        )
        assert depth.to("mm").magnitude / hours == pytest.approx(intensity, rel=0.01)


def test_the_day_and_any_24_hours() -> None:
    found = F["hershfield1961_24_hour_depth_from_day"].evaluate(P_d=Q_(100, "mm"))
    assert found.to("mm").magnitude == pytest.approx(113)
    assert not feeds("MaximumDailyRainfallDepth", "MaximumRainfallDepth")
    assert not feeds("MaximumRainfallDepth", "MaximumDailyRainfallDepth")


# Figure 1 and table 4 of report 35 of the Institute of Hydrology (1976),
# the tables the relation fits.
@pytest.mark.parametrize(
    ("area", "hours", "factor"), [(1000, 24, 0.89), (100, 1, 0.79)]
)
def test_an_areal_reduction_factor_against_its_tables(
    area: float, hours: float, factor: float
) -> None:
    found = F["koutsoyiannis_xanthopoulos1999_areal_reduction_factor"].evaluate(
        A=Q_(area, "km^2"), k=Q_(hours, "hour")
    )
    assert float(found.magnitude) == pytest.approx(factor, abs=0.02)


def test_the_areal_reduction_factors_side_by_side() -> None:
    names = (
        "leclerc_schaake1972_areal_reduction_factor",
        "koutsoyiannis_xanthopoulos1999_areal_reduction_factor",
        "norma_5_2_ic_areal_reduction_factor",
    )
    assert {f.key for f in CATALOG.formulations_of("ArealReductionFactor")} == set(
        names
    )
    found = F[names[0]].evaluate(A=Q_(100, "mile^2"), t=Q_(1, "hour"))
    assert float(found.magnitude) == pytest.approx(1 - math.exp(-1.1) + math.exp(-2.1))
    for area, factor in ((0.5, 1), (1, 1), (100, 1 - 2 / 15)):
        spanish = F[names[2]].evaluate(A=Q_(area, "km^2"))
        assert float(spanish.magnitude) == pytest.approx(factor)
    # The floor of the relation: a large area, a short rain.
    floor = F[names[1]].evaluate(A=Q_(30000, "km^2"), k=Q_(1, "minute"))
    assert float(floor.magnitude) == 0.25


@pytest.mark.parametrize(
    ("mean", "deviation", "factor", "depth"),
    [(25.4, 8.6, 14, 146), (53.6, 23.4, 14, 381), (72.4, 26.7, 16, 500)],
)
def test_the_probable_maximum_precipitation_of_wmo_1045(
    mean: float, deviation: float, factor: float, depth: float
) -> None:
    """Table 4.1, pages 71 and 72, before its adjustments."""
    found = F["wmo2009_probable_maximum_precipitation"].evaluate(
        x_m=Q_(mean, "mm"), s=Q_(deviation, "mm"), K_m=Q_(factor, "")
    )
    assert found.to("mm").magnitude == pytest.approx(depth, abs=0.5)


# --- Comparing and searching ------------------------------------------


def test_one_rain_by_several_formulas() -> None:
    """One return period per kind, and the two of them are not mixed."""
    names = [
        "kothyari1990_intensity_india",
        "ram_babu2006_intensity_northern_india",
        "ram_babu2006_intensity_southern_india",
        "dahlstrom2010_intensity_sweden",
    ]
    found = compare(
        [F[n] for n in names],
        F[names[0]],
        {
            "ReturnPeriod": Q_(10, "year"),
            "RainfallDuration": Q_(1, "hour"),
            "MaximumRainfallDepth": Q_(100, "mm"),
        },
    )
    assert found is not None
    listed = {f.key for f in CATALOG.formulations_of(INTENSITY)}
    assert set(names) <= listed
    assert not any(k.startswith("marshall") for k in listed)


@pytest.mark.parametrize(
    ("words", "kind"),
    [
        ("ARI", "PartialSeriesReturnPeriod"),
        ("AEP", "ReturnPeriod"),
        ("recurrence interval", "ReturnPeriod"),
    ],
)
def test_the_words_of_the_trade_find_the_return_periods(words: str, kind: str) -> None:
    hits = CATALOG.search(words)
    assert hits
    term = CATALOG.trade_terms["return_period"]
    assert kind in {m.kind for m in term.meanings}
    assert any(getattr(h, "key", "") == "return_period" for h in hits)


def test_idf_finds_the_intensities() -> None:
    keys = {getattr(h, "key", "") for h in CATALOG.search("IDF")}
    assert "kothyari1990_intensity_india" in keys
    assert "dahlstrom2010_intensity_sweden" in keys


def test_a_partial_return_period_is_refused_where_the_annual_is_asked() -> None:
    document = """
[formulations.wrong]
label = "Wrong"
composition = { outer = "kothyari1990_intensity_india", inner = { T = "chow1953_return_period_partial_from_annual" } }
"""
    files = sorted(FOLDER.glob("*.toml"))
    texts = [f.read_text(encoding="utf-8") for f in files]
    texts = [
        t + document if 'name = "precipitation-frequency"' in t else t for t in texts
    ]
    with pytest.raises(CatalogError, match="PartialSeriesReturnPeriod"):
        load_catalog(texts)


def test_a_frequency_factor_does_not_stand_for_the_enveloping_one() -> None:
    """The one of a return period does not give the probable maximum rain."""
    inputs = F["wmo2009_probable_maximum_precipitation"].inputs
    assert "EnvelopingFrequencyFactor" in {variable.kind for variable in inputs}
    assert not feeds("FrequencyFactor", "EnvelopingFrequencyFactor")
