# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the waves of the sea and for the roughness they give it.

Expected values are printed by the sources, or computed by the code of
COARE 3.6, named in each test.
"""

import importlib.util
import math
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.systems import CONVERGED
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations
EXAMPLES = Path(__file__).parents[1] / "docs" / "examples"


def value(name: str, unit: str, /, **inputs: tuple[Any, str]) -> Any:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    return F[name].evaluate(**quantities).to(unit).magnitude


# --- Heights ----------------------------------------------------------


def test_the_heights_of_the_example_of_the_coastal_engineering_manual() -> None:
    # Page II-1-75: a significant height of 10 m.
    ten = (10.0, "m")
    tenth = value("cem2008_mean_height_of_highest_tenth", "m", H_s=ten)
    assert tenth == pytest.approx(12.7)
    highest = value(
        "wmo2018_most_probable_maximum_wave_height", "m", H_s=ten, N=(1000, "")
    )
    assert highest == pytest.approx(18.6, abs=0.05)


@pytest.mark.parametrize("waves", [2000, 5000])
def test_the_highest_wave_of_six_hours_is_about_twice_h13(waves: int) -> None:
    # WMO-No. 702, equation 1.29.
    name = "wmo2018_most_probable_maximum_wave_height"
    assert value(name, "m", H_s=(1.0, "m"), N=(waves, "")) == pytest.approx(2, abs=0.07)


def test_the_two_significant_heights_are_not_each_other() -> None:
    variance = (0.25, "m**2")
    spectral = value("spectral_significant_wave_height", "m", m_0=variance)
    assert spectral == pytest.approx(2.0)
    counted = value("cem2008_significant_wave_height_rayleigh", "m", m_0=variance)
    assert counted == pytest.approx(spectral)
    ratio = value("wmo2018_spectral_from_statistical_wave_height", "m", H_s=(2.0, "m"))
    assert ratio == pytest.approx(2.1)
    h13, hm0 = "SignificantWaveHeight", "SpectralSignificantWaveHeight"
    assert not feeds(h13, hm0)
    assert not feeds(hm0, h13)


def test_the_heights_of_sea_and_swell_add_by_their_squares() -> None:
    name = "wmo2018_combined_wave_height"
    assert value(name, "m", H_sea=(3, "m"), H_swell=(4, "m")) == pytest.approx(5)


# --- Length and speed -------------------------------------------------

#: The gravity of the example II-1-1 of the Coastal Engineering Manual.
G = (9.8, "m/s**2")


def test_the_example_of_the_coastal_engineering_manual() -> None:
    # Example II-1-1, pages II-1-10 and II-1-11: a period of 10 s, at 200 m
    # and 3 m; the manual solves the relation by trial, hence 0.2 %.
    period = (10.0, "s")
    deep = value("deep_water_wavelength", "m", T=period, g=G)
    assert deep == pytest.approx(156, abs=0.5)
    speed = value("deep_water_phase_speed", "m/s", T=period, g=G)
    assert speed == pytest.approx(15.6, abs=0.05)
    length = value("linear_wave_wavelength", "m", T=period, d=(200, "m"), g=G)
    assert length == pytest.approx(156, abs=0.5)
    shallow = value("linear_wave_wavelength", "m", T=period, d=(3, "m"), g=G)
    assert shallow == pytest.approx(53.2, rel=2e-3)
    speed = value("linear_wave_phase_speed", "m/s", L=(shallow, "m"), d=(3, "m"), g=G)
    assert speed == pytest.approx(5.32, rel=2e-3)
    peak = value("peak_wave_phase_speed", "m/s", T_p=period, d=(3, "m"), g=G)
    assert peak == pytest.approx(speed, rel=1e-9)
    eckart = value("eckart_wavelength", "m", T=period, d=(3, "m"), g=G)
    assert eckart == pytest.approx(54.1, abs=0.05)


def test_eckart_is_at_most_five_percent_above() -> None:
    depth = np.geomspace(0.5, 300, 400)
    given = {"T": (10.0, "s"), "d": (depth, "m"), "g": G}
    exact = value("linear_wave_wavelength", "m", **given)
    above = value("eckart_wavelength", "m", **given) / exact - 1
    assert above.min() > -1e-9
    assert above.max() == pytest.approx(0.052, abs=5e-4)
    assert (depth / exact)[above.argmax()] == pytest.approx(0.15, abs=0.01)


def test_the_water_under_a_wave_of_the_coastal_engineering_manual() -> None:
    # Example II-1-2 (pp. II-1-15 and II-1-16): u = 0.99 m/s, w = 1.11 m/s.
    wave: dict[str, tuple[Any, str]] = {
        "H": (5.5, "m"),
        "T": (8.0, "s"),
        "L": (81.7, "m"),
        "d": (15.0, "m"),
        "theta": (60.0, "deg"),
        "g": G,
    }
    along, upward = "linear_wave_horizontal_velocity", "linear_wave_vertical_velocity"
    at = (5.0, "m")
    assert value(along, "m/s", z=at, **wave) == pytest.approx(0.99, abs=5e-3)
    assert value(upward, "m/s", z=at, **wave) == pytest.approx(1.11, abs=5e-3)
    assert value(upward, "m/s", z=(15.0, "m"), **wave) == pytest.approx(0, abs=1e-12)
    # Example II-1-4 (p. II-1-24): 0.8949, by cosh(...) = 1.1178.
    response = "linear_wave_pressure_response"
    assert value(
        response, "", L=(156.8, "m"), d=(12.0, "m"), z=(11.4, "m")
    ) == pytest.approx(0.8949, abs=2e-4)
    # No overflow of the exponentials in the deep sea.
    deep = value(response, "", L=(10.0, "m"), d=(5000.0, "m"), z=(5.0, "m"))
    assert deep == pytest.approx(math.exp(-math.pi))


def test_the_depth_under_a_wave_goes_from_the_surface_to_the_bottom() -> None:
    for name in (
        "linear_wave_horizontal_velocity",
        "linear_wave_vertical_velocity",
        "linear_wave_pressure_response",
    ):
        domain = F[name].domains[0]
        assert domain.at_most == {"z": "d"}
        assert domain.bounds["z"][0] == 0


def test_the_stokes_drift_keeps_its_transport() -> None:
    transport = value(
        "breivik2014_stokes_transport", "m**2/s", H_m0=(3.0, "m"), T_m01=(7.0, "s")
    )
    assert transport == pytest.approx(2 * math.pi / 16 * 9 / 7)
    depths = np.concatenate([[0], np.geomspace(1e-4, 400, 40001)])
    single, sea = (
        value(
            name, "m/s", v_0=(0.15, "m/s"), V_s=(transport, "m**2/s"), z=(depths, "m")
        )
        for name in (
            "monochromatic_stokes_drift_profile",
            "breivik2014_stokes_drift_profile",
        )
    )
    assert single[0] == sea[0] == pytest.approx(0.15)
    assert np.trapezoid(single, depths) == pytest.approx(transport, rel=1e-4)
    # The constant 5.97 is rounded from 8/1.34.
    assert np.trapezoid(sea, depths) == pytest.approx(transport, rel=2e-3)
    # Faster near the surface, slower below.
    assert np.interp(1.0, depths, sea) < np.interp(1.0, depths, single)
    assert np.interp(20.0, depths, sea) > np.interp(20.0, depths, single)


@pytest.mark.parametrize(
    "word", ["Tm01", "Stokes drift", "orbital velocity", "pressure gauge"]
)
def test_the_water_under_the_waves_is_found(word: str) -> None:
    found = CATALOG.search(word).formulations
    assert F[found[0].key].family == "ocean-waves"


@pytest.mark.parametrize("depth", [1.0, 20.0, 500.0])
def test_the_group_speed_is_the_slope_of_the_dispersion_relation(depth: float) -> None:
    k, step = 2 * math.pi / 80, 1e-6
    numbers = (np.array([k - step, k + step]), "rad/m")
    d = (depth, "m")
    omega = value("linear_wave_dispersion_relation", "rad/s", k=numbers, d=d, g=G)
    c = value("linear_wave_phase_speed", "m/s", L=(80, "m"), d=d, g=G)
    found = value("linear_wave_group_speed", "m/s", c=(c, "m/s"), L=(80, "m"), d=d)
    assert found == pytest.approx((omega[1] - omega[0]) / (2 * step), rel=1e-7)


def test_the_deep_water_peak_is_the_limit_of_any_depth() -> None:
    period = (np.array([4.0, 8.0, 12.0]), "s")
    deep = value("deep_water_peak_phase_speed", "m/s", T_p=period, g=G)
    any_depth = value("peak_wave_phase_speed", "m/s", T_p=period, d=(3000, "m"), g=G)
    assert any_depth == pytest.approx(deep, rel=1e-9)
    length = value("peak_wavelength", "m", c_p=(deep, "m/s"), T_p=period)
    height = (2.0, "m")
    steepness = value(
        "sea_state_steepness_deep_water", "", H_m0=height, T_p=period, g=G
    )
    assert steepness == pytest.approx(2.0 / length)


# --- The age of waves and the roughness -------------------------------


def test_the_two_ages_of_waves_have_their_kinds() -> None:
    speed = (12.0, "m/s")
    assert value("wave_age", "", c_p=speed, U_10N=(10, "m/s")) == pytest.approx(1.2)
    age = value("wave_age_friction_velocity", "", c_p=speed, u_s=(0.375, "m/s"))
    assert age == pytest.approx(32)
    assert not feeds("WaveAge", "WaveAgeWithFrictionVelocity")


def test_wind_sea_up_to_33_times_the_friction_velocity() -> None:
    # IFS, equation 10.1: 1.2 x 28 = 33.6.
    def index(speed: float, angle: float) -> float:
        given: dict[str, tuple[float, str]] = {
            "u_s": (0.4, "m/s"),
            "c": (speed, "m/s"),
            "dtheta": (angle, "degree"),
        }
        return float(value("ecmwf_wam_wind_sea_index", "", **given))

    assert index(0.4 * 33.6, 0) == pytest.approx(1)
    assert index(10, 0) > 1 > index(10, 60)
    assert index(10, 180) < 0


def test_the_charnock_coefficient_of_a_fully_developed_sea() -> None:
    # Edson et al. (2013), p. 1598: 0.013 at c_p/u_* = 32.
    name = "edson2013_charnock_coefficient_wave_age"
    found = value(name, "", u_s=(1 / 32, "m/s"), c_p=(1, "m/s"))
    assert found == pytest.approx(0.013, abs=5e-4)


def test_the_roughness_of_edson_from_the_sea_state() -> None:
    # Equation 19 worked by hand: 0.09 x 3 m x (0.4 / 12)^2.
    given = {"H_m0": (3.0, "m"), "u_s": (0.4, "m/s"), "c_p": (12.0, "m/s")}
    rough = value("edson2013_roughness_length_sea_state", "m", **given)
    assert rough == pytest.approx(3.0e-4)
    assert not feeds(
        "RoughFlowRoughnessLengthForMomentum", "RoughnessLengthForMomentum"
    )


@pytest.mark.parametrize(("waves", "below"), [(10, 0.04), (100, 0.012), (1000, 0.005)])
def test_the_highest_wave_against_the_rayleigh_distribution(
    waves: int, below: float
) -> None:
    # Mode of the highest of N heights, P(h) = (1 - exp(-2 h^2))^N, h in H1/3.
    h = np.linspace(0.4, 3.0, 260_001)
    density = np.gradient((1 - np.exp(-2 * h**2)) ** waves, h)
    mode = h[np.argmax(density)]
    name = "wmo2018_most_probable_maximum_wave_height"
    found = value(name, "m", H_s=(1.0, "m"), N=(waves, ""))
    assert found / mode - 1 == pytest.approx(-below, rel=0.15)


def test_taylor_and_yelland_against_their_drag_coefficient() -> None:
    # Equation 8, p. 584, an approximation of equation 6 for a wind sea in
    # deep water, with the height and the period of the appendix, p. 588.
    wind = np.array([5.0, 10.0, 20.0, 30.0])
    height, period = 0.0248 * wind**2, 0.729 * wind
    length = value("deep_water_wavelength", "m", T=(period, "s"), g=G)
    given = {"H_m0": (height, "m"), "L_p": (length, "m")}
    rough = value("taylor_yelland2001_roughness_length", "m", **given)
    drag = 1e3 * (0.4 / np.log(10 / rough)) ** 2
    assert drag == pytest.approx(0.87 + 0.0752 * wind - 0.000661 * wind**2, rel=0.02)


def test_the_charnock_coefficient_of_the_wave_model() -> None:
    # Equation 3.14 gives back 3.13 with the background roughness of 3.11;
    # without waves, both give the background coefficient.
    u_s, part = (0.4, "m/s"), (np.array([0.0, 0.5, 0.9]), "")
    before = value(
        "ecmwf_wam_charnock_coefficient", "", alpha_hat=(0.0065, ""), x_w=part
    )
    assert before[0] == pytest.approx(0.0065)
    background = value(
        "ecmwf_wam_background_roughness_length", "m", alpha_hat=(0.0065, ""), u_s=u_s
    )
    name = "ecmwf_wam_charnock_coefficient_background_roughness"
    given = {"z_b": (background, "m"), "u_s": u_s, "x_w": part}
    after = value(name, "", g=(9.80665, "m/s**2"), **given)
    assert after == pytest.approx(before)
    whole = F["ecmwf_wam_charnock_coefficient"].evaluate(
        alpha_hat=Q_(0.0065, ""), x_w=Q_(1.0, "")
    )
    assert math.isnan(whole.magnitude)


# --- COARE 3.6 with waves ---------------------------------------------


def outputs_with_waves() -> dict[str, np.ndarray]:
    """Ten rows of the data of COARE 3.6 and of its outputs with waves."""
    path = EXAMPLES / "data" / "coare36_waves_test.csv"
    lines = path.read_text(encoding="utf-8").splitlines()
    rows = [line.split(",") for line in lines if not line.startswith("#")]
    table = np.array(rows[1:], dtype=float)
    return {name: table[:, i] for i, name in enumerate(rows[0])}


def coare_inputs(m: dict[str, np.ndarray]) -> dict[str, Any]:
    """The inputs the code computes, by the script of the guide, and waves."""
    script = EXAMPLES / "coare_system.py"
    spec = importlib.util.spec_from_file_location("coare_system_waves", script)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    inputs: dict[str, Any] = module.code_inputs(m)
    return inputs | {"H_m0": Q_(m["sigH"], "m"), "c_p": Q_(m["cp"], "m/s")}


M = outputs_with_waves()


def test_the_roughness_length_of_the_code_over_waves() -> None:
    given = coare_inputs(M)
    u_s = Q_(M["usr"], "m/s")
    rough = F["coare36_roughness_length_sea_state"].evaluate(
        H_m0=given["H_m0"], u_s=u_s, c_p=given["c_p"]
    )
    alpha = F["charnock_coefficient_from_roughness_length"].evaluate(
        z_r=rough, u_s=u_s, g=given["g"]
    )
    total = F["edson2013_roughness_length_momentum"].evaluate(
        alpha=alpha, u_s=u_s, nu=given["nu"], g=given["g"]
    )
    assert total.to("m").magnitude == pytest.approx(M["zo"], rel=1e-7)


def test_the_system_gives_back_the_outputs_of_the_code_over_waves() -> None:
    system = CATALOG.systems["coare36_surface_layer_waves"]
    solution = system.evaluate(**coare_inputs(M))
    assert (solution.status == CONVERGED).all()
    for name, column, unit, rtol in (
        ("u_s", "usr", "m/s", 1e-6),
        ("q_s", "qsr", "kg/kg", 3e-6),
        ("L", "L", "m", 1e-5),
        ("z_0M", "zo", "m", 3e-6),
        ("u_g", "gust", "m/s", 5e-6),
        ("T_s", "tsr", "K", 1e-4),
    ):
        assert solution[name].to(unit).magnitude == pytest.approx(M[column], rel=rtol)


# --- Search -----------------------------------------------------------


@pytest.mark.parametrize(
    ("words", "term"),
    [
        ("H1/3", "h13"),
        ("Hs", "hs"),
        ("SWH", "swh"),
        ("hauteur significative", "hauteur_significative"),
    ],
)
def test_the_names_of_the_significant_height_find_it(words: str, term: str) -> None:
    assert f"trade_terms.{term}" in CATALOG.search(words).refs
    kinds = [m.kind for m in CATALOG.trade_terms[term].meanings]
    assert kinds[0] == "SignificantWaveHeight"
