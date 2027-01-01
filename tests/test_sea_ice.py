# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Growth, strength, albedo and weight of the sea ice."""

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


def conductivity(temperature: float) -> float:
    key = "yen1981_pure_ice_conductivity"
    return float(value(key, "W/(m*K)", T=Q_(temperature, "K")))


def test_the_ice_of_stefan_is_the_example_of_the_source() -> None:
    # Zhaka et al. (2022), p. 688.
    k = conductivity(273.15)
    assert k == pytest.approx(2.07, abs=0.005)

    def thickness(days: float) -> float:
        h = value(
            "stefan_ice_thickness",
            "mm",
            theta=Q_(days, "K*day"),
            k_i=Q_(k, "W/(m*K)"),
            rho_i=Q_(917.0, "kg/m^3"),
            L_f=Q_(3.88, "W*day/kg"),
        )
        return float(h)

    assert thickness(1.0) == pytest.approx(34.12, abs=0.01)
    assert thickness(400.0) == pytest.approx(20 * thickness(1.0))
    assert thickness(0.0) == 0


def test_cold_ice_conducts_better_and_water_is_refused() -> None:
    assert conductivity(253.15) > conductivity(273.15)
    assert np.isnan(conductivity(280.0))


def test_the_strength_falls_when_the_ice_opens() -> None:
    def strength(volume: float, area: float) -> float:
        inputs = {"V_i": Q_(volume, "m"), "A": Q_(area, "")}
        return float(value("hibler1979_ice_strength", "N/m", **inputs))

    assert strength(1.0, 1.0) == pytest.approx(20000)
    assert strength(2.0, 1.0) == pytest.approx(40000)
    assert strength(1.0, 1.0) / strength(1.0, 0.9) == pytest.approx(np.exp(2))
    names = CATALOG.kinds["SeaIceStrength"].cf_standard_names
    assert names == ("compressive_strength_of_sea_ice",)


def bare(thickness: Any, thick: float = 0.6, water: float = 0.066) -> Any:
    return value(
        "si3_bare_ice_albedo",
        "",
        h_i=Q_(thickness, "m"),
        alpha_t=Q_(thick, ""),
        alpha_w=Q_(water, ""),
    )


def test_the_bare_ice_goes_from_the_sea_to_thick_ice() -> None:
    assert bare(0.0) == pytest.approx(0.066)
    assert bare(0.05) == pytest.approx(0.18)
    assert bare(1.5) == pytest.approx(0.6)
    assert bare(3.0) == pytest.approx(0.6)
    # Continuous on both sides of its two limits.
    for limit in (0.05, 1.5):
        assert bare(limit - 1e-6) == pytest.approx(bare(limit + 1e-6), abs=1e-4)
    # Computed apart from the package.
    assert bare(1.0) == pytest.approx(0.549931, abs=1e-5)
    assert np.all(np.diff(bare(np.linspace(0, 1.5, 40))) > 0)


def test_the_snow_hides_the_ice() -> None:
    def snowy(depth: float, scale: float = 0.02) -> float:
        albedo = value(
            "si3_snow_covered_ice_albedo",
            "",
            h_s=Q_(depth, "m"),
            alpha_i=Q_(0.6, ""),
            alpha_d=Q_(0.85, ""),
            h_r=Q_(scale, "m"),
        )
        return float(albedo)

    assert snowy(0.0) == pytest.approx(0.6)
    assert snowy(0.1) == pytest.approx(0.85, abs=0.002)
    assert snowy(0.02) == pytest.approx(0.758030, abs=1e-6)
    # Wet snow, whose scale is larger, hides less.
    assert snowy(0.02, 0.03) < snowy(0.02)
    output = F["si3_bare_ice_albedo"].output.kind
    assert feeds(output, "OvercastSkyAlbedo")
    assert not feeds(output, "ClearSkyAlbedo")


def test_the_clear_sky_lowers_the_albedo() -> None:
    def clear(overcast: float) -> float:
        inputs = {"alpha_o": Q_(overcast, "")}
        return float(value("si3_clear_sky_albedo", "", **inputs))

    assert clear(0.5) == pytest.approx(0.4434, abs=1e-6)
    assert clear(0.93) == pytest.approx(0.8523859, abs=1e-7)
    # Read on figure 7.2: a correction of 0.056 at 0.49, 0.077 at 0.93.
    assert 0.49 - clear(0.49) == pytest.approx(0.056, abs=0.002)
    assert 0.93 - clear(0.93) == pytest.approx(0.077, abs=0.002)


def test_the_weight_of_the_ice_is_taken_back() -> None:
    # A metre of ice at 900 kg/m3 lowers the water by 0.88 m.
    level = value(
        "effective_sea_level_under_ice",
        "m",
        eta=Q_(-0.5, "m"),
        p_i=Q_(900 * 9.81, "Pa"),
        g=Q_(9.81, "m/s^2"),
        rho=Q_(1025.0, "kg/m^3"),
    )
    assert level == pytest.approx(-0.5 + 900 / 1025)


@pytest.mark.parametrize("word", ["ice growth", "ice albedo", "ridging", "degree days"])
def test_the_ice_is_found(word: str) -> None:
    found = {f.family for f in CATALOG.search(word).formulations}
    assert "sea-ice" in found


def under_snow(insulance: float) -> float:
    h = value(
        "ice_thickness_under_snow",
        "mm",
        theta=Q_(100.0, "K*day"),
        r_sa=Q_(insulance, "m^2*K/W"),
        k_i=Q_(2.2, "W/(m*K)"),
        rho_i=Q_(917.0, "kg/m^3"),
        L_f=Q_(333.6, "kJ/kg"),
    )
    return float(h)


def test_the_snow_slows_the_growth_of_the_ice() -> None:
    bare = value(
        "stefan_ice_thickness",
        "mm",
        theta=Q_(100.0, "K*day"),
        k_i=Q_(2.2, "W/(m*K)"),
        rho_i=Q_(917.0, "kg/m^3"),
        L_f=Q_(333.6, "kJ/kg"),
    )
    assert under_snow(0.0) == pytest.approx(bare)
    assert under_snow(0.5) < under_snow(0.05) < bare


def test_the_ice_under_snow_grows_at_the_rate_of_the_heat_it_lets_out() -> None:
    # Zhaka et al. (2022), eq. 20: theta = rho L (H^2 / (2 k) + H h_e).
    h = under_snow(0.5) / 1000
    heat = 917.0 * 333.6e3 * (h**2 / (2 * 2.2) + h * 0.5)
    assert heat / 86400 == pytest.approx(100.0)


def test_the_insulance_adds_the_snow_and_the_air() -> None:
    def insulance(depth: float) -> float:
        r = value(
            "insulance_of_snow_and_air",
            "m^2*K/W",
            h_s=Q_(depth, "m"),
            k_s=Q_(0.23, "W/(m*K)"),
            h_a=Q_(20.0, "W/(m^2*K)"),
        )
        return float(r)

    assert insulance(0.0) == pytest.approx(0.05)
    assert insulance(0.1) == pytest.approx(0.1 / 0.23 + 0.05)
