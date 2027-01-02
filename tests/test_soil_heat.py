# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Heat flux into the soil and thermal conductivity of a soil.

Expected values are printed by the sources or computed by hand from
their numbers, as each test says.
"""

import math
from typing import Any

import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

Input = tuple[float, str]
FLUX = "MJ/(m^2*day)"
CONDUCTIVITY = "W/(m*K)"


def value(name: str, unit: str, /, **inputs: Input) -> float:
    quantities: dict[str, Any] = {k: Q_(x, u) for k, (x, u) in inputs.items()}
    return float(F[name].evaluate(**quantities).to(unit).magnitude)


# --- Flux at the surface ----------------------------------------------


def test_the_monthly_flux_is_the_example_of_the_source() -> None:
    # Pereira et al. (2025), example 3.12: Algiers, 0.33 MJ/(m2 d) in April.
    march, april, may = (14.1, "degC"), (16.1, "degC"), (18.8, "degC")
    both = value("fao56_monthly_soil_heat_flux", FLUX, T_n=may, T_p=march)
    assert both == pytest.approx(0.33, abs=0.005)
    before = value(
        "fao56_monthly_soil_heat_flux_without_next_month", FLUX, T_m=april, T_p=march
    )
    assert before == pytest.approx(0.28)


def test_the_monthly_flux_is_the_heat_stored_over_two_metres() -> None:
    # 2.1 MJ/(m3 K) over 2 m and two months of 30.4 days: 0.069, for 0.07.
    stored = value(
        "soil_heat_flux_from_temperature_change",
        FLUX,
        c_s=(2.1e6, "J/(m^3*K)"),
        T_i=(18.8, "degC"),
        T_p=(14.1, "degC"),
        dt=(60.8, "day"),
        dz=(2, "m"),
    )
    assert stored == pytest.approx(0.33, abs=0.01)


def test_the_flux_of_a_month_gives_the_evapotranspiration_of_bangkok() -> None:
    # Pereira et al. (2025), example 4.1, pp. 117 and 118: 5.72 mm/d in April.
    soil = F["fao56_monthly_soil_heat_flux_without_next_month"].evaluate(
        T_m=Q_(30.2, "degC"), T_p=Q_(29.2, "degC")
    )
    assert soil.to(FLUX).magnitude == pytest.approx(0.14)
    grass = F["fao56_reference_evapotranspiration"].evaluate(
        R_n=Q_(14.33, FLUX),
        G=soil,
        T=Q_(30.2, "degC"),
        u_2=Q_(2, "m/s"),
        e_s=Q_(4.42, "kPa"),
        e_a=Q_(2.85, "kPa"),
        Delta=Q_(0.246, "kPa/K"),
        P=Q_(101.3, "kPa"),
    )
    assert grass.to("mm/day").magnitude == pytest.approx(5.72, abs=0.01)


@pytest.mark.parametrize(("net", "flux"), [(300, 30), (0, 0), (-50, -25)])
def test_the_hourly_flux_follows_the_sign_of_the_radiation(
    net: float, flux: float
) -> None:
    found = value("fao56_hourly_soil_heat_flux", "W/m^2", R_n=(net, "W/m^2"))
    assert found == pytest.approx(flux)


def test_clipped_grass_lets_a_tenth_of_the_radiation_in() -> None:
    # Pereira et al. (2025), p. 57: a leaf area index of 2.8 gives 0.1 R_n.
    grass = value(
        "choudhury_soil_heat_flux", "W/m^2", LAI=(2.8, ""), R_n=(300, "W/m^2")
    )
    assert grass == pytest.approx(30, rel=0.02)


def test_the_fluxes_feed_the_evapotranspiration() -> None:
    fluxes = {
        f.key
        for f in CATALOG.formulations_of("DownwardSoilHeatFlux")
        if f.family == "soil-heat"
    }
    assert len(fluxes) == 5
    balance = F["penman_monteith_latent_heat_flux"]
    heat = next(q for q in balance.inputs if q.identifier == "G")
    assert all(feeds(F[key].output.kind, heat.kind) for key in fluxes)


# --- Thermal conductivity ---------------------------------------------


def test_the_dry_conductivity() -> None:
    # By hand: (0.135 x 1515 + 64.7) / (2700 - 0.947 x 1515) = 269.2 / 1265.3.
    dry = value(
        "johansen1975_dry_soil_thermal_conductivity",
        CONDUCTIVITY,
        rho_d=(1515, "kg/m^3"),
    )
    assert dry == pytest.approx(0.2128, abs=1e-4)


def saturated(porosity: float, unfrozen: float) -> float:
    return value(
        "johansen1975_saturated_soil_thermal_conductivity",
        CONDUCTIVITY,
        k_s=(3.44, CONDUCTIVITY),
        k_i=(2.2, CONDUCTIVITY),
        k_w=(0.57, CONDUCTIVITY),
        n=(porosity, ""),
        w_u=(unfrozen, ""),
    )


def test_the_saturated_conductivity_goes_from_the_grains_to_the_water() -> None:
    assert saturated(0, 0) == pytest.approx(3.44)
    assert saturated(1, 1) == pytest.approx(0.57)
    assert saturated(1, 0) == pytest.approx(2.2)
    # Ice conducts better than water: a frozen soil does too.
    assert saturated(0.4, 0) > saturated(0.4, 0.1) > saturated(0.4, 0.4)
    assert saturated(0.4, 0.4) == pytest.approx(math.sqrt(3.44**1.2 * 0.57**0.8))
    assert math.isnan(saturated(0.4, 0.5))


def kersten(soil: str, saturation: float) -> float:
    return value(f"johansen1975_kersten_number_{soil}_soil", "", S_r=(saturation, ""))


def test_the_kersten_number_goes_from_dry_to_saturated() -> None:
    assert kersten("fine", 1) == pytest.approx(1)
    assert kersten("coarse", 1) == pytest.approx(1)
    assert kersten("fine", 0.1) == pytest.approx(0, abs=1e-12)
    assert kersten("coarse", 0.1) == pytest.approx(0.3)
    assert math.isnan(kersten("fine", 0.05))


def test_the_conductivity_lies_between_dry_and_saturated() -> None:
    def conductivity(number: float) -> float:
        return value(
            "johansen1975_soil_thermal_conductivity",
            CONDUCTIVITY,
            k_sat=(1.676, CONDUCTIVITY),
            k_dry=(0.19, CONDUCTIVITY),
            K_e=(number, ""),
        )

    assert conductivity(0) == pytest.approx(0.19)
    assert conductivity(1) == pytest.approx(1.676)
    assert conductivity(0.5) == pytest.approx(0.933)


def test_the_silty_clay_of_the_source() -> None:
    # Farouki (1981), figure 160, example 2: a silty clay with 20 % of quartz,
    # 1600 kg/m3, seven tenths saturated, 1.2 W/(m K) read on a graph.
    porosity = 1 - 1600 / 2700
    dry = F["johansen1975_dry_soil_thermal_conductivity"].evaluate(
        rho_d=Q_(1600, "kg/m^3")
    )
    wet = F["johansen1975_saturated_soil_thermal_conductivity"].evaluate(
        k_s=Q_(7.7**0.2 * 2**0.8, CONDUCTIVITY),
        k_i=Q_(2.2, CONDUCTIVITY),
        k_w=Q_(0.57, CONDUCTIVITY),
        n=Q_(porosity, ""),
        w_u=Q_(porosity, ""),
    )
    number = F["johansen1975_kersten_number_fine_soil"].evaluate(S_r=Q_(0.7, ""))
    clay = F["johansen1975_soil_thermal_conductivity"].evaluate(
        k_sat=wet, k_dry=dry, K_e=number
    )
    assert clay.to(CONDUCTIVITY).magnitude == pytest.approx(1.2, abs=0.05)


@pytest.mark.parametrize("word", ["ground heat flux", "Kersten", "Johansen"])
def test_the_heat_of_the_soil_is_found(word: str) -> None:
    found = [F[f.key].family for f in CATALOG.search(word).formulations]
    assert "soil-heat" in found
