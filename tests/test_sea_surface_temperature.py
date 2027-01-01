# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the cool skin and the warm layer of the sea.

Expected values are the outputs of the code of COARE 3.6 on its test data
(docs/examples/data/NOTICE.md), or worked by hand from the equations, as
each test says.
"""

import importlib.util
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
SYSTEM = CATALOG.systems["coare36_surface_layer_cool_skin"]
EXAMPLES = Path(__file__).parents[1] / "docs" / "examples"


def measurements() -> dict[str, np.ndarray]:
    """Ten rows of the data of COARE 3.6 and of its outputs, cool skin on."""
    path = EXAMPLES / "data" / "coare36_cool_skin_test.csv"
    lines = path.read_text(encoding="utf-8").splitlines()
    rows = [line.split(",") for line in lines if not line.startswith("#")]
    table = np.array(rows[1:], dtype=float)
    return {name: table[:, i] for i, name in enumerate(rows[0])}


M = measurements()
#: The constants of the code for the water (lines 350 to 353).
WATER: dict[str, Any] = {
    "rho_w": Q_(1022, "kg/m**3"),
    "c_w": Q_(4000, "J/kg/K"),
    "nu_w": Q_(1e-6, "m**2/s"),
    "k_w": Q_(0.6, "W/m/K"),
}


def reference_salinity(practical: Any) -> Any:
    """Salinity on the reference scale, which the catalog takes: the
    Practical Salinity of the code times 35.16504/35 g/kg (TEOS-10)."""
    return Q_(practical * 35.16504 / 35, "g/kg")


def expansion(t: np.ndarray, salinity: np.ndarray) -> Any:
    """Thermal expansion of sea water, as the code has it (lines 340 to 344)."""
    salt = 2.1e-5 * (t + 3.2) ** 0.79
    fresh = (2.2 * (t - 1) ** 0.82 - 5) * 1e-5
    return Q_(fresh + (salt - fresh) * salinity / 35, "1/K")


def code_inputs() -> dict[str, Any]:
    """The inputs of the surface layer, by the script of the guide."""
    script = EXAMPLES / "coare_system.py"
    spec = importlib.util.spec_from_file_location("coare_system_skin", script)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    nothing = np.zeros_like(M["u"])
    inputs: dict[str, Any] = module.code_inputs({**M, "T_skin": nothing, "Qs": nothing})
    return {k: v for k, v in inputs.items() if k not in {"T_surf", "q_surf"}}


def saturation(t: np.ndarray) -> Any:
    """Saturation specific humidity over the sea of the code, qsat26sea."""
    e = 6.1121 * np.exp(17.502 * t / (t + 240.97)) * (1.0007 + 3.46e-6 * M["P"])
    e = e * (1 - 0.02 * M["Ss"] / 35)
    return Q_(0.622 * e / (M["P"] - 0.378 * e), "kg/kg")


def test_each_step_of_the_cool_skin_gives_the_output_of_the_code() -> None:
    rho_a, latent = Q_(M["rhoa"], "kg/m**3"), Q_(M["Le"], "J/kg")
    u_s, q_s = Q_(M["usr"], "m/s"), Q_(M["qsr"], "kg/kg")
    sensible = F["coare36_sensible_heat_flux"].evaluate(
        rho_a=rho_a, u_s=u_s, T_s=Q_(M["tsr"], "K")
    )
    assert -sensible.to("W/m**2").magnitude == pytest.approx(M["hsb"], rel=1e-8)
    vapour = F["coare36_latent_heat_flux"].evaluate(
        rho_a=rho_a, L_e=latent, u_s=u_s, q_s=q_s
    )
    assert -vapour.to("W/m**2").magnitude == pytest.approx(M["hlb"], rel=1e-8)
    absorbed = F["cool_skin_absorbed_shortwave_fraction"].evaluate(
        delta=Q_(M["dz_skin"], "m")
    )
    loss = F["cool_skin_heat_loss"].evaluate(
        Q_H=sensible,
        Q_E=vapour,
        L_net=Q_(M["lw_net"], "W/m**2"),
        S_net=Q_(M["sw_net"], "W/m**2"),
        f_s=absorbed,
    )
    water = F["friction_velocity_in_water"].evaluate(
        u_s=u_s, rho_a=rho_a, rho_w=WATER["rho_w"]
    )
    saunders = F["coare36_saunders_coefficient"].evaluate(
        Q_c=loss,
        Q_E=vapour,
        L_e=latent,
        u_sw=water,
        S_w=reference_salinity(M["Ss"]),
        alpha_w=expansion(M["T_sub"], M["Ss"]),
        g=code_inputs()["g"],
        **WATER,
    )
    delta = F["cool_skin_thickness"].evaluate(
        lambda_s=saunders, nu_w=WATER["nu_w"], u_sw=water
    )
    assert delta.to("m").magnitude == pytest.approx(M["dz_skin"], rel=1e-7)
    below = Q_(M["T_sub"] + 273.16, "K")
    skin = F["sea_surface_skin_temperature"].evaluate(
        T_sub=below, Q_c=loss, delta=delta, k_w=WATER["k_w"]
    )
    assert (below - skin).magnitude == pytest.approx(M["dT_skinx"], rel=1e-7)


def test_the_system_gives_back_the_outputs_of_the_code() -> None:
    solution = SYSTEM.evaluate(
        **code_inputs(),
        T_sub=Q_(M["T_sub"] + 273.16, "K"),
        q_sub=saturation(M["T_sub"]),
        L_down=Q_(M["lw_dn"], "W/m**2"),
        S_net=Q_(M["sw_net"], "W/m**2"),
        rho_a=Q_(M["rhoa"], "kg/m**3"),
        L_e=Q_(M["Le"], "J/kg"),
        S_w=reference_salinity(M["Ss"]),
        alpha_w=expansion(M["T_sub"], M["Ss"]),
        epsilon=Q_(0.97, ""),
        **WATER,
    )
    assert (solution.status == CONVERGED).all()
    cooling = M["T_sub"] + 273.16 - solution["T_surf"].to("K").magnitude
    # The constant of Stefan and Boltzmann of the code has three digits.
    assert cooling == pytest.approx(M["dT_skinx"], rel=3e-4)
    for name, column, unit, rtol in (
        ("delta", "dz_skin", "m", 3e-5),
        ("u_s", "usr", "m/s", 3e-6),
        ("q_s", "qsr", "kg/kg", 3e-5),
        ("T_s", "tsr", "K", 1e-3),
        ("L", "L", "m", 1e-4),
    ):
        assert solution[name].to(unit).magnitude == pytest.approx(M[column], rel=rtol)


def test_the_system_beyond_the_data_of_the_code() -> None:
    # Strong winds, where the absorbed part is negative, and an air warmer
    # than the sea, whose skin gains buoyancy: Newton's method finds what
    # the passes of the code give.
    wind = np.array([2.0, 10.0, 15.0, 20.0, 30.0])
    same = np.ones_like(wind)
    for air, sea, longwave in ((25.0, 26.0, 400.0), (30.0, 20.0, 450.0)):
        given: dict[str, Any] = {
            "T": Q_((air + 273.16) * same, "K"),
            "T_sub": Q_((sea + 273.16) * same, "K"),
            "q": Q_(0.016 * same, "kg/kg"),
            "q_sub": Q_((0.021 if sea > 25 else 0.0144) * same, "kg/kg"),
            "U": Q_(wind, "m/s"),
            "z_u": Q_(10.0, "m"),
            "z_t": Q_(10.0, "m"),
            "z_q": Q_(10.0, "m"),
            "z_i": Q_(600.0, "m"),
            "nu": Q_(1.5e-5, "m**2/s"),
            "g": Q_(9.81, "m/s**2"),
            "rho_a": Q_(1.18, "kg/m**3"),
            "L_e": Q_(2.45e6, "J/kg"),
            "L_down": Q_(longwave, "W/m**2"),
            "S_net": Q_(300.0, "W/m**2"),
            "S_w": reference_salinity(35.0),
            "alpha_w": Q_(2.5e-4, "1/K"),
            "epsilon": Q_(0.97, ""),
            **WATER,
        }
        newton = SYSTEM.evaluate(**given)
        passes = SYSTEM.evaluate(method="fixed-point", **given)
        assert (newton.status == CONVERGED).all()
        found = newton["T_surf"].to("K").magnitude
        assert np.isfinite(found).all()
        # Ten passes are not at their limit in the lightest wind.
        assert found == pytest.approx(passes["T_surf"].to("K").magnitude, abs=2e-3)


def test_the_sunlight_absorbed_by_the_skin() -> None:
    # Worked by hand: 0.065 + 0.011 - 0.066 (1 - e^-1.25) = 0.0289 for 1 mm.
    def part(millimetres: float) -> float:
        found = F["cool_skin_absorbed_shortwave_fraction"].evaluate(
            delta=Q_(millimetres, "mm")
        )
        return float(found.magnitude)

    assert part(1.0) == pytest.approx(0.0289, abs=1e-4)
    assert part(0.32) > 0
    assert np.isnan(part(0.30))


def test_the_humidity_at_the_skin() -> None:
    # Worked by hand: 0.622 x 2.45e6 x 0.3 / (287.1 x 300^2) = 0.017693,
    # so 1.77 % less than below the skin for a cooling of 0.3 K.
    found = F["coare36_surface_humidity_of_cool_skin"].evaluate(
        q_sub=Q_(0.020, "kg/kg"),
        T_sub=Q_(300.0, "K"),
        T_surf=Q_(299.7, "K"),
        L_e=Q_(2.45e6, "J/kg"),
    )
    assert found.to("kg/kg").magnitude == pytest.approx(
        0.020 * (1 - 0.017693), rel=1e-5
    )


def test_a_skin_that_gains_buoyancy_keeps_the_largest_coefficient() -> None:
    def coefficient(loss: float, salinity: float) -> float:
        found = F["coare36_saunders_coefficient"].evaluate(
            Q_c=Q_(loss, "W/m**2"),
            Q_E=Q_(-100, "W/m**2"),
            L_e=Q_(2.45e6, "J/kg"),
            u_sw=Q_(0.007, "m/s"),
            S_w=reference_salinity(salinity),
            alpha_w=Q_(3e-4, "1/K"),
            g=Q_(9.81, "m/s**2"),
            **WATER,
        )
        return float(found.magnitude)

    assert coefficient(-200, 35) == pytest.approx(6)
    # Worked by hand: 16 g c rho nu^3 alpha Q / (k^2 u^4) for 200 W/m2, hence
    # 6 / (1 + x^0.75)^(1/3) in nearly fresh water.
    x = 16 * 9.81 * 4000 * 1022 * 1e-18 * 3e-4 * 200 / (0.36 * 0.007**4)
    fresh = 6 / (1 + x**0.75) ** (1 / 3)
    assert coefficient(200, 3) == pytest.approx(fresh, rel=0.01)
    # The salt left by the evaporation thins the skin.
    assert coefficient(200, 35) < coefficient(200, 3)


def test_the_warm_layer_from_its_top_to_its_base() -> None:
    def temperature(depth: float) -> float:
        found = F["kang2024_warm_layer_temperature"].evaluate(
            T_sub=Q_(302, "K"),
            T_d=Q_(300, "K"),
            z=Q_(depth, "m"),
            d=Q_(5, "m"),
            delta=Q_(0.001, "m"),
        )
        return float(found.to("K").magnitude)

    assert temperature(0.001) == pytest.approx(302)
    assert temperature(5) == pytest.approx(300)
    # Half of the warming is gone at a tenth of the depth: 0.1^0.3 = 0.50.
    assert temperature(0.5) == pytest.approx(301, abs=0.01)
    assert np.isnan(temperature(6))


def test_the_kinds_of_the_surface_of_the_sea_are_kept_apart() -> None:
    assert feeds("SeaSurfaceSkinTemperature", "ThermodynamicTemperature")
    assert not feeds("SeaSurfaceSkinTemperature", "SeaSurfaceSubskinTemperature")
    assert not feeds("FrictionVelocityInWater", "FrictionVelocity")
    assert not feeds("FrictionVelocity", "FrictionVelocityInWater")


def test_the_cool_skin_is_found() -> None:
    assert "systems.coare36_surface_layer_cool_skin" in CATALOG.search("cool skin").refs
    assert "trade_terms.sst" in CATALOG.search("SST").refs
