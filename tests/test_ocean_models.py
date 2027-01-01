# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Simplified equations of state, vertical mixing, bottom friction, current."""

from typing import Any

import numpy as np
import pytest

from nomogram.catalog import catalog
from nomogram.comparison import feeds
from nomogram.units import Q_

CATALOG = catalog()
F = CATALOG.formulations

SIMPLIFIED = {
    "linear": "roquet2015_linear_density",
    "cabbeling": "roquet2015_cabbeling_density",
    "thermobaric": "roquet2015_cabbeling_thermobaric_density",
    "freezing": "roquet2015_freezing_density",
    "nemo": "nemo_simplified_density",
}


def value(key: str, to: str, **inputs: Any) -> Any:
    return F[key].evaluate(**inputs).to(to).magnitude


def kind_of(key: str, name: str) -> str:
    return next(q.kind for q in F[key].inputs if q.identifier == name)


def density(name: str, temperature: Any, salinity: float = 35.0, z: float = 0) -> Any:
    f = F[SIMPLIFIED[name]]
    given: dict[str, Any] = {
        "Theta": Q_(temperature, "degC"),
        "S_A": Q_(salinity, "g/kg"),
        "Theta_r": Q_(10.0, "degC"),
        "S_r": Q_(35.0, "g/kg"),
        "rho_r": Q_(1026.0, "kg/m**3"),
        "z": Q_(z, "m"),
    }
    names = {q.identifier for q in f.inputs}
    return value(f.key, "kg/m**3", **{k: v for k, v in given.items() if k in names})


def expansion(name: str, temperature: float, z: float = 0) -> float:
    warm, cold = (density(name, temperature + d, z=z) for d in (0.5, -0.5))
    return float(cold - warm)


def test_the_simplified_density_of_nemo_from_its_table() -> None:
    assert density("nemo", 10.0) == 1026
    # One kelvin and one gram per kilogram, from table 6.1.
    assert density("nemo", 11.0) - 1026 == pytest.approx(-0.1655 * (1 + 5.952e-2 / 2))
    assert density("nemo", 10.0, 36.0) - 1026 == pytest.approx(
        0.76554 * (1 - 5.4914e-4 / 2)
    )


def test_the_freezing_equation_keeps_the_expansion_it_imposes() -> None:
    # Page 2569: 0.028 kg/(m3 K) at -1.9 degC.
    assert expansion("freezing", -1.9) == pytest.approx(0.028, abs=1e-4)
    assert expansion("linear", -1.9) == pytest.approx(0.1775)


def test_the_warm_water_expands_as_that_of_eos80() -> None:
    eos80 = [
        value(
            "eos80_density_at_atmospheric_pressure",
            "kg/m**3",
            S=Q_(35.16504, "g/kg"),
            t=t,
        )
        for t in (Q_(5.0, "degC"), Q_(25.0, "degC"))
    ]
    reference = eos80[0] - eos80[1]
    assert reference == pytest.approx(4.33, abs=0.01)
    for name in SIMPLIFIED:
        contrast = density(name, 5.0) - density(name, 25.0)
        # The linear equation departs from it by 18 %.
        allowed = 0.2 if name == "linear" else 0.03
        assert contrast == pytest.approx(reference, rel=allowed)


def test_the_expansion_grows_with_the_depth() -> None:
    # z is positive downward: a depth of 1 m for 1 dbar (Roquet et al. 2015,
    # p. 2564). Table 3 for two of them; a_0 mu_1 for NEMO, which its own
    # term in 2.468e-5, of the complete expansion, comes close to.
    gains = {"thermobaric": 2.5681e-5, "freezing": 3.4977e-5, "nemo": 2.468e-5}
    for name, expected in gains.items():
        gain = (expansion(name, 4.0, 4000) - expansion(name, 4.0, 0)) / 4000
        assert gain == pytest.approx(expected, rel=5e-3)
        assert np.isnan(density(name, 4.0, z=-1.0))


def test_the_contraction_falls_with_the_depth_in_nemo() -> None:
    def contraction(z: float) -> float:
        return float(density("nemo", 10.0, 35.5, z) - density("nemo", 10.0, 34.5, z))

    gain = (contraction(4000) - contraction(0)) / 4000
    # Roquet et al. (2015), table 3, second-order line: -8.24e-6.
    assert gain == pytest.approx(-8.24e-6, rel=0.05)


def test_a_warm_brackish_water_has_a_density() -> None:
    for name in SIMPLIFIED:
        assert 995 < density(name, 25.0, 5.0) < 1002
    gain = density("linear", 25.0, 6.0) - density("linear", 25.0, 5.0)
    assert gain == pytest.approx(0.7718)
    # The reference water keeps its density.
    assert density("freezing", 10.0, 35.0, 3000) == pytest.approx(1026)


def mixing(ri: Any) -> tuple[Any, Any, Any]:
    none = Q_(0.0, "m**2/s")
    nu = F["pacanowski_philander1981_viscosity"].evaluate(
        Ri=Q_(ri, ""), nu_0=Q_(1e-2, "m**2/s"), nu_b=none
    )
    kappa = value(
        "pacanowski_philander1981_diffusivity",
        "m**2/s",
        nu=nu,
        Ri=Q_(ri, ""),
        kappa_b=none,
    )
    large = value("large1994_shear_diffusivity", "m**2/s", Ri=Q_(ri, ""))
    return nu.to("m**2/s").magnitude, kappa, large


def test_the_mixing_falls_with_the_richardson_number() -> None:
    ri = np.array([0.0, 0.2, 0.5, 1.0])
    nu, kappa, large = mixing(ri)
    assert nu == pytest.approx(1e-2 / (1 + 5 * ri) ** 2)
    # CVMix, equation 5.6: the turbulent Prandtl number.
    assert nu / kappa == pytest.approx(1 + 5 * ri)
    assert large == pytest.approx(
        5e-3 * np.array([1, (45 / 49) ** 3, (24 / 49) ** 3, 0])
    )
    nu, kappa, large = mixing(-0.3)
    assert np.isnan(nu)
    assert np.isnan(kappa)
    assert large == 5e-3


def test_the_mixing_by_the_shear_falls_fastest_where_cvmix_says() -> None:
    # Near 0.4 Ri_0 (p. 24): the exponent 2 within the cube, where the
    # documentation of CROCO prints 1 - (Ri/Ri_0)^3, steepest at Ri_0.
    ri = np.linspace(0, 0.7, 701)
    steepest = ri[np.argmin(np.gradient(mixing(ri)[2], ri))]
    assert steepest / 0.7 == pytest.approx(0.447, abs=0.01)


def test_the_richardson_number_of_a_current() -> None:
    # 1e-2 1/s of buoyancy and as much of shear, along one axis or both.
    ri = F["richardson_number_of_currents"]
    n2, shear, none = Q_(1e-4, "1/s**2"), Q_(1e-2, "1/s"), Q_(0.0, "1/s")
    assert ri.evaluate(N__2=n2, S_u=shear, S_v=none).magnitude == pytest.approx(1)
    assert ri.evaluate(N__2=n2, S_u=shear, S_v=shear).magnitude == pytest.approx(0.5)


def test_the_friction_on_the_bottom() -> None:
    drag = "log_layer_bottom_drag_coefficient"
    rough = Q_(3e-3, "m")
    at_half, at_one = (value(drag, "", z_b=Q_(z, "m"), z_0=rough) for z in (0.5, 1.0))
    # The height where the speed is taken changes the coefficient by 29 %.
    assert at_half == pytest.approx((0.4 / np.log(0.5 / 3e-3)) ** 2)
    assert at_half / at_one == pytest.approx(1.29, abs=0.01)
    water = {"rho": Q_(1026.0, "kg/m**3"), "C_D": Q_(1e-3, "")}
    speed = Q_(0.1, "m/s")
    alone = value(
        "quadratic_bottom_stress", "Pa", U=speed, e_b=Q_(0.0, "m**2/s**2"), **water
    )
    assert alone == pytest.approx(1.026e-2)
    # The default energy, a speed of 5 cm/s.
    tides = value(
        "quadratic_bottom_stress", "Pa", U=speed, e_b=Q_(2.5e-3, "m**2/s**2"), **water
    )
    assert tides / alone == pytest.approx(np.sqrt(1.25))


def test_the_current_reduces_the_stress_of_the_wind_it_follows() -> None:
    coupling = "renault2020_coupling_coefficient"
    # Page 9: -0.0007 N s/m3 below 3 m/s, its value there.
    for speed in (0.0, 2.999, 3.0):
        assert value(coupling, "N*s/m**3", U_10=Q_(speed, "m/s")) == pytest.approx(
            -7e-4, abs=1e-5
        )
    wind, current = Q_(10.0, "m/s"), Q_(0.5, "m/s")
    none = Q_(0.0, "m/s")
    relative = value(
        "wind_speed_relative_to_current",
        "m/s",
        u_a=wind,
        v_a=none,
        u_o=current,
        v_o=none,
    )
    assert relative == pytest.approx(9.5)
    absolute = 1.22 * 1.2e-3 * 100
    corrected = value(
        "renault2020_stress_with_current",
        "Pa",
        tau_0=Q_(absolute, "Pa"),
        s_tau=F[coupling].evaluate(U_10=wind),
        u_o=current,
    )
    # 7 % below, and 10 % with the relative wind.
    assert corrected / absolute == pytest.approx(0.928, abs=1e-3)
    assert (relative / 10) ** 2 == pytest.approx(0.9025)


def test_the_kinds_of_the_models_are_kept_apart() -> None:
    log_layer = F["log_layer_bottom_drag_coefficient"].output.kind
    surface = F["beljaars1992_neutral_drag_coefficient"].output.kind
    assert feeds(log_layer, kind_of("quadratic_bottom_stress", "C_D"))
    assert not feeds(surface, kind_of("quadratic_bottom_stress", "C_D"))
    # A simplified density is not the density of the place.
    simplified = F["nemo_simplified_density"].output.kind
    assert not feeds(simplified, kind_of("quadratic_bottom_stress", "rho"))
    assert F["roquet2015_linear_density"].output.kind == "SeaWaterDensity"
    shear = F["large1994_shear_diffusivity"].output.kind
    assert not feeds(shear, kind_of("pacanowski_philander1981_diffusivity", "nu"))


@pytest.mark.parametrize(
    "word",
    [
        "cabbeling",
        "thermobaricity",
        "bottom friction",
        "eddy diffusivity",
        "eddy killing",
    ],
)
def test_the_ocean_models_are_found(word: str) -> None:
    found = CATALOG.search(word).formulations
    assert F[found[0].key].family == "ocean-models"
