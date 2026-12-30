# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Where a formulation has no value: NaN, never an infinity.

A division by zero, the horizon a domain excludes; and, the other way
round, an input the active piece does not use, which removes no value.
"""

import math
import warnings
from typing import Any

import numpy as np
import pytest

from nomogram.catalog import CatalogError, catalog, load_catalog
from nomogram.comparison import compose
from nomogram.display import table
from nomogram.inversion import invert
from nomogram.model import (
    Formulation,
    OutOfDomainError,
    RootWarning,
    ValidityWarning,
)
from nomogram.semantics import semantic_catalog
from nomogram.systems import (
    CONVERGED,
    SINGULAR,
    UNDEFINED,
    ConvergenceWarning,
    Equation,
    System,
)
from nomogram.units import Q_

F = catalog().formulations

SOURCE = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"
"""


def entry(
    key: str, expression: str, inputs: str, domain: str = "", bounded: bool = False
) -> str:
    """A formulation of dimensionless inputs, positive with ``bounded``."""
    kind = "MassFraction" if bounded else "DimensionlessRatio"
    given = ", ".join(
        f'{{ identifier = "{name}", kind = "{kind}", unit = "UNITLESS", '
        f'description = "{name}" }}'
        for name in inputs.split()
    )
    return f"""
[formulations.{key}]
label = "{key}"
expression = "{expression}"
fixed_units = false
output = {{ identifier = "{key}", kind = "DimensionlessRatio", unit = "UNITLESS", description = "{key}" }}
inputs = [{given}]
{f"[[formulations.{key}.domains]]" if domain else ""}
{domain}
[[formulations.{key}.citations]]
reference = "src"
"""


def load(*entries: str) -> dict[str, Formulation]:
    return dict(load_catalog([SOURCE + "".join(entries)]).formulations)


def at(formulation: Formulation, **inputs: Any) -> Any:
    options = {
        k: inputs.pop(k) for k in ("outside", "basis") if k in inputs
    }  # evaluate's own
    given: dict[str, Any] = {k: Q_(v, "") for k, v in inputs.items()}
    return formulation.evaluate(**options, **given).magnitude


# --- Infinities ---------------------------------------------------------------------


@pytest.mark.parametrize("outside", ["nan", "warn", "raise"])
def test_a_division_by_zero_has_no_value(outside: Any) -> None:
    f = load(entry("y", "1 / x", "x"))["y"]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = at(f, x=np.array([-2.0, 0.0, 2.0]), outside=outside)
        assert math.isnan(at(f, x=0.0, outside=outside))
    np.testing.assert_array_equal(found, [-0.5, np.nan, 0.5])
    assert at(f, x=0.0, outside="ignore") == math.inf


def test_an_overflow_has_no_value() -> None:
    f = load(entry("y", "exp(x)", "x"))["y"]
    assert math.isnan(at(f, x=1000.0))
    assert at(f, x=-1000.0) == 0.0


def test_an_infinity_inside_a_composition_has_no_value() -> None:
    # exp(-1/x) tends to 0, but the inner formulation has no value at 0.
    entries = entry("y", "1 / x", "x"), entry("z", "exp(-y)", "y")
    found = load(*entries, COMPOSED)
    chain = compose(found["z"], {"y": found["y"]})
    assert math.isnan(at(found["w"], x=0.0))
    assert math.isnan(float(chain.evaluate(x=Q_(0.0, "")).magnitude))
    assert at(found["w"], x=0.5) == pytest.approx(math.exp(-2))
    assert at(found["w"], x=0.0, outside="ignore") == 0.0


COMPOSED = """
[formulations.w]
label = "w"
composition = { outer = "z", inner = { y = "y" } }
[[formulations.w.citations]]
reference = "src"
"""


def solve(*formulations: Formulation, **inputs: Any) -> dict[str, float]:
    options = {k: inputs.pop(k) for k in ("outside", "start") if k in inputs}
    start = options.pop("start", {})
    system = System("s", "s", tuple(Equation(f) for f in formulations), start)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        given: dict[str, Any] = {k: Q_(v, "") for k, v in inputs.items()}
        found = system.evaluate(**options, **given)
    return {k: float(v.magnitude) for k, v in found.values.items()}


@pytest.mark.parametrize("inner", ["1 / x", "ln(x)"])
def test_a_part_without_a_value_leaves_none_to_the_whole(inner: str) -> None:
    # exp(-1/x) tends to 0, and SymPy reduces exp(-ln(x)) to 1/x: numbers,
    # where the chain of the parts gives none.
    x = 0.0 if inner == "1 / x" else -1.0
    branches = """
[formulations.b]
label = "b"
branches = [
  { formulation = "w", where = "x <= 1" }, { formulation = "n", where = "x > 1" },
]
output = { identifier = "b", kind = "DimensionlessRatio", unit = "UNITLESS", description = "b" }
"""
    f = load(
        entry("y", inner, "x"),
        entry("z", "1 + exp(-y)", "y"),
        entry("n", "3 * x", "x"),
        entry("v", "2 * z", "z"),
        COMPOSED,
        branches,
    )
    assert math.isnan(at(f["w"], x=x))
    assert math.isnan(at(f["b"], x=x))
    assert at(f["b"], x=2.0) == 6.0
    assert math.isfinite(at(f["b"], x=0.5))
    for equations in ((f["w"], f["v"]), (f["y"], f["z"], f["v"])):
        assert all(math.isnan(v) for v in solve(*equations, x=x).values())


def test_a_loop_beside_a_division_by_zero_keeps_its_own_values() -> None:
    f = load(
        entry("a", "b / 2 + x + 1", "b x"),
        entry("b", "a / 2", "a"),
        entry("c", "1 / x", "x"),
        entry("d", "exp(-c)", "c"),
    )
    equations = [f[k] for k in "abcd"]
    found = solve(*equations, start={"b": "x"}, x=0.0)
    assert (found["a"], found["b"]) == pytest.approx((4 / 3, 2 / 3))
    assert math.isnan(found["c"])
    assert math.isnan(found["d"])


def test_ignore_keeps_the_infinity_in_a_chain_too() -> None:
    f = load(entry("y", "1 / x", "x"), entry("z", "exp(-y)", "y"))
    found = solve(f["y"], f["z"], x=0.0, outside="ignore")
    assert found == {"y": math.inf, "z": 0.0}


def test_the_index_of_a_vanishing_sum_has_no_value_in_a_system() -> None:
    names = ("tucker1979_ndvi", "camps_valls2021_kndvi")
    given = {"N": 0.02, "R": -0.02}
    for key in names:
        assert math.isnan(at(F[key], **given))
    assert all(math.isnan(v) for v in solve(*(F[k] for k in names), **given).values())


def test_an_infinity_an_inactive_piece_leaves_aside_removes_no_value() -> None:
    entries = (
        entry("y", "1 / x", "x"),
        entry("z", "piecewise((0, u <= 0), (u * y, u > 0))", "u y"),
    )
    f = load(*entries, COMPOSED)["w"]
    found = at(f, x=0.0, u=np.array([-1.0, 1.0]))
    np.testing.assert_array_equal(found, [0.0, np.nan])


def test_the_obukhov_length_of_a_neutral_atmosphere_is_infinite() -> None:
    # The height of the duct is continuous there: z/L = 0.
    length = F["paulus1989_obukhov_length"]
    height = F["paulus1989_evaporation_duct_height_stable"]
    ri = np.array([0.0, 1e-9])
    given = length.evaluate(Ri_b=Q_(ri, ""))
    assert given.magnitude[0] == math.inf
    jump = Q_(-5.0, "ppm")
    by_hand = height.evaluate(L=given, Delta_N_p=jump).magnitude
    chain = compose(height, {"L": length})
    chained = chain.evaluate(Ri_b=Q_(ri, ""), Delta_N_p=jump).magnitude
    for found in (by_hand, chained):
        assert math.isfinite(found[0])
        assert found[0] == pytest.approx(found[1], rel=1e-6)
    system = System("duct", "duct", (Equation(length), Equation(height)), {})
    name = height.output.identifier
    solved = system.evaluate(Ri_b=Q_(ri, ""), Delta_N_p=jump).values[name]
    np.testing.assert_allclose(solved.magnitude, by_hand)


@pytest.mark.parametrize(
    ("bounds", "message"),
    [
        ("low = -inf, high = inf", "one of them finite"),
        ("low = 0, high = 1, infinite = true", "neither end is infinite"),
        ("low = 0, high = inf, infinite = false", "expected true, or no key"),
    ],
)
def test_a_kind_admits_an_infinite_value_at_an_open_end(
    bounds: str, message: str
) -> None:
    kind = f"""
[kinds.K]
label = "K"
specialization_of = "DimensionlessRatio"
bounds = {{ {bounds}, unit = "UNITLESS", criterion = "c" }}
description = "k"
"""
    with pytest.raises(CatalogError, match=message):
        load_catalog([SOURCE + kind])


def test_the_clearness_index_has_no_value_without_the_sun() -> None:
    f = F["clearness_index"]
    given: dict[str, Any] = {v.identifier: Q_(0.0, "W/m^2") for v in f.inputs}
    assert math.isnan(f.evaluate(**given).magnitude)
    first = f.inputs[0].identifier
    given[first] = Q_(10.0, "W/m^2")
    assert math.isnan(f.evaluate(**given).magnitude)


# --- An end excluded -------------------------------------------------------------


def test_an_excluded_end_is_outside() -> None:
    domain = 'bounds = { x = [0, 1] }\nexcluded = { x = "%s" }'
    near = 1.0 - 1e-10
    x = np.array([-1.0, 0.0, 1e-10, 1e-8, 0.5, 1.0 - 1e-8, near, 1.0, 1.1])
    inside = np.array([0, 0, 0, 1, 1, 1, 0, 0, 0], dtype=bool)
    for end, kept in (
        ("both", inside),
        ("low", inside | (x == 1.0) | (x == near)),
        ("high", inside | (x == 0.0) | (x == 1e-10)),
    ):
        f = load(entry("y", "x", "x", domain % end))["y"]
        np.testing.assert_array_equal(~np.isnan(at(f, x=x)), kept)
    assert "0 to 1 (excluded)" in table([f]).to_markdown()
    with pytest.raises(OutOfDomainError):
        at(f, x=1.0, outside="raise")
    with pytest.warns(ValidityWarning):
        assert at(f, x=1.0, outside="warn") == 1.0


@pytest.mark.parametrize(
    ("line", "message"),
    [
        ("excluded = {}", 'expected a table of variable to "low"'),
        ('excluded = { y = "low" }', "the domain does not bound y"),
        ('excluded = { x = "left" }', 'expected "low", "high" or "both"'),
        ("excluded = { x = 1 }", 'expected "low", "high" or "both"'),
        ('excluded = { x = "high" }', "an infinite end has no value to exclude"),
        ('excluded = { x = "both" }', "an infinite end has no value to exclude"),
    ],
)
def test_what_excluded_accepts(line: str, message: str) -> None:
    with pytest.raises(CatalogError, match=message):
        load(entry("y", "x", "x", "bounds = { x = [0, inf] }\n" + line))


def test_a_domain_a_source_states_excludes_no_end() -> None:
    stated = (
        "[[formulations.y.citations.domains]]\nbounds = { x = [0, 1] }\n"
        'criterion = "c"\nexcluded = { x = "low" }\n'
    )
    with pytest.raises(CatalogError, match="only a physical domain excludes an end"):
        load(entry("y", "x", "x") + stated)


def test_a_composition_keeps_the_ends_excluded() -> None:
    domain = 'bounds = {{ {0} = [0, 1] }}\nexcluded = {{ {0} = "{1}" }}'
    f = load(
        entry("y", "2 * x", "x", domain.format("x", "low")),
        entry("z", "u * y", "u y", domain.format("u", "high")),
        COMPOSED,
    )["w"]
    excluded = [dict(d.excluded) for d in f.physical_domains]
    assert excluded == [{"u": "high"}, {"x": "low"}]
    assert math.isnan(at(f, x=0.5, u=1.0))
    assert math.isnan(at(f, x=0.0, u=0.5))
    assert at(f, x=0.5, u=0.5) == 0.5


def test_an_end_excluded_on_the_output_goes_to_the_input_of_the_inverse() -> None:
    domain = 'bounds = { y = [0, 2] }\nexcluded = { y = "both" }\ncriterion = "c"'
    f = load(entry("y", "2 * x", "x", domain))["y"]
    inverse = invert(f, "x", output=f.inputs[0], input=f.output)
    found = inverse.evaluate(y=Q_(np.array([0.0, 1.0, 2.0]), "")).magnitude
    np.testing.assert_allclose(found, [np.nan, 0.5, np.nan])


def test_an_inverse_keeps_the_end_excluded() -> None:
    f = load(
        entry("y", "2 * x", "x", 'bounds = { x = [0, 1] }\nexcluded = { x = "low" }')
    )["y"]
    inverse = invert(f, "x", output=f.inputs[0], input=f.output)
    found = inverse.evaluate(y=Q_(np.array([0.0, 1.0, 2.0]), "")).magnitude
    np.testing.assert_allclose(found, [np.nan, 0.5, 1.0])


HORIZON = {
    "chander2009_toa_reflectance": "theta_s",
    "landsat8_toa_reflectance": "theta_s",
    "plane_parallel_air_mass": "z",
    "direct_normal_shortwave_flux": "mu_0",
    "direct_transmittance_of_layer": "mu_0",
    "hdkr_sky_diffuse_flux_on_tilted_surface": "mu_0",
}


@pytest.mark.parametrize("key", HORIZON)
def test_a_formula_divided_by_the_cosine_has_no_value_at_the_horizon(key: str) -> None:
    f, name = F[key], HORIZON[key]
    units = semantic_catalog().units
    given: dict[str, Any] = {
        v.identifier: Q_(0.5, units[v.unit].pint) for v in f.inputs
    }
    cosine = name == "mu_0"
    for value, valued in ((90.0, False), (89.0, True)):
        # 90 degrees converts to the float next to a right angle.
        given[name] = Q_(math.cos(math.radians(value)) if cosine else value, "")
        if not cosine:
            given[name] = Q_(value, "degree")
        assert math.isfinite(f.evaluate(**given).magnitude) is valued


def test_a_table_says_which_end_is_excluded() -> None:
    f = F["direct_normal_shortwave_flux"]
    text = table([f]).to_markdown()
    assert "0 (excluded) to 1" in text


# --- An input that is not used -----------------------------------------------------


X = '{ identifier = "x", kind = "MassFraction", unit = "UNITLESS", description = "x" }'


def gated(domain: str = "") -> Formulation:
    text = entry("y", "piecewise((1, u <= 0), (x, u > 0))", "u", domain)
    head, tail = text.split("inputs = [", 1)
    return load(head + "inputs = [" + X + ", " + tail)["y"]


@pytest.mark.parametrize("outside", ["nan", "warn", "raise"])
@pytest.mark.parametrize("domain", ["", "bounds = { x = [0, 1] }"])
def test_an_input_not_used_is_not_checked(outside: Any, domain: str) -> None:
    f = gated(domain)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert at(f, u=-1.0, x=-3.0, outside=outside) == 1.0
        assert at(f, u=-1.0, x=math.nan, outside=outside) == 1.0
    assert math.isnan(at(f, u=1.0, x=-3.0))
    with pytest.raises(OutOfDomainError):
        at(f, u=1.0, x=-3.0, outside="raise")


def test_a_relative_bound_on_an_input_not_used_is_not_checked() -> None:
    f = gated('at_most = { x = "u" }')
    assert at(f, u=-1.0, x=0.5) == 1.0
    assert math.isnan(at(f, u=0.2, x=0.5))
    assert at(f, u=0.7, x=0.5) == 0.5


def test_the_global_flux_at_night_does_without_the_direct_one() -> None:
    f = F["downwelling_shortwave_flux"]
    names = {v.kind: v.identifier for v in f.inputs}
    given: dict[str, Any] = {
        names["CosineOfZenithAngle"]: Q_(np.array([-0.1, 0.5]), ""),
        names["DiffuseDownwellingShortwaveFlux"]: Q_(20.0, "W/m^2"),
        names["DirectNormalShortwaveFlux"]: Q_(-1.0, "W/m^2"),
    }
    np.testing.assert_array_equal(f.evaluate(**given).magnitude, [20.0, np.nan])


def test_an_input_the_expression_simplifies_away_is_checked() -> None:
    f = F["wmo_relative_humidity_from_dew_point"]
    given: dict[str, Any] = {"t": Q_(20.0, "degC"), "t_d": Q_(10.0, "degC")}
    names = {v.identifier: v for v in f.inputs}
    (cancelled,) = set(names) - set(given)
    assert cancelled not in f._governed
    given[cancelled] = Q_(-1.0, "hPa")
    assert math.isnan(f.evaluate(**given).magnitude)


# --- Systems without a loop, neutral and dry atmospheres ---------------------------


def test_a_chain_solves_its_implicit_equations_in_turn() -> None:
    # Above liquid saturation, the threshold temperature has no solution; its
    # maximum, which does not depend on the humidity, stands.
    system = catalog().systems["schumann1996_threshold_temperature"]
    humidity = np.array([0.5, 1.2])
    with pytest.warns(ConvergenceWarning):
        found = system.evaluate(G=Q_(1.5, "Pa/K"), U=Q_(humidity, ""))
    highest, threshold = (found[k].magnitude for k in ("T_LM", "T_LC"))
    assert highest[0] == highest[1]
    alone = F["schumann1996_maximum_threshold_temperature_liquid"]
    assert highest[0] == alone.evaluate(G=Q_(1.5, "Pa/K")).to("K").magnitude
    assert threshold[0] < highest[0]
    assert math.isnan(threshold[1])
    assert found.status.tolist() == [CONVERGED, UNDEFINED]


def surface_layer(method: Any = "newton", **changed: Any) -> Any:
    given: dict[str, Any] = {
        "T": Q_(288.0, "K"),
        "T_surf": Q_(290.0, "K"),
        "U": Q_(8.0, "m/s"),
        "q": Q_(0.01, "kg/kg"),
        "q_surf": Q_(0.01, "kg/kg"),
        "g": Q_(9.81, "m/s^2"),
        "nu": Q_(1.5e-5, "m^2/s"),
        "z_i": Q_(600.0, "m"),
        **{z: Q_(10.0, "m") for z in ("z_u", "z_q", "z_t")},
        **changed,
    }
    system = catalog().systems["coare36_surface_layer"]
    options: Any = {"iterations": 60} if method == "fixed-point" else {}
    options |= {k: given.pop(k) for k in ("outside",) if k in given}
    return system.evaluate(method=method, **options, **given)


@pytest.mark.parametrize("humidity", [0.0, 0.01])
def test_newton_solves_an_exactly_neutral_atmosphere(humidity: float) -> None:
    # g z / c_pa = 0.0625 K exactly: air and surface alike, T_* = q_* = 0.
    q = Q_(humidity, "kg/kg")
    neutral: dict[str, Any] = {
        "T_surf": Q_(288.0625, "K"),
        "g": Q_(1004.67 / 10 * 0.0625, "m/s^2"),
        "U": Q_(np.array([0.5, 2.0, 8.0, 20.0]), "m/s"),
        "q": q,
        "q_surf": q,
    }
    found = surface_layer(**neutral)
    passes = surface_layer("fixed-point", **neutral)
    assert (found.status == CONVERGED).all()
    assert np.isinf(found["L"].magnitude).all()
    assert (found["T_s"].magnitude == 0).all()
    np.testing.assert_allclose(
        found["u_s"].magnitude, passes["u_s"].magnitude, rtol=1e-12
    )


def test_newton_solves_dry_air() -> None:
    dry = Q_(0.0, "kg/kg")
    surface = np.linspace(280.0, 300.0, 21)
    given: dict[str, Any] = {"T_surf": Q_(surface, "K"), "q": dry, "q_surf": dry}
    found = surface_layer(U=Q_(1.0, "m/s"), **given)
    assert (found.status == CONVERGED).all()
    assert (found["q_s"].magnitude == 0).all()


def test_a_zero_divided_by_an_infinity_solves_nothing() -> None:
    # ln(z_t / z_0T) is infinite at a height of 0: T_* = 0 is no neutral air.
    with pytest.warns(ConvergenceWarning):
        found = surface_layer(z_t=Q_(0.0, "m"))
    assert found.status != CONVERGED
    assert math.isnan(found["T_s"].magnitude)


def test_the_implicit_obukhov_length_of_a_neutral_atmosphere_is_infinite() -> None:
    f = F["ecmwf_ifs_obukhov_length_from_bulk_richardson_number"]
    given: dict[str, Any] = {
        "z_n": Q_(10.0, "m"),
        "z_0M": Q_(1e-3, "m"),
        "z_0H": Q_(1e-4, "m"),
    }
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ri = Q_(np.array([-1e-6, 0.0, 1e-6]), "")
        found = f.evaluate(Ri_b=ri, **given).magnitude
    assert np.isinf(found).tolist() == [False, True, False]
    assert found[0] < -1e5
    assert found[2] > 1e5


def test_the_neutral_height_does_not_depend_on_the_sign_of_the_infinity() -> None:
    length = Q_(np.array([math.inf, -math.inf]), "m")
    jump = Q_(-5.0, "ppm")
    stable = (
        F["paulus1989_evaporation_duct_height_stable"]
        .evaluate(L=length, Delta_N_p=jump)
        .magnitude
    )
    unstable = F["paulus1989_evaporation_duct_height_unstable"].evaluate(
        L=length, Delta_N_p=jump, Psi_H=Q_(0.0, "")
    )
    np.testing.assert_allclose(stable, stable[0])
    np.testing.assert_allclose(unstable.magnitude, stable[0], rtol=1e-12)


def test_an_infinity_no_kind_admits_stays_outside_a_half_line() -> None:
    f = load(entry("y", "exp(-x)", "x", "bounds = { x = [0, inf] }"))["y"]
    assert math.isnan(at(f, x=-math.inf))
    assert at(f, x=math.inf) == 0.0


def test_a_calm_has_no_evaporation_duct() -> None:
    richardson = F["paulus1989_bulk_richardson_number"]
    wind = Q_(np.array([0.0, 0.009, 0.01, 5.0]), "knot")
    ri = richardson.evaluate(T_a=Q_(290.0, "K"), T_s=Q_(291.0, "K"), u=wind)
    length = F["paulus1989_obukhov_length"].evaluate(Ri_b=ri)
    computed = F["paulus1989_evaporation_duct_height_unstable"].evaluate(
        Delta_N_p=Q_(-5.0, "ppm"), L=length, Psi_H=Q_(1.0, "")
    )
    assert math.isnan(computed.magnitude[0])
    final = F["paulus1989_evaporation_duct_height_of_wind"]
    found = final.evaluate(delta_c=computed, u=wind).magnitude
    assert found[:2].tolist() == [0.0, 0.0]
    assert found[2:].tolist() == computed.magnitude[2:].tolist()


# --- What is given -------------------------------------------------------------------


def test_a_system_takes_an_infinite_input_as_a_formulation_does() -> None:
    f = load(entry("y", "exp(-x)", "x"), entry("z", "2 + y", "y"))
    assert at(f["y"], x=math.inf) == 0.0
    assert solve(f["y"], f["z"], x=math.inf) == {"y": 0.0, "z": 2.0}
    assert all(math.isnan(v) for v in solve(f["y"], f["z"], x=math.nan).values())


def test_a_masked_value_is_none() -> None:
    f = load(entry("y", "2 * x", "x"), entry("z", "2 + y", "y"))
    x = Q_(np.ma.masked_array([1.0, 2.0], mask=[False, True]), "")
    whole = Q_(np.ma.masked_array([1, 2], mask=[False, True]), "")
    expected = [2.0, np.nan]
    np.testing.assert_array_equal(f["y"].evaluate(x=x).magnitude, expected)
    np.testing.assert_array_equal(f["y"].evaluate(x=whole).magnitude, expected)
    system = System("s", "s", (Equation(f["y"]), Equation(f["z"])), {})
    np.testing.assert_array_equal(system.evaluate(x=x)["z"].magnitude, [4.0, np.nan])
    source = f["y"]
    inverse = invert(source, "x", output=source.inputs[0], input=source.output)
    np.testing.assert_array_equal(inverse.evaluate(y=x).magnitude, [0.5, np.nan])


def test_a_condition_comparing_the_same_values_twice_is_refused() -> None:
    expression = "piecewise((1, a < b < a), (0, b >= a))"
    with pytest.raises(CatalogError, match="compares the same two values twice"):
        load(entry("y", expression, "a b"))


# --- Where a bound counts ------------------------------------------------------------


def test_a_closed_bound_tolerates_its_rounding_only() -> None:
    f = load(entry("y", "x", "x", "bounds = { x = [0, 1] }"))["y"]
    x = np.array([-1e-8, -1e-10, 1.0 + 1e-10, 1.0 + 1e-8])
    assert np.isnan(at(f, x=x)).tolist() == [True, False, False, True]


def test_a_relative_bound_counts_only_where_its_input_is_used() -> None:
    f = load(
        entry("y", "piecewise((0, u <= 0), (x, u > 0))", "u x", "at_most = { x = 'u' }")
    )["y"]
    found = at(f, u=np.array([-1.0, 1.0, 1.0]), x=np.array([5.0, 5.0, 0.5]))
    np.testing.assert_array_equal(found, [0.0, np.nan, 0.5])


def test_an_input_simplified_away_beside_a_piecewise_definition_is_checked() -> None:
    text = "piecewise((0, u <= 0), (1, u > 0)) * c(x=x, a=u) / c(x=x, a=v)"
    calling = entry("y", text, "u v x", bounded=True).replace(
        "fixed_units", 'calls = { c = "c" }\nfixed_units'
    )
    f = load(entry("c", "(1 + x) * (1 + a)", "x a", bounded=True), calling)["y"]
    assert math.isnan(at(f, u=0.5, v=0.5, x=-1.0))
    assert at(f, u=0.5, v=0.5, x=0.5) == 1.0


# --- What the exceptions let through -------------------------------------------------


@pytest.mark.parametrize("outside", ["nan", "warn", "ignore"])
def test_a_roughness_computed_as_zero_is_no_neutral_atmosphere(outside: Any) -> None:
    # nu = 0: a roughness Reynolds number infinite, ln(z / z_0T) too.
    with pytest.warns(ConvergenceWarning, match="1 undefined"):
        found = surface_layer(
            nu=Q_(0.0, "m^2/s"), T_surf=Q_(288.0, "K"), outside=outside
        )
    assert found.status == UNDEFINED
    assert all(math.isnan(v.magnitude) for v in found.values.values())


def test_a_loop_whose_roughness_vanishes_is_not_solved() -> None:
    # z_0H = 0 is finite, and a value its kind admits.
    keys = (
        "coare36_obukhov_length",
        "ecmwf_ifs_roughness_length_heat_sea_simplified",
        "ecmwf_ifs_roughness_length_humidity_sea_simplified",
        "coare36_temperature_scale",
        "coare36_humidity_scale",
    )
    bind = {"z_0H": "z_0T"}
    equations = tuple(
        Equation(F[k], bind if F[k].output.identifier == "z_0H" else {}) for k in keys
    )
    start = {"T_s": "0.03 * (T - T_surf)", "q_s": "0.03 * (q - q_surf)"}
    system = System("loop", "loop", equations, start)
    given: dict[str, Any] = {
        "T": Q_(288.0, "K"),
        "T_surf": Q_(290.0, "K"),
        "q": Q_(0.008, ""),
        "q_surf": Q_(0.01, ""),
        "u_s": Q_(0.3, "m/s"),
        "g": Q_(9.81, "m/s^2"),
        "z_t": Q_(10.0, "m"),
        "z_q": Q_(10.0, "m"),
    }
    given = {k: v for k, v in given.items() if k in system.inputs}
    assert system.evaluate(z_0M=Q_(1e-4, "m"), **given).status == CONVERGED
    with pytest.warns(ConvergenceWarning, match="1 undefined"):
        found = system.evaluate(z_0M=Q_(0.0, "m"), **given)
    assert found.status == UNDEFINED


@pytest.mark.parametrize("method", ["newton", "fixed-point"])
def test_an_input_a_loop_does_not_read_may_have_no_value(method: Any) -> None:
    # A stable layer has no gust of free convection, whatever z_i.
    stable = Q_(286.0, "K")
    expected = surface_layer(method, T_surf=stable)
    for height in (math.nan, math.inf):
        found = surface_layer(method, T_surf=stable, z_i=Q_(height, "m"))
        assert found.status == expected.status
        assert found["u_s"].magnitude == expected["u_s"].magnitude


def implicit(expression: str) -> Formulation:
    """An implicit equation for a length its kind admits infinite."""
    kind = """
[kinds.Length1]
label = "Length1"
specialization_of = "DimensionlessRatio"
bounds = { low = -inf, high = inf, unit = "UNITLESS", infinite = true, criterion = "c" }
description = "k"
"""
    text = entry("L", expression, "a").replace(
        'identifier = "L", kind = "DimensionlessRatio"',
        'identifier = "L", kind = "Length1"',
    )
    return dict(load_catalog([SOURCE + kind + text]).formulations)["L"]


@pytest.mark.parametrize(
    "expression",
    [
        "a * L == L + 1",  # both infinite
        "a * exp(-L ** 2) == -1 / (1 + L ** 2)",  # both tend to 0
    ],
)
def test_a_common_limit_is_no_root(expression: str) -> None:
    with pytest.warns(RootWarning, match="no root"):
        assert math.isnan(at(implicit(expression), a=1.0))


def test_an_infinite_root_is_taken_only_without_a_finite_one() -> None:
    f = implicit("a == (L - 1) / (1 + L ** 2)")
    assert at(f, a=0.0) == pytest.approx(1.0)
    g = implicit("a == 1 / (1 + L ** 2)")
    assert at(g, a=0.0) == math.inf
    with pytest.warns(RootWarning, match="no root"):
        searched = g.evaluate(a=Q_(0.0, ""), search=(-10.0, 10.0))
    assert math.isnan(searched.magnitude)


def test_a_bounded_domain_leaves_out_an_infinity_the_kind_admits() -> None:
    kind = """
[kinds.Length1]
label = "Length1"
specialization_of = "DimensionlessRatio"
bounds = { low = -inf, high = inf, unit = "UNITLESS", infinite = true, criterion = "c" }
description = "k"
"""
    text = entry("y", "1 / x", "x", "bounds = { x = [%s] }").replace(
        'identifier = "x", kind = "DimensionlessRatio"',
        'identifier = "x", kind = "Length1"',
    )
    for bounds, expected in (("-1000, 1000", [True, True]), ("0, inf", [False, False])):
        f = load_catalog([SOURCE + kind + text % bounds]).formulations["y"]
        found = at(f, x=np.array([math.inf, -math.inf]))
        assert np.isnan(found).tolist() == expected


def test_an_equation_that_ignores_domains_keeps_its_infinity() -> None:
    f = load(entry("y", "1 / x", "x"), entry("z", "exp(-y)", "y"))
    equations = (Equation(f["y"], outside="ignore"), Equation(f["z"]))
    found = System("s", "s", equations, {}).evaluate(x=Q_(0.0, ""))
    assert found["y"].magnitude == math.inf
    assert found["z"].magnitude == 0.0


@pytest.mark.parametrize(
    ("kind", "low", "high"),
    [
        ("EnhancementFactor", 0.0, math.inf),
        ("Emissivity", 0.0, 1.0),
        ("Irradiance", 0.0, math.inf),
        ("Radiosity", 0.0, math.inf),
        ("Illuminance", 0.0, math.inf),
        ("Luminance", 0.0, math.inf),
        ("SpectralIrradiance", 0.0, math.inf),
    ],
)
def test_the_bounds_of_kinds_never_negative(kind: str, low: float, high: float) -> None:
    bounds = catalog().bounds_of(kind)
    assert bounds is not None
    assert (bounds.low, bounds.high) == (low, high)


LENGTH = """
[kinds.Length1]
label = "Length1"
specialization_of = "DimensionlessRatio"
bounds = { low = -inf, high = inf, unit = "UNITLESS", infinite = true, criterion = "c" }
description = "k"
"""


def length(text: str) -> str:
    """An entry whose L is a length its kind admits infinite."""
    given = 'identifier = "L", kind = "DimensionlessRatio"'
    return text.replace(given, 'identifier = "L", kind = "Length1"')


def neutral_loop(flux: str, reads: str, *others: str, start: str = "d") -> System:
    """A loop L = u / t, t a flux that depends on L, and other equations."""
    texts = (entry("L", "u / t", "u t"), *others, entry("t", flux, reads))
    f = load_catalog([SOURCE + LENGTH + "".join(length(t) for t in texts)])
    return System(
        "s", "s", tuple(Equation(g) for g in f.formulations.values()), {"t": start}
    )


def numbers(**values: float) -> dict[str, Any]:
    return {name: Q_(value, "") for name, value in values.items()}


@pytest.mark.parametrize("outside", ["nan", "ignore"])
def test_a_zero_through_an_intermediate_variable_is_no_neutral(outside: Any) -> None:
    system = neutral_loop(
        "c * d * (1 + 1 / L)", "c d L", entry("c", "1 / ln(z / y)", "z y")
    )
    with pytest.warns(ConvergenceWarning, match="1 undefined"):
        found = system.evaluate(outside=outside, **numbers(u=1, d=2, z=10, y=0))
    assert found.status == UNDEFINED
    assert all(math.isnan(v.magnitude) for v in found.values.values())
    # A neutral atmosphere, and an infinite height given, are taken as they are.
    for given in ({"d": 0, "z": 10}, {"d": 2, "z": math.inf}):
        neutral = system.evaluate(**numbers(u=1, y=1e-4, **given))
        assert neutral.status == CONVERGED
        assert neutral["L"].magnitude == math.inf


def test_the_coefficients_of_a_vanishing_roughness_make_no_neutral() -> None:
    names = ("momentum", "heat", "humidity")
    given = {"momentum": {"C_M": "C_D"}, "humidity": {"C_Q": "C_E"}}
    system = System(
        "s",
        "s",
        (
            Equation(F["coare36_obukhov_length"]),
            *(
                Equation(F[f"ecmwf_ifs_transfer_coefficient_{n}"], given.get(n, {}))
                for n in names
            ),
            Equation(F["large_yeager2004_temperature_scale"]),
            Equation(F["large_yeager2004_humidity_scale"]),
        ),
        {"T_s": "0.033 * (theta - T_surf)", "q_s": "0.033 * (q - q_sat)"},
    )
    inputs: dict[str, Any] = {
        "T": Q_(288.0, "K"),
        "theta": Q_(288.1, "K"),
        "T_surf": Q_(290.0, "K"),
        "q": Q_(0.008, ""),
        "q_sat": Q_(0.01, ""),
        "u_s": Q_(0.3, "m/s"),
        "g": Q_(9.81, "m/s**2"),
        "z_n": Q_(10.0, "m"),
        "z_0M": Q_(1e-4, "m"),
    }
    with pytest.warns(ConvergenceWarning, match="1 undefined"):
        found = system.evaluate(
            z_0H=Q_(np.array([1e-5, 0.0]), "m"),
            z_0Q=Q_(np.array([1e-5, 0.0]), "m"),
            **inputs,
        )
    assert found.status.tolist() == [CONVERGED, UNDEFINED]
    assert np.isnan(found["T_s"].magnitude).tolist() == [False, True]


def test_a_root_of_zero_is_a_neutral_atmosphere() -> None:
    # An infinite derivative, but no infinity inside the formula.
    system = neutral_loop("w * (1 + 1 / L)", "w L", entry("w", "d ** (1 / 3)", "d"))
    found = system.evaluate(**numbers(u=1, d=0))
    assert found.status == CONVERGED
    assert (found["L"].magnitude, found["w"].magnitude) == (math.inf, 0.0)


@pytest.mark.parametrize("side", [("v", "1 / (u - 1)", "u"), ("v", "1 / t", "t")])
def test_a_variable_beside_a_neutral_loop_may_have_no_value(side: Any) -> None:
    system = neutral_loop("d * (1 + 1 / L) / 7", "d L", entry(*side))
    # The equation beside comes after the loop.
    first, beside, last = system.equations
    system = System("s", "s", (first, last, beside), {"t": "d"})
    found = system.evaluate(**numbers(u=1, d=0))
    assert found.status == CONVERGED
    assert (found["L"].magnitude, found["t"].magnitude) == (math.inf, 0.0)
    assert math.isnan(found["v"].magnitude)


def test_a_failure_is_told_beside_an_input_without_a_value() -> None:
    f = load(
        entry("a", "piecewise((b ** 2 + 1, u <= 0), (b / 2 + x, u > 0))", "b u x"),
        entry("b", "a", "a"),
    )
    system = System("s", "s", (Equation(f["a"]), Equation(f["b"])), {"b": "u"})
    for x in (5.0, math.nan):
        with pytest.warns(ConvergenceWarning, match="1 singular"):
            assert system.evaluate(**numbers(u=-1, x=x)).status == SINGULAR
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert system.evaluate(**numbers(u=1, x=math.nan)).status == UNDEFINED


def test_a_masked_first_guess_solves_nothing() -> None:
    f = load(entry("a", "b / 2 + x", "b x"), entry("b", "a", "a"))
    system = System("s", "s", (Equation(f["a"]), Equation(f["b"])), {"b": "x"})
    start = Q_(np.ma.masked_array([1.0, 1.0], mask=[False, True]), "")
    with pytest.warns(ConvergenceWarning, match="1 undefined"):
        found = system.evaluate(start={"b": start}, x=Q_(np.array([1.0, 1.0]), ""))
    assert found.status.tolist() == [CONVERGED, UNDEFINED]


@pytest.mark.parametrize(
    ("expression", "a"),
    [
        ("a == exp(-1e-13 * L)", 0.0),  # an underflow, at one end only
        ("a == atan(L)", math.pi / 2),  # a limit at one end only
        ("a == L ** 2", math.inf),  # infinite as its input
    ],
)
def test_a_limit_at_one_end_is_no_root(expression: str, a: float) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RootWarning)
        assert math.isnan(at(implicit(expression), a=a))


@pytest.mark.parametrize(
    ("expression", "at_zero"),
    [
        ("exp(-1 / x)", math.nan),
        ("1 / ln(x)", math.nan),
        ("1 / (1 + 1 / x)", math.nan),
        ("atan(1 / (1 + ln(x)))", math.nan),
        ("2 ** (-1 / x)", math.nan),
        ("1 / log10(x)", math.nan),
        ("atan(1 / x)", math.pi / 2),  # a right angle
        ("atan(sqrt(1 / x))", math.pi / 2),
        ("atan(sqrt(1 / (1 + 1 / x)))", math.nan),
        ("x ** (1 / 3)", 0.0),  # an infinite derivative only
        ("piecewise((3, x <= 0), (1 / ln(x), x > 0))", 3.0),  # an inactive piece
    ],
)
def test_a_division_by_zero_inside_a_formula_has_no_value(
    expression: str, at_zero: float
) -> None:
    f = load(entry("y", expression, "x"))["y"]
    assert at(f, x=0.0) == pytest.approx(at_zero, nan_ok=True)
    assert math.isfinite(f.evaluate(x=Q_(0.0, ""), outside="ignore").magnitude)
    assert math.isfinite(at(f, x=0.5))


def test_a_number_too_large_is_no_division_by_zero() -> None:
    f = load(entry("y", "1 / (exp(x) - 1)", "x"))["y"]
    assert at(f, x=2000.0) == 0.0


def test_an_infinity_divided_by_zero_has_no_value() -> None:
    f = load(entry("y", "exp(-z / x)", "x z"))["y"]
    assert math.isnan(at(f, x=0.0, z=math.inf))
    assert at(f, x=1.0, z=math.inf) == 0.0


def test_a_right_angle_keeps_its_value() -> None:
    angle = F["zenith_angle"].evaluate(
        phi=Q_(0.0, "radian"), delta=Q_(0.0, "radian"), h=Q_(0.0, "radian")
    )
    assert angle.magnitude == 0.0


def test_the_moon_opposite_the_sun_keeps_its_elongation() -> None:
    f = F["elongation_of_moon"]
    given: dict[str, Any] = {v.identifier: Q_(0.0, "degree") for v in f.inputs}
    given["l"] = Q_(180.0, "degree")
    assert f.evaluate(**given).to("degree").magnitude == pytest.approx(180.0)


def test_an_unstable_atmosphere_without_a_refractivity_drop_has_no_duct() -> None:
    height = F["paulus1989_evaporation_duct_height_unstable"].evaluate(
        Delta_N_p=Q_(np.array([-1e-9, 0.0, 1.0]), "ppm"),
        L=Q_(-50.0, "m"),
        Psi_H=Q_(0.0, ""),
    )
    np.testing.assert_allclose(height.magnitude, 0.0, atol=1e-8)


@pytest.mark.parametrize(
    "expression", ["y + exp(-1 / x) == 2", "y ** 3 + y == 1 / ln(x)"]
)
def test_an_implicit_equation_that_divides_by_zero_has_no_root(expression: str) -> None:
    f = load(entry("y", expression, "x"))["y"]
    assert math.isnan(at(f, x=0.0))
    assert math.isfinite(at(f, x=0.5))


def test_a_scale_at_a_height_of_zero_has_no_value() -> None:
    f = F["ecmwf_ifs_transfer_coefficient_heat"]
    given: dict[str, Any] = {
        "z_n": Q_(10.0, "m"),
        "z_0M": Q_(1e-4, "m"),
        "L": Q_(-50.0, "m"),
    }
    found = f.evaluate(z_0H=Q_(np.array([1e-5, 0.0]), "m"), **given)
    assert np.isnan(found.magnitude).tolist() == [False, True]


def test_numbers_and_arrays_go_together_down_to_zero() -> None:
    units = semantic_catalog().units
    for key, f in F.items():
        # A salinity on another scale needs its temperature, which 0 is not.
        if f.implicit or len(f.inputs) < 2 or key == "ittc2011_vapour_pressure":
            continue
        for varied in f.inputs:
            values: dict[str, Any] = {
                v.identifier: Q_(
                    np.array([0.0, 1.0]) if v is varied else 0.5, units[v.unit].pint
                )
                for v in f.inputs
            }
            found = f.evaluate(**values)
            assert np.shape(found.magnitude) == (2,), (key, varied.identifier)
