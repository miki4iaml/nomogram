# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause
"""The root of a rank: ``root = { rank = n }`` (plan decision D5).

An implicit equation with several roots gives the n-th from the bottom of
the interval searched, a double root counting for two. Its first client:
equation 13 of Schumann (1996), the points L1 and L2 where the diluting
plume of a contrail reaches and leaves water saturation (case 14).
"""

import math
import warnings
from typing import Any

import mpmath
import numpy as np
import pytest
import sympy
from bundled_catalog import bundled_documents, with_families

from nomogram.catalog import CatalogError, load_catalog
from nomogram.comparison import compose
from nomogram.model import RootWarning
from nomogram.relations import _canonical, signature
from nomogram.systems import CONVERGED, Equation, System
from nomogram.units import Q_

CATALOG = with_families(("contrail",))
F = CATALOG.formulations
L1 = F["schumann1996_plume_water_saturation_onset_temperature"]
L2 = F["schumann1996_plume_water_saturation_end_temperature"]
KEROSENE = Q_(1.49, "Pa/K")

SOURCE = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"
"""


def cubic(rank: str, expression: str = "(y - 1) * (y - 2) * (y - 3) == x") -> str:
    return (
        SOURCE
        + f"""
[formulations.f]
label = "f"
expression = "{expression}"
fixed_units = true
{rank}
citations = [{{ reference = "src" }}]
output = {{ identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }}
inputs = [{{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }}]

[[formulations.f.domains]]
bounds = {{ y = [0.0, 10.0] }}
criterion = "Where the roots are."
"""
    )


# --- The key and its rank ---------------------------------------------------


@pytest.mark.parametrize(("rank", "root"), [(1, 1.0), (2, 2.0), (3, 3.0)])
def test_each_rank_gives_its_root(rank: int, root: float) -> None:
    f = load_catalog([cubic(f"root = {{ rank = {rank} }}")]).formulations["f"]
    assert f.root_rank == rank
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = f.evaluate(x=Q_(0.0, ""))
    assert found.magnitude == pytest.approx(root, rel=1e-12)


def test_fewer_roots_than_the_rank_give_nan_and_say_so() -> None:
    f = load_catalog([cubic("root = { rank = 4 }")]).formulations["f"]
    with pytest.warns(RootWarning, match="fewer than 4 roots"):
        found = f.evaluate(x=Q_(np.array([0.0, 0.0]), ""))
    assert np.isnan(found.magnitude).all()


def test_a_stretch_gives_no_root_of_any_rank() -> None:
    # At x = 0 the residual is 0 over [1, 2]: the stretch is not listed, so
    # no root counted from the bottom is known there.
    expression = "piecewise((y - 1, y < 1), (0, 1 <= y <= 2), (y - 2, y > 2)) == x"
    f = load_catalog([cubic("root = { rank = 1 }", expression)]).formulations["f"]
    with pytest.warns(RootWarning, match="1 with a residual zero .* over a whole"):
        found = f.evaluate(x=Q_(np.array([-0.5, 0.0, 0.5]), ""))
    assert found.magnitude[[0, 2]].tolist() == pytest.approx([0.5, 2.5])
    assert np.isnan(found.magnitude[1])


@pytest.mark.parametrize(("rank", "root"), [(1, 1.0), (2, 1.0), (3, 3.0)])
def test_a_double_root_counts_for_two_ranks(rank: int, root: float) -> None:
    entry = cubic(f"root = {{ rank = {rank} }}", "(y - 1)**2 * (y - 3) == x")
    f = load_catalog([entry]).formulations["f"]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = f.evaluate(x=Q_(0.0, ""))
    assert found.magnitude == pytest.approx(root, abs=1e-7)


def test_without_a_rank_several_roots_still_give_nan() -> None:
    f = load_catalog([cubic("")]).formulations["f"]
    assert f.root_rank is None
    with pytest.warns(RootWarning, match="several roots"):
        assert math.isnan(f.evaluate(x=Q_(0.0, "")).magnitude)


@pytest.mark.parametrize(
    ("rank", "message"),
    [
        ("root = { rank = 0 }", "whole number of 1 or more, not 0"),
        ("root = { rank = 1.5 }", "not 1.5"),
        ("root = { rank = true }", "not True"),
        ('root = { rank = "1" }', "not '1'"),
        ("root = { rank = 1, sign = 1 }", "unknown keys: sign"),
        ("root = { }", "missing keys: rank"),
        ("root = 1", "expected a table"),
    ],
)
def test_a_rank_is_a_whole_number_of_one_or_more(rank: str, message: str) -> None:
    with pytest.raises(CatalogError, match=message):
        load_catalog([cubic(rank)])


def test_an_explicit_formulation_has_no_root_to_choose() -> None:
    entry = cubic("root = { rank = 1 }", "x + 1")
    with pytest.raises(CatalogError, match="explicit formulation has one value"):
        load_catalog([entry])


def test_the_rank_enters_the_signature_only_where_written() -> None:
    plain = load_catalog([cubic("")]).formulations["f"]
    first = load_catalog([cubic("root = { rank = 1 }")]).formulations["f"]
    second = load_catalog([cubic("root = { rank = 2 }")]).formulations["f"]
    assert len({signature(plain), signature(first), signature(second)}) == 3
    head, body = _canonical(plain, keep_coefficients=True).rsplit("|", 1)
    assert "root rank" not in head + body
    ranked = _canonical(first, keep_coefficients=True)
    assert ranked == f"{head}|root rank 1|{body}"


# --- Equation 13 of Schumann (1996): L1 and L2 (case 14) --------------------

TABLE_3: dict[str, Any] = {"T_E": Q_(-59.0, "degC"), "U": Q_(0.42, ""), "G": KEROSENE}


def test_both_points_are_loaded_without_a_duplicate() -> None:
    assert (L1.root_rank, L2.root_rank) == (2, 1)
    assert signature(L1) != signature(L2)


def test_the_points_of_table_3() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        onset = L1.evaluate(**TABLE_3).to("degC").magnitude
        end = L2.evaluate(**TABLE_3).to("degC").magnitude
    # docs/contrails.md, by bisection; Table 3 prints -32.4 and -58.0 degC.
    assert onset == pytest.approx(-32.42, abs=0.005)
    assert end == pytest.approx(-57.93, abs=0.005)
    assert onset == pytest.approx(-32.4, abs=0.05)
    assert end == pytest.approx(-58.0, abs=0.1)


P_LIQ = F["schumann2012_saturation_vapour_pressure_liquid"]


def _oracle(u: float, g: float) -> tuple[mpmath.mpf, mpmath.mpf]:
    """T_LM and the ambient temperature that makes the two points one, T_LC,
    from the formula of A1 of Schumann (2012), at 40 digits."""
    mpmath.mp.dps = 40
    coefficients = {c.identifier: mpmath.mpf(c.value) for c in P_LIQ.coefficients}
    expression = P_LIQ.sympy_expression
    t = sympy.Symbol(P_LIQ.inputs[0].identifier, real=True)
    names = [sympy.Symbol(n, real=True) for n in P_LIQ.names]
    e = sympy.lambdify(names, expression, "mpmath")
    de = sympy.lambdify(names, sympy.diff(expression, t), "mpmath")

    def p(x: mpmath.mpf) -> mpmath.mpf:
        return e(x, *(coefficients[n] for n in P_LIQ.names[1:]))

    def dp(x: mpmath.mpf) -> mpmath.mpf:
        return de(x, *(coefficients[n] for n in P_LIQ.names[1:]))

    t_lm = mpmath.findroot(lambda x: dp(x) - g, (200, 260), solver="bisect")
    t_lc = mpmath.findroot(
        lambda x: t_lm - (p(t_lm) - u * p(x)) / g - x, (150, t_lm), solver="bisect"
    )
    return t_lm, t_lc


def test_where_the_two_points_meet_both_ranks_give_the_tangent_point() -> None:
    t_lm, t_lc = _oracle(0.42, 1.49)
    values: dict[str, Any] = {
        "T_E": Q_(float(t_lc), "K"),
        "U": Q_(0.42, ""),
        "G": KEROSENE,
    }
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        onset = L1.evaluate(**values).to("K").magnitude
        end = L2.evaluate(**values).to("K").magnitude
    # A double root, known to about the square root of the precision.
    assert onset == pytest.approx(float(t_lm), abs=1e-4)
    assert end == pytest.approx(float(t_lm), abs=1e-4)


def test_one_simple_root_gives_no_second() -> None:
    # The interval searched stops between L2 and L1.
    with pytest.warns(RootWarning, match="fewer than 2 roots"):
        onset = L1.evaluate(**TABLE_3, search=(200.0, 230.0))
    assert math.isnan(onset.magnitude)
    end = L2.evaluate(**TABLE_3, search=(200.0, 230.0)).to("degC").magnitude
    assert end == pytest.approx(-57.93, abs=0.005)


def test_air_warmer_than_the_threshold_gives_no_point() -> None:
    warm: dict[str, Any] = {**TABLE_3, "T_E": Q_(-45.0, "degC")}
    for f in (L1, L2):
        with pytest.warns(RootWarning, match="fewer than"):
            assert math.isnan(f.evaluate(**warm).magnitude)


def test_at_liquid_saturation_the_plume_leaves_it_at_the_ambient_point() -> None:
    saturated: dict[str, Any] = {**TABLE_3, "U": Q_(1.0, "")}
    assert L2.evaluate(**saturated).to("degC").magnitude == pytest.approx(
        -59.0, abs=1e-9
    )
    assert L1.evaluate(**saturated).to("degC").magnitude > -40.0


def test_in_air_supersaturated_over_water_l2_does_not_exist() -> None:
    wet: dict[str, Any] = {**TABLE_3, "U": Q_(1.01, "")}
    # The physical domain of L2 leaves it out; L1 is then the only root.
    assert math.isnan(L2.evaluate(**wet, basis="physical").magnitude)
    with pytest.warns(RootWarning, match="fewer than 2 roots"):
        assert math.isnan(L1.evaluate(**wet).magnitude)
    # Under the default evaluation, the first root is L1: the limit of a
    # rank counted from the bottom, which the note of L2 states.
    assert L2.evaluate(**wet).to("K").magnitude > 235.0


# --- Where the rank goes (D5, scope) ----------------------------------------


def test_the_derivative_at_the_second_root_is_that_of_the_equation() -> None:
    """-h_x / h_y at L1, against a central difference of evaluate."""
    left, right = L1.equation_members
    residual = left - L1._member_factor * right
    names = [sympy.Symbol(n, real=True) for n in ("T_L1", *L1.names)]
    h_y = sympy.lambdify(names, sympy.diff(residual, names[0]))
    h_x = sympy.lambdify(names, sympy.diff(residual, names[1]))
    fixed = [c.value for c in L1.coefficients] + [k.value for k in L1.constants]
    t_e = 273.15 - 59.0
    y = float(L1.evaluate(**TABLE_3).to("K").magnitude)
    point = (y, t_e, 0.42, 1.49, *fixed)
    exact = -h_x(*point) / h_y(*point)
    step = 1e-3
    up, down = (
        float(L1.evaluate(**{**TABLE_3, "T_E": Q_(t_e + s, "K")}).to("K").magnitude)
        for s in (step, -step)
    )
    assert (up - down) / (2 * step) == pytest.approx(exact, rel=1e-6)
    assert exact < 0  # L1 is the higher root: warmer air brings it down.


def test_a_composition_keeps_the_rank() -> None:
    slope = F["schumann1996_mixing_line_slope"]
    kerosene: dict[str, Any] = {
        "EI": Q_(1.25, "kg/kg"),
        "c_p": Q_(1004, "J/(kg*K)"),
        "Q": Q_(43, "MJ/kg"),
        "eta": Q_(0.3, ""),
    }
    pressure = Q_(220.0, "hPa")
    g = slope.evaluate(p=pressure, **kerosene)
    composed = compose(L1, {"G": slope})
    direct = L1.evaluate(T_E=TABLE_3["T_E"], U=TABLE_3["U"], G=g)
    found = composed.evaluate(
        T_E=TABLE_3["T_E"], U=TABLE_3["U"], p=pressure, **kerosene
    )
    assert found.to("K").magnitude == pytest.approx(direct.to("K").magnitude, rel=1e-12)


LOOP = (
    SOURCE
    + """
[formulations.ambient]
label = "An ambient temperature that depends on L1, to make a loop"
expression = "T_0 + 0.05 * (T_L1 - 240)"
fixed_units = true
output = { identifier = "T_E", kind = "ThermodynamicTemperature", unit = "K", description = "T_E" }
inputs = [
  { identifier = "T_0", kind = "ThermodynamicTemperature", unit = "K", description = "T_0" },
  { identifier = "T_L1", kind = "ContrailPlumeWaterSaturationOnsetTemperature", unit = "K", description = "T_L1" },
]

[[formulations.ambient.citations]]
reference = "src"
"""
)


@pytest.mark.parametrize("start", [213.0, 216.0, 250.0])
def test_a_system_keeps_the_rank_of_its_root(start: float) -> None:
    """Started at L2, Newton's method would find L2; the root of rank 2 is
    found as a function of its inputs, its derivatives -h_x / h_y."""
    documents = [*bundled_documents("contrail"), LOOP]
    ambient = load_catalog(documents).formulations["ambient"]
    system = System(
        "loop",
        "A loop through equation 13",
        (Equation(ambient), Equation(L1)),
        start={"T_L1": "250"},
    )
    t_0 = 273.15 - 59.0
    solution = system.evaluate(
        T_0=Q_(t_0, "K"), U=Q_(0.42, ""), G=KEROSENE, start={"T_L1": Q_(start, "K")}
    )
    assert int(solution.status) == CONVERGED
    found = float(solution["T_L1"].to("K").magnitude)

    def gap(x: float) -> float:
        t_e = t_0 + 0.05 * (x - 240.0)
        value = L1.evaluate(T_E=Q_(t_e, "K"), U=Q_(0.42, ""), G=KEROSENE)
        return x - float(value.to("K").magnitude)

    low, high = 230.0, 260.0
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if gap(middle) < 0 else (low, middle)
    assert found == pytest.approx(low, abs=1e-8)
    assert found > 235.0  # L1, not L2 near 214 K
    # Exact derivatives: Newton's method converges in a few steps.
    assert int(solution.iterations) <= 6
