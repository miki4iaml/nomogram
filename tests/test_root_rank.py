# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause
"""The root of a rank: ``root = { rank = n }``.

An implicit equation with several roots gives the n-th from the bottom of
the interval searched, a double root counting for two. Its first client:
equation 13 of Schumann (1996), the points L1 and L2 where the diluting
plume of a contrail reaches and leaves water saturation.
"""

import dataclasses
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


@pytest.mark.parametrize("rank", [0, -1, 1.5, 2.0, True, "1"])
def test_a_rank_set_without_the_loader_is_checked_at_evaluation(rank: Any) -> None:
    f = load_catalog([cubic("root = { rank = 1 }")]).formulations["f"]
    wrong = dataclasses.replace(f, root_rank=rank)
    with pytest.raises(ValueError, match="whole number of 1 or more"):
        wrong.evaluate(x=Q_(0.0, ""))


@pytest.mark.parametrize("rank", [np.int64(2), np.int32(1)])
def test_a_rank_of_numpy_is_a_whole_number(rank: Any) -> None:
    written = load_catalog([cubic(f"root = {{ rank = {int(rank)} }}")])
    f = written.formulations["f"]
    given = dataclasses.replace(f, root_rank=rank)
    assert given.evaluate(x=Q_(0.0, "")) == f.evaluate(x=Q_(0.0, ""))


def test_an_explicit_formulation_has_no_root_to_choose() -> None:
    entry = cubic("root = { rank = 1 }", "x + 1")
    with pytest.raises(CatalogError, match="explicit formulation has one value"):
        load_catalog([entry])


def test_a_residual_undefined_in_a_bracket_gives_no_root_of_any_rank() -> None:
    # A root at 2, then a bracket where the square root is undefined, near 6:
    # the roots above are not known, nor the ranks counted from the bottom.
    expression = "(y - 2) * (y - 6) + 1e-30 * sqrt((y - 6)**2 - 1e-12) == x"
    for rank in (1, 2):
        f = load_catalog([cubic(f"root = {{ rank = {rank} }}", expression)])
        with pytest.warns(RootWarning, match="residual undefined inside the bracket"):
            found = f.formulations["f"].evaluate(x=Q_(0.0, ""))
        assert math.isnan(found.magnitude)


def ranked(kind: str, unit: str, domains: str, cited: str) -> str:
    """An entry of rank 1, with physical ``domains`` and domains stated by
    its source (``cited``)."""
    return (
        SOURCE
        + f"""
[formulations.f]
label = "f"
expression = "(y - 1) * (y - 2) * (y - 3) == x"
fixed_units = true
root = {{ rank = 1 }}
output = {{ identifier = "y", kind = "{kind}", unit = "{unit}", description = "y" }}
inputs = [{{ identifier = "x", kind = "{kind}", unit = "{unit}", description = "x" }}]
{domains}
[[formulations.f.citations]]
reference = "src"
{cited}
"""
    )


ONE = ("DimensionlessRatio", "UNITLESS")
PHYSICAL = '[[formulations.f.domains]]\n{} = {{ y = {} }}\ncriterion = "c"\n'
STATED = '[[formulations.f.citations.domains]]\nbounds = { y = [0.0, 10.0] }\ncriterion = "c"\n'


@pytest.mark.parametrize(
    ("kind", "domains", "cited"),
    [
        (ONE, PHYSICAL.format("bounds", "[-1.0, 1.0]").replace("y =", "x ="), ""),
        # A domain its source states does not bound the search.
        (ONE, "", STATED),
        # Below the input only: no bottom.
        (ONE, PHYSICAL.format("at_most", '"x"'), ""),
    ],
)
def test_a_rank_needs_a_bottom_to_count_from(
    kind: tuple[str, str], domains: str, cited: str
) -> None:
    with pytest.raises(CatalogError, match="a rank counts from the bottom"):
        load_catalog([ranked(*kind, domains, cited)])


@pytest.mark.parametrize(
    ("kind", "domains"),
    [
        # The bounds of its kind: a thermodynamic temperature is positive.
        (("ThermodynamicTemperature", "K"), ""),
        (ONE, PHYSICAL.format("at_least", '"x"')),
        (ONE, PHYSICAL.format("bounds", "[0.0, 10.0]")),
    ],
)
def test_a_bottom_comes_from_a_physical_domain_or_the_kind(
    kind: tuple[str, str], domains: str
) -> None:
    f = load_catalog([ranked(*kind, domains, "")]).formulations["f"]
    assert f.root_rank == 1


def test_ranks_of_one_equation_load_together_and_a_rank_twice_does_not() -> None:
    first = cubic("root = { rank = 1 }")
    second = cubic("root = { rank = 2 }").replace("[formulations.f", "[formulations.g")
    pair = load_catalog([first, second.replace(SOURCE, "")])
    assert (pair.formulations["f"].root_rank, pair.formulations["g"].root_rank) == (
        1,
        2,
    )
    again = cubic("root = { rank = 1 }").replace("[formulations.f", "[formulations.g")
    with pytest.raises(CatalogError, match="units, and rank of the root"):
        load_catalog([first, again.replace(SOURCE, "")])


def test_the_monotonicity_of_a_rank_is_not_tried() -> None:
    # The root of rank 1 jumps from x + 3 down to x where x enters [0, 10].
    from nomogram.monotonicity import monotonicity

    expression = "(y - x) * (y - x - 3) == 0"
    f = load_catalog([cubic("root = { rank = 1 }", expression)]).formulations["f"]
    found = monotonicity(f, "x", {"x": (-1.0, 1.0), "y": (0.0, 10.0)})
    assert (found.status, found.direction) == ("unproven", None)
    assert "the root of a rank" in found.method


def test_the_rendering_says_which_root() -> None:
    assert "The root of rank 2, counted from the bottom" in L1.render().markdown
    assert "The root of rank 1, counted from the bottom" in L2.render().markdown
    assert (
        "root of rank"
        not in F["schumann1996_threshold_temperature_liquid"].render().markdown
    )


def test_both_points_are_found_by_their_kind_by_implicit_and_by_name() -> None:
    for f in (L1, L2):
        assert f in CATALOG.search(kind=f.output.kind).formulations
        assert f in CATALOG.search(implicit=True).formulations
    assert L1 in CATALOG.search("L1").formulations
    assert L2 in CATALOG.search("L2").formulations


def test_the_rank_enters_the_signature_only_where_written() -> None:
    plain = load_catalog([cubic("")]).formulations["f"]
    first = load_catalog([cubic("root = { rank = 1 }")]).formulations["f"]
    second = load_catalog([cubic("root = { rank = 2 }")]).formulations["f"]
    assert len({signature(plain), signature(first), signature(second)}) == 3
    head, body = _canonical(plain, keep_coefficients=True).rsplit("|", 1)
    assert "root rank" not in head + body
    ranked = _canonical(first, keep_coefficients=True)
    assert ranked == f"{head}|root rank 1|{body}"


# --- Equation 13 of Schumann (1996): L1 and L2 ------------------------------

TABLE_3: dict[str, Any] = {"T_E": Q_(-59.0, "degC"), "U": Q_(0.42, ""), "G": KEROSENE}


def test_both_points_are_loaded_without_a_duplicate() -> None:
    assert (L1.root_rank, L2.root_rank) == (2, 1)
    assert signature(L1) != signature(L2)


def test_the_points_of_table_3() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        onset = L1.evaluate(**TABLE_3).to("degC").magnitude
        end = L2.evaluate(**TABLE_3).to("degC").magnitude
    # The values docs/contrails.md gives; Table 3 prints -32.4 degC for L1.
    assert onset == pytest.approx(-32.42, abs=0.005)
    assert end == pytest.approx(-57.93, abs=0.005)
    assert onset == pytest.approx(-32.4, abs=0.05)


@pytest.mark.xfail(
    strict=True,
    raises=AssertionError,
    reason="the equation gives -57.93 degC, 0.07 K above the -58.0 of Table 3",
)
def test_l2_of_table_3() -> None:
    end = L2.evaluate(**TABLE_3).to("degC").magnitude
    assert end == pytest.approx(-58.0, abs=0.05)


#: The saturation vapour pressure over liquid water of Sonntag (1994), in
#: hPa, as A1 of Schumann (2012) prints it: ln e = a0 / T + a1 + a2 T +
#: a3 T^2 + a4 ln T, typed here so that the oracle does not read the catalog.
SONNTAG = ("-6096.9385", "16.635794", "-2.711193e-2", "1.673952e-5", "2.433502")


def _sonntag(ctx: Any) -> tuple[Any, Any]:
    """The pressure in Pa and its derivative in T, in the context ctx."""
    a0, a1, a2, a3, a4 = (ctx.mpf(c) for c in SONNTAG)

    def p(x: Any) -> Any:
        return 100 * ctx.exp(a0 / x + a1 + a2 * x + a3 * x**2 + a4 * ctx.log(x))

    def dp(x: Any) -> Any:
        return p(x) * (-a0 / x**2 + a2 + 2 * a3 * x + a4 / x)

    return p, dp


def _oracle(u: float, g: float) -> tuple[Any, Any]:
    """T_LM and the ambient temperature that makes the two points one, T_LC,
    from the formula of A1 of Schumann (2012), at 40 digits."""
    ctx = mpmath.MPContext()
    ctx.dps = 40
    p, dp = _sonntag(ctx)
    t_lm = ctx.findroot(lambda x: dp(x) - g, (200, 260), solver="bisect")
    t_lc = ctx.findroot(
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
    # The rounded T_E leaves two roots some 4e-7 K apart, a double root to
    # the precision of the data: both ranks give the critical point, T_LM.
    assert onset == pytest.approx(float(t_lm), abs=1e-7)
    assert end == pytest.approx(float(t_lm), abs=1e-7)


def test_a_double_root_on_an_end_counts_for_two_whatever_the_rounding() -> None:
    # exp(y) - exp(x) = G (y - x) above y = x, at x = ln G: the line is
    # tangent to exp at the bottom end, where h is 0 exactly and h_y only
    # rounding, positive or negative with G.
    text = (
        SOURCE
        + """
[formulations.f]
label = "f"
expression = "exp(y) - exp(x) == G * (y - x)"
fixed_units = true
root = { rank = 2 }
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [
  { identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" },
  { identifier = "G", kind = "DimensionlessRatio", unit = "UNITLESS", description = "G" },
]

[[formulations.f.domains]]
at_least = { y = "x" }
bounds = { y = [-50.0, 50.0] }
criterion = "Above the point of the line."
"""
    )
    f = load_catalog([text]).formulations["f"]
    g = np.array([0.5, 0.8, 1.2, 1.49, 2.0, 2.31, 3.0, 3.82, 5.0, 7.0, 10.0, 20.0])
    x = np.log(g)
    assert (np.exp(x) - g > 0).any()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = f.evaluate(x=Q_(x, ""), G=Q_(g, ""))
    assert found.magnitude.tolist() == x.tolist()
    # Off the tangent, the end is a simple root, and the second is the other
    # crossing.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        other = f.evaluate(x=Q_(x - 0.5, ""), G=Q_(g, "")).magnitude
    assert (other > x).all()


@pytest.mark.parametrize(
    ("expression", "other"),
    [
        # A kink inside the step over which the curvature is taken, 2^-20.
        (
            "piecewise((y, y < 5e-7), (5e-7 - 1e9 * (y - 5e-7), y >= 5e-7)) + 1 == 1 + x",
            5e-7,
        ),
        # A pole just beyond it: roots 0 and half the pole.
        (f"y + y**2 / (y - {2.0**-20 * (1 + 1e-9)!r}) + 1 == 1 + x", 2.0**-21),
    ],
)
def test_an_end_where_the_curvature_does_not_hold_is_a_simple_root(
    expression: str, other: float
) -> None:
    f = load_catalog([cubic("root = { rank = 2 }", expression)]).formulations["f"]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = f.evaluate(x=Q_(0.0, "")).magnitude
    assert found == pytest.approx(other, rel=1e-6)


def test_an_end_where_the_residual_varies_faster_is_a_simple_root() -> None:
    # The exponential of the test above on a scale of 1e-9, off the tangent:
    # the curvature at the end changes over the step, and the second root is
    # the other crossing.
    text = (
        SOURCE
        + """
[formulations.f]
label = "f"
expression = "exp(y / 1e-9) - exp(x / 1e-9) == G * (y - x) / 1e-9"
fixed_units = true
root = { rank = 2 }
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [
  { identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" },
  { identifier = "G", kind = "DimensionlessRatio", unit = "UNITLESS", description = "G" },
]

[[formulations.f.domains]]
at_least = { y = "x" }
bounds = { y = [-1e-7, 1e-7] }
criterion = "Above the point of the line."
"""
    )
    f = load_catalog([text]).formulations["f"]
    g = np.array([0.8, 1.49, 3.0])
    x = 1e-9 * (np.log(g) - 0.5)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        other = f.evaluate(x=Q_(x, ""), G=Q_(g, "")).magnitude
    assert (other > x).all()


def test_beside_a_double_root_on_the_end_the_pair_counts_for_two_ranks() -> None:
    # U = 1 and T_E just below T_LM: T_E and the other root, some 2d above,
    # lie in the band where h stays within rounding of 0, one double root on
    # the end; rounding may list the other root or the critical point apart.
    t_lm_of = F["schumann1996_maximum_threshold_temperature_liquid"]
    g = np.round(np.geomspace(0.5, 8.0, 24), 4)
    d = np.geomspace(1e-9, 5e-6, 40)
    t_lm = t_lm_of.evaluate(G=Q_(g, "Pa/K")).to("K").magnitude
    slope = np.repeat(g, d.size)
    t_e = np.repeat(t_lm, d.size) - np.tile(d, g.size)
    found = L1._every_root({"T_E": t_e, "U": np.ones(t_e.size), "G": slope}, None)
    ranks = np.where(np.isnan(found.every), 0, np.where(found.double, 2, 1)).sum(-1)
    assert ranks.tolist() == [2] * t_e.size


def test_saturated_ambient_air_at_the_threshold_gives_both_points_there() -> None:
    # U = 1 and T_E = T_LC = T_LM, chained through the catalog: the double
    # root lies on the bottom end, T_E, for any slope.
    t_lm_of = F["schumann1996_maximum_threshold_temperature_liquid"]
    t_lc_of = F["schumann1996_threshold_temperature_liquid"]
    g = Q_(np.array([0.8, 1.0, 1.2, 1.49, 1.8, 2.0, 2.31, 2.6, 3.0, 3.5, 3.82]), "Pa/K")
    saturated = Q_(1.0, "")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        t_lm = t_lm_of.evaluate(G=g)
        t_lc = t_lc_of.evaluate(T_LM=t_lm, U=saturated, G=g)
        onset = L1.evaluate(T_E=t_lc, U=saturated, G=g)
        end = L2.evaluate(T_E=t_lc, U=saturated, G=g)
    expected = t_lm.to("K").magnitude
    assert t_lc.to("K").magnitude.tolist() == expected.tolist()
    assert onset.to("K").magnitude == pytest.approx(expected, abs=1e-9)
    assert end.to("K").magnitude == pytest.approx(expected, abs=1e-9)


def test_one_simple_root_gives_no_second() -> None:
    # The interval searched stops between L2 and L1.
    with pytest.warns(RootWarning, match="fewer than 2 roots"):
        onset = L1.evaluate(**TABLE_3, search=(200.0, 230.0))
    assert math.isnan(onset.magnitude)
    end = L2.evaluate(**TABLE_3, search=(200.0, 230.0)).to("degC").magnitude
    assert end == pytest.approx(-57.93, abs=0.005)


def test_air_warmer_than_the_threshold_gives_no_point() -> None:
    warm: dict[str, Any] = {**TABLE_3, "T_E": Q_(-45.0, "degC")}
    for f, reason in ((L1, "fewer than 2 roots"), (L2, "with no root in the")):
        with pytest.warns(RootWarning, match=reason):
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


# --- Where the rank goes -----------------------------------------------------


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

    # The loop by mpmath: equation 13 at T_E(T_L1), the root above 235 K.
    ctx = mpmath.MPContext()
    ctx.dps = 40
    p, _ = _sonntag(ctx)

    def loop(x: Any) -> Any:
        t_e = ctx.mpf(t_0) + ctx.mpf("0.05") * (x - 240)
        return p(x) - ctx.mpf("0.42") * p(t_e) - ctx.mpf("1.49") * (x - t_e)

    oracle = ctx.findroot(loop, (235, 260), solver="bisect")
    assert found == pytest.approx(float(oracle), abs=1e-8)
    assert found > 235.0  # L1, not L2 near 214 K
    # Exact derivatives: Newton's method converges in a few steps.
    assert int(solution.iterations) <= 6


FOLD = (
    SOURCE
    + """
[formulations.p3]
label = "p3"
expression = "y**3 - 3*y == x"
fixed_units = true
root = { rank = RANK }
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }]

[[formulations.p3.domains]]
bounds = { y = [-5.0, 5.0] }
criterion = "Where the roots are."

[formulations.line]
label = "line"
expression = "c + k * y"
fixed_units = true
citations = [{ reference = "src" }]
output = { identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }
inputs = [
  { identifier = "c", kind = "DimensionlessRatio", unit = "UNITLESS", description = "c" },
  { identifier = "k", kind = "DimensionlessRatio", unit = "UNITLESS", description = "k" },
  { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" },
]
"""
)


def around_the_fold(
    rank: int, start: float, lines: list[tuple[float, float]]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The status of the loop of x = c + k y and y^3 - 3 y = x, the root of
    that rank, for each line (c, k), from that start, with the oracle: the
    root of that rank by numpy, a double root twice."""
    formulations = load_catalog([FOLD.replace("RANK", str(rank))]).formulations
    system = System(
        "fold",
        "A loop through the fold of a rank",
        (Equation(formulations["line"]), Equation(formulations["p3"])),
        start={"y": "0"},
    )
    c, k = (np.array(v) for v in zip(*lines, strict=True))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        solution = system.evaluate(
            c=Q_(c, ""), k=Q_(k, ""), start={"y": Q_(np.full(c.size, start), "")}
        )
    y = np.asarray(solution["y"].magnitude, dtype=float)
    oracle = np.full(c.size, np.nan)
    for i in np.flatnonzero(np.isfinite(y)):
        roots = np.roots([1.0, 0.0, -3.0, -(c[i] + k[i] * y[i])])
        oracle[i] = np.sort(roots[np.abs(roots.imag) <= 1e-6].real)[rank - 1]
    return np.asarray(solution.status), y, oracle


@pytest.mark.parametrize(
    ("rank", "start", "lines"),
    [
        (
            1,
            1.5,
            [
                (2.0172700340411955, -0.4515999208772078),
                (1.8753680037806308, -0.3589893960872631),
                (1.8500033938582607, -0.5250891978419494),
            ],
        ),
        (2, -1.5, [(2.3785852338582467, 0.3572940949341591)]),
        (
            2,
            1.5,
            [
                (-1.1463867262039973, -0.5523090267473234),
                (-1.3790218485611716, -0.4094784613344963),
            ],
        ),
        (
            3,
            -1.5,
            [
                (-2.035705331169736, -0.45885576855874455),
                (-1.9165139960952726, -0.39966904239514955),
            ],
        ),
        (
            3,
            0.0,
            [
                (-1.762602849344737, -0.287357885970184),
                (-1.8042627142696077, -0.5642477002293984),
            ],
        ),
    ],
)
def test_a_loop_through_the_fold_of_a_rank_converges_only_on_a_solution(
    rank: int, start: float, lines: list[tuple[float, float]]
) -> None:
    """Near x = -2 or 2, the root of a rank of y^3 - 3 y = x turns double
    and its derivative grows without bound: it must not hide a residual
    of order 1 (these lines once converged where no solution is)."""
    status, y, oracle = around_the_fold(rank, start, lines)
    converged = status == CONVERGED
    assert y[converged] == pytest.approx(oracle[converged], abs=1e-6)
    assert np.isnan(y[status != CONVERGED]).all()


@pytest.mark.parametrize(
    ("rank", "start", "lines"),
    [
        (
            1,
            -1.5,
            [(2.517375, 0.5), (1.677375, -0.3), (2.504699, 0.5), (1.699697, -0.3)],
        ),
        (2, -0.5, [(1.707625, -0.3)]),
    ],
)
def test_a_loop_near_the_fold_of_a_rank_still_converges(
    rank: int, start: float, lines: list[tuple[float, float]]
) -> None:
    # Solutions within 0.001 to 0.15 of the fold at y = -1: the residual of
    # the rank is measured on its values, which converge all the same.
    status, y, oracle = around_the_fold(rank, start, lines)
    assert (status == CONVERGED).all()
    assert y == pytest.approx(oracle, abs=1e-6)
