# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause
"""The root of a crossing: ``root = { crossing = "rising" }``.

An implicit equation with several roots gives that where left - right goes
from below zero to above as the unknown grows (rising), or from above to
below (falling), a double root being both. Its first clients: equations 13
and 14 of Schumann (1996), the points L1, L2, I1 and I2 where the diluting
plume of a contrail reaches and leaves saturation over water and over ice.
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
from nomogram.model import OutOfDomainError, RootWarning
from nomogram.relations import _canonical, signature
from nomogram.systems import CONVERGED, Equation, System
from nomogram.units import Q_

CATALOG = with_families(("contrail",))
F = CATALOG.formulations
L1 = F["schumann1996_plume_water_saturation_onset_temperature"]
L2 = F["schumann1996_plume_water_saturation_end_temperature"]
I1 = F["schumann1996_plume_ice_saturation_onset_temperature"]
I2 = F["schumann1996_plume_ice_saturation_end_temperature"]
KEROSENE = Q_(1.49, "Pa/K")
RISING = 'root = { crossing = "rising" }'
FALLING = 'root = { crossing = "falling" }'

SOURCE = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"
"""


def pair(root: str, expression: str = "(y - 1) * (y - 3) == x") -> str:
    return (
        SOURCE
        + f"""
[formulations.f]
label = "f"
expression = "{expression}"
fixed_units = true
{root}
citations = [{{ reference = "src" }}]
output = {{ identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }}
inputs = [{{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }}]

[[formulations.f.domains]]
bounds = {{ y = [0.0, 10.0] }}
criterion = "Where the roots are."
"""
    )


# --- The key and its crossing -----------------------------------------------


def value_of(entry: str, x: float = 0.0) -> float:
    """The value of an entry at x, no warning allowed."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = load_catalog([entry]).formulations["f"].evaluate(x=Q_(x, ""))
    return float(found.magnitude)


@pytest.mark.parametrize(
    ("expression", "rising", "falling"),
    [
        ("(y - 1) * (y - 3) == x", 3.0, 1.0),
        # The crossing is that of left - right as written.
        ("x == (y - 1) * (y - 3)", 1.0, 3.0),
        # A root on the bottom of the interval, read on its inner side.
        ("y * (y - 3) == x", 3.0, 0.0),
        ("y * (3 - y) == x", 0.0, 3.0),
        # And on its top.
        ("(y - 3) * (y - 10) == x", 10.0, 3.0),
        # A kink on the root: the slope jumps there, the crossing does not.
        (
            "piecewise((3 - y, y < 3), (5 * (3 - y), 3 <= y < 5), (y - 15, y >= 5)) == x",
            None,
            3.0,
        ),
    ],
)
def test_each_crossing_gives_its_root(
    expression: str, rising: float | None, falling: float
) -> None:
    for root, value in ((RISING, rising), (FALLING, falling)):
        entry = pair(root, expression)
        f = load_catalog([entry]).formulations["f"]
        assert f.root_crossing == ("rising" if root == RISING else "falling")
        if value is not None:
            assert value_of(entry) == pytest.approx(value, abs=1e-12)
        else:
            with pytest.warns(RootWarning, match="no root where left - right"):
                assert math.isnan(f.evaluate(x=Q_(0.0, "")).magnitude)


def test_a_triple_root_has_a_crossing_where_its_slope_is_zero() -> None:
    entry = pair(RISING, "(y - 3)**3 == x")
    assert value_of(entry) == pytest.approx(3.0, abs=1e-5)
    with pytest.warns(RootWarning, match="no root where left - right is falling"):
        found = (
            load_catalog([pair(FALLING, "(y - 3)**3 == x")])
            .formulations["f"]
            .evaluate(x=Q_(0.0, ""))
        )
    assert math.isnan(found.magnitude)


def test_no_root_of_the_crossing_gives_nan_and_says_so() -> None:
    # The lower root leaves the interval at x > 3: the other does not take
    # its place, which a count from the bottom would let it do.
    f = load_catalog([pair(FALLING)]).formulations["f"]
    with pytest.warns(RootWarning, match="2 with no root where left - right is fal"):
        found = f.evaluate(x=Q_(np.array([0.0, 3.5, 4.0]), "")).magnitude
    assert found[0] == pytest.approx(1.0, abs=1e-12)
    assert np.isnan(found[1:]).all()
    assert value_of(pair(RISING), 3.5) == pytest.approx(2 + 4.5**0.5, rel=1e-12)


def test_several_roots_of_the_crossing_give_nan_and_say_so() -> None:
    cubic = "(y - 1) * (y - 2) * (y - 3) == x"
    f = load_catalog([pair(RISING, cubic)]).formulations["f"]
    with pytest.warns(RootWarning, match="several roots where left - right is rising"):
        assert math.isnan(f.evaluate(x=Q_(0.0, "")).magnitude)
    assert value_of(pair(FALLING, cubic)) == pytest.approx(2.0, rel=1e-12)
    # search= narrows the interval to one of the two.
    found = f.evaluate(x=Q_(0.0, ""), search=(2.5, 10.0))
    assert found.magnitude == pytest.approx(3.0, rel=1e-12)


def test_a_pole_between_two_roots_leaves_them_the_same_crossing() -> None:
    # h rises through both roots and jumps from +inf to -inf at the pole
    # between them, y = 5: the rule that two neighbouring roots cross in
    # opposite directions holds for a continuous residual only.
    f = load_catalog([pair(RISING, "(y - 3) * (y - 7) / (y - 5) == x")])
    with pytest.warns(RootWarning, match="several roots where left - right is rising"):
        assert math.isnan(f.formulations["f"].evaluate(x=Q_(0.0, "")).magnitude)


def test_a_stretch_gives_no_root_of_any_crossing() -> None:
    # At x = 0 the residual is 0 over [1, 2]: the stretch is not listed.
    expression = "piecewise((y - 1, y < 1), (0, 1 <= y <= 2), (y - 2, y > 2)) == x"
    f = load_catalog([pair(RISING, expression)]).formulations["f"]
    with pytest.warns(RootWarning, match="1 with a residual zero .* over a whole"):
        found = f.evaluate(x=Q_(np.array([-0.5, 0.0, 0.5]), ""))
    assert found.magnitude[[0, 2]].tolist() == pytest.approx([0.5, 2.5])
    assert np.isnan(found.magnitude[1])


@pytest.mark.parametrize("root", [RISING, FALLING])
def test_a_double_root_crosses_both_ways(root: str) -> None:
    assert value_of(pair(root, "(y - 1)**2 == x")) == pytest.approx(1.0, abs=1e-7)


def test_without_a_crossing_several_roots_still_give_nan() -> None:
    f = load_catalog([pair("")]).formulations["f"]
    assert f.root_crossing is None
    with pytest.warns(RootWarning, match="several roots: narrow"):
        assert math.isnan(f.evaluate(x=Q_(0.0, "")).magnitude)


@pytest.mark.parametrize(
    ("root", "message"),
    [
        ('root = { crossing = "up" }', "expected 'rising' or 'falling', not 'up'"),
        ("root = { crossing = 1 }", "not 1"),
        ('root = { crossing = ["rising"] }', "not \\['rising'\\]"),
        ('root = { crossing = "rising", rank = 1 }', "unknown keys: rank"),
        ("root = { rank = 1 }", "unknown keys: rank"),
        ("root = { }", "missing keys: crossing"),
        ("root = 1", "expected a table"),
    ],
)
def test_a_crossing_is_rising_or_falling(root: str, message: str) -> None:
    with pytest.raises(CatalogError, match=message):
        load_catalog([pair(root)])


@pytest.mark.parametrize("crossing", ["up", 1, True, ""])
def test_a_crossing_set_without_the_loader_is_checked_at_evaluation(
    crossing: Any,
) -> None:
    f = load_catalog([pair(RISING)]).formulations["f"]
    wrong = dataclasses.replace(f, root_crossing=crossing)
    with pytest.raises(ValueError, match="must be 'rising' or 'falling'"):
        wrong.evaluate(x=Q_(0.0, ""))


def test_an_explicit_formulation_has_no_root_to_choose() -> None:
    entry = pair(RISING, "x + 1")
    with pytest.raises(CatalogError, match="explicit formulation has one value"):
        load_catalog([entry])


def test_a_residual_undefined_in_a_bracket_gives_no_root_of_any_crossing() -> None:
    # A root at 2, then a bracket where the square root is undefined, near 6:
    # the other roots are not known.
    expression = "(y - 2) * (y - 6) + 1e-30 * sqrt((y - 6)**2 - 1e-12) == x"
    for root in (RISING, FALLING):
        f = load_catalog([pair(root, expression)]).formulations["f"]
        with pytest.warns(RootWarning, match="residual undefined inside the bracket"):
            found = f.evaluate(x=Q_(0.0, ""))
        assert math.isnan(found.magnitude)


def test_a_crossing_needs_no_bottom() -> None:
    # Nothing is counted: the interval may be open below.
    entry = pair(FALLING).replace(
        "bounds = { y = [0.0, 10.0] }", "bounds = { x = [-1.0, 1.0] }"
    )
    assert value_of(entry) == pytest.approx(1.0, rel=1e-12)


def second(entry: str) -> str:
    """The same entry under another key, its reference left out."""
    return entry.replace("[formulations.f", "[formulations.g").replace(SOURCE, "")


def test_crossings_of_one_equation_load_together_and_one_twice_does_not() -> None:
    both = load_catalog([pair(RISING), second(pair(FALLING))]).formulations
    assert (both["f"].root_crossing, both["g"].root_crossing) == ("rising", "falling")
    with pytest.raises(CatalogError, match="units, and crossing of the root"):
        load_catalog([pair(RISING), second(pair(RISING))])


def test_the_members_swapped_reverse_the_crossing() -> None:
    swapped = "x == (y - 1) * (y - 3)"
    assert value_of(pair(RISING)) == value_of(pair(FALLING, swapped))
    # One root of one equation, written twice: a duplicate.
    with pytest.raises(CatalogError, match="units, and crossing of the root"):
        load_catalog([pair(RISING), second(pair(FALLING, swapped))])
    both = load_catalog([pair(RISING), second(pair(RISING, swapped))]).formulations
    assert signature(both["f"]) != signature(both["g"])


def test_the_monotonicity_of_a_crossing_is_not_tried() -> None:
    from nomogram.monotonicity import monotonicity

    expression = "(y - x) * (y - x - 3) == 0"
    f = load_catalog([pair(RISING, expression)]).formulations["f"]
    found = monotonicity(f, "x", {"x": (-1.0, 1.0), "y": (0.0, 10.0)})
    assert (found.status, found.direction) == ("unproven", None)
    assert "that of a crossing" in found.method


def test_the_rendering_says_which_root() -> None:
    assert "goes from below zero to above" in L1.render().markdown
    assert "goes from above zero to below" in L2.render().markdown
    assert (
        "left - right"
        not in F["schumann1996_threshold_temperature_liquid"].render().markdown
    )


def test_the_points_are_found_by_their_kind_by_implicit_and_by_name() -> None:
    for f in (L1, L2, I1, I2):
        assert f in CATALOG.search(kind=f.output.kind).formulations
        assert f in CATALOG.search(implicit=True).formulations
    assert L1 in CATALOG.search("L1").formulations
    assert L2 in CATALOG.search("L2").formulations
    assert I1 in CATALOG.search("I1").formulations
    assert I2 in CATALOG.search("I2").formulations


def test_the_crossing_enters_the_signature_only_where_written() -> None:
    plain, rising, falling = (
        load_catalog([pair(root)]).formulations["f"] for root in ("", RISING, FALLING)
    )
    assert len({signature(plain), signature(rising), signature(falling)}) == 3
    head, body = _canonical(plain, keep_coefficients=True).rsplit("|", 1)
    assert "root crossing" not in head + body
    crossed = {_canonical(f, keep_coefficients=True) for f in (rising, falling)}
    assert crossed == {
        f"{head}|root crossing {w}|{body}" for w in ("rising", "falling")
    }


# --- Equations 13 and 14 of Schumann (1996) ---------------------------------

TABLE_3: dict[str, Any] = {"T_E": Q_(-59.0, "degC"), "U": Q_(0.42, ""), "G": KEROSENE}


def test_the_points_are_loaded_without_a_duplicate() -> None:
    assert [f.root_crossing for f in (L1, L2)] == ["rising", "falling"]
    assert [f.root_crossing for f in (I1, I2)] == ["rising", "falling"]
    assert len({signature(f) for f in (L1, L2, I1, I2)}) == 4


@pytest.mark.parametrize(
    ("slope", "printed"),
    [
        (1.49, {"I1": -27.9, "L1": -32.4, "I2": -58.8}),  # L2 below
        (2.31, {"I1": -21.8, "L1": -25.3, "L2": -58.4, "I2": -58.9}),
        (3.82, {"I1": -14.7, "L1": -17.1, "L2": -58.6, "I2": -58.9}),
    ],
)
def test_the_three_fuels_of_table_3(slope: float, printed: dict[str, float]) -> None:
    """Kerosene, methane and hydrogen, at -59 degC and 42 %, to a tenth."""
    points = {"L1": L1, "L2": L2, "I1": I1, "I2": I2}
    for name, value in printed.items():
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            found = points[name].evaluate(**{**TABLE_3, "G": Q_(slope, "Pa/K")})
        assert found.to("degC").magnitude == pytest.approx(value, abs=0.05), name


def test_the_points_of_table_3() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        onset = L1.evaluate(**TABLE_3).to("degC").magnitude
        end = L2.evaluate(**TABLE_3).to("degC").magnitude
    # The values docs/contrails.md gives; Table 3 prints -32.4 degC for L1.
    assert onset == pytest.approx(-32.42, abs=0.005)
    assert end == pytest.approx(-57.93, abs=0.005)
    assert onset == pytest.approx(-32.4, abs=0.05)


def test_the_kerosene_of_table_3_lies_within_the_rounding_of_its_inputs() -> None:
    # At the inputs printed, L2 comes out 0.07 K above the -58.0 of the table.
    # These round to them (-59 degC, 42 %, 1.49 Pa/K), and give the eight
    # temperatures of the column, L2 included, to the tenth printed.
    inputs: dict[str, Any] = {
        "T_E": Q_(-59.03, "degC"),
        "U": Q_(0.4215, ""),
        "G": Q_(1.4895, "Pa/K"),
    }
    printed = ((L1, -32.4), (L2, -58.0), (I1, -27.9), (I2, -58.8))
    for f, value in printed:
        found = f.evaluate(**inputs).to("degC").magnitude
        assert found == pytest.approx(value, abs=0.05), f.key
    for of, name, highest, threshold in (
        ("liquid", "T_LM", -42.9, -50.6),
        ("ice", "T_IM", -39.8, -45.7),
    ):
        top = F[f"schumann1996_maximum_threshold_temperature_{of}"].evaluate(
            G=inputs["G"]
        )
        met = F[f"schumann1996_threshold_temperature_{of}"].evaluate(
            **{name: top, "U": inputs["U"], "G": inputs["G"]}
        )
        assert top.to("degC").magnitude == pytest.approx(highest, abs=0.05)
        assert met.to("degC").magnitude == pytest.approx(threshold, abs=0.05)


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


def test_where_the_two_points_meet_both_give_the_tangent_point() -> None:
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
    # the precision of the data: both points are the critical point, T_LM.
    assert onset == pytest.approx(float(t_lm), abs=1e-7)
    assert end == pytest.approx(float(t_lm), abs=1e-7)


def test_a_double_root_on_an_end_crosses_both_ways_whatever_the_rounding() -> None:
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
root = { crossing = "rising" }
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
    # Off the tangent, the end is a simple root, falling, and the rising
    # one lies above it.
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
    f = load_catalog([pair(FALLING, expression)]).formulations["f"]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = f.evaluate(x=Q_(0.0, "")).magnitude
    assert found == pytest.approx(other, rel=1e-6)


def test_an_end_where_the_residual_varies_faster_is_a_simple_root() -> None:
    # The exponential of the test above on a scale of 1e-9, off the tangent:
    # the curvature at the end changes over the step, and the rising root
    # lies above the end.
    text = (
        SOURCE
        + """
[formulations.f]
label = "f"
expression = "exp(y / 1e-9) - exp(x / 1e-9) == G * (y - x) / 1e-9"
fixed_units = true
root = { crossing = "rising" }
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


def test_beside_a_double_root_on_the_end_each_crossing_has_its_root() -> None:
    # U = 1 and T_E just below T_LM: T_E and the other root, some 2d above,
    # lie in the band where h stays within rounding of 0, one double root on
    # the end; rounding may list the other root or the critical point apart.
    t_lm_of = F["schumann1996_maximum_threshold_temperature_liquid"]
    g = np.round(np.geomspace(0.5, 8.0, 24), 4)
    d = np.geomspace(1e-9, 5e-6, 40)
    t_lm = t_lm_of.evaluate(G=Q_(g, "Pa/K")).to("K").magnitude
    slope = np.repeat(g, d.size)
    gap = np.tile(d, g.size)
    t_e = np.repeat(t_lm, d.size) - gap
    found = L1._every_root({"T_E": t_e, "U": np.ones(t_e.size), "G": slope}, None)
    roots = np.where(np.isnan(found.every), 0, np.where(found.double, 2, 1)).sum(-1)
    assert roots.tolist() == [2] * t_e.size
    values: dict[str, Any] = {
        "T_E": Q_(t_e, "K"),
        "U": Q_(1.0, ""),
        "G": Q_(slope, "Pa/K"),
    }
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        onset = L1.evaluate(**values).to("K").magnitude
        end = L2.evaluate(**values).to("K").magnitude
    assert (end <= onset).all()
    assert (np.abs(end - t_e) <= 3 * gap + 1e-6).all()
    assert (np.abs(onset - t_e) <= 3 * gap + 1e-6).all()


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


def test_the_root_of_the_other_crossing_is_not_taken() -> None:
    # The interval searched stops between L2 and L1.
    with pytest.warns(RootWarning, match="no root where left - right is rising"):
        onset = L1.evaluate(**TABLE_3, search=(200.0, 230.0))
    assert math.isnan(onset.magnitude)
    end = L2.evaluate(**TABLE_3, search=(200.0, 230.0)).to("degC").magnitude
    assert end == pytest.approx(-57.93, abs=0.005)


def test_air_warmer_than_the_threshold_gives_no_point() -> None:
    warm: dict[str, Any] = {**TABLE_3, "T_E": Q_(-39.0, "degC")}
    for f in (L1, L2, I1, I2):
        with pytest.warns(RootWarning, match=f"left - right is {f.root_crossing}"):
            assert math.isnan(f.evaluate(**warm).magnitude)


def test_at_liquid_saturation_the_plume_leaves_it_at_the_ambient_point() -> None:
    saturated: dict[str, Any] = {**TABLE_3, "U": Q_(1.0, "")}
    assert L2.evaluate(**saturated).to("degC").magnitude == pytest.approx(
        -59.0, abs=1e-9
    )
    assert L1.evaluate(**saturated).to("degC").magnitude > -40.0


def test_in_air_supersaturated_over_water_l2_does_not_exist() -> None:
    wet: dict[str, Any] = {**TABLE_3, "U": Q_(1.01, "")}
    # L1 is then the only root: a count from the bottom would give it for L2.
    with pytest.warns(RootWarning, match="no root where left - right is falling"):
        assert math.isnan(L2.evaluate(**wet, outside="ignore").magnitude)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # U is at most 1 for L2, a physical domain: no root is sought.
        assert math.isnan(L2.evaluate(**wet).magnitude)
        assert L1.evaluate(**wet).to("K").magnitude > 235.0


def test_in_air_supersaturated_over_ice_i2_does_not_exist() -> None:
    # At -59 degC, ice saturation is at U = 0.56 or so: below water
    # saturation, the plume leaves the latter at L2 but never the former.
    icy: dict[str, Any] = {**TABLE_3, "U": Q_(0.8, "")}
    with pytest.warns(RootWarning, match="no root where left - right is falling"):
        assert math.isnan(I2.evaluate(**icy).magnitude)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        onset, water, end = (f.evaluate(**icy).to("K").magnitude for f in (I1, L1, L2))
    assert onset > water > end


@pytest.mark.parametrize(("onset", "end"), [(L1, L2), (I1, I2)])
def test_drawn_ambient_air_gives_the_points_of_a_bisection(
    onset: Any, end: Any
) -> None:
    """h is convex above T_E: about its minimum, where its slope is 0, each
    side holds one root at most, which a bisection finds or shows absent."""
    draw = np.random.default_rng(1996)
    t_e = draw.uniform(200.0, 235.0, 2000)
    u = draw.uniform(0.0, 1.3, 2000)
    g = draw.uniform(0.8, 5.0, 2000)
    ice = onset is I1
    p_liq = F["schumann2012_saturation_vapour_pressure_liquid"]
    p_ice = F["schumann2012_saturation_vapour_pressure_ice"]
    curve = p_ice if ice else p_liq
    of = "ice" if ice else "liquid"
    lowest = F[f"schumann1996_maximum_threshold_temperature_{of}"]

    def pressure(entry: Any, t: np.ndarray) -> np.ndarray:
        found = entry.evaluate(T=Q_(t, "K"), outside="ignore")
        return np.asarray(found.to("Pa").magnitude)

    e_e = u * pressure(p_liq, t_e)
    t_m = lowest.evaluate(G=Q_(g, "Pa/K")).to("K").magnitude
    t_m = np.maximum(t_m, t_e)

    def h(t: np.ndarray) -> np.ndarray:
        return np.asarray(pressure(curve, t) - e_e - g * (t - t_e))

    def bisect(low: np.ndarray, high: np.ndarray) -> np.ndarray:
        absent = np.sign(h(low)) * np.sign(h(high)) >= 0
        side = np.sign(h(low))
        for _ in range(60):
            middle = 0.5 * (low + high)
            same = np.sign(h(middle)) == side
            low, high = np.where(same, middle, low), np.where(same, high, middle)
        return np.where(absent, np.nan, 0.5 * (low + high))

    top = np.full_like(t_e, 273.16 if ice else 330.0)
    expected = ((onset, bisect(t_m, top)), (end, bisect(t_e, t_m)))
    for f, oracle in expected:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RootWarning)
            found = f.evaluate(
                T_E=Q_(t_e, "K"), U=Q_(u, ""), G=Q_(g, "Pa/K"), outside="ignore"
            )
        assert 200 < np.isfinite(oracle).sum() < 2000
        assert found.to("K").magnitude == pytest.approx(oracle, abs=1e-6, nan_ok=True)


# --- Where the crossing goes -------------------------------------------------


def test_the_derivative_at_the_rising_root_is_that_of_the_equation() -> None:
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


def test_a_composition_keeps_the_crossing() -> None:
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
def test_a_system_keeps_the_crossing_of_its_root(start: float) -> None:
    """Started at L2, Newton's method would find L2; the rising root is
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
root = { crossing = "CROSSING" }
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }]

[[formulations.p3.domains]]
bounds = { y = [LOW, HIGH] }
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


#: The three branches of y^3 - 3 y = x: the crossing of each and an interval
#: that holds no other branch of that crossing.
BRANCHES = {
    "lower": ("rising", -5.0, 0.0),
    "middle": ("falling", -5.0, 5.0),
    "upper": ("rising", 0.0, 5.0),
}


def around_the_fold(
    branch: str, start: float, lines: list[tuple[float, float]]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The status of the loop of x = c + k y and y^3 - 3 y = x, the root of
    that branch, for each line (c, k), from that start, with the oracle: the
    root of that branch by numpy, |y| = 1 being where two of them meet."""
    crossing, low, high = BRANCHES[branch]
    entry = FOLD.replace("CROSSING", crossing)
    entry = entry.replace("LOW", str(low)).replace("HIGH", str(high))
    formulations = load_catalog([entry]).formulations
    system = System(
        "fold",
        "A loop through the fold of a branch",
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
        real = np.sort(roots[np.abs(roots.imag) <= 1e-6].real)
        ends = {"lower": (-5, -1), "middle": (-1, 1), "upper": (1, 5)}[branch]
        there = real[(real >= ends[0] - 1e-3) & (real <= ends[1] + 1e-3)]
        assert there.size, (branch, real)
        oracle[i] = there[np.argmin(np.abs(there - y[i]))]
    return np.asarray(solution.status), y, oracle


@pytest.mark.parametrize(
    ("branch", "start", "lines"),
    [
        (
            "lower",
            1.5,
            [
                (2.0172700340411955, -0.4515999208772078),
                (1.8753680037806308, -0.3589893960872631),
                (1.8500033938582607, -0.5250891978419494),
            ],
        ),
        ("middle", -1.5, [(2.3785852338582467, 0.3572940949341591)]),
        (
            "middle",
            1.5,
            [
                (-1.1463867262039973, -0.5523090267473234),
                (-1.3790218485611716, -0.4094784613344963),
            ],
        ),
        (
            "upper",
            -1.5,
            [
                (-2.035705331169736, -0.45885576855874455),
                (-1.9165139960952726, -0.39966904239514955),
            ],
        ),
        (
            "upper",
            0.0,
            [
                (-1.762602849344737, -0.287357885970184),
                (-1.8042627142696077, -0.5642477002293984),
            ],
        ),
    ],
)
def test_a_loop_through_the_fold_of_a_branch_converges_only_on_a_solution(
    branch: str, start: float, lines: list[tuple[float, float]]
) -> None:
    """Near x = -2 or 2, a branch of the roots of y^3 - 3 y = x turns double
    and its derivative grows without bound: it must not hide a residual
    of order 1 (these lines once converged where no solution is)."""
    status, y, oracle = around_the_fold(branch, start, lines)
    converged = status == CONVERGED
    assert y[converged] == pytest.approx(oracle[converged], abs=1e-6)
    assert np.isnan(y[status != CONVERGED]).all()


@pytest.mark.parametrize(
    ("branch", "start", "lines"),
    [
        ("lower", -1.5, [(2.517375, 0.5), (2.504699, 0.5)]),
        # From y = -1.5, x would be past the fold, where the branch has no
        # root: no value to start from.
        ("lower", -0.5, [(1.677375, -0.3), (1.699697, -0.3)]),
        ("middle", -0.5, [(1.707625, -0.3)]),
    ],
)
def test_a_loop_near_the_fold_of_a_branch_still_converges(
    branch: str, start: float, lines: list[tuple[float, float]]
) -> None:
    # Solutions within 0.001 to 0.15 of the fold at y = -1: the residual of
    # the crossing is measured on its values, which converge all the same.
    status, y, oracle = around_the_fold(branch, start, lines)
    assert (status == CONVERGED).all()
    assert y == pytest.approx(oracle, abs=1e-6)


def test_the_end_of_water_saturation_needs_air_not_supersaturated() -> None:
    # The domain U <= 1, physical, says why there is no L2 above it.
    air: dict[str, Any] = {"T_E": Q_(214.15, "K"), "U": Q_(1.01, ""), "G": KEROSENE}
    with pytest.raises(OutOfDomainError, match="outside its physical domain"):
        L2.evaluate(**air, basis="physical", outside="raise")


def test_a_steep_line_reaches_ice_saturation_above_no_triple_point() -> None:
    # At -59 degC and U = 42 %, the mixing line of 11 Pa/K crosses the
    # curve over ice above 273.16 K, where there is no ice: no root.
    air: dict[str, Any] = {"T_E": Q_(214.15, "K"), "U": Q_(0.42, "")}
    assert 268.0 < I1.evaluate(**air, G=Q_(10.0, "Pa/K")).magnitude < 273.16
    with pytest.warns(RootWarning, match="no root"):
        assert math.isnan(I1.evaluate(**air, G=Q_(11.0, "Pa/K")).magnitude)
