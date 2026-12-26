# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Every root of an implicit equation, and a residual zero to the precision
of its data.

The search of ``nomogram._roots`` with the slope of the residual: critical
points (Rolle) for two roots in one cell of the grid and for double roots;
the criterion of a zero, |left - right| <= 8 eps size, at each end, at
each critical point and between two roots; the relative bounds of the
output, taken exactly. Then the formulations that need it: the threshold
of Schumann (1996) at liquid saturation, a pair of close roots of
kappa-Koehler, the M profile of Paulus (1990), the pole of Appleman
(1953), the monotonicity of an implicit equation within a relative bound,
and a system whose loop holds one.
"""

import math
import warnings
from typing import Any

import mpmath
import numpy as np
import pytest
from bundled_catalog import with_families

from nomogram import _roots
from nomogram.catalog import load_catalog
from nomogram.model import Formulation, RootWarning
from nomogram.monotonicity import monotonicity
from nomogram.systems import Equation, System
from nomogram.units import Q_

CATALOG = with_families(("contrail",))
F = CATALOG.formulations
EPS = float(np.finfo(float).eps)

SOURCE = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"
"""


def every(
    members: object,
    low: float,
    high: float,
    *inputs: object,
    slope: object = None,
    within: object = None,
) -> _roots.Roots:
    return _roots.solve(
        members,  # type: ignore[arg-type]
        list(inputs),
        low,
        high,
        slope=slope,  # type: ignore[arg-type]
        within=within,  # type: ignore[arg-type]
    )


def roots_of(found: _roots.Roots) -> list[list[float]]:
    rows = np.atleast_2d(found.every)
    return [[float(v) for v in row if not math.isnan(v)] for row in rows]


# --- The search --------------------------------------------------------------


def test_a_double_root_is_a_critical_point_where_the_residual_is_zero() -> None:
    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return (y - 2.0) ** 2, 0 * y

    def slope(y: np.ndarray) -> np.ndarray:
        return 2 * (y - 2.0)

    found = every(members, 0.0, 10.0, slope=slope)
    assert found.status == _roots.ONE
    assert found.value == pytest.approx(2.0, abs=1e-15)
    assert found.double.tolist() == [True]
    # Without the slope, no change of sign: none found.
    assert every(members, 0.0, 10.0).status == _roots.NONE


def test_a_double_root_on_a_sample_of_the_grid_is_double() -> None:
    # The residual and its slope are exactly 0 at the sample 1.0: no cell
    # sees the slope change sign strictly.
    assert 1.0 in _roots.grid(0.0, 10.0)

    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return (y - 1.0) ** 2 * (y - 3.0), 0 * y

    def slope(y: np.ndarray) -> np.ndarray:
        return (y - 1.0) * (3.0 * y - 7.0)

    found = every(members, 0.0, 10.0, slope=slope)
    assert roots_of(found)[0] == pytest.approx([1.0, 3.0], abs=1e-12)
    assert found.double.tolist() == [True, False]


def test_two_roots_in_one_cell_lie_either_side_of_its_critical_point() -> None:
    # 2.3 and 2.301 fall in one cell of the grid, the residual of one
    # sign at both its ends.
    samples = _roots.grid(0.0, 10.0)
    assert not ((samples >= 2.3) & (samples <= 2.301)).any()

    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return (y - 2.3) * (y - 2.301), 0 * y

    def slope(y: np.ndarray) -> np.ndarray:
        return 2 * y - 4.601

    found = every(members, 0.0, 10.0, slope=slope)
    assert found.status == _roots.SEVERAL
    assert roots_of(found)[0] == pytest.approx([2.3, 2.301], rel=1e-14)
    assert found.double.tolist() == [False, False]
    assert np.isnan(found.value)
    assert every(members, 0.0, 10.0).status == _roots.NONE


def test_an_end_where_the_residual_is_zero_to_its_precision_is_a_root() -> None:
    # y**2 = 4 (1 - 2 eps): its root lies below 2 by a unit of roundoff,
    # and the residual keeps its sign on [2, 3].
    def members(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return y * y, 4.0 * (1 - 2 * EPS) + 0 * y

    found = every(members, 2.0, 3.0)
    assert found.status == _roots.ONE
    assert found.value == 2.0
    assert found.double.tolist() == [False]
    # Beyond the criterion, no root.
    far = every(lambda y: (y * y, 4.0 * (1 - 1e-12) + 0 * y), 2.0, 3.0)
    assert far.status == _roots.NONE


def test_a_bound_of_each_row_is_taken_exactly() -> None:
    # The root c, on the bound of its row, then a bound below the root.
    c = np.array([1.0 / 3.0, 0.7])
    found = every(
        lambda y, c: (y, c),
        0.0,
        10.0,
        c,
        within=(np.zeros(2), np.array([1.0 / 3.0, 0.5])),
    )
    assert found.status.tolist() == [_roots.ONE, _roots.NONE]
    assert found.value[0] == 1.0 / 3.0


def test_an_infinite_member_proves_no_zero() -> None:
    # At y = 0, 1/y is infinite: the end is no root, whatever its size.
    found = every(lambda y: (1 / y, 2.0 + 0 * y), 0.0, 1.0)
    assert found.value == pytest.approx(0.5, rel=1e-15)
    assert found.status == _roots.ONE


def test_two_exact_zeros_of_the_grid_stay_two() -> None:
    found = every(lambda y: (0 * y, 0 * y), 0.0, 1.0)
    assert found.status == _roots.SEVERAL


def test_the_junctions_of_pieces_are_samples() -> None:
    assert 3.3 in _roots.grid(0.0, 10.0, [3.3, math.inf])
    assert 30.0 not in _roots.grid(0.0, 10.0, [30.0])


def test_a_condition_on_the_output_alone_gives_a_junction() -> None:
    entry = (
        SOURCE
        + """
[formulations.f]
label = "f"
expression = "x == piecewise((y, y < 2.5), (2 * y - 2.5, y >= 2.5))"
fixed_units = true
citations = [{ reference = "src" }]
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "y" }
inputs = [{ identifier = "x", kind = "DimensionlessRatio", unit = "UNITLESS", description = "x" }]
"""
    )
    f = load_catalog([entry]).formulations["f"]
    assert f._criterion_functions[2] == (2.5,)
    assert f.evaluate(x=Q_(2.5, "")).magnitude == 2.5


# --- Schumann (1996), equation 11, at liquid saturation (case 10) -----------

G = Q_(1.49, "Pa/K")
T_LM = 230.23997738687473


def schumann_eq11(written: str) -> Formulation:
    """Equation 11 with the fit of Schumann (2012), written another way."""
    source = F["schumann1996_threshold_temperature_liquid"]
    a = [c.value for c in source.coefficients]
    p = "100 * exp({0} / {{t}} + {1} + {2} * {{t}} + {3} * {{t}}**2 + {4} * ln({{t}}))"
    p = p.format(*(repr(v) for v in a))
    right = f"T_LM - ({p.format(t='T_LM')} - U * {p.format(t='T_LC')}) / G"
    expression = written.format(left="T_LC", right=right)
    entry = (
        SOURCE
        + f"""
[formulations.f]
label = "f"
expression = "{expression}"
fixed_units = true
citations = [{{ reference = "src" }}]
output = {{ identifier = "T_LC", kind = "ThermodynamicTemperature", unit = "K", description = "T_LC" }}
inputs = [
  {{ identifier = "T_LM", kind = "ThermodynamicTemperature", unit = "K", description = "T_LM" }},
  {{ identifier = "U", kind = "RelativeHumidity", unit = "UNITLESS", description = "U" }},
  {{ identifier = "G", kind = "MixingLineSlope", unit = "PA-PER-K", description = "G" }},
]

[[formulations.f.domains]]
at_most = {{ T_LC = "T_LM" }}
criterion = "Below the maximum threshold."
"""
    )
    return load_catalog([entry]).formulations["f"]


def threshold(f: Formulation, u: float, t_lm: float = T_LM) -> tuple[float, list[str]]:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        found = f.evaluate(T_LM=Q_(t_lm, "K"), U=Q_(u, ""), G=G)
    return float(found.to("K").magnitude), [str(w.message) for w in caught]


def schumann_oracle(u: float) -> float:
    """The root below T_LM, mpmath at 40 digits, by bisection."""
    source = F["schumann1996_threshold_temperature_liquid"]
    ctx = mpmath.MPContext()
    ctx.dps = 40
    a = [ctx.mpf(c.value) for c in source.coefficients]

    def p(t: Any) -> Any:
        return 100 * ctx.exp(
            a[0] / t + a[1] + a[2] * t + a[3] * t**2 + a[4] * ctx.log(t)
        )

    t_lm, g, u_ = ctx.mpf(T_LM), ctx.mpf(1.49), ctx.mpf(u)
    low, high = t_lm - 20, t_lm
    for _ in range(140):
        middle = (low + high) / 2
        if middle - t_lm + (p(t_lm) - u_ * p(middle)) / g < 0:
            low = middle
        else:
            high = middle
    return float(low)


def moved(f: Formulation, root: float, u: float) -> float:
    """How far a residual of two units of roundoff of the members of ``f``
    moves its root, by its slope there."""
    left, right = f._members_functions
    slope = f._criterion_functions[0]
    fixed = [c.value for c in f.coefficients]
    args = (root, T_LM, u, 1.49, *fixed)
    size = max(abs(float(left(*args))), abs(float(f._member_factor * right(*args))))
    return 2 * EPS * size / abs(float(slope(*args)))


@pytest.mark.parametrize(
    "written",
    [
        "{left} == {right}",
        "1e6 * {left} == 1e6 * ({right})",
        "ln({left}) == ln({right})",
    ],
)
def test_the_threshold_at_liquid_saturation_is_t_lm(written: str) -> None:
    f = (
        F["schumann1996_threshold_temperature_liquid"]
        if written == "{left} == {right}"
        else schumann_eq11(written)
    )
    t_lm = F["schumann1996_maximum_threshold_temperature_liquid"].evaluate(G=G)
    assert float(t_lm.to("K").magnitude) == T_LM
    # On the end, exactly: the double root of the tangent mixing line.
    for u in (1.0, 1 - 1e-15, 1 + 1e-15):
        assert threshold(f, u) == (T_LM, [])
    below, said = threshold(f, 1 - 1e-12)
    exact = schumann_oracle(1 - 1e-12)
    # Ill-conditioned there: within 1e-7 K, or what a unit of roundoff of
    # the members of this writing moves the root, for the logarithm.
    limit = max(1e-7, moved(f, exact, 1 - 1e-12))
    assert below == pytest.approx(exact, abs=limit)
    assert below - T_LM == pytest.approx(-1.396e-5, abs=limit + 1e-8)
    assert said == []
    above, said = threshold(f, 1 + 1e-12)
    assert math.isnan(above)
    assert any("no root" in s for s in said)
    # A bound below the tangent point: the end, its residual 0.
    assert threshold(f, 1.0, T_LM - 0.01) == (T_LM - 0.01, [])
    # Above it, two roots under the bound, 0.02 K apart.
    beyond, said = threshold(f, 1.0, T_LM + 0.01)
    assert math.isnan(beyond)
    assert any("several roots" in s for s in said)
    middle, said = threshold(f, 0.42)
    assert middle - T_LM == pytest.approx(-7.731, abs=1e-3)
    assert middle == pytest.approx(schumann_oracle(0.42), abs=1e-9)


def test_the_two_roots_under_a_bound_above_the_tangent_point() -> None:
    f = F["schumann1996_threshold_temperature_liquid"]
    found = f._every_root(
        {"T_LM": np.array(T_LM + 0.01), "U": np.array(1.0), "G": np.array(1.49)}, None
    )
    assert found.status == _roots.SEVERAL
    low, high = (float(v) for v in found.every)
    assert high == T_LM + 0.01
    assert high - low == pytest.approx(0.02, rel=1e-3)
    assert found.double.tolist() == [False, False]


def test_a_writing_that_loses_its_digits_answers_in_its_noise() -> None:
    # Adding 1e6 to both members leaves 1e-10 of the residual's digits:
    # near the tangent point, the root lies where that noise does.
    f = schumann_eq11("{left} + 1e6 == {right} + 1e6")
    assert threshold(f, 1.0)[0] == pytest.approx(T_LM, abs=1e-3)
    assert threshold(f, 0.42)[0] == pytest.approx(schumann_oracle(0.42), abs=1e-6)


# --- kappa-Koehler, a pair of close roots (case 11) -------------------------

KOEHLER = (
    SOURCE
    + """
[formulations.kohler]
label = "kappa-Koehler, wet diameter"
expression = "S == (D**3 - D_d**3) / (D**3 - D_d**3 * (1 - kappa)) * exp(A / D)"
fixed_units = true
output = { identifier = "D", kind = "Height", unit = "M", description = "wet diameter" }
inputs = [
  { identifier = "S", kind = "RelativeHumidity", unit = "UNITLESS", description = "saturation ratio" },
  { identifier = "D_d", kind = "Height", unit = "M", description = "dry diameter" },
  { identifier = "kappa", kind = "RelativeHumidity", unit = "UNITLESS", description = "hygroscopicity" },
  { identifier = "A", kind = "Height", unit = "M", description = "Kelvin length" },
]

[[formulations.kohler.citations]]
reference = "src"

[[formulations.kohler.domains]]
at_least = { D = "D_d" }
criterion = "The wet diameter is at least the dry one."
"""
)


def test_a_pair_of_close_roots_is_never_lost() -> None:
    a, dry, kappa = 2.1e-9, 100e-9, 0.6
    ctx = mpmath.MPContext()
    ctx.dps = 40
    a_, dry_, kappa_ = ctx.mpf(a), ctx.mpf(dry), ctx.mpf(kappa)

    def s_of(d: Any) -> Any:
        return (d**3 - dry_**3) / (d**3 - dry_**3 * (1 - kappa_)) * ctx.exp(a_ / d)

    def slope(d: Any) -> Any:
        return ctx.diff(s_of, d)

    critical = ctx.findroot(
        slope, (ctx.mpf("0.5e-6"), ctx.mpf("2e-6")), solver="anderson"
    )
    peak = s_of(critical)

    def bisect(residual: Any, low: Any, high: Any) -> Any:
        # Down to 1e-30 of the root: what 40 digits hold.
        below = residual(low) < 0
        while high - low > ctx.mpf("1e-30") * high:
            middle = (low + high) / 2
            if (residual(middle) < 0) == below:
                low = middle
            else:
                high = middle
        return low

    def oracle(s: float) -> list[Any]:
        target = ctx.mpf(s)
        if target >= peak:
            return []
        ends = [(dry_ * (1 + ctx.mpf("1e-30")), critical)]
        if target > 1:  # S tends to 1 from above as D grows
            ends.append((critical, a_ / (target - 1) * 10))
        return [bisect(lambda d: s_of(d) - target, *end) for end in ends]

    deltas = np.concatenate(
        [-np.logspace(-16, -6, 41), [0.0], np.logspace(-16, -1, 151)]
    )
    s = np.array([float(peak * (1 - d)) for d in deltas])
    f = load_catalog([KOEHLER]).formulations["kohler"]
    ones = np.ones(s.shape)
    found = f._every_root(
        {"S": s, "D_d": dry * ones, "kappa": kappa * ones, "A": a * ones}, None
    )
    for delta, target, row, double in zip(
        deltas, s, found.every, found.double, strict=True
    ):
        roots = [float(v) for v in row if not math.isnan(v)]
        twice = len(roots) == 1 and bool(double[0])
        expected = oracle(target)
        if abs(delta) <= 1e-15:
            assert twice, delta
            assert roots[0] == pytest.approx(float(critical), rel=1e-12)
        elif 1e-15 < delta < 1e-13:
            assert len(roots) == 2 or twice, delta
        elif -1e-13 < delta < -1e-15:
            assert not roots or twice, delta
        elif delta <= -1e-13:
            assert not roots, delta
        else:
            assert len(roots) == len(expected), delta
            for got, exact in zip(roots, expected, strict=True):
                # Within what a residual of a few units of roundoff of S
                # moves a root, its slope small near the double root.
                moved = 4 * EPS * target / abs(float(slope(exact) * exact))
                assert abs(got / float(exact) - 1) <= max(1e-9, moved), delta
    with pytest.warns(RootWarning, match="several roots"):
        f.evaluate(
            S=Q_(float(peak * (1 - ctx.mpf("1e-6"))), ""),
            D_d=Q_(dry, "m"),
            kappa=Q_(kappa, ""),
            A=Q_(a, "m"),
        )


# --- Paulus (1990), the M profile of an evaporation duct (case 12) ---------

PAULUS = (
    SOURCE
    + """
[formulations.m]
label = "M profile of an evaporation duct"
expression = "M == M_0 + 0.125 * z - 0.125 * (delta + z_0) * ln((z + z_0) / z_0)"
fixed_units = true
output = { identifier = "z", kind = "Height", unit = "M", description = "height" }
inputs = [
  { identifier = "M", kind = "RelativeHumidity", unit = "UNITLESS", description = "modified refractivity" },
  { identifier = "M_0", kind = "RelativeHumidity", unit = "UNITLESS", description = "at the surface" },
  { identifier = "delta", kind = "Height", unit = "M", description = "duct height" },
  { identifier = "z_0", kind = "Height", unit = "M", description = "roughness length" },
]

[[formulations.m.citations]]
reference = "src"
"""
)


def test_the_heights_of_a_modified_refractivity_are_double_at_the_duct() -> None:
    m0, delta, z0 = 325.0, 13.0, 1.5e-4
    lowest = m0 + 0.125 * delta - 0.125 * (delta + z0) * math.log((delta + z0) / z0)
    ctx = mpmath.MPContext()
    ctx.dps = 40

    def heights(target: float) -> list[float]:
        c, z0_ = ctx.mpf(delta) + ctx.mpf(z0), ctx.mpf(z0)
        k = (ctx.mpf(target) - ctx.mpf(m0)) / ctx.mpf("0.125") + z0_
        big = k / c + ctx.log(c / z0_)
        return sorted(
            float(ctx.re(-ctx.lambertw(-ctx.exp(-big), b)) * c - z0_) for b in (0, -1)
        )

    f = load_catalog([PAULUS]).formulations["m"]

    def found(target: float, search: Any = None) -> Any:
        values = {"M": np.array(target), "M_0": np.array(m0)}
        values |= {"delta": np.array(delta), "z_0": np.array(z0)}
        return f._every_root(values, search)

    double = found(lowest)
    assert (int(double.status), float(double.value)) == (_roots.ONE, 13.0)
    assert double.double.tolist() == [True]
    pair = found(lowest + 1e-6)
    assert pair.status == _roots.SEVERAL
    assert roots_of(pair)[0] == pytest.approx(heights(lowest + 1e-6), rel=1e-9)
    assert roots_of(pair)[0] == pytest.approx([12.9856, 13.0144], abs=1e-4)
    surface = found(m0, (0.0, 40.0))
    assert (int(surface.status), float(surface.value)) == (_roots.ONE, 0.0)


# --- Appleman (1953), a pole inside (case 13) -------------------------------


def test_the_pole_of_appleman_is_no_root_and_the_bound_stays() -> None:
    f = F["appleman1953_critical_temperature_fixed_mixing"]
    values = {"f_w": np.array([0.0, 60.0, 100.0]), "p": np.full(3, 100.0)}
    values["dT"] = np.full(3, 60.0)
    assert (f._every_root(values, (255.0, 262.0)).status == _roots.NONE).all()
    assert (f._every_root(values, None).status == _roots.ONE).all()
    found = f.evaluate(
        basis="physical", f_w=Q_(0.0, "percent"), p=Q_(100.0, "hPa"), dT=Q_(60.0, "K")
    )
    assert found.to("K").magnitude == pytest.approx(178.49, abs=0.01)
    p = np.array(
        [10.0, 20.0, 30.0, 50.0, 70.0, 100.0, 150.0, 200.0, 300.0, 500.0, 1000.0]
    )
    grid = np.meshgrid(
        p, np.geomspace(0.5, 60.0, 25), [0.0, 40.0, 80.0, 100.0], indexing="ij"
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        swept = f.evaluate(
            outside="ignore",
            p=Q_(grid[0], "hPa"),
            dT=Q_(grid[1], "K"),
            f_w=Q_(grid[2], "percent"),
        )
    assert swept.magnitude.size == 1100
    assert not np.isnan(swept.magnitude).any()


# --- Monotonicity within a relative bound (case 15) -------------------------


def test_the_threshold_is_proven_increasing_in_u_below_saturation() -> None:
    f = F["schumann1996_threshold_temperature_liquid"]
    box = {"G": (1.49, math.nextafter(1.49, math.inf))}
    box["T_LM"] = (T_LM, math.nextafter(T_LM, math.inf))
    below = monotonicity(f, "U", {**box, "U": (0.0, 0.99)})
    assert (below.status, below.direction, below.strict) == (
        "proven",
        "increasing",
        True,
    )
    # The default interval of T_LC ends at T_LM, its bound, and starts
    # above 0 K.
    low, high = below.over["T_LC"]
    assert 0.0 < low < 1e-300
    assert high == math.nextafter(T_LM, math.inf)
    # Up to saturation, h_T vanishes at the corner: unproven, never refuted.
    up = monotonicity(f, "U", {**box, "U": (0.0, 1.0)})
    assert (up.status, up.direction) == ("unproven", None)


def test_a_sign_is_kept_below_the_smallest_float() -> None:
    from nomogram.monotonicity import _float

    tiny = mpmath.mpf("1e-400")
    assert _float(tiny, -1) == math.ulp(0.0)
    assert _float(-tiny, 1) == -math.ulp(0.0)
    assert _float(-tiny, -1) == -math.ulp(0.0)
    assert _float(tiny, 1) == math.ulp(0.0)
    assert _float(mpmath.mpf(0), -1) == 0.0


# --- A loop through an implicit equation (case 16) --------------------------

HELPER = (
    SOURCE
    + """
[formulations.humidity]
label = "U, a loop through T_LC that leaves it as it is"
expression = "U_0 + 1e-300 * T_LC"
fixed_units = true
output = { identifier = "U", kind = "RelativeHumidity", unit = "UNITLESS", description = "U" }
inputs = [
  { identifier = "U_0", kind = "RelativeHumidity", unit = "UNITLESS", description = "U" },
  { identifier = "T_LC", kind = "ThermodynamicTemperature", unit = "K", description = "T_LC" },
]

[[formulations.humidity.citations]]
reference = "src"
"""
)


@pytest.mark.parametrize("u", [0.42, 1.0])
@pytest.mark.parametrize("start", [T_LM + 5.0, T_LM + 0.5])
def test_a_loop_keeps_the_threshold_below_its_bound(u: float, start: float) -> None:
    eq11 = F["schumann1996_threshold_temperature_liquid"]
    helper = load_catalog([HELPER]).formulations["humidity"]
    system = System(
        "loop",
        "A loop through equation 11",
        (Equation(helper), Equation(eq11)),
        start={"T_LC": "300"},
    )
    solution = system.evaluate(
        T_LM=Q_(T_LM, "K"), U_0=Q_(u, ""), G=G, start={"T_LC": Q_(start, "K")}
    )
    found = float(solution["T_LC"].to("K").magnitude)
    direct = float(
        eq11.evaluate(T_LM=Q_(T_LM, "K"), U=Q_(u, ""), G=G).to("K").magnitude
    )
    assert found <= T_LM
    assert found == pytest.approx(direct, abs=1e-9)
