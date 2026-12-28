# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Sets of solutions of numerical inverses: points, plateaus, steps back."""

import dataclasses
import math
import warnings
from typing import Any

import numpy as np
import pytest
import sympy
from bundled_catalog import bundled_documents

from nomogram.catalog import catalog, load_catalog
from nomogram.expression import ExpressionError, _pieces
from nomogram.inversion import (
    PLATEAU_TOLERANCE,
    InversionError,
    NumericalInverse,
    SolutionSet,
    invert,
)
from nomogram.model import (
    Derivation,
    Formulation,
    OutOfDomainError,
    RootWarning,
    ValidityWarning,
)
from nomogram.monotonicity import monotonicity
from nomogram.semantics import semantic_catalog
from nomogram.units import Q_

FORMULATIONS = catalog().formulations


def inverse(source: Formulation, **options: Any) -> NumericalInverse:
    """The numerical inverse of a formulation of one input, onto that input."""
    (x,) = source.inputs
    found = invert(source, x.identifier, output=x, input=source.output, **options)
    assert isinstance(found, NumericalInverse)
    return found


def unit_of(found: NumericalInverse) -> Any:
    """The pint unit of the source's output."""
    return semantic_catalog().units[found.source.output.unit].pint


def sets(found: NumericalInverse, *targets: float, **options: Any) -> SolutionSet:
    """The sets of solutions of targets, in the unit of the source's output."""
    arguments: dict[str, Any] = {
        found.input.identifier: Q_(list(targets), unit_of(found)),
        **options,
    }
    return found.solutions(**arguments)


def numbers(source: Formulation) -> dict[Any, float]:
    """The values of the coefficients and constants, by SymPy symbol."""
    pairs = [(c.identifier, c.value) for c in source.coefficients]
    pairs += [(k.identifier, k.value) for k in source.constants]
    return {sympy.Symbol(name, real=True): value for name, value in pairs}


#: The variable of the definitions by pieces the oracle reads.
X = sympy.Symbol("x", real=True)


def oracle(definition: Any, target: float, search: tuple[float, float]) -> Any:
    """The solutions of definition = target over the search interval, for a
    definition by pieces in x: by ``solveset`` on each branch, over the set
    where SymPy says it holds (``as_expr_set_pairs``, the first condition
    that holds choosing the branch)."""
    found: Any = sympy.EmptySet
    for expression, where in definition.as_expr_set_pairs(sympy.Interval(*search)):
        found = found | sympy.solveset(expression - target, X, where)
    return found


def bisected(
    source: Formulation, target: float, search: tuple[float, float]
) -> tuple[float, float]:
    """The ends of the solutions of source = target over the search
    interval, for a monotonic source: by bisection on the predicates
    source >= target and source > target (<= and < where it decreases)."""
    (x,) = source.inputs
    unit = semantic_catalog().units[x.unit].pint

    def at(value: float) -> float:
        given: dict[str, Any] = {x.identifier: Q_(value, unit)}
        return float(source.evaluate(**given).magnitude)

    sign = 1.0 if at(search[1]) >= at(search[0]) else -1.0

    def first(strict: bool) -> float:
        low, high = search
        for _ in range(100):
            middle = (low + high) / 2
            gap = sign * (at(middle) - target)
            if gap > 0 or (gap == 0 and not strict):
                high = middle
            else:
                low = middle
        return high

    return first(strict=False), first(strict=True)


# --- The mixed-phase fraction of the IFS -------------------------------------

FRACTION = FORMULATIONS["ecmwf_ifs_mixed_phase_fraction"]
#: Its definition typed from the source, apart from the catalog.
TYPED_FRACTION = sympy.Piecewise(
    (0, X <= 250.16),
    (((X - 250.16) / (273.16 - 250.16)) ** 2, X < 273.16),
    (1, True),
)


def test_the_plateaus_of_the_mixed_phase_fraction() -> None:
    found = inverse(FRACTION, search=(230.0, 290.0))
    t_ice, t_0 = FRACTION.coefficients[0].value, FRACTION.constants[0].value
    solved = sets(found, 0.0, 1.0, 0.25)
    assert list(solved.state) == ["interval", "interval", "point"]
    # Ends read on the conditions, never bisected.
    assert list(solved.low.magnitude[:2]) == [230.0, t_0]
    assert list(solved.high.magnitude[:2]) == [t_ice, 290.0]
    assert solved.low_closed.all()
    assert solved.high_closed.all()
    assert list(solved.low_searched) == [True, False, False]
    assert list(solved.high_searched) == [False, True, False]
    (point,) = oracle(TYPED_FRACTION, 0.25, (230.0, 290.0))
    assert solved.low.magnitude[2] == pytest.approx(float(point), rel=1e-12)
    assert solved.high.magnitude[2] == solved.low.magnitude[2]
    # The oracle gives the plateaus too.
    assert oracle(TYPED_FRACTION, 0.0, (230.0, 290.0)) == sympy.Interval(230.0, t_ice)
    # And the bisection on the predicates, every end.
    for row, target in enumerate((0.0, 1.0, 0.25)):
        ends = bisected(FRACTION, target, (230.0, 290.0))
        assert ends == pytest.approx(
            (solved.low.magnitude[row], solved.high.magnitude[row]), rel=1e-12
        )


def test_evaluate_gives_nan_on_a_plateau() -> None:
    found = inverse(FRACTION, search=(230.0, 290.0))
    with pytest.warns(RootWarning, match=r"not one point .* solutions\(\) gives"):
        values = found.evaluate(alpha=Q_([0.0, 1.0, 0.25], "")).magnitude
    assert np.isnan(values[:2]).all()
    assert values[2] == pytest.approx(261.66, rel=1e-12)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert float(found.evaluate(alpha=Q_(0.25, "")).magnitude) == pytest.approx(
            261.66, rel=1e-12
        )


def test_the_tolerance_of_a_plateau_is_relative() -> None:
    # Within PLATEAU_TOLERANCE of 1, the plateau; beyond it, a point next
    # to T_0. Of 0, the value itself only.
    found = inverse(FRACTION, search=(230.0, 290.0))
    half, four = PLATEAU_TOLERANCE / 2, 4 * PLATEAU_TOLERANCE
    targets = (1.0 - half, 1.0 + half, 1.0 - four, 1.0 + four, 1e-300, -0.0)
    solved = sets(found, *targets)
    assert list(solved.state) == [
        "interval",
        "interval",
        "point",
        "empty",
        "point",
        "interval",
    ]
    t_ice, t_0 = FRACTION.coefficients[0].value, FRACTION.constants[0].value
    assert t_ice < solved.low.magnitude[4] < solved.low.magnitude[2] < t_0


def test_every_point_of_a_plateau_is_a_solution() -> None:
    found = inverse(FRACTION, search=(230.0, 290.0))
    solved = found.solutions(alpha=Q_(1.0, ""))
    inside = np.linspace(solved.low.magnitude, solved.high.magnitude, 101)
    values = FRACTION.evaluate(T=Q_(inside, "K")).magnitude
    assert np.abs(values - 1.0).max() <= PLATEAU_TOLERANCE


# --- A decreasing copy -------------------------------------------------------

DECREASING = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.d]
label = "One minus the mixed-phase fraction"
fixed_units = true
expression = "piecewise((1, T <= T_ice), (1 - ((T - T_ice) / (T_0 - T_ice)) ** 2, T_ice < T < T_0), (0, T >= T_0))"
output = { identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }
inputs = [{ identifier = "T", kind = "ThermodynamicTemperature", unit = "K", description = "in" }]
coefficients = { T_ice = 250.16, T_0 = 273.16 }

[[formulations.d.citations]]
reference = "src"
"""


def test_a_decreasing_copy_has_the_same_sets() -> None:
    copy = load_catalog([DECREASING]).formulations["d"]
    found = inverse(copy, search=(230.0, 290.0))
    assert found.monotonicity is not None
    assert found.monotonicity.direction == "decreasing"
    mirrored = sets(found, 1.0, 0.0, 0.75)
    original = sets(inverse(FRACTION, search=(230.0, 290.0)), 0.0, 1.0, 0.25)
    for name in (
        "state",
        "low_closed",
        "high_closed",
        "low_searched",
        "high_searched",
    ):
        assert list(getattr(mirrored, name)) == list(getattr(original, name))
    assert list(mirrored.low.magnitude[:2]) == list(original.low.magnitude[:2])
    assert list(mirrored.high.magnitude[:2]) == list(original.high.magnitude[:2])
    (point,) = oracle(sympy.piecewise_fold(1 - TYPED_FRACTION), 0.75, (230.0, 290.0))
    assert mirrored.low.magnitude[2] == pytest.approx(float(point), rel=1e-12)
    # Next to T_ice, 1 - (dT / 23)^2 rounds to 1 within about 2e-7 K: the
    # bisection sees the plateau go on that far.
    for row, target in enumerate((1.0, 0.0, 0.75)):
        ends = bisected(copy, target, (230.0, 290.0))
        assert ends == pytest.approx(
            (mirrored.low.magnitude[row], mirrored.high.magnitude[row]), abs=1e-6
        )


# --- The profile coefficient of Paulus (1989) --------------------------------

PAULUS = FORMULATIONS["paulus1989_profile_coefficient"]
#: Its definition typed from the source, apart from the catalog.
TYPED_PAULUS = sympy.Piecewise(
    (0.05, X <= -3.75),
    (0.065 + 0.004 * X, X <= -0.12),
    (0.109 + 0.367 * X, X <= 0.14),
    (0.155 + 0.021 * X, True),
)


def test_a_plateau_a_gap_and_a_step_back() -> None:
    found = inverse(PAULUS, search=(-5.0, 1.0), step_back=0.2)
    solved = sets(found, 0.05, 0.0647, 0.16, 0.157)
    assert list(solved.state) == ["interval", "empty", "pair", "point"]
    assert (solved.low.magnitude[0], solved.high.magnitude[0]) == (-5.0, -3.75)
    assert bool(solved.low_closed[0])
    assert bool(solved.high_closed[0])
    assert bool(solved.low_searched[0])
    assert not solved.high_searched[0]
    assert np.isnan([solved.low.magnitude[1], solved.high.magnitude[1]]).all()
    for row, target in ((2, 0.16), (3, 0.157)):
        points = sorted(float(p) for p in oracle(TYPED_PAULUS, target, (-5.0, 1.0)))
        ends = sorted({solved.low.magnitude[row], solved.high.magnitude[row]})
        assert ends == pytest.approx(points, rel=1e-9)
    assert solved.low.magnitude[2:] == pytest.approx([0.138965, 0.130790], rel=1e-5)
    assert solved.high.magnitude[2] == pytest.approx(0.238095, rel=1e-5)


def test_evaluate_within_a_step_back_gives_either_solution() -> None:
    found = inverse(PAULUS, search=(-5.0, 1.0), step_back=0.2)
    with pytest.warns(RootWarning) as caught:
        values = found.evaluate(Gamma_e=Q_([0.05, 0.0647, 0.16, 0.157], "")).magnitude
    messages = " ".join(str(w.message) for w in caught)
    assert "solutions() gives them" in messages
    assert "within a gap" in messages
    assert np.isnan(values[:2]).all()
    solved = sets(found, 0.16)
    assert values[2] in (solved.low.magnitude[0], solved.high.magnitude[0])
    (point,) = oracle(TYPED_PAULUS, 0.157, (-5.0, 1.0))
    assert values[3] == pytest.approx(float(point), rel=1e-12)


def test_both_points_of_a_step_back_solve_and_not_their_middle() -> None:
    found = inverse(PAULUS, search=(-5.0, 1.0), step_back=0.2)
    solved = sets(found, 0.16)
    low, high = solved.low.magnitude[0], solved.high.magnitude[0]
    values = PAULUS.evaluate(Ri_b=Q_([low, high, (low + high) / 2], "")).magnitude
    assert values[:2] == pytest.approx([0.16, 0.16], rel=1e-12)
    assert abs(values[2] - 0.16) > 1e-3


# --- The pressure of ITU-R P.835 and ISO 2533 --------------------------------


def test_the_pressure_steps_back_at_11_km() -> None:
    p835 = FORMULATIONS["itu_r_p835_pressure"]
    found = inverse(p835, method="numerical")
    solved = sets(found, 226.321594)
    assert solved.state[0] == "pair"
    # Closed form of each layer: the troposphere, then the isothermal layer.
    c = {k.identifier: k.value for k in p835.coefficients}
    below = c["T_0"] * ((226.321594 / c["P_0"]) ** (-c["L_0"] / c["k"]) - 1) / c["L_0"]
    above = 11 - c["T_1"] * math.log(226.321594 / c["P_1"]) / c["k"]
    assert solved.low.magnitude[0] == pytest.approx(below, rel=1e-9)
    assert solved.high.magnitude[0] == pytest.approx(above, rel=1e-9)
    assert (below, above) == pytest.approx((10.9999718, 11.0000282), rel=1e-8)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        value = float(found.evaluate(P=Q_(226.321594, "hPa")).magnitude)
    assert value == pytest.approx(below, rel=1e-9) or value == pytest.approx(
        above, rel=1e-9
    )


def test_iso_2533_steps_back_at_20_km() -> None:
    iso = FORMULATIONS["iso2533_pressure"]
    found = inverse(iso, method="numerical")
    assert found.monotonicity is not None
    cut = 20000.0
    assert cut in found.monotonicity.steps
    near = iso.evaluate(H_p=Q_([np.nextafter(cut, 0), np.nextafter(cut, 1e9)], "m"))
    target = float(np.mean(near.magnitude))
    solved = sets(found, target)
    assert solved.state[0] == "pair"
    low, high = solved.low.magnitude[0], solved.high.magnitude[0]
    assert low <= cut <= high
    back = iso.evaluate(H_p=Q_([low, high], "m")).magnitude
    assert back == pytest.approx([target, target], rel=1e-12)
    # Closed form of each layer: the isothermal one, then the next.
    c = {k.identifier: k.value for k in iso.coefficients}
    below = (c["c_2"] - math.log(target / c["p_2"])) / c["k_2"]
    above = (c["a_3"] / target ** (1 / c["e_3"]) - 1) / c["b_3"]
    assert (low, high) == pytest.approx((below, above), rel=1e-9)


# --- The Charnock coefficient of COARE 3.6 -----------------------------------


def test_a_plateau_closed_by_its_neighbour() -> None:
    charnock = FORMULATIONS["coare36_charnock_coefficient"]
    found = inverse(charnock, search=(3.0, 30.0))
    u_max = next(c.value for c in charnock.coefficients if c.identifier == "U_max")
    solved = sets(found, 0.0273, 0.0274)
    assert list(solved.state) == ["interval", "empty"]
    # The branch above U_max leaves it out; the branch below reaches its value.
    assert (solved.low.magnitude[0], solved.high.magnitude[0]) == (u_max, 30.0)
    assert bool(solved.low_closed[0])
    assert bool(solved.high_closed[0])
    assert bool(solved.high_searched[0])
    assert not solved.low_searched[0]
    with pytest.warns(RootWarning, match="solutions"):
        value = found.evaluate(alpha=Q_(0.0273, "")).magnitude
    assert math.isnan(value)
    # Beyond the image, NaN without a warning, as outside the domains.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        beyond = found.evaluate(alpha=Q_(0.0274, "")).magnitude
    assert math.isnan(beyond)


# --- A relative bound cuts a plateau -----------------------------------------

PROBE = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.d]
label = "Probe"
expression = "piecewise((c, x <= c), (2 * x - c, x > c))"
fixed_units = true
output = {{ identifier = "y", kind = "ThermodynamicTemperature", unit = "K", description = "out" }}
inputs = [{{ identifier = "x", kind = "ThermodynamicTemperature", unit = "K", description = "in" }}]
coefficients = {{ c = 300.0 }}

[[formulations.d.citations]]
reference = "src"
{domains}"""


def probe(
    *domains: str, search: tuple[float, float] = (250.0, 400.0)
) -> NumericalInverse:
    """The inverse of the probe, with these domains in its citation."""
    text = "".join(f"\n[[formulations.d.citations.domains]]\n{d}\n" for d in domains)
    source = load_catalog([PROBE.format(domains=text)]).formulations["d"]
    return inverse(source, search=search)


RELATIVE = 'bounds = {}\nat_most = { y = "x" }\ncriterion = "y never exceeds x"'


def test_a_relative_bound_cuts_a_plateau_to_a_point() -> None:
    found = probe(RELATIVE)
    solved = found.solutions(y=Q_(300.0, "K"))
    assert (solved.state, solved.low.magnitude, solved.high.magnitude) == (
        "point",
        300.0,
        300.0,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert float(found.evaluate(y=Q_(300.0, "K")).magnitude) == 300.0
    # Without the domains, the whole plateau.
    whole = found.solutions(y=Q_(300.0, "K"), outside="ignore")
    assert (whole.state, whole.low.magnitude, whole.high.magnitude) == (
        "interval",
        250.0,
        300.0,
    )


def test_the_options_on_a_set_partly_outside() -> None:
    found = probe("bounds = { x = [270.0, 400.0] }")
    target = Q_(300.0, "K")
    cut = found.solutions(y=target)
    assert (cut.state, cut.low.magnitude, cut.high.magnitude) == (
        "interval",
        270.0,
        300.0,
    )
    assert not cut.low_searched
    with pytest.warns(ValidityWarning, match="partly or wholly outside"):
        whole = found.solutions(y=target, outside="warn")
    assert (whole.low.magnitude, whole.high.magnitude) == (250.0, 300.0)
    with pytest.raises(OutOfDomainError, match="partly or wholly outside"):
        found.solutions(y=target, outside="raise")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert found.solutions(y=target, outside="ignore").low.magnitude == 250.0
    # evaluate: NaN on the plateau whatever the option, never an error.
    for outside in ("nan", "warn", "raise", "ignore"):
        with pytest.warns(RootWarning):
            value = found.evaluate(y=target, outside=outside).magnitude
        assert math.isnan(value)


@pytest.mark.parametrize(
    ("basis", "low"), [("stated", 270.0), ("physical", 250.0), ("all", 270.0)]
)
def test_the_basis_of_the_domains_that_cut_a_plateau(basis: Any, low: float) -> None:
    found = probe("bounds = { x = [270.0, 400.0] }")
    solved = found.solutions(y=Q_(300.0, "K"), basis=basis)
    assert (solved.state, solved.low.magnitude, solved.high.magnitude) == (
        "interval",
        low,
        300.0,
    )


def test_warn_and_raise_on_a_set_wholly_inside() -> None:
    found = probe("bounds = { x = [240.0, 400.0] }")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for outside in ("warn", "raise"):
            solved = found.solutions(y=Q_(300.0, "K"), outside=outside)
            assert (solved.low.magnitude, solved.high.magnitude) == (250.0, 300.0)


def test_sets_wholly_outside() -> None:
    found = probe("bounds = { x = [350.0, 400.0] }", search=(250.0, 500.0))
    solved = found.solutions(y=Q_([300.0, 450.0, 600.0, 900.0], "K"))
    assert list(solved.state) == ["outside", "point", "outside", "empty"]
    assert np.isnan(solved.low.magnitude[[0, 2, 3]]).all()
    assert solved.low.magnitude[1] == 375.0


def test_a_plateau_split_by_the_domains_is_not_represented() -> None:
    first = "bounds = { x = [250.0, 260.0] }"
    # Two citations, by union: the plateau falls in two parts.
    text = PROBE.format(domains=f"\n[[formulations.d.citations.domains]]\n{first}\n")
    text += '\n[references.other]\nauthors = "Other, O."\ntitle = "Another title"\n'
    text += 'status = "verified"\n'
    text += '\n[[formulations.d.citations]]\nreference = "other"\n'
    text += "\n[[formulations.d.citations.domains]]\nbounds = { x = [290.0, 400.0] }\n"
    found = inverse(load_catalog([text]).formulations["d"], search=(250.0, 400.0))
    with pytest.raises(InversionError, match="several parts"):
        found.solutions(y=Q_(300.0, "K"))
    with pytest.warns(RootWarning, match="solutions"):
        assert math.isnan(found.evaluate(y=Q_(300.0, "K")).magnitude)


TOLERANCE = (
    "bounds = { x = [270.0, 400.0] }\ntolerance = { x = 0.2 }\n"
    'criterion = "fitted within 0.2 K"'
)


def test_a_bound_widened_by_its_tolerance_cuts_a_plateau() -> None:
    # The admitted values start at 269.8 K, which is no bound of the
    # domains, next to one: found between samples, then by bisection.
    found = probe(TOLERANCE)
    solved = found.solutions(y=Q_(300.0, "K"))
    assert solved.state == "interval"
    assert solved.low.magnitude == pytest.approx(269.8, rel=1e-9)
    assert solved.high.magnitude == 300.0


# --- What solutions() does not represent -------------------------------------

STEPS = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.d]
label = "Steps"
expression = "{expression}"
fixed_units = true
output = {{ identifier = "y", kind = "ThermodynamicTemperature", unit = "K", description = "out" }}
inputs = [{{ identifier = "x", kind = "ThermodynamicTemperature", unit = "K", description = "in" }}]

[[formulations.d.citations]]
reference = "src"
"""


def defined(expression: str) -> Formulation:
    """A source of one input from its expression, in K."""
    return load_catalog([STEPS.format(expression=expression)]).formulations["d"]


def stepping(expression: str, search: tuple[float, float]) -> NumericalInverse:
    """The numerical inverse of a definition that steps back, every step
    accepted."""
    return inverse(
        defined(expression), search=search, step_back=math.inf, method="numerical"
    )


#: Steep before a junction at 1.01, where it reaches 50.41, and not proven
#: monotonic: the rounding of its apex at 0.3, the end of the search.
STEEP = "piecewise((((x - 0.3) / 0.1) ** 2, x <= 1.01), ({after} + x, x > 1.01))"


def test_a_step_back_is_seen_where_the_proof_fails() -> None:
    # From 50.41 back to 49.01, which samples alone jump over: 50 is
    # reached twice, at 1.0071 and 2.
    source = defined(STEEP.format(after=48))
    assert monotonicity(source, "x", (0.3, 100.0)).status == "unproven"
    for step_back in (None, math.inf):
        with pytest.raises(InversionError, match=r"steps back by 0\.0278 .*x = 1\.01"):
            inverse(source, search=(0.3, 100.0), step_back=step_back)


def test_a_small_step_back_without_a_proof_gives_both_solutions() -> None:
    # From 50.41 back to 50.408, 4e-5 of the value.
    found = inverse(defined(STEEP.format(after=49.398)), search=(0.3, 100.0))
    verdict = found.monotonicity
    assert verdict is not None
    assert verdict.status == "unproven"
    assert dict(verdict.steps) == pytest.approx({1.01: 0.002 / 50.41})
    assert dict(verdict.widths) == {1.01: math.inf}
    solved = found.solutions(y=Q_(50.409, "K"))
    assert solved.state == "pair"
    low, high = 0.3 + 0.1 * math.sqrt(50.409), 1.011
    assert solved.low.magnitude == pytest.approx(low, rel=1e-12)
    assert solved.high.magnitude == pytest.approx(high, rel=1e-12)


def test_a_jump_is_listed_where_the_proof_fails() -> None:
    found = inverse(defined(STEEP.format(after=59)), search=(0.3, 100.0))
    verdict = found.monotonicity
    assert verdict is not None
    assert dict(verdict.jumps) == pytest.approx({1.01: 9.6})
    solved = sets(found, 50.0, 55.0, 61.0)
    assert list(solved.state) == ["point", "empty", "point"]


@pytest.mark.parametrize("top", [5.0, 20.0, 40.0])
def test_a_jump_small_beside_the_range_leaves_a_gap(top: float) -> None:
    # From 1 to 1.5 at x = 1, whatever the values reached far from there:
    # 5e8 at 20, 5e17 at 40.
    source = defined(
        "piecewise((x, x <= 1), (x + 0.5, 1 < x < 2), (2.5 * exp(x - 2), x >= 2))"
    )
    found = inverse(source, search=(0.0, top), method="numerical")
    solved = sets(found, 1.0, 1.25, 1.75)
    assert list(solved.state) == ["point", "empty", "point"]
    with pytest.warns(RootWarning, match="jumps forward"):
        assert math.isnan(found.evaluate(y=Q_(1.25, "K")).magnitude)


def test_the_rounding_of_a_continuous_junction_is_no_jump() -> None:
    # 0.1 x - 0.3 is 5.6e-17 at 3, not 0: the branches meet all the same.
    source = defined("piecewise((0.1 * x - 0.3, x <= 3), (0.2 * x - 0.6, x > 3))")
    found = inverse(source, search=(0.0, 10.0), method="numerical")
    targets = (0.0, 1e-17, 3e-17, 1e-16)
    solved = sets(found, *targets)
    assert list(solved.state) == ["point"] * len(targets)
    assert solved.low.magnitude == pytest.approx(3.0, rel=1e-12)


def test_a_plateau_with_a_point_across_a_step_back() -> None:
    # Constant at 101 up to 100, then from 100.5 rising again: 101 is
    # reached on the plateau and once more beyond the junction.
    found = stepping("piecewise((101, x <= 100), (x + 0.5, x > 100))", (99.0, 102.0))
    with pytest.raises(
        InversionError, match=r"\[99\.0, 100\.0\].*step back at x = 100\.0"
    ):
        found.solutions(y=Q_(101.0, "K"))
    with pytest.warns(RootWarning, match="none of the sets .* an interval and a"):
        assert math.isnan(found.evaluate(y=Q_(101.0, "K")).magnitude)
    # Within the step but below the plateau: one solution, beyond it.
    solved = found.solutions(y=Q_(100.75, "K"))
    assert solved.state == "point"
    assert solved.low.magnitude == pytest.approx(100.25)


def test_more_than_two_solutions_across_steps_back() -> None:
    found = stepping(
        "piecewise((x, x <= 100), (x - 0.6, 100 < x <= 101), (x - 1.2, x > 101))",
        (99.0, 102.0),
    )
    with pytest.raises(InversionError, match="more than two solutions"):
        found.solutions(y=Q_(99.9, "K"))
    # evaluate gives none of the three, whatever the option.
    for outside in ("nan", "ignore"):
        with pytest.warns(RootWarning, match="none of the sets .* more than two"):
            value = found.evaluate(y=Q_(99.9, "K"), outside=outside).magnitude
        assert math.isnan(value)
    solved = found.solutions(y=Q_(99.5, "K"))
    assert solved.state == "pair"


def test_a_plateau_reached_again_only_beyond_the_search_interval() -> None:
    # 101 on the plateau up to 100; beyond, x + 0.5 reaches 101 at 100.5
    # only, past the search interval.
    found = stepping("piecewise((101, x <= 100), (x + 0.5, x > 100))", (99.0, 100.2))
    solved = found.solutions(y=Q_(101.0, "K"))
    assert (solved.state, solved.low.magnitude, solved.high.magnitude) == (
        "interval",
        99.0,
        100.0,
    )
    assert (bool(solved.low_searched), bool(solved.high_searched)) == (True, False)


def test_a_staircase_that_steps_back_by_a_rounding() -> None:
    # Accepted by default: the step back, 1e-4, is within STEP_BACK_TOLERANCE
    # of the value. Each plateau is reached on its own side only.
    source = defined("piecewise((5, x <= 100), (6, 100 < x <= 101), (5.9999, x > 101))")
    found = inverse(source, search=(99.0, 102.0))
    solved = sets(found, 6.0, 5.9999, 5.99995)
    assert list(solved.state) == ["interval", "interval", "empty"]
    assert list(solved.low.magnitude[:2]) == [100.0, 101.0]
    assert list(solved.high.magnitude[:2]) == [101.0, 102.0]
    assert not solved.low_closed[:2].any()
    assert list(solved.high_searched[:2]) == [False, True]


@pytest.mark.parametrize(
    ("target", "expected"), [(0.75, (0.75, 1.25)), (0.6, (0.6, 1.1))]
)
def test_a_pair_next_to_a_junction_that_jumps_forward(
    target: float, expected: tuple[float, float]
) -> None:
    # Down by 10 at 0, then back by 0.5 at 1: the target is reached on
    # either side of 1, and the side after it starts beyond 0.5.
    found = stepping(
        "piecewise((x + 10, x <= 0), (x, 0 < x <= 1), (x - 0.5, x > 1))", (-0.1, 2.0)
    )
    solved = found.solutions(y=Q_(target, "K"))
    assert solved.state == "pair"
    assert (solved.low.magnitude, solved.high.magnitude) == pytest.approx(
        expected, rel=1e-12
    )


@pytest.mark.parametrize(
    ("expression", "target", "gap"),
    [
        # Increasing: the branch above holds the junction, at 110.
        ("piecewise((x, x < 100), (x + 10, x >= 100))", 110.0, 105.0),
        # Decreasing: the branch on the left holds it, at 200.
        ("piecewise((300 - x, x <= 100), (250 - x, x > 100))", 200.0, 175.0),
    ],
)
def test_a_target_taken_at_a_jump_by_the_branch_holding_it(
    expression: str, target: float, gap: float
) -> None:
    found = inverse(defined(expression), search=(90.0, 110.0), method="numerical")
    solved = found.solutions(y=Q_(target, "K"))
    assert (solved.state, solved.low.magnitude) == ("point", 100.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert float(found.evaluate(y=Q_(target, "K")).magnitude) == 100.0
    assert found.solutions(y=Q_(gap, "K")).state == "empty"
    with pytest.warns(RootWarning, match="within a gap"):
        assert math.isnan(found.evaluate(y=Q_(gap, "K")).magnitude)


def test_a_target_within_the_rounding_of_a_plateau_across_a_step_back() -> None:
    # 6.8 on the plateau after 101, reached once more at 100.8: one ulp
    # below, the same answer.
    found = stepping(
        "piecewise((5, x <= 100), (x - 94, 100 < x <= 101), (6.8, x > 101))",
        (99.0, 102.0),
    )
    for target in (6.8, np.nextafter(6.8, 0)):
        with pytest.raises(InversionError, match="an interval and a point"):
            found.solutions(y=Q_(float(target), "K"))


@pytest.mark.parametrize(
    ("expression", "target", "closed", "searched"),
    [
        # The condition leaves out the start of the search, where the value
        # changes; the value goes on beyond its stop.
        ("piecewise((0, x <= 250), (5, x > 250))", 5.0, (False, True), (False, True)),
        ("piecewise((0, x < 260), (5, x >= 260))", 0.0, (True, False), (True, False)),
        # The value goes on below the start of the search.
        (
            "piecewise((0, x <= 255), (x - 255, x > 255))",
            0.0,
            (True, True),
            (True, False),
        ),
        # Two piecewise definitions: the branches on either side reach the
        # value of the plateau and leave it at once.
        (
            (
                "piecewise((x - 245, x < 250), (5, 250 <= x <= 255), (x - 250, x > 255))"
                " * piecewise((1, x <= 300), (2, x > 300))"
            ),
            5.0,
            (True, True),
            (False, False),
        ),
        # A nested definition, which has no branch beyond the stop: the
        # outer one keeps the value there.
        (
            (
                "piecewise((piecewise((x - 245, x < 255), (10, 255 <= x <= 260)), "
                "x <= 260), (10, x > 260))"
            ),
            10.0,
            (True, True),
            (False, True),
        ),
    ],
)
def test_an_end_of_the_search_is_searched_where_the_value_goes_on(
    expression: str,
    target: float,
    closed: tuple[bool, bool],
    searched: tuple[bool, bool],
) -> None:
    found = inverse(defined(expression), search=(250.0, 260.0))
    solved = found.solutions(y=Q_(target, "K"))
    assert solved.state == "interval"
    assert (bool(solved.low_closed), bool(solved.high_closed)) == closed
    assert (bool(solved.low_searched), bool(solved.high_searched)) == searched


def test_an_end_whose_value_goes_on_only_at_the_end_is_not_searched() -> None:
    # 201 on (10.5, 13), which the side after reaches at 13 and leaves at
    # once: the solutions end at the stop of the search.
    found = inverse(
        defined(
            "piecewise((-x + 210.5, x <= 10.5), (201.0, 10.5 < x < 13.0), "
            "(-2 * x + 227.0, x >= 13.0))"
        ),
        search=(10.5, 13.0),
        method="numerical",
    )
    solved = found.solutions(y=Q_(201.0, "K"))
    assert solved.state == "interval"
    assert (bool(solved.low_closed), bool(solved.high_closed)) == (False, True)
    assert (bool(solved.low_searched), bool(solved.high_searched)) == (False, False)


JUNCTIONS = (
    # A branch that holds only at a junction that steps back, its value
    # beyond the side after (12), between both sides (9.5), below both (288,
    # decreasing), or that of the plateau before (200.5).
    "piecewise((x, x < 10), (12, 10 <= x <= 10), (x + 1, x > 10))",
    "piecewise((x, x < 10), (9.5, 10 <= x <= 10), (x - 1, x > 10))",
    "piecewise((300 - x, x < 10), (288, 10 <= x <= 10), (299 - x, x > 10))",
    (
        "piecewise((200.5, 7.5 <= x <= 7.5), (-0.5 * x + 201.25, x <= 2.5), "
        "(199.5, 2.5 < x < 7.5), (199.5, 7.5 < x <= 14.0), (200.5, x > 14.0))"
    ),
    # A junction that no branch holds.
    "piecewise((x, x < 10), (x - 1, x > 10))",
    # A junction held by a side, steeper than the tolerance over a float,
    # or where the value is near zero.
    "piecewise((x - 10, x <= 10), (x - 10.0001, x > 10))",
    "piecewise((10 - x, x < 10), (10.0009765625 - x, x >= 10))",
    "piecewise((1000000 * (x - 10) + 5, x <= 10), (1000000 * (x - 10) + 4, x > 10))",
    # A jump forward that no branch holds.
    "piecewise((x, x < 10), (x + 1, x > 10))",
    # A value of its own at a power of two, where the floats are twice as
    # close below as above, increasing and decreasing.
    "piecewise((x, x < 1), (6, 1 <= x <= 1), (x + 10, x > 1))",
    "piecewise((600 - x, x < 256), (300, 256 <= x <= 256), (590 - x, x > 256))",
    # Two junctions two floats apart.
    (
        "piecewise((x, x < 1), (x + 10, 1 <= x < 1.0000000000000004), "
        "(x + 20, x >= 1.0000000000000004))"
    ),
)


@pytest.mark.parametrize(
    ("expression", "search", "target"),
    [
        (JUNCTIONS[0], (5.0, 15.0), 11.5),
        (JUNCTIONS[0], (5.0, 15.0), 12.0),
        (JUNCTIONS[0], (5.0, 15.0), 10.5),
        (JUNCTIONS[1], (5.0, 15.0), 9.75),
        (JUNCTIONS[2], (5.0, 15.0), 288.5),
        (JUNCTIONS[3], (0.0, 14.0), 200.25),
        (JUNCTIONS[3], (0.0, 14.0), 200.0625),
        (JUNCTIONS[4], (5.0, 15.0), 12.0),
        (JUNCTIONS[4], (5.0, 15.0), 9.5),
        (JUNCTIONS[5], (5.0, 15.0), 0.0),
        (JUNCTIONS[6], (5.0, 15.0), 0.0009765625),
        (JUNCTIONS[7], (9.0, 11.0), 5.0),
        (JUNCTIONS[8], (5.0, 15.0), 11.5),
        (JUNCTIONS[8], (5.0, 15.0), 12.0),
        (JUNCTIONS[8], (5.0, 15.0), 10.5),
        (JUNCTIONS[9], (0.0, 2.0), 3.0),
        (JUNCTIONS[9], (0.0, 2.0), 8.0),
        (JUNCTIONS[10], (250.0, 260.0), 340.0),
        (JUNCTIONS[11], (0.0, 2.0), 5.0),
        (JUNCTIONS[11], (0.0, 2.0), 15.0),
    ],
)
def test_a_junction_of_a_value_of_its_own_or_of_none(
    expression: str, search: tuple[float, float], target: float
) -> None:
    found = stepping(expression, search)
    truth = sorted(
        float(v) for v in oracle(found.source.sympy_expression, target, search)
    )
    solved = sets(found, target)
    state = {0: "empty", 1: "point", 2: "pair"}[len(truth)]
    assert solved.state[0] == state
    if not truth:
        with pytest.warns(RootWarning, match="within a gap"):
            assert math.isnan(found.evaluate(y=Q_(target, "K")).magnitude)
        return
    got = [solved.low.magnitude[0], solved.high.magnitude[0]]
    assert got == pytest.approx([truth[0], truth[-1]], rel=1e-12)
    # evaluate gives one of them.
    value = float(found.evaluate(y=Q_(target, "K")).magnitude)
    assert min(abs(value - t) for t in truth) <= 1e-12 * abs(value)


def test_a_side_holds_a_junction_where_a_nested_definition_has_none() -> None:
    # At 10 the outer definition takes x - 1; the inner one, which holds
    # at neither side of 10 there, is not used.
    found = stepping(
        "piecewise((piecewise((x, x < 10), (x + 1, x > 10)), x < 10), "
        "(x - 1, x >= 10))",
        (5.0, 15.0),
    )
    solved = sets(found, 9.0)
    assert solved.state[0] == "pair"
    got = [solved.low.magnitude[0], solved.high.magnitude[0]]
    assert got == pytest.approx([9.0, 10.0], rel=1e-12)
    value = float(found.evaluate(y=Q_(9.0, "K")).magnitude)
    assert min(abs(value - 9.0), abs(value - 10.0)) <= 1e-11


def test_three_solutions_across_a_junction_of_a_value_of_its_own() -> None:
    found = stepping(JUNCTIONS[1], (5.0, 15.0))
    with pytest.raises(
        InversionError,
        match=r"9\.5 has more than two solutions, across the steps "
        r"back at x = 10\.0",
    ):
        sets(found, 9.5)


@pytest.mark.parametrize("start", [0.0, -1.0])
def test_an_end_of_the_search_where_the_source_is_not_finite(start: float) -> None:
    # ln(x) searched from 0, where its image is infinite, or from -1, where
    # it has none.
    found = inverse(defined("ln(x)"), search=(1.0, 10.0), method="numerical")
    replaced = dataclasses.replace(found, search=(start, 10.0))
    solved = sets(replaced, 0.0, 1.0, 2.0)
    assert list(solved.state) == ["point", "point", "point"]
    assert list(solved.low.magnitude) == pytest.approx(
        [1.0, math.e, math.exp(2.0)], rel=1e-12
    )


def test_a_gap_next_to_an_end_of_the_search_where_the_source_is_not_finite() -> None:
    # ln(x) jumps forward by 1 at 2: the gap stays one, the image at 0
    # infinite.
    found = inverse(
        defined("piecewise((ln(x), x < 2), (ln(x) + 1, x >= 2))"),
        search=(1.0, 10.0),
        method="numerical",
    )
    replaced = dataclasses.replace(found, search=(0.0, 10.0))
    assert list(sets(replaced, 1.0, 1.2, 1.6).state) == ["empty"] * 3


@pytest.mark.parametrize(
    ("expression", "target"),
    [
        ("1 / x", 1e18),
        ("piecewise((1 / x, x < 2), (1 / x - 1, x >= 2))", 1e20),
    ],
)
def test_no_gap_where_the_source_is_steep_next_to_an_end_not_finite(
    expression: str, target: float
) -> None:
    # Steep next to 0, where the image is infinite: the image changes more
    # over the last bracket than over the scale of the source, and no
    # junction lies there.
    found = inverse(defined(expression), search=(1.0, 10.0), method="numerical")
    replaced = dataclasses.replace(found, search=(0.0, 10.0))
    solved = sets(replaced, target)
    assert solved.state[0] == "point"
    assert solved.low.magnitude[0] == pytest.approx(1 / target, rel=1e-9)


@pytest.mark.parametrize(
    ("expression", "search"),
    [
        # A jump forward of a continuous expression, at 0, from -pi/2 to
        # pi/2, with no piecewise definition or away from its junction.
        ("x + atan(1 / x)", (-1.0, 1.0)),
        ("piecewise((x + atan(1 / x), x < 5), (x + 10, x >= 5))", (-1.0, 6.0)),
    ],
)
def test_a_gap_away_from_the_junctions_of_the_conditions(
    expression: str, search: tuple[float, float]
) -> None:
    found = inverse(defined(expression), search=search, method="numerical")
    assert sets(found, 1.0).state[0] == "empty"
    with pytest.warns(RootWarning, match="within a gap"):
        assert math.isnan(found.evaluate(y=Q_(1.0, "K")).magnitude)


def test_a_search_interval_not_finite_is_left_as_it_is() -> None:
    # The end without a value is not moved: the bisection would never end.
    found = inverse(defined("ln(x)"), search=(1.0, 10.0), method="numerical")
    replaced = dataclasses.replace(found, search=(-math.inf, math.inf))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert sets(replaced, 1.0).state.shape == (1,)


@pytest.mark.parametrize(
    "inner",
    [
        # The inner definition holds no branch from 10, where its parent
        # does not hold either; or it covers every value.
        "piecewise((x, x < 5), (x + 1, 5 <= x < 10))",
        "piecewise((x, x < 5), (x + 1, x >= 5))",
    ],
)
def test_a_nested_definition_needs_a_branch_only_where_its_parent_holds(
    inner: str,
) -> None:
    source = defined(f"piecewise(({inner}, x < 10), (20, x >= 10))")
    verdict = monotonicity(source, "x", (0.0, 12.0))
    assert (verdict.status, verdict.direction, verdict.strict) == (
        "proven",
        "increasing",
        False,
    )
    (plateau,) = verdict.plateaus
    assert (plateau.low, plateau.high, plateau.value) == (10.0, 12.0, (20.0, 20.0))
    assert dict(verdict.jumps) == {5.0: 1.0, 10.0: 9.0}
    found = inverse(source, search=(0.0, 12.0), method="numerical")
    solved = sets(found, 20.0, 7.0)
    assert list(solved.state) == ["interval", "point"]
    assert list(solved.low.magnitude) == [10.0, 6.0]
    assert list(solved.high.magnitude) == [12.0, 6.0]
    assert list(solved.high_searched) == [True, False]
    with pytest.warns(RootWarning, match="not one point"):
        values = found.evaluate(y=Q_([20.0, 7.0], "K")).magnitude
    assert math.isnan(values[0])
    assert values[1] == 6.0


@pytest.mark.parametrize(
    ("search", "target"),
    [
        ((1e-300, 1.0), 1e30),
        ((1e-300, 1.0), 2e29),
        ((1e-300, 1.0), 1e20),
        ((1e-40, 1e3), 1e30),
    ],
)
def test_the_bisection_reaches_a_solution_far_smaller_than_the_search(
    search: tuple[float, float], target: float
) -> None:
    # Halved in the order of floats down to adjacent floats: 1e-30 in
    # [1e-300, 1] as 1 would be, never within a false gap.
    found = inverse(defined("1 / x"), search=search, method="numerical")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        value = float(found.evaluate(y=Q_(target, "K")).magnitude)
    assert value == pytest.approx(1 / target, rel=4 * np.finfo(float).eps, abs=0)


def test_the_bisection_reaches_a_solution_near_the_largest_float() -> None:
    # The last bracket is halved before its ends are added, which would
    # overflow there.
    found = inverse(defined("x / 2"), search=(1.0, 1.7e308), method="numerical")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        value = float(found.evaluate(y=Q_(6e307, "K")).magnitude)
    assert value == pytest.approx(1.2e308, rel=4 * np.finfo(float).eps, abs=0)


@pytest.mark.parametrize("method", ["auto", "numerical"])
def test_a_source_constant_over_the_search_interval_has_no_inverse(method: str) -> None:
    source = defined("piecewise((0, x <= 250), (5, x > 250))")
    with pytest.raises(
        InversionError, match=r"constant in x over \[260\.0, 270\.0\]: no inverse"
    ):
        inverse(source, search=(260.0, 270.0), method=method)


def test_two_plateaus_of_one_value_are_not_represented() -> None:
    # 5 up to 100, up to 6 by 100.5, then 5 again.
    found = stepping(
        "piecewise((5, x <= 100), (x - 94.5, 100 < x <= 100.5), (5, x > 100.5))",
        (99.0, 102.0),
    )
    with pytest.raises(InversionError, match="not represented"):
        found.solutions(y=Q_(5.0, "K"))
    with pytest.warns(RootWarning, match="none of the sets"):
        assert math.isnan(found.evaluate(y=Q_(5.0, "K")).magnitude)


def around_the_junctions(source: Formulation) -> tuple[float, float] | None:
    """The interval holding every junction of a source, widened on each side
    by its width (or half the magnitude of a single junction, or 1)."""
    node = next(
        n
        for n in sympy.preorder_traversal(source.sympy_expression)
        if isinstance(n, sympy.Piecewise)
    )
    values = numbers(source)
    try:
        pieces = _pieces(node, [source.inputs[0].identifier])
    except ExpressionError:
        return None
    ends = sorted(
        {
            float(end.xreplace(values))
            for piece in pieces
            for end in (piece.low, piece.high)
        }
        - {math.inf, -math.inf}
    )
    if not ends:
        return None
    low, high = ends[0], ends[-1]
    margin = max(high - low, abs(high) / 2, 1.0)
    return low - margin, high + margin


@pytest.mark.parametrize("step_back", [None, 1e300])
def test_no_source_of_the_catalog_has_a_plateau_and_a_point(
    step_back: float | None,
) -> None:
    # Around its junctions, every numerical inverse of a piecewise source
    # of one input gives a set to each value of its plateaus: none is
    # reached again across a step back. A step back next to a plateau has
    # an infinite width, which no finite step_back accepts; the default
    # relative tolerance accepts it when it is small.
    examined = set()
    for source in FORMULATIONS.values():
        if source.implicit or len(source.inputs) != 1:
            continue
        if not source.sympy_expression.has(sympy.Piecewise):
            continue
        window = around_the_junctions(source)
        if window is None:
            continue
        try:
            found = inverse(
                source, search=window, step_back=step_back, method="numerical"
            )
        except InversionError:
            continue  # not monotonic there: no inverse at all
        assert found.monotonicity is not None
        values = [p.value[0] for p in found.monotonicity.plateaus]
        if values:
            examined.add(source.key)
            assert set(sets(found, *values, outside="ignore").state) == {"interval"}
    expected = {
        "coare36_charnock_coefficient",
        "ecmwf_ifs_mixed_phase_fraction",
        "fairall2003_charnock_coefficient",
    }
    if step_back is not None:
        # Its step back at 0.14, 1.5 % of the value, is beyond the default.
        expected.add("paulus1989_profile_coefficient")
    assert examined >= expected


def test_a_step_back_next_to_a_plateau_accepted_without_limit() -> None:
    # The profile function of Paulus (1989) holds at 2 below -2.2, and
    # steps back there to 2.0034 as it decreases: 2 is reached on the
    # plateau, and once more beyond the junction.
    source = FORMULATIONS["paulus1989_profile_function"]
    found = inverse(source, search=(-6.0, 1.0), step_back=math.inf, method="numerical")
    with pytest.raises(InversionError, match=r"an interval and a point"):
        sets(found, 2.0)
    with pytest.raises(InversionError, match="beyond step_back = 1e"):
        inverse(source, search=(-6.0, 1.0), step_back=1e300, method="numerical")


# --- A scale other than the reference ---------------------------------------

ON_IPTS68 = """
[references.src]
authors = "Author, A."
title = "A title"
status = "verified"

[formulations.d]
label = "Probe on IPTS-68"
expression = "{expression}"
fixed_units = true
output = {{ identifier = "y", kind = "DimensionlessRatio", unit = "UNITLESS", description = "out" }}
inputs = [{{ identifier = "x", kind = "CelsiusTemperature", unit = "DEG_C", description = "in" }}]

[[formulations.d.citations]]
reference = "src"
scales = {{ x = "ipts68" }}
"""


def on_ipts68(expression: str) -> Formulation:
    """A source whose input is on IPTS-68, which converts from -190 degC."""
    documents = [*bundled_documents("core"), ON_IPTS68.format(expression=expression)]
    return load_catalog(documents).formulations["d"]


def test_a_plateau_partly_beyond_the_scale_conversion_keeps_the_rest() -> None:
    source = on_ipts68("piecewise((2, x <= 20), (x - 18, x > 20))")
    scale = source.inputs[0].scale
    assert scale is not None
    found = inverse(source, search=(-195.0, 60.0))
    solved = sets(found, 2.0)
    carried = scale.interval_to_reference(-195.0, 20.0)
    assert carried is not None
    low, high = carried
    assert low == -190.0
    assert solved.state[0] == "interval"
    assert (solved.low.magnitude[0], solved.high.magnitude[0]) == (low, high)
    # Cut where the conversion stops: closed, not the end of the search.
    assert bool(solved.low_closed[0])
    assert not solved.low_searched[0]
    within = sets(inverse(source, search=(0.0, 60.0)), 2.0)
    assert bool(within.low_searched[0])


def test_a_plateau_on_another_scale_taken_as_it_is() -> None:
    found = inverse(
        on_ipts68("piecewise((2, x <= 20), (x - 18, x > 20))"), search=(-195.0, 60.0)
    )
    solved = found.solutions(y=Q_(2.0, ""), scale="ignore")
    assert (solved.state, solved.low.magnitude, solved.high.magnitude) == (
        "interval",
        -195.0,
        20.0,
    )
    assert bool(solved.low_searched)


def test_a_solution_beyond_the_scale_conversion_is_undefined() -> None:
    found = inverse(on_ipts68("x + 300"), search=(-250.0, 60.0), method="numerical")
    solved = sets(found, 60.0, 350.0)
    assert list(solved.state) == ["undefined", "point"]
    assert math.isnan(solved.low.magnitude[0])


# --- Shapes, targets and inverses built directly -----------------------------


def test_the_sets_take_the_shape_of_the_targets() -> None:
    found = inverse(FRACTION, search=(230.0, 290.0))
    scalar = found.solutions(alpha=Q_(0.25, ""))
    assert isinstance(scalar.state, str)
    assert isinstance(scalar.low_closed, bool)
    assert isinstance(scalar.low.magnitude, float)
    grid = found.solutions(alpha=Q_([[0.0, 0.25], [1.0, math.nan]], ""))
    assert grid.state.shape == (2, 2)
    assert grid.state.tolist() == [["interval", "point"], ["interval", "undefined"]]
    assert np.isnan(grid.low.magnitude[1, 1])
    assert not grid.low_closed[1, 1]


def test_an_infinite_target_has_no_solution() -> None:
    found = inverse(FRACTION, search=(230.0, 290.0))
    solved = found.solutions(alpha=Q_([math.inf, -math.inf, math.nan], ""))
    assert list(solved.state) == ["empty", "empty", "undefined"]


def test_the_sets_cannot_be_changed() -> None:
    solved = inverse(FRACTION, search=(230.0, 290.0)).solutions(
        alpha=Q_([0.0, 0.25], "")
    )
    with pytest.raises(dataclasses.FrozenInstanceError):
        solved.state = solved.state  # type: ignore[misc]
    for array in (solved.state, solved.low.magnitude, solved.low_searched):
        with pytest.raises(ValueError, match="read-only"):
            array[0] = array[1]


def test_an_inverse_whose_search_is_replaced_finds_its_own_sets() -> None:
    found = inverse(FRACTION, search=(230.0, 290.0))
    narrower = dataclasses.replace(found, search=(240.0, 280.0))
    t_ice, t_0 = FRACTION.coefficients[0].value, FRACTION.constants[0].value
    solved = sets(narrower, 0.0, 1.0)
    assert list(solved.low.magnitude) == [240.0, t_0]
    assert list(solved.high.magnitude) == [t_ice, 280.0]
    assert list(solved.low_searched) == [True, False]
    assert list(solved.high_searched) == [False, True]


def test_evaluate_far_from_every_step_back_does_not_search_across_them(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # The cost of a scalar evaluate stays that of one bisection.
    found = inverse(FORMULATIONS["itu_r_p835_pressure"], method="numerical")
    assert found.monotonicity is not None
    assert len(found.monotonicity.steps) == 6

    def across(*arguments: Any) -> None:
        raise AssertionError("searched across the steps back")

    monkeypatch.setattr(NumericalInverse, "_across_steps", across)
    assert float(found.evaluate(P=Q_(500.0, "hPa")).magnitude) == pytest.approx(
        5.574, rel=1e-3
    )


def test_the_plateaus_of_fairall_2003_are_no_point() -> None:
    # 0.011 below 10 m/s, 0.018 above 18 m/s, linear between.
    found = inverse(
        FORMULATIONS["fairall2003_charnock_coefficient"], search=(3.0, 30.0)
    )
    with pytest.warns(RootWarning, match="not one point"):
        values = found.evaluate(alpha=Q_([0.011, 0.018, 0.0145], "")).magnitude
    assert np.isnan(values[:2]).all()
    assert values[2] == pytest.approx(14.0, rel=1e-12)


def test_an_inverse_built_directly_finds_its_plateaus() -> None:
    checked = inverse(FRACTION, search=(230.0, 290.0))
    direct = NumericalInverse(
        key="direct",
        label="direct",
        output=checked.output,
        input=checked.input,
        source=FRACTION,
        search=checked.search,
        derivation=Derivation(FRACTION.key, "numerical inversion", "T"),
    )
    assert direct.monotonicity is None
    assert direct.solutions(alpha=Q_(0.0, "")).state == "interval"
    with pytest.warns(RootWarning):
        assert math.isnan(direct.evaluate(alpha=Q_(0.0, "")).magnitude)
    # A search interval the proof does not take: neither plateau nor step.
    unbounded = dataclasses.replace(direct, search=(230.0, math.inf))
    assert unbounded._verdict.method.startswith("not examined: ")
    assert unbounded._verdict.plateaus == ()


def built_directly(
    source: Formulation, search: tuple[float, float]
) -> NumericalInverse:
    """A numerical inverse built without invert(), which checks its ends."""
    (x,) = source.inputs
    return NumericalInverse(
        key="direct",
        label="direct",
        output=x,
        input=source.output,
        source=source,
        search=search,
        derivation=Derivation(source.key, "numerical inversion", x.identifier),
    )


@pytest.mark.parametrize("search", [(-0.5, 100.0), (-10.0, 200.0)])
def test_an_inverse_built_directly_without_a_value_at_its_ends(
    search: tuple[float, float],
) -> None:
    # The pressure of ITU-R P.835 has no value below 0 km nor above 86 km:
    # the search moves each end to the outermost samples with one.
    found = built_directly(FORMULATIONS["itu_r_p835_pressure"], search)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        heights = found.evaluate(P=Q_([500.0, 100.0, 1.0], "hPa"))
    assert heights.to("km").magnitude == pytest.approx(
        [5.5744, 16.1798, 47.8204], abs=1e-4
    )
    assert list(found.solutions(P=Q_([500.0, 1.0], "hPa")).state) == ["point"] * 2


def test_an_inverse_built_directly_with_a_value_between_its_ends_only() -> None:
    found = built_directly(defined("piecewise((x ** 2, 1 <= x <= 3))"), (0.0, 4.0))
    values = found.evaluate(y=Q_([2.0, 4.0, 9.0], "K")).magnitude
    assert values == pytest.approx([math.sqrt(2.0), 2.0, 3.0], rel=1e-12)
    nowhere = built_directly(defined("piecewise((x, x > 100))"), (0.0, 10.0))
    with pytest.raises(InversionError, match="no value at the ends"):
        nowhere.evaluate(y=Q_(1.0, "K"))
    with pytest.raises(InversionError, match="no value at the ends"):
        nowhere.solutions(y=Q_(1.0, "K"))


def test_solutions_checks_its_input() -> None:
    found = inverse(FRACTION, search=(230.0, 290.0))
    with pytest.raises(TypeError, match="expected the input alpha"):
        found.solutions(beta=Q_(0.0, ""))
    with pytest.raises(ValueError, match="outside"):
        found.solutions(alpha=Q_(0.0, ""), outside="drop")  # type: ignore[arg-type]
